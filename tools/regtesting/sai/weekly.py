# SPDX-License-Identifier: GPL-2.0-or-later
"""Run the GPU benchmarks from the tested CP2K revision."""
import json
from pathlib import Path
import shutil
import subprocess

from server import ROOT, STATE, source_reader, write
from weekly_report import INPUTS, timings


def last():
    pointer = STATE / "weekly/latest.json"
    if not pointer.exists():
        return {"empty": True}
    return observe(json.loads(pointer.read_text())["run_id"], None)


def observe(run_id, latest):
    task = STATE / "weekly" / run_id
    request = task / "request.json"
    if not request.exists() and latest is None:
        raise ValueError("missing weekly request")
    if not request.exists():
        image = latest()
        manifest = json.loads(Path(image["manifest"]).read_text())
        read = source_reader(image["source_sha"])
        inputs = [Path(path) for path in INPUTS]
        task.mkdir(parents=True, exist_ok=True)
        for i, source in enumerate(inputs):
            case = task / str(i)
            case.mkdir(exist_ok=True)
            (case / source.name).write_bytes(read(f"benchmarks/GPU/{source}"))
        shutil.copyfile(ROOT / "code/weekly.sbatch", task / "weekly.sbatch")
        record = dict(
            run_id=run_id,
            gpus=8,
            inputs=[p.name for p in inputs],
            input_commit=image["source_sha"],
            source_sha=image["source_sha"],
            image_sha256=image["image_sha256"],
        )
        write(request, record)
        job = (
            subprocess.check_output(
                [
                    "sbatch",
                    "--parsable",
                    "--account=org-open-sai",
                    "--chdir=" + str(task),
                    str(task / "weekly.sbatch"),
                    manifest["artifact"],
                    manifest["identity"]["install_prefix"],
                ],
                text=True,
            )
            .strip()
            .split(";")[0]
        )
        if not job.isdigit():
            raise ValueError("invalid Slurm job ID")
        record["job"] = job
        write(request, record)
        write(task.parent / "latest.json", {"run_id": run_id})
    record = json.loads(request.read_text())
    if "job" not in record:
        raise ValueError(
            "submission interrupted; inspect the recorded run before retrying"
        )
    job = record["job"]
    rows = subprocess.check_output(
        ["sacct", "-XnP", "-j", job, "-o", "JobID,State,ExitCode,Elapsed"], text=True
    )
    accounting = {
        fields[0]: fields[1:]
        for fields in (line.split("|") for line in rows.splitlines())
    }
    cases = []
    for i, name in enumerate(record["inputs"]):
        state, code, elapsed = accounting.get(f"{job}_{i}", ["PENDING", "", ""])[:3]
        case = dict(input=name, state=state, exit_code=code, elapsed=elapsed)
        result = task / str(i) / "result.json"
        if result.is_file():
            case.update(json.loads(result.read_text()))
            log = result.with_name("output.log")
            if state == "COMPLETED" and log.is_file():
                case["timings"] = timings(log.read_text(errors="replace"))
        cases.append(case)
    terminal = {
        "COMPLETED",
        "FAILED",
        "TIMEOUT",
        "CANCELLED",
        "OUT_OF_MEMORY",
        "NODE_FAIL",
        "PREEMPTED",
        "BOOT_FAIL",
        "DEADLINE",
        "REVOKED",
    }
    return dict(
        **record,
        cases=cases,
        terminal=all(c["state"].split()[0] in terminal for c in cases),
        passed=all(
            c["state"] == "COMPLETED" and c["exit_code"] == "0:0" and "energy" in c
            for c in cases
        ),
    )
