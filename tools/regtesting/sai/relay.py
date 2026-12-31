#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
"""Drive the restricted SAI endpoint from the VPS GitHub runner."""
import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import subprocess
import tarfile
import time

import publication


def action_url(number):
    return f"{os.environ['GITHUB_SERVER_URL']}/{os.environ['GITHUB_REPOSITORY']}/actions/runs/{number}"


def remote(*args, binary=False):
    command = ["ssh", "-F", os.environ["SAI_SSH_CONFIG"], "sai-cp2k-tester", " ".join(args)]
    result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=180)
    if result.returncode:
        raise RuntimeError(result.stderr.decode(errors="replace").strip())
    return result.stdout if binary else json.loads(result.stdout)


def outputs(**items):
    if os.environ.get("GITHUB_OUTPUT"):
        with open(os.environ["GITHUB_OUTPUT"], "a") as stream:
            for key, value in items.items():
                stream.write(f"{key}={value}\n")


def wait_for_run(state):
    run_id = state["run_id"]
    deadline = time.monotonic() + 45 * 60
    previous = None
    while not state.get("terminal"):
        if time.monotonic() > deadline:
            raise TimeoutError(f"Slurm run {run_id} is still active; a later Action will resume it")
        text = f"Slurm {state.get('job')}: {state.get('state')} {state.get('detail', '')}"
        if text != previous:
            print(text, flush=True)
            previous = text
        time.sleep(15)
        # A lost observation does not resubmit/cancel the live allocation.
        for attempt in range(3):
            try:
                state = remote("status", run_id)
                break
            except (RuntimeError, subprocess.TimeoutExpired):
                if attempt == 2:
                    raise
                time.sleep(10)
    return state


def extract_report(raw, state):
    destination = raw.parent
    with tarfile.open(raw) as archive:
        for source, target in (("results/report.txt", "report.txt"),
                               ("results/summary.md", "summary.md"),
                               ("results/final.json", "latest.json")):
            member = archive.getmember(source)
            if not member.isfile() or member.size > 3_000_000:
                raise ValueError("invalid report artifact")
            (destination / target).write_bytes(archive.extractfile(member).read())
    final = json.loads((destination / "latest.json").read_text())
    report = (destination / "report.txt").read_text()
    summary = (destination / "summary.md").read_text()
    # The harness can print its own Status before the controller's final verdict.
    fields = dict(re.findall(r"^(CommitSHA|ImageSHA256|Status|ReportTime|ActionURL): (.+)$", report, re.M))
    expected = dict(CommitSHA=state["source_sha"], ImageSHA256=state["image_sha256"],
                    Status=state["status"], ReportTime=state["completed_at"], ActionURL=state["action_url"])
    markers = [f"[Action]({state['action_url']})", f"CP2K: `{state['source_sha']}`", f"Status: **{state['status']}**"]
    if state["job"]:
        markers.append(f"Slurm `{state['job']}`:")
    if final != state or fields != expected or not all(marker in summary for marker in markers):
        raise ValueError("downloaded report differs from final server state")
    print(report, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--force", action="store_true")
    mode.add_argument("--report-run-id")
    args = parser.parse_args()
    if args.report_run_id is not None and not re.fullmatch(r"github-[0-9]{1,20}-[0-9]{1,6}", args.report_run_id):
        parser.error("expected a SAI run ID: github-<run>-<attempt>")
    destination = Path("artifacts")
    destination.mkdir(exist_ok=True)
    raw = destination / "raw-files.tar.gz"
    run_id = args.report_run_id or f"github-{os.environ['GITHUB_RUN_ID']}-{os.environ['GITHUB_RUN_ATTEMPT']}"
    state = latest = None
    try:
        inspect = remote("inspect")
        if inspect["uid"] != 1478400824 or not inspect["container"] or inspect["home_ssh_visible"] or inspect["code_writable"]:
            raise ValueError("SAI submission container isolation check failed")
        (destination / "submission-container.json").write_text(json.dumps(inspect, indent=2) + "\n")
        if args.report_run_id:
            # fetch only accepts finalized runs. status on a live run could release a held job.
            raw.write_bytes(remote("fetch", run_id, binary=True))
            state = remote("status", run_id)
        else:
            latest = remote("latest")
            print(f"Latest build-verified CP2K image: {latest['source_sha']} ({latest['image_sha256']})", flush=True)
            state = remote("start", run_id, latest["image_sha256"], os.environ["GITHUB_SHA"],
                           "force" if args.force else "once")
            run_id = state["run_id"]
            if state.get("skipped"):
                if (not state["terminal"] or state["status"] != "OK" or
                        any(state[k] != latest[k] for k in ("source_sha", "image_sha256", "server_version"))):
                    raise ValueError("cached result differs from the selected image or controller")
                del state["skipped"]  # Only the start response has this flag.
                print(f"Image already tested by {run_id}; no GPU job submitted.")
            else:
                state = wait_for_run(state)
        if (not state["terminal"] or state["run_id"] != run_id
                or state["action_url"] != action_url(run_id.split("-")[1])):
            raise ValueError("unexpected final run identity")
        if not publication.newer(state, Path("reports")):
            print(f"Already published {run_id} or a newer report.")
            outputs(publish="false", skipped="true")
            if os.environ.get("GITHUB_STEP_SUMMARY"):
                Path(os.environ["GITHUB_STEP_SUMMARY"]).write_text(
                    f"Report already current. Previous test: [{state['status']}]({state['action_url']}).\n")
            return 0
        if not args.report_run_id:
            raw.write_bytes(remote("fetch", run_id, binary=True))
        extract_report(raw, state)
    except Exception as exc:
        print(f"::error::{exc}", flush=True)
        # A publication failure must not supersede the completed result with a
        # newer UNKNOWN, which would block recovery on the next poll.
        if args.report_run_id or (state and (state.get("terminal") or state.get("skipped"))):
            outputs(publish="false", skipped="false")
            return 1
        # Infrastructure failures replace stale success, without claiming that
        # an untested image passed or that a still-running allocation failed.
        source = (state or latest or {}).get("source_sha")
        report = f"CommitSHA: {source}\n" if source else ""
        report += f"Summary: Tester infrastructure: {' '.join(str(exc).split())}\nStatus: UNKNOWN\n"
        (destination / "report.txt").write_text(report)
        final = dict(status="UNKNOWN", source_sha=source, run_id=run_id,
                     completed_at=datetime.now(timezone.utc).isoformat(), error=str(exc),
                     action_url=action_url(os.environ["GITHUB_RUN_ID"]))
        (destination / "latest.json").write_text(json.dumps(final, indent=2) + "\n")
        (destination / "summary.md").write_text("SAI tester infrastructure error: " + str(exc) + "\n")
    outputs(publish="true", skipped="false", report=publication.bundle(destination))
    if os.environ.get("GITHUB_STEP_SUMMARY"):
        Path(os.environ["GITHUB_STEP_SUMMARY"]).write_text((destination / "summary.md").read_text())
    return 0 if state and state.get("status") == "OK" else 1


if __name__ == "__main__":
    raise SystemExit(main())
