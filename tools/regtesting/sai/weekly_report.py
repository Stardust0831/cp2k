# SPDX-License-Identifier: GPL-2.0-or-later
"""Dashboard format for the weekly SAI GPU benchmarks."""

import math
from pathlib import Path
import re

INPUTS = {
    "QS/CsPbI3-500-OT-GPU-grid.inp": "CsPbI3_OT",
    "QS_diag/Ag500-Gamma-cuSOLVERMp.inp": "Ag500_Gamma",
    "QS_diag/CsPbI3-500-diag-cuSOLVERMp.inp": "CsPbI3_diag",
    "QS_kp/Ag192-k222-cuSOLVERMp.inp": "Ag192_k222",
}


def timings(text):
    """Use average total and average self times as in plot_performance.py."""
    _, header, table = text.rpartition("T I M I N G")
    if not header:
        return {}
    rows = table.splitlines()[5:]
    values = {}
    for row in rows:
        if row.strip().startswith("----"):
            if len(values) > 1:
                total = values.pop("total")
                return dict(
                    total=total, **dict(sorted(values.items(), key=lambda x: -x[1])[:5])
                )
            break
        fields = row.split()
        if len(fields) != 7:
            break
        name = fields[0]
        if not values and name != "CP2K":
            break
        try:
            value = float(fields[5 if name == "CP2K" else 3])
        except ValueError:
            break
        if not math.isfinite(value) or value < 0:
            break
        if name == "CP2K":
            if value == 0:
                break
            values["total"] = value
        elif re.fullmatch(r"[A-Za-z0-9_.-]+", name):
            values[name] = value
    return {}


def dashboard(result):
    lines = [
        f"CommitSHA: {result['source_sha']}",
        f"Machine: SAI, {result['gpus']} x V100, {result['gpus']} MPI ranks x 4 OpenMP threads",
        f"Input revision: {result['input_commit']}",
        f"Slurm job: {result['job']}",
    ]
    cases = {case["input"]: case for case in result["cases"]}
    count = 0
    for path, label in INPUTS.items():
        case = cases.get(Path(path).name, {})
        times = case.get("timings", {})
        if case.get("state") != "COMPLETED" or not times.get("total") or len(times) < 2:
            lines.append(f"Missing successful timings for {path}")
            continue
        if not count:
            lines.append(
                'Plot: name="total", title="GPU benchmarks", ylabel="time [s]"'
            )
        lines.append(
            f'PlotPoint: plot="total", name="{label}", label="{label}", y={times["total"]}, yerr=0.0'
        )
        lines.append(
            f'Plot: name="{label}", title="{Path(path).stem}", ylabel="self time [s]"'
        )
        for name, value in times.items():
            if name != "total":
                lines.append(
                    f'PlotPoint: plot="{label}", name="{name}", label="{name}", y={value}, yerr=0.0'
                )
        count += 1
    ok = result["passed"] and count == len(INPUTS) and result["gpus"] == 8
    lines.append(
        f"Summary: SAI weekly GPU benchmarks, {result['gpus']} x V100, {count}/4 timed"
    )
    lines.append("Status: OK" if ok else "Status: FAILED")
    return "\n".join(lines) + "\n"
