# SPDX-License-Identifier: GPL-2.0-or-later
"""Pass the public SAI report between jobs independently of raw artifact storage."""
import base64
from datetime import datetime
import gzip
import json
import os
from pathlib import Path

FILES = ("report.txt", "latest.json", "summary.md")


def newer(candidate, reports):
    """Check the poll's snapshot and check again against the publisher's checkout."""
    previous = reports / "latest.json"
    if not previous.exists():
        return True
    old = json.loads(previous.read_text())
    if old["run_id"] == candidate["run_id"] and old.get("terminal"):
        return False
    return datetime.fromisoformat(candidate["completed_at"]) > datetime.fromisoformat(old["completed_at"])


def read_files(artifacts):
    return {name: (artifacts / name).read_text() for name in FILES}


def bundle(artifacts):
    encoded = base64.b64encode(gzip.compress(json.dumps(read_files(artifacts)).encode())).decode()
    # Fit both the Actions job output and a single Linux environment variable.
    # Oversized reports still travel with the full artifact.
    return encoded if len(encoded) <= 100_000 else ""


def publish(reports, artifacts, encoded, action_url):
    if encoded:
        files = json.loads(gzip.decompress(base64.b64decode(encoded, validate=True)))
    else:
        files = read_files(artifacts)
    latest = json.loads(files["latest.json"])
    if not newer(latest, reports):
        print(f"Already published {latest['run_id']} or a newer report.")
        return
    for name in FILES:
        (reports / name).write_text(files[name])
    (reports / "README.md").write_text(
        "# SAI cuSOLVERMp tester\n\n"
        "Computing resources are provided by [OPEN-SAI](https://www.open-sai.com/?lang=en-US) "
        "(Open Source Supercomputing Center of SAI).\n\n"
        "Four V100 GPUs, four MPI ranks and four OpenMP threads per rank. "
        "Tests run inside the complete build-verified CP2K Apptainer image.\n\n"
        "[Latest report](report.txt) · [Detailed results](summary.md) · "
        f"[Test]({latest['action_url']}) · [Publication]({action_url})\n\n"
        "Raw inputs, outputs and provenance are retained on SAI and, when uploaded, "
        "in Action artifacts for 90 days. The source commit in the report identifies the tested image.\n\n"
        "An isolated self-hosted runner on the relay VPS checks hourly for new "
        "development/16V100 builds and refreshes the test each Beijing day. "
        "SAI accepts only the fixed tester commands through a dedicated restricted SSH key.\n")


if __name__ == "__main__":
    publish(Path("reports"), Path("artifacts"), os.environ["REPORT_BUNDLE"], os.environ["ACTION_URL"])
