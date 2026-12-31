"""Exercise the SSH boundary, interrupted submissions, and failure reporting."""
import importlib.util
import io
import json
import os
from pathlib import Path
import sys
import tarfile
import tempfile
import types
import unittest
from unittest.mock import call, patch

BASE = Path(__file__).resolve().parents[1]


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, BASE / path)
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


entry = module("entry", "deployment/entry.py")
server = module("server", "server.py")
with patch.object(sys, "path", [str(BASE), *sys.path]):
    import publication
    import relay


class GatewayTests(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.root = Path(self.directory.name).resolve()
        self.task = self.root / "state/runtime-tests/github-123-1"
        (self.task / "results").mkdir(parents=True)
        (self.root / "code").mkdir()
        (self.root / "code/version.json").write_text('{"version": 1}')
        self.request = dict(source_sha="a" * 40, artifact_sha256="b" * 64,
                            recipe_sha256="c" * 64, action_url="https://example.test/run/123",
                            server_version={"version": 1})
        server.write(self.task / "request.json", self.request)
        self.enterContext(patch.object(server, "ROOT", self.root))
        self.enterContext(patch.object(server, "STATE", self.root / "state"))

    def test_fixed_protocol(self):
        for command in ("inspect", "latest", "status github-123-1", "fetch github-123-1",
                        "start github-123-1 " + "b" * 64 + " " + "a" * 40 + " once"):
            with self.subTest(command=command):
                self.assertEqual(entry.parse_command(command), command.split())
        for command in ("", "bash", "inspect; id", "latest && id", "sftp", "scp -t /tmp/x",
                        "fetch ../../.ssh/id_ed25519", "status github-123-1 extra",
                        "start github-123-1 " + "b" * 64 + " " + "a" * 40 + " arbitrary"):
            with self.subTest(command=command), self.assertRaises(ValueError):
                entry.parse_command(command)

    def test_lost_submit_response_recovers_only_matching_held_job(self):
        (self.task / "submission.started").touch()
        replies = ["987|other-job|github-123-1\n456|cp2k-cusolvermp-github-123-1|github-123-1",
                   "456|PENDING|JobHeldUser"]
        with patch.object(server, "capture", side_effect=replies) as capture, patch.object(server.subprocess, "run") as run:
            result = server.describe(self.task)
        self.assertEqual(capture.call_args_list[0].args, ("squeue", "-h", "-u", "cp2k-ci", "-o", "%i|%j|%k"))
        self.assertEqual(result["job"], "456")
        self.assertEqual(result["state"], "RELEASED")
        self.assertEqual((self.task / "job.id").read_text(), "456\n")
        self.assertEqual(run.call_args.args[0], ["scontrol", "release", "456"])

    def test_ambiguous_submission_does_not_resubmit(self):
        (self.task / "submission.started").touch()
        with patch.object(server, "capture", return_value=""), self.assertRaisesRegex(ValueError, "Unresolved"):
            server.describe(self.task)
        self.assertFalse((self.task / "job.id").exists())

    def test_later_manual_hold_is_not_released(self):
        (self.task / "job.id").write_text("456\n")
        (self.task / "job.released").write_text("456\n")
        with patch.object(server, "capture", return_value="456|PENDING|JobHeldUser"), patch.object(server, "release") as release:
            result = server.describe(self.task)
        self.assertFalse(result["terminal"])
        release.assert_not_called()

    def test_departed_job_uses_exact_accounting_and_work_directory(self):
        (self.task / "job.id").write_text("456\n")
        row = f"456|COMPLETED|0:0|00:01|node|cp2k-ci|org-open-sai|gpu=4|{self.task}"
        for queue in ("", "4567|RUNNING|node"):
            with patch.object(server, "capture", side_effect=[queue, row]) as query, patch.object(server, "finalize") as finish:
                server.describe(self.task)
            self.assertEqual(query.call_args_list[0].args, ("squeue", "-h", "-u", "cp2k-ci", "-o", "%i|%T|%R"))
            self.assertEqual(finish.call_args.args[2]["job"], "456")
        with patch.object(server, "capture", side_effect=["", row + "-other"]), self.assertRaisesRegex(ValueError, "directory"):
            server.describe(self.task)

    def test_scheduler_query_errors_propagate(self):
        (self.task / "job.id").write_text("456\n")
        error = server.subprocess.CalledProcessError(1, ["squeue"])
        with patch.object(server, "capture", side_effect=error), self.assertRaises(server.subprocess.CalledProcessError):
            server.describe(self.task)

    def test_slurm_failure_cannot_publish_success(self):
        def report(task, request, error):
            (task / "results/report.txt").write_text("Status: " + ("FAILED" if error else "OK") + "\n")
        suite = types.SimpleNamespace(write_report=report)
        with patch.dict(sys.modules, cp2k_regtest_suite=suite):
            result = server.finalize(self.task, self.request, dict(job="456", state="FAILED",
                exit_code="1:0", user="cp2k-ci", account="org-open-sai", elapsed="00:01:00", nodes="node"))
        self.assertEqual(result["status"], "FAILED")
        self.assertEqual(json.loads((self.task / "results/final.json").read_text()), result)
        self.assertEqual(json.loads((self.root / "state/completed" / ("b" * 64 + ".json")).read_text()), result)

    def test_completed_job_from_wrong_user_or_account_is_rejected(self):
        def report(task, request, error):
            (task / "results/report.txt").write_text("Status: FAILED\n")
        suite = types.SimpleNamespace(write_report=report)
        for user, account in (("stardust", "org-open-sai"), ("cp2k-ci", "private-cp2k-ci")):
            with self.subTest(user=user, account=account), patch.dict(sys.modules, cp2k_regtest_suite=suite):
                result = server.finalize(self.task, self.request, dict(job="456", state="COMPLETED",
                    exit_code="0:0", user=user, account=account, elapsed="00:01:00", nodes="node"))
                self.assertEqual(result["status"], "FAILED")
                self.assertIn(f"user {user}, account {account}", result["error"])

    def test_same_image_skips_without_allocating(self):
        previous = dict(self.request, status="OK", terminal=True, run_id=self.task.name,
                        completed_at=server.datetime.now(server.timezone.utc).isoformat())
        server.write(self.task / "results/final.json", previous)
        (self.root / "state/completed").mkdir()
        server.write(self.root / "state/completed" / ("b" * 64 + ".json"), previous)
        modules = dict(cp2k_regtest=types.SimpleNamespace(), cp2k_regtest_suite=types.SimpleNamespace(),
                       delivery_layout=types.SimpleNamespace(load_artifact=None),
                       source_cache=types.SimpleNamespace(checksum=None))
        with patch.dict(sys.modules, modules), patch.object(server, "capture") as capture:
            result = server.start("github-124-1", "b" * 64, "a" * 40, "once")
        self.assertTrue(result["skipped"])
        capture.assert_not_called()
        previous["completed_at"] = "2000-01-01T00:00:00+00:00"
        server.write(self.root / "state/completed" / ("b" * 64 + ".json"), previous)
        with patch.dict(sys.modules, modules), patch.object(server, "records", return_value=[]):
            with self.assertRaisesRegex(ValueError, "not a build-verified"):
                server.start("github-124-1", "b" * 64, "a" * 40, "once")

    def test_relay_replaces_stale_success_on_transport_error(self):
        previous_cwd = Path.cwd()
        self.addCleanup(os.chdir, previous_cwd)
        os.chdir(self.root)
        environment = dict(GITHUB_RUN_ID="124", GITHUB_RUN_ATTEMPT="1", GITHUB_SHA="a" * 40,
                           GITHUB_SERVER_URL="https://github.com", GITHUB_REPOSITORY="Stardust0831/cp2k")
        inspect = dict(uid=1478400824, container="ubuntu-submit.sif", home_ssh_visible=False, code_writable=False)
        latest = dict(source_sha="d" * 40, image_sha256="b" * 64)
        with patch.dict(os.environ, environment, clear=True), patch.object(sys, "argv", ["relay.py"]), \
                patch.object(relay, "remote", side_effect=[inspect, latest, RuntimeError("SSH unavailable")]), \
                patch("builtins.print"):
            self.assertEqual(relay.main(), 1)
        final = json.loads(Path("artifacts/latest.json").read_text())
        self.assertEqual(final["status"], "UNKNOWN")
        self.assertEqual(final["source_sha"], latest["source_sha"])
        self.assertIn("Status: UNKNOWN", Path("artifacts/report.txt").read_text())

    def test_relay_rejects_previous_personal_account_before_submission(self):
        previous_cwd = Path.cwd()
        self.addCleanup(os.chdir, previous_cwd)
        os.chdir(self.root)
        environment = dict(GITHUB_RUN_ID="124", GITHUB_RUN_ATTEMPT="1", GITHUB_SHA="a" * 40,
                           GITHUB_SERVER_URL="https://github.com", GITHUB_REPOSITORY="Stardust0831/cp2k")
        inspect = dict(uid=1478400690, container="ubuntu-submit.sif", home_ssh_visible=False, code_writable=False)
        with patch.dict(os.environ, environment, clear=True), patch.object(sys, "argv", ["relay.py"]), \
                patch.object(relay, "remote", return_value=inspect) as remote, patch("builtins.print"):
            self.assertEqual(relay.main(), 1)
        remote.assert_called_once_with("inspect")
        final = json.loads(Path("artifacts/latest.json").read_text())
        self.assertEqual(final["status"], "UNKNOWN")
        self.assertIn("isolation check failed", final["error"])


class ReportTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.addCleanup(os.chdir, Path.cwd())
        os.chdir(directory.name)
        self.reports = Path("reports")
        self.reports.mkdir()
        self.previous = self.reports / "latest.json"
        self.output = Path("output")
        self.enterContext(patch.dict(os.environ, dict(
            GITHUB_RUN_ID="124", GITHUB_RUN_ATTEMPT="1", GITHUB_SHA="d" * 40,
            GITHUB_OUTPUT=str(self.output), GITHUB_STEP_SUMMARY="step.md",
            GITHUB_SERVER_URL="https://github.com", GITHUB_REPOSITORY="Stardust0831/cp2k"), clear=True))
        self.enterContext(patch("builtins.print"))
        self.inspect = dict(uid=1478400824, container="ubuntu-submit.sif", home_ssh_visible=False, code_writable=False)
        self.latest = dict(source_sha="a" * 40, image_sha256="b" * 64, server_version={"version": 1})
        self.final = dict(self.latest, status="OK", terminal=True, run_id="github-123-2", job="456",
                          action_url="https://github.com/Stardust0831/cp2k/actions/runs/123",
                          completed_at="2026-01-01T21:00:00+00:00")
        self.cached = dict(self.final, skipped=True)
        self.report = (f"CommitSHA: {self.final['source_sha']}\nImageSHA256: {self.final['image_sha256']}\n"
                       f"Status: OK\nStatus: OK\nReportTime: {self.final['completed_at']}\n"
                       f"ActionURL: {self.final['action_url']}\n")
        self.summary = (f"Status: **OK**\nCP2K: `{self.final['source_sha']}`\nSlurm `456`: COMPLETED\n"
                        f"[Action]({self.final['action_url']})\n")
        server.write(self.previous, dict(self.final, run_id="github-122-1", completed_at="2026-01-01T05:00:00+08:00"))

    def archive(self, **changes):
        files = {"final.json": json.dumps(self.final), "summary.md": self.summary, "report.txt": self.report}
        files.update(changes)
        raw = io.BytesIO()
        with tarfile.open(fileobj=raw, mode="w:gz") as archive:
            for name, content in files.items():
                member = tarfile.TarInfo("results/" + name)
                member.size = len(content.encode())
                archive.addfile(member, io.BytesIO(content.encode()))
        return raw.getvalue()

    def invoke(self, responses, *args, code=0):
        self.output.unlink(missing_ok=True)
        with patch.object(sys, "argv", ["relay.py", *args]), patch.object(relay, "remote", side_effect=responses) as remote:
            self.assertEqual(relay.main(), code)
        self.calls = remote.call_args_list
        return dict(line.split("=", 1) for line in self.output.read_text().splitlines())

    def poll(self, *responses, code=0):
        return self.invoke([self.inspect, self.latest, self.cached.copy(), *responses], code=code)

    def test_already_published_skips_fetch_and_upload(self):
        server.write(self.previous, self.final)
        self.assertEqual(self.poll(), {"publish": "false", "skipped": "true"})
        self.assertEqual(self.calls, [call("inspect"), call("latest"),
                                     call("start", "github-124-1", "b" * 64, "d" * 40, "once")])

    def test_cached_result_recovers_without_artifact_and_next_poll_skips(self):
        outputs = self.poll(self.archive())
        self.assertEqual(outputs["publish"], "true")
        self.assertEqual(self.calls[2:], [call("start", "github-124-1", "b" * 64, "d" * 40, "once"),
                                          call("fetch", "github-123-2", binary=True)])
        publication.publish(self.reports, Path("no-artifact"), outputs["report"], "https://example.test/124")
        self.assertEqual(json.loads(self.previous.read_text()), self.final)
        self.assertEqual((self.reports / "report.txt").read_text(), self.report)
        self.assertEqual((self.reports / "summary.md").read_text(), self.summary)
        self.assertEqual(self.poll(), {"publish": "false", "skipped": "true"})
        self.assertEqual(len(self.calls), 3)

    def test_publish_race_and_later_poll_cannot_overwrite_equal_or_newer_result(self):
        outputs = self.poll(self.archive())
        for stamp in ("2026-01-01T16:00:00-05:00", "2026-01-01T17:00:00-05:00"):
            other = dict(self.final, completed_at=stamp, run_id="github-125-1")
            server.write(self.previous, other)
            publication.publish(self.reports, Path("no-artifact"), outputs["report"], "https://example.test/124")
            self.assertEqual(json.loads(self.previous.read_text()), other)
            self.assertFalse((self.reports / "README.md").exists())
            self.assertEqual(self.poll()["publish"], "false")
            self.assertEqual(len(self.calls), 3)

    def test_report_only_never_starts_or_resumes_a_job(self):
        outputs = self.invoke([self.inspect, self.archive(), self.final], "--report-run-id", "github-123-2")
        self.assertEqual(outputs["publish"], "true")
        self.assertEqual(self.calls, [call("inspect"), call("fetch", "github-123-2", binary=True),
                                      call("status", "github-123-2")])
        result = self.invoke([self.inspect, RuntimeError("not finalized")], "--report-run-id", "github-123-2", code=1)
        self.assertEqual(result["publish"], "false")
        self.assertEqual(len(self.calls), 2)

    def test_report_only_must_match_requested_run_and_cannot_force(self):
        outputs = self.invoke([self.inspect, self.archive(), self.final], "--report-run-id", "github-125-1", code=1)
        self.assertEqual(outputs["publish"], "false")
        for args in (["--report-run-id", "bad id"], ["--report-run-id", "github-123-2", "--force"]):
            with patch.object(sys, "argv", ["relay.py", *args]), patch.object(sys, "stderr", io.StringIO()), \
                    patch.object(relay, "remote") as remote:
                with self.assertRaises(SystemExit):
                    relay.main()
                remote.assert_not_called()

    def test_failed_fetch_can_be_retried_without_newer_unknown(self):
        result = self.poll(RuntimeError("SSH timeout"), code=1)
        self.assertEqual(result["publish"], "false")
        self.assertFalse(Path("artifacts/latest.json").exists())
        self.assertEqual(self.poll(self.archive())["publish"], "true")

    def test_mixed_results_are_never_published(self):
        for name, content in (("final.json", json.dumps(dict(self.final, job="123"))),
                              ("final.json", json.dumps(self.cached)),
                              ("report.txt", self.report.replace("Status: OK\nReportTime", "Status: FAILED\nReportTime")),
                              ("report.txt", self.report.replace("a" * 40, "c" * 40)),
                              ("report.txt", self.report.replace("b" * 64, "e" * 64)),
                              ("report.txt", self.report.replace("21:00", "20:00")),
                              ("report.txt", self.report.replace("runs/123", "runs/122")),
                              ("summary.md", self.summary.replace("456", "457")),
                              ("summary.md", self.summary.replace("runs/123", "runs/122"))):
            with self.subTest(name=name, content=content):
                self.assertEqual(self.poll(self.archive(**{name: content}), code=1)["publish"], "false")

    def test_cached_result_must_match_the_original_action_controller_and_image(self):
        for changes in (dict(server_version={"version": 2}), dict(image_sha256="1" * 64),
                        dict(source_sha="2" * 40), dict(run_id="github-122-2"), dict(terminal=False)):
            with self.subTest(changes=changes):
                self.cached = dict(self.final, skipped=True, **changes)
                self.assertEqual(self.poll(code=1)["publish"], "false")
                self.assertEqual(len(self.calls), 3)

    def test_force_still_submits_and_publishes_a_new_result(self):
        running = dict(run_id="github-123-2", terminal=False, job="456", state="SUBMITTED")
        with patch.dict(os.environ, GITHUB_RUN_ID="123", GITHUB_RUN_ATTEMPT="2"), patch.object(relay.time, "sleep"):
            result = self.invoke([self.inspect, self.latest, running, self.final, self.archive()], "--force")
        self.assertEqual(self.calls[2:], [call("start", "github-123-2", "b" * 64, "d" * 40, "force"),
                                          call("status", "github-123-2"), call("fetch", "github-123-2", binary=True)])
        self.assertEqual(result["publish"], "true")

    def test_fresh_failure_publishes_even_when_report_needs_artifact(self):
        self.final.update(status="FAILED")
        self.report = self.report.replace("Status: OK\nReportTime", "Status: FAILED\nReportTime")
        self.summary = self.summary.replace("**OK**", "**FAILED**") + os.urandom(120000).hex()
        running = dict(run_id=self.final["run_id"], terminal=False, resumed=True)
        with patch.object(relay.time, "sleep"):
            result = self.invoke([self.inspect, self.latest, running, self.final, self.archive()], code=1)
        self.assertEqual(result["publish"], "true")
        self.assertEqual(result["report"], "")
        publication.publish(self.reports, Path("artifacts"), result["report"], "https://example.test/124")
        self.assertEqual(json.loads(self.previous.read_text()), self.final)


if __name__ == "__main__":
    unittest.main()
