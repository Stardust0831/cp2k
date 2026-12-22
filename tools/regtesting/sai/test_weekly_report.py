# SPDX-License-Identifier: GPL-2.0-or-later
from pathlib import Path
import unittest

from weekly_report import INPUTS, dashboard, timings

TABLE = """T I M I N G
 -
 ----
 SUBROUTINE
 MAXIMUM
 CP2K 1 1.0 0.1 0.2 10.0 11.0
 fft 2 2.0 3.0 4.0 5.0 6.0
 ----
"""


class WeeklyReportTest(unittest.TestCase):
    def test_average_times(self):
        self.assertEqual(timings(TABLE), {"total": 10.0, "fft": 3.0})
        for bad in ("", TABLE[:-6], TABLE.replace("3.0", "nan")):
            self.assertEqual(timings(bad), {})

    def test_report(self):
        cases = [
            dict(input=Path(p).name, state="COMPLETED", timings=timings(TABLE))
            for p in INPUTS
        ]
        result = dict(
            cases=cases,
            passed=True,
            gpus=8,
            job="1",
            source_sha="a" * 40,
            input_commit="b" * 40,
        )
        report = dashboard(result)
        self.assertIn("CommitSHA: " + "a" * 40, report)
        self.assertEqual(report.count("Plot: "), 5)
        self.assertTrue(report.endswith("Status: OK\n"))
        self.assertIn("Status: FAILED", dashboard(dict(result, passed=False)))
        del cases[0]["timings"]
        self.assertIn("3/4 timed\nStatus: FAILED", dashboard(result))
