"""Supervisor lifecycle contracts; no Julia or real subprocess is launched."""
import contextlib
import importlib.util
import io
import json
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

SOURCE = Path(__file__).resolve().parents[1] / "scripts/run_experiments.py"
spec = importlib.util.spec_from_file_location("experiment_runner_under_test", SOURCE)
runner = importlib.util.module_from_spec(spec)
spec.loader.exec_module(runner)


class FakeProcess:
    pid = 43210  # killpg is mocked; this is never used as a real OS process ID.

    def __init__(self, exit_code=0, timeout=False):
        self.exit_code = exit_code
        self.timeout = timeout
        self.waits = 0

    def wait(self, timeout=None):
        self.waits += 1
        if self.timeout and self.waits == 1:
            raise subprocess.TimeoutExpired("fixture", timeout)
        return self.exit_code


class RunnerLifecycleTests(unittest.TestCase):
    def run_case(self, exit_code=0, timeout=False, launch_failure=False):
        # Cases are sequential because they patch module globals. Every file is
        # owned by this temporary fixture; no repository artifact is overwritten.
        with tempfile.TemporaryDirectory(prefix="runner-lifecycle-") as directory:
            root = Path(directory)
            executable = root / "not-executed-julia"
            executable.write_text("fixture only")
            process = FakeProcess(exit_code, timeout)
            argv = ["runner", "--julia", str(executable), "--stages",
                    "01-equilibria", "--phase", "tests", "--jobs", "1",
                    "--timeout", "0.1"]
            with (patch.object(runner, "ROOT", root),
                  patch.object(sys, "argv", argv),
                  patch.object(runner.signal, "signal"),
                  patch.object(runner.os, "killpg") as killpg,
                  patch.object(runner.subprocess, "check_output",
                               side_effect=["fixture-head\n", ""]),
                  patch.object(runner.subprocess, "Popen", return_value=process,
                               side_effect=OSError("fixture launch failure") if launch_failure else None) as popen,
                  patch.object(runner, "drain", wraps=runner.drain) as drain,
                  contextlib.redirect_stdout(io.StringIO())):
                result = runner.main()
                receipts = list((root / ".tools/runs").glob("*/timings.json"))
                self.assertEqual(len(receipts), 1)
                receipt = json.loads(receipts[0].read_text())
                record = receipt["stages"][0]["processes"][0]
                self.assertEqual(receipt["source_head_at_start"], "fixture-head")
                self.assertFalse(receipt["cancelled"])
                self.assertTrue(popen.call_args.kwargs["start_new_session"])
                self.assertEqual(popen.call_args.kwargs["env"]["JULIA_NUM_THREADS"], "1")
                return result, record, drain.call_count, killpg.call_args_list

    def test_success_preserves_receipt_and_cleanup(self):
        result, record, drains, signals = self.run_case()
        self.assertEqual((result, record["returncode"], record["timeout"]), (0, 0, False))
        self.assertEqual(drains, 1)
        self.assertEqual([call.args[1] for call in signals], [signal.SIGTERM, signal.SIGKILL])

    def test_nonzero_exit_is_not_hidden(self):
        result, record, drains, _ = self.run_case(exit_code=7)
        self.assertEqual((result, record["returncode"], record["timeout"]), (1, 7, False))
        self.assertEqual(drains, 1)

    def test_timeout_drains_once(self):
        result, record, drains, signals = self.run_case(timeout=True)
        self.assertEqual((result, record["returncode"], record["timeout"]), (1, 124, True))
        self.assertEqual(drains, 1)
        self.assertEqual([call.args[1] for call in signals], [signal.SIGTERM, signal.SIGKILL])

    def test_launch_failure_has_no_process_to_drain(self):
        result, record, drains, signals = self.run_case(launch_failure=True)
        self.assertEqual((result, record["returncode"]), (1, 127))
        self.assertEqual(record["error"], "fixture launch failure")
        self.assertEqual(drains, 0)
        self.assertEqual(signals, [])


if __name__ == "__main__":
    unittest.main(verbosity=2)
