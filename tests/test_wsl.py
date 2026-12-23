import subprocess
import unittest
from types import SimpleNamespace
from unittest.mock import patch

from winpygromacs import wsl


class WslLiveInvocationTests(unittest.TestCase):
    def test_windows_path_uses_wslpath(self):
        command = ["wsl.exe", "--", "wslpath", "-w", "/home/student/run"]
        completed = subprocess.CompletedProcess(
            command,
            0,
            stdout="\\\\wsl.localhost\\Ubuntu\\home\\student\\run\n",
            stderr="",
        )
        with patch("winpygromacs.wsl.invoke", return_value=completed) as invoke:
            path = wsl.windows_path("/home/student/run")

        self.assertEqual(path, "\\\\wsl.localhost\\Ubuntu\\home\\student\\run")
        invoke.assert_called_once_with("wslpath", "-w", "/home/student/run")

    def test_invoke_live_inherits_console_and_uses_wsl_command(self):
        command = ["wsl.exe", "--cd", "/home/student/run", "--", "gmx", "mdrun"]
        completed = subprocess.CompletedProcess(command, 0)
        with (
            patch("winpygromacs.wsl.os", SimpleNamespace(name="nt")),
            patch(
                "winpygromacs.wsl.subprocess.run",
                return_value=completed,
            ) as run,
        ):
            result = wsl.invoke_live("gmx", "mdrun", cwd="/home/student/run")

        self.assertIs(result, completed)
        run.assert_called_once_with(command)

    def test_invoke_live_reports_nonzero_exit(self):
        command = ["wsl.exe", "--", "gmx", "mdrun"]
        completed = subprocess.CompletedProcess(command, 1)
        with (
            patch("winpygromacs.wsl.os", SimpleNamespace(name="nt")),
            patch("winpygromacs.wsl.subprocess.run", return_value=completed),
            self.assertRaisesRegex(RuntimeError, "exit 1"),
        ):
            wsl.invoke_live("gmx", "mdrun")


if __name__ == "__main__":
    unittest.main()
