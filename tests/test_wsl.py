import subprocess
import unittest
from types import SimpleNamespace
from unittest.mock import patch

from winpygromacs import wsl


class WslLiveInvocationTests(unittest.TestCase):
    def test_home_directory_uses_wsl_home_environment(self):
        completed = subprocess.CompletedProcess(
            ["wsl.exe", "--", "printenv", "HOME"],
            0,
            stdout="/home/student\n",
            stderr="",
        )
        with patch("winpygromacs.wsl.invoke", return_value=completed) as invoke:
            home = wsl.home_directory()

        self.assertEqual(home, "/home/student")
        invoke.assert_called_once_with("printenv", "HOME")

    def test_home_directory_reports_missing_home(self):
        completed = subprocess.CompletedProcess(
            ["wsl.exe", "--", "printenv", "HOME"],
            0,
            stdout="",
            stderr="",
        )
        with (
            patch("winpygromacs.wsl.invoke", return_value=completed),
            self.assertRaisesRegex(RuntimeError, "home directory"),
        ):
            wsl.home_directory()

    def test_to_linux_path_keeps_absolute_linux_path(self):
        with patch("winpygromacs.wsl.invoke") as invoke:
            path = wsl.to_linux_path("/home/student/run")

        self.assertEqual(path, "/home/student/run")
        invoke.assert_not_called()

    def test_to_linux_path_converts_wsl_unc_path(self):
        completed = subprocess.CompletedProcess(
            ["wsl.exe", "--", "printenv", "WSL_DISTRO_NAME"],
            0,
            stdout="Ubuntu\n",
            stderr="",
        )
        with patch("winpygromacs.wsl.invoke", return_value=completed) as invoke:
            path = wsl.to_linux_path(r"\\wsl$\Ubuntu\home\student\run")

        self.assertEqual(path, "/home/student/run")
        invoke.assert_called_once_with("printenv", "WSL_DISTRO_NAME")

    def test_to_linux_path_rejects_a_different_wsl_distro(self):
        completed = subprocess.CompletedProcess(
            ["wsl.exe", "--", "printenv", "WSL_DISTRO_NAME"],
            0,
            stdout="Ubuntu\n",
            stderr="",
        )
        with (
            patch("winpygromacs.wsl.invoke", return_value=completed),
            self.assertRaisesRegex(ValueError, "default distro 'Ubuntu'"),
        ):
            wsl.to_linux_path(r"\\wsl$\Debian\home\student\run")

    def test_to_linux_path_converts_a_drive_path_with_wslpath(self):
        path = r"C:\Users\student\run"
        completed = subprocess.CompletedProcess(
            ["wsl.exe", "--", "wslpath", "-u", "C:/Users/student/run"],
            0,
            stdout="/mnt/c/Users/student/run\n",
            stderr="",
        )
        with patch("winpygromacs.wsl.invoke", return_value=completed) as invoke:
            converted = wsl.to_linux_path(path)

        self.assertEqual(converted, "/mnt/c/Users/student/run")
        invoke.assert_called_once_with("wslpath", "-u", "C:/Users/student/run")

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
