"""Safe, argument-vector WSL and GROMACS invocation from Windows Python."""
import ntpath
import os
import re
import subprocess
from datetime import datetime
from pathlib import Path, PurePosixPath

GMX = "/usr/local/gromacs-avx2/bin/gmx"


def _command(args, cwd):
    if os.name != "nt":
        raise RuntimeError("Application launcher is intended for Windows Python; use PowerShell/VS Code on Windows")
    cmd = ["wsl.exe"]
    if cwd is not None:
        loc = str(cwd)
        if not loc.startswith("/") or "\n" in loc:
            raise ValueError("cwd must be an absolute Linux path")
        cmd += ["--cd", loc]
    cmd += ["--", *map(str, args)]
    return cmd


def invoke(*args, cwd=None, input_text=None):
    """Run an executable in default WSL distro; no shell command expansion."""
    cmd = _command(args, cwd)
    completed = subprocess.run(cmd, input=input_text, capture_output=True, text=True)
    if completed.returncode:
        raise RuntimeError(
            f"WSL command failed (exit {completed.returncode}): {cmd!r}\n"
            + completed.stdout[-4000:] + "\n" + completed.stderr[-4000:]
        )
    return completed


def windows_path(linux_path):
    """Convert an absolute WSL path to its Windows Explorer UNC path."""
    if not linux_path.startswith("/") or "\n" in linux_path:
        raise ValueError("linux_path must be an absolute Linux path")
    converted = invoke("wslpath", "-w", linux_path).stdout.strip()
    if not converted:
        raise RuntimeError(f"Could not convert WSL path to Windows: {linux_path}")
    return converted


def home_directory() -> str:
    """Return the default WSL user's home directory."""
    home = invoke("printenv", "HOME").stdout.strip()
    if not home.startswith("/") or "\n" in home:
        raise RuntimeError("Could not resolve the WSL home directory")
    return home


def to_linux_path(path: str) -> str:
    """Convert an absolute Windows path to a path usable by the default WSL distro."""
    if not path or "\n" in path or "\r" in path:
        raise ValueError("Path must be an absolute WSL/Linux or Windows path")
    if PurePosixPath(path).is_absolute():
        return path

    wsl_unc = re.fullmatch(
        r"\\\\wsl(?:\$|\.localhost)?\\([^\\]+)\\(.+)",
        path,
        flags=re.IGNORECASE,
    )
    if wsl_unc is not None:
        distro, windows_subpath = wsl_unc.groups()
        default_distro = invoke("printenv", "WSL_DISTRO_NAME").stdout.strip()
        if not default_distro:
            raise RuntimeError("Could not determine the default WSL distribution")
        if distro.casefold() != default_distro.casefold():
            raise ValueError(
                f"Windows WSL path targets distro '{distro}', but commands run "
                f"in the default distro '{default_distro}'"
            )
        return "/" + windows_subpath.replace("\\", "/")

    if not ntpath.isabs(path):
        raise ValueError("Path must be an absolute WSL/Linux or Windows path")
    converted = invoke("wslpath", "-u", path.replace("\\", "/")).stdout.strip()
    if not converted or not PurePosixPath(converted).is_absolute():
        raise RuntimeError(f"Could not convert Windows path to WSL: {path}")
    return converted


def invoke_live(*args, cwd=None):
    """Run a WSL command with stdout and stderr sent directly to the console."""
    cmd = _command(args, cwd)
    completed = subprocess.run(cmd)
    if completed.returncode:
        raise RuntimeError(
            f"WSL command failed (exit {completed.returncode}): {cmd!r}"
        )
    return completed


def check():
    return invoke(GMX, "--version")


def argon_test():
    # Existing input from the user's successful earlier argon run.
    work_dir = f"{home_directory()}/gromacs-work"
    src = f"{work_dir}/argon/argon.tpr"
    dest = f"{work_dir}/winpygromacs-smoke"
    invoke("mkdir", "-p", dest)
    invoke("cp", src, f"{dest}/argon.tpr")
    # -nsteps caps work at 1000; selected new prefix prevents overwriting original.
    return invoke(GMX, "mdrun", "-s", "argon.tpr", "-deffnm", "smoke", "-nt", "4", "-nsteps", "1000", cwd=dest)


def methanol_test() -> tuple[str, list[subprocess.CompletedProcess[str]]]:
    repo_root = Path(__file__).resolve().parents[1]
    linux_repo = invoke("wslpath", "-a", repo_root.as_posix()).stdout.strip()
    if not linux_repo.startswith("/"):
        raise RuntimeError(f"Could not convert repository path to WSL: {repo_root}")

    work_dir = f"{home_directory()}/gromacs-work"
    example_dir = f"{linux_repo}/examples/methanol-smoke"
    forcefield_dir = f"{linux_repo}/forcefields/trappeua_tip4p2005"
    run_dir = (
        f"{work_dir}/winpygromacs-methanol-smoke-"
        f"{datetime.now().strftime('%Y%m%d-%H%M%S')}"
    )

    invoke("mkdir", "-p", work_dir)
    invoke("mkdir", run_dir)
    for filename in ("methanol.gro", "topol.top", "minimize.mdp", "methanol.mdp"):
        invoke("cp", f"{example_dir}/{filename}", run_dir)
    for filename in ("forcefield.itp", "alcohols.itp"):
        invoke("cp", f"{forcefield_dir}/{filename}", run_dir)

    results = [
        invoke(
            GMX, "insert-molecules", "-ci", "methanol.gro", "-nmol", "128",
            "-box", "2.1", "2.1", "2.1", "-radius", "0.20", "-try", "1000",
            "-o", "system.gro", cwd=run_dir,
        ),
        invoke(
            GMX, "grompp", "-f", "minimize.mdp", "-c", "system.gro",
            "-p", "topol.top", "-o", "minimize.tpr", cwd=run_dir,
        ),
        invoke(GMX, "mdrun", "-s", "minimize.tpr", "-deffnm", "minimize", "-nt", "4", cwd=run_dir),
        invoke(
            GMX, "grompp", "-f", "methanol.mdp", "-c", "minimize.gro",
            "-p", "topol.top", "-o", "methanol.tpr", cwd=run_dir,
        ),
        invoke(GMX, "mdrun", "-s", "methanol.tpr", "-deffnm", "methanol", "-nt", "4", cwd=run_dir),
    ]
    return run_dir, results


def extract_energy(run_dir, terms, prefix="smoke"):
    if not terms:
        raise ValueError("At least one energy term required")
    # Term names rather than numeric selections: avoids version/force-field dependent numbering.
    request = "\n".join(terms) + "\n0\n"
    result = invoke(
        GMX, "energy", "-f", f"{prefix}.edr", "-o", "energy.xvg", "-xvg", "none",
        cwd=run_dir, input_text=request
    )
    return result
