"""Safe, argument-vector WSL and GROMACS invocation from Windows Python."""
import os
import subprocess
from pathlib import Path

GMX = "/usr/local/gromacs-avx2/bin/gmx"


def invoke(*args, cwd=None, input_text=None):
    """Run an executable in default WSL distro; no shell command expansion."""
    if os.name != "nt":
        raise RuntimeError("Application launcher is intended for Windows Python; use PowerShell/VS Code on Windows")
    cmd = ["wsl.exe"]
    if cwd is not None:
        loc = str(cwd)
        if not loc.startswith("/") or "\n" in loc:
            raise ValueError("cwd must be an absolute Linux path")
        cmd += ["--cd", loc]
    cmd += ["--", *map(str, args)]
    completed = subprocess.run(cmd, input=input_text, capture_output=True, text=True)
    if completed.returncode:
        raise RuntimeError(
            f"WSL command failed (exit {completed.returncode}): {cmd!r}\n"
            + completed.stdout[-4000:] + "\n" + completed.stderr[-4000:]
        )
    return completed


def check():
    return invoke(GMX, "--version")


def argon_test():
    # Existing input from the user's successful earlier argon run.
    src = "/home/ellio/gromacs-work/argon/argon.tpr"
    dest = "/home/ellio/gromacs-work/winpygromacs-smoke"
    invoke("mkdir", "-p", dest)
    invoke("cp", src, f"{dest}/argon.tpr")
    # -nsteps caps work at 1000; selected new prefix prevents overwriting original.
    return invoke(GMX, "mdrun", "-s", "argon.tpr", "-deffnm", "smoke", "-nt", "4", "-nsteps", "1000", cwd=dest)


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
