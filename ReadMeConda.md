# Install Miniconda3 and create the wpg environment

The class uses **Miniconda3**, the lightweight Windows installer for Conda
and Python. Install Miniconda3, not the full Anaconda Distribution. Use its
default per-user installation folder, typically
`C:\Users\<your-user>\miniconda3`.

## Install Miniconda3

1. Go to [anaconda.com/download](https://www.anaconda.com/download) and select
   the Windows x86-64 **Miniconda** installer (not Anaconda Distribution).
2. Run the installer for your Windows user and keep the default installation
   folder, typically `C:\Users\<your-user>\miniconda3`.
3. Open the prompt installed with Miniconda3 from the Windows Start menu
   (often named **Anaconda Prompt (Miniconda3)**).

Confirm this prompt uses Miniconda3:

```bat
conda info --base
```

The output should be the path represented by `%USERPROFILE%\miniconda3`.

## Create the project environment

Clone the WinPyGromacs repository with GitHub Desktop first. The main
[README](README.md) explains how to do that. In the Miniconda3 prompt, go to the
repository folder. Check whether the `wpg` path already exists before creating
the environment:

```bat
cd /d "%USERPROFILE%\GitHub\WinPyGromacs"
conda env list
```

Conda can list environments registered from other installations, so use the
path—not just the name—to identify it. The Miniconda3 environment path must be
`%USERPROFILE%\miniconda3\envs\wpg`. If it already exists, skip creation and
use the update command below. Otherwise create it with:

```bat
conda env create -p "%USERPROFILE%\miniconda3\envs\wpg" -f environment.yml
conda activate "%USERPROFILE%\miniconda3\envs\wpg"
```

If you cloned the repository somewhere else, replace the path in the `cd`
command with your local repository path. The environment file installs Python
3.11, the project dependencies, and Packmol.

Confirm that the expected Python environment is active:

```bat
python --version
where.exe python
where.exe packmol
```

The Python version should be 3.11, and `where.exe python` should resolve to
`%USERPROFILE%\miniconda3\envs\wpg\python.exe`. `packmol.exe` should be inside that
environment's `Library\bin` directory.

## Updating the environment

You only need `conda env create` the first time. If a later project update
changes the dependencies in `environment.yml`, update the existing environment
from the repository folder:

```bat
conda env update -p "%USERPROFILE%\miniconda3\envs\wpg" -f environment.yml
conda activate "%USERPROFILE%\miniconda3\envs\wpg"
```

The project environment uses the `conda-forge` channel only; `nodefaults` in
`environment.yml` prevents packages from being mixed with Miniconda3's default
channels. GROMACS is **not** installed in this Windows Conda environment. It runs in
Ubuntu under WSL2; see the WSL/GROMACS setup in the main
[README](README.md).
