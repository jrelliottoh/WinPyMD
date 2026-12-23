# Install and configure VS Code

VS Code is optional: WinPyGromacs can be run from the **Miniconda3 prompt** without
it. If you use VS Code for the class, install the Windows version and select
the project's Windows Conda interpreter. Install Miniconda3 and create the
`wpg` environment first; see [ReadMeConda.md](ReadMeConda.md).

## Install VS Code and Python support

1. Download and install VS Code for Windows from
   [code.visualstudio.com/download](https://code.visualstudio.com/download).
2. Open VS Code and install Microsoft's **Python** extension from the
   Extensions view (`Ctrl+Shift+X`). The Python extension supplies the
   Pylance language support used for Python editing and diagnostics.
3. In VS Code, choose **File > Open Folder...** and open the cloned
   `WinPyGromacs` repository on the Windows filesystem.

## Select the project interpreter

1. Press `Ctrl+Shift+P` to open the Command Palette.
2. Run **Python: Select Interpreter**.
3. Choose the Conda environment named **wpg** with Python 3.11.

The interpreter must be the Windows Conda environment, not a Linux interpreter
inside WSL. This project keeps its Python code and Conda environment on
Windows; the Python launcher calls GROMACS in the default Ubuntu WSL
distribution.

If `wpg` is not listed, open the **Miniconda3 prompt**, activate the
environment, and launch VS Code from the repository folder:

```bat
cd /d "%USERPROFILE%\GitHub\WinPyGromacs"
conda activate "%USERPROFILE%\miniconda3\envs\wpg"
code .
```

If the `code` command is unavailable, reopen the folder using **File > Open
Folder...** and repeat **Python: Select Interpreter**. The interpreter path
should point to `%USERPROFILE%\miniconda3\envs\wpg\python.exe`.

VS Code is only the editor; WSL2 and GROMACS must still be installed separately
as described in the main [README](README.md).
