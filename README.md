# WinPyGromacs

Python-first classroom tools for GROMACS 2025.4 on Windows via WSL2.

**Status: starter project, not yet a validated mixture simulation package.** The force-field validation and Packmol/GROMACS topology builder for TraPPE-UA alcohols + TIP4P/2005 water are **not implemented**. No literature numerical data are supplied or invented.

## Project design
- Six mixtures: methanol–water, ethanol–water, 1-butanol–water, 1-octanol–water, methanol–1-butanol, methanol–1-octanol.
- Temperature: 300 and 450 K. Weight fraction of first component: 0.1, 0.3, 0.5, 0.7, 0.9.
- 60 unique states, 12 five-composition assignments. For 60 students, five independent repeats per assignment if all run five states.
- The elevated pressure is **not chosen**; check phase behavior and validate models before production MD, particularly for phase-separating mixtures.

## Windows setup
Run from VS Code or PowerShell with **Windows Python 3.11+**. Standard library suffices for the planning and WSL bridge. Literature interpolation needs NumPy, pandas and SciPy (`python -m pip install -r requirements.txt`).

1. Extract this starter bundle into `C:\Users\ellio\GitHub\WinPyGromacs` (keep the GitHub Desktop-created `.git` and LICENSE files).
2. From a Windows terminal in that folder run `python -m winpygromacs check`.
3. Generate `python -m winpygromacs plan --out assignments.csv`.
4. Existing argon verification (requires your earlier simulation at `/home/ellio/gromacs-work/argon/argon.tpr`): `python -m winpygromacs argon-test`. This runs a **new** 1,000-step argon result under `/home/ellio/gromacs-work/winpygromacs-smoke` without overwriting original outputs.
5. Extract energies from the smoke test: `python -m winpygromacs energy --run-dir /home/ellio/gromacs-work/winpygromacs-smoke --terms Potential Temperature`.

The `argon-test` and `energy` commands run **inside WSL's native filesystem** for performance, while the repository remains managed by GitHub Desktop on Windows. No Bash knowledge is required. Do not commit large MD output to Git.

## Literature interpolation
Create a source CSV manually by transcribing verified values from the appropriate published table (or carefully documented figure digitization), using `x1` for mole fraction of the **first named component** and other columns for property values; e.g., `x1,rho_g_cm3`. Record the publication, model, temperature, pressure, original units, and digitization details in your lab notes. **Do not combine data from different model variants or state conditions.**

Then:

`python -m winpygromacs literature --input ethanol_reference.csv --component1 ethanol --component2 water --out ethanol_weight.csv`

This uses PCHIP interpolation within source composition bounds only; it does not extrapolate to 450 K or new pressures. The output is an adapted literature reference, **not a new simulation**.

## Next engineering milestones
1. Reviewed TraPPE-UA `.itp` topology for methanol, ethanol, 1-butanol and 1-octanol and TIP4P/2005 water model, plus verified cross mixing rules.
2. Validate pure-component densities and thermodynamic conventions.
3. Build coordinates using Packmol and consistent molecule counts, using the provided weight-to-mole conversion.
4. Implement energy minimization → NPT equilibration → production, plus convergence checks / independent seeds.
5. Evaluate liquid–liquid phase segregation and size/time limitations before interpreting excess properties.

## Sources
- https://manual.gromacs.org/2025.4/user-guide/index.html
- https://learn.microsoft.com/en-us/windows/wsl/filesystems
- https://arxiv.org/abs/2406.18707 (ethanol/water at 298.15 K and 0.1013 MPa)
- https://arxiv.org/abs/1903.11479 (methanol/water model comparisons)

MIT license applies to original code bundled here. Third-party force fields, models, and published data retain their own terms. No third-party force-field files are redistributed.
