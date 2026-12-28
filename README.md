# WinPyMD

Python-first classroom tools for GROMACS 2025.4 on Windows via WSL2.

**Status: runnable workflows, not yet a validated simulation package.** TraPPE-UA alcohol and TIP4P/2005 GROMACS parameter/topology files and a Packmol/GROMACS liquid workflow are included, but the parameter files and predicted properties still require independent validation. The test-mode checkup displays measured 0.2 ns references for pure methanol, pure water, and a 50 wt% methanol/water mixture; these are illustrative smoke-test results, not validated production data.

## Student setup: start here (Windows)

Follow these steps on a 64-bit Windows 10 computer (version 2004/build 19041
or later) or Windows 11. WSL2 requires hardware virtualization to be enabled.
Some school-managed computers require an instructor or IT administrator to
enable/install WSL.

### 1. Install GitHub Desktop and clone this repository

1. Download and install [GitHub Desktop](https://desktop.github.com/).
2. In GitHub Desktop, choose **File > Clone repository...**, select the **URL**
   tab, and enter:
   `https://github.com/jrelliottoh/WinPyMD.git`
3. Set the local path to `%USERPROFILE%\GitHub\WinPyMD` and select
   **Clone**. If you choose a different location, use that location in the
   commands below.

The repository is the Windows-side source code. Simulation runs and their
large output files are stored in Ubuntu under WSL, not in this Git repository.

### 2. Install the Windows Conda environment

Follow [ReadMeConda.md](ReadMeConda.md) to install Miniconda3 in
`%USERPROFILE%\miniconda3` and create the `wpg` Windows Python environment.
Use Miniconda3, not the full Anaconda Distribution.

### 3. Install VS Code (optional)

VS Code is not required to run the simulations from the Miniconda3 prompt. If you
will use it for the class, follow [ReadMeVsCode.md](ReadMeVsCode.md) and make
sure it uses the Windows `wpg` Python environment.

### 4. Install WSL2 and Ubuntu 24.04

Open **PowerShell as Administrator** and run:

```powershell
wsl --install -d Ubuntu-24.04
```

**RESTART YOUR COMPUTER WHEN THE WSL INSTALLER PROMPTS YOU. IF IT DOES NOT PROMPT, NO RESTART IS REQUIRED AT THIS STEP.**

Open **Ubuntu 24.04** from the Start menu and
create a Linux username and password when asked. This Linux account is separate
from your Windows account; the password does not appear on screen while you
type it.

Back in PowerShell, update WSL, confirm Ubuntu is using version 2, and make it
the default distribution. The project calls the default WSL distribution:

```powershell
wsl --update
wsl --list --verbose
wsl --set-default Ubuntu-24.04
```

The `VERSION` column should show `2` for `Ubuntu-24.04`. If it shows `1`, run
`wsl --set-version Ubuntu-24.04 2` and check again. For official troubleshooting
and other Windows requirements, see Microsoft's
[WSL installation guide](https://learn.microsoft.com/en-us/windows/wsl/install).

### 5. Install GROMACS 2025.4 inside Ubuntu

Open the **Ubuntu 24.04** app from the Windows start menu. Run the following in its Linux terminal. These
commands build the same GROMACS version used by this project and install it at
the exact path expected by the Windows launcher. GROMACS is separate from the
Conda environment.

Install the build tools:

```bash
sudo apt update
sudo apt install -y build-essential cmake curl
cmake --version
```

GROMACS 2025.4 requires CMake 3.28 or later. If the displayed version is older,
stop and ask the instructor for help before continuing.

Download and build GROMACS:

```bash
mkdir -p ~/src
cd ~/src
curl -fLO https://ftp.gromacs.org/gromacs/gromacs-2025.4.tar.gz
tar -xzf gromacs-2025.4.tar.gz
cmake -S gromacs-2025.4 -B gromacs-2025.4/build \
  -DGMX_BUILD_OWN_FFTW=ON \
  -DGMX_MPI=OFF \
  -DCMAKE_INSTALL_PREFIX=/usr/local/gromacs-avx2
cmake --build gromacs-2025.4/build --parallel 4
sudo cmake --install gromacs-2025.4/build
/usr/local/gromacs-avx2/bin/gmx --version
```

The last command should report GROMACS 2025.4. Keep the installation prefix
`/usr/local/gromacs-avx2`; the project launcher expects the executable at
`/usr/local/gromacs-avx2/bin/gmx`. The build uses GROMACS' default CPU
instruction-set detection. For GROMACS' full installation notes, see the
[2025.4 installation guide](https://manual.gromacs.org/2025.4/install-guide/index.html).

**CLOSE THE UBUNTU WINDOW AFTER THE GROMACS VERSION CHECK SUCCEEDS. FROM THEN ON, USE THE MINICONDA3 PROMPT OR WINDOWS VS CODE FOR PROJECT COMMANDS; THEY WILL START WSL AUTOMATICALLY WHEN NEEDED.**

### 6. Verify the complete setup

Return to the **Miniconda3 prompt** and run:

```bat
cd /d "%USERPROFILE%\GitHub\WinPyMD"
conda info --base
conda activate "%USERPROFILE%\miniconda3\envs\wpg"
python -m winpygromacs check
python -m winpygromacs methanol-test
```

`conda info --base` should print `%USERPROFILE%\miniconda3`. After activation,
`where.exe python` should include
`%USERPROFILE%\miniconda3\envs\wpg\python.exe`.

`check` verifies that the Windows program can reach GROMACS in the default
Ubuntu WSL distribution. `methanol-test` runs a tiny 2 ps smoke test; it checks
that the basic workflow runs, not that any liquid property is scientifically
validated. Once these pass, students can run `python -m winpygromacs LiqMix`
as described below.

## Project design
- Six mixtures: methanol–water, ethanol–water, 1-butanol–water, 1-octanol–water, methanol–1-butanol, methanol–1-octanol.
- Temperature: 300 and 450 K. Weight fraction of first component: 0.1, 0.3, 0.5, 0.7, 0.9.
- 60 unique states, 12 five-composition assignments. For 60 students, five independent repeats per assignment if all run five states.
- The elevated pressure is **not chosen**; check phase behavior and validate models before production MD, particularly for phase-separating mixtures.

## Other Python commands

Run these from the **Miniconda3 prompt** with the `wpg` environment active.
The `argon-test` and `energy` commands are optional utilities for users who
already have the referenced Argon files; they are not required for new student
installations. The smoke tests and production workflows run in WSL's Linux
filesystem for performance. Do not commit large MD output to Git.

- Generate a course assignment manifest: `python -m winpygromacs plan --out assignments.csv`.
- Existing Argon verification (requires `$HOME/gromacs-work/argon/argon.tpr` in WSL): `python -m winpygromacs argon-test`.
- Extract energies from an existing run: `python -m winpygromacs energy --run-dir /path/to/run --terms Potential Temperature`.

## Force-field parameter files
GROMACS topology files for methanol, ethanol, *n*-butanol, *n*-octanol, and TIP4P/2005 water are in [`forcefields/trappeua_tip4p2005/`](forcefields/trappeua_tip4p2005/). They use Lorentz-Berthelot mixing for cross interactions, as in published TraPPE-UA alcohol/water mixture studies. The files are parameter inputs only; they do not generate coordinates or replace pure-fluid validation. See that directory's README for include examples, references, and limitations.

## Kij reruns with MBAR

The interactive `LiqMix` workflow now offers `production`, `test`, and
`rerun`. Choose `rerun` to re-evaluate a completed alcohol/water production
trajectory at a new set of Lennard-Jones combining-rule parameters. For each
unlike group pair, epsilon is calculated as
`epsilon_ij = sqrt(epsilon_i * epsilon_j) * (1 - kij)`; sigma remains at the
Lorentz-Berthelot value. The displayed symmetric matrix is ordered CH3, CH2,
H2O, with a zero diagonal. For alcohols with CH2 sites, enter the three
upper-triangle values; the lower triangle is filled symmetrically. For
methanol, only `kij(CH3,H2O)` is prompted because methanol has no CH2 sites.

Run `python -m winpygromacs LiqMix`, choose `rerun`, and enter the two
DIPPR IDs in either order (e.g. 1102 for ethanol and 1921 for water).
WinPyMD searches `~/gromacs-work/LiqMix-*` and lists each available combination of
composition (wt% in the order entered), temperature (K), and pressure (MPa).
Press Enter to accept choice 1 in any numbered rerun menu, or type another
listed number. If multiple simulations share the selected conditions,
choose a run from a second numbered menu. Kij values are listed in
CH3-CH2, CH3-water, CH2-water order. After the Kij and thread prompts,
choose each pure reference by number. Only runs matching the mixture's
target temperature and pressure appear. Prefer production runs over
short tests with zero complete 1 ns blocks.

To archive a completed simulation, rename its top-level folder from
`LiqMix-...` to `86LiqMix-...`. This hides it from the mixture and pure
reference menus and excludes it from the next SimSum rebuild. Remove
the `86` prefix to restore it. Leave the files inside unchanged.

To use a replica elsewhere, type `P` at a selection prompt and enter its
absolute WSL or Windows directory ending in `system/replica-NN`.
The `--run-dir` option still bypasses mixture selection.

For example, values
`0.01`, `0.03`, and `0.04` produce:

```text
       CH3      CH2      H2O
 CH3   0.0000   0.0100   0.0300
 CH2   0.0100   0.0000   0.0400
 H2O   0.0300   0.0400   0.0000
```

For methanol, the CH3–CH2 and CH2–water kij values remain zero and are not
prompted. Earlier production summaries without Kij columns are interpreted as
Lorentz–Berthelot references (all kij values zero).

For enthalpy, potential energy and molar volume, reruns add the MBAR
change (target minus reference) to the selected replica's production
average. Volume uses molar mass divided by mean density, as in SimSum.
The console displays V and its change in cm³/mol. The rerun summary uses
the same `V_cm3/mol` column and six decimal places as SimSum. Excess properties use
these adjusted mixture values and the selected pure references.
`mbar_summary.csv` retains the original estimates and standard errors in
`raw_mbar_` columns. Adjusted and excess standard errors are blank because
the production average and MBAR change share frames and their covariance
is unknown.

Rerun mode uses GROMACS `mdrun -rerun` and PyMBAR; it does not generate new
dynamics. Results are saved inside the source replica in a `Rerun-*`
directory, including the reference and requested matrices, reweighted molar volume,
enthalpy, potential energy, free-energy differences, and overlap/effective
sample diagnostics. Poor overlap or low effective sample size means new
simulations at the altered parameters are needed; do not treat such
reweighted estimates as validated predictions.

## Methanol/water liquid batch workflow

The project provides `python -m winpygromacs liquid-batch`. It creates
Packmol configurations and runs energy minimization, NVT equilibration, NPT
equilibration, and NPT production in WSL for pure TraPPE-UA methanol, pure
TIP4P/2005 water, and a 50 wt% methanol/water mixture. The default is 3,000
molecules per system, three independently seeded replicas, 1 ns NVT + 2 ns NPT
equilibration per replica, then 10 ns production per replica at 298.15 K and
1 bar (0.1 MPa). That is 30 ns of production per system. For 3,000 molecules,
the mixture is built with integer counts and reports its realized mass and
mole fractions.

The environment now includes Packmol and PyMBAR. If the Miniconda3
environment at `%USERPROFILE%\miniconda3\envs\wpg` already exists, update it
with:

```bat
conda env update -p "%USERPROFILE%\miniconda3\envs\wpg" -f environment.yml
```

If that path does not exist yet, create it with:

```bat
conda env create -p "%USERPROFILE%\miniconda3\envs\wpg" -f environment.yml
```

If the run reports that Packmol is missing, make sure the prompt is using
`wpg` (`conda activate "%USERPROFILE%\miniconda3\envs\wpg"`) and check
`where.exe packmol`. It should resolve inside that environment's
`Library\bin` directory.

Then run the default workflow from the activated `wpg` environment:

```powershell
python -m winpygromacs liquid-batch
```

It uses the native WSL filesystem and four GROMACS threads by default. To run
a short end-to-end software pilot (not a property calculation), use:

```powershell
python -m winpygromacs liquid-batch --molecules 1000 --replicas 1 --nvt-ns 0.01 --npt-ns 0.01 --production-ns 0.01 --threads 4
```

This pilot runs only 10 ps in each stage and only checks that the workflow
executes; it is not long enough for property estimates.

Options include `--systems methanol`, `--systems water`, or `--systems
mixture`; durations, molecule count, replica count, and threads can also be
overridden. Outputs are saved under
`$HOME/gromacs-work/liquid-batch-<timestamp>/` in WSL. Each replica keeps
its Packmol inputs/log, topology, MDP files, GROMACS logs, checkpoints,
trajectory, and energy file. The root contains `replica_summary.csv`,
`system_summary.csv`, and (when all three systems are run)
`mixture_excess.csv`. The reported standard errors use 1 ns block means and
are diagnostics, not a proof of convergence.

## Student-assigned single replica: LiqMix

Use `python -m winpygromacs LiqMix` to run one liquid simulation rather than
the nine-run batch. The first prompt asks whether this is a production, test,
or rerun; pressing Enter selects production. A test run displays the available
methanol reference before asking for the total molecule count (Enter uses
3,000). Then LiqMix prompts for stage durations and the number of GROMACS CPU
threads (default 4), followed by component DIPPR IDs, the mixture's component-1
weight percent, temperature in K, pressure in MPa, and a student/replica number.
The thread count is not necessarily the number of physical cores; a higher
value may use logical processor threads but is not guaranteed to run faster.
Press Enter at the temperature and pressure prompts to use the defaults,
298.15 K and 0.1 MPa. A blank second ID selects a pure fluid. Composition is
**mass percent** of component 1, consistent with the course's 50 wt%
methanol/water mixture.

For production runs of alcohol/water mixtures, LiqMix displays the reference
Lorentz-Berthelot Kij matrix and asks `Change Kij matrix? [y/N]`. Press Enter
or type `n` to keep all values zero; type `y` to enter new values. For
methanol/water, only `kij(CH3,H2O)` is requested. The selected matrix is applied
to the force field for minimization, equilibration, and production, and is
recorded in the run summaries. Pure-fluid runs and test runs retain the
Lorentz-Berthelot defaults without this prompt.

The duration defaults depend on the selected run type:

| Stage | Test default (ns) | Production default (ns) |
| --- | ---: | ---: |
| NVT equilibration | 0.1 | 1 |
| NPT equilibration | 0.1 | 2 |
| Production | 0.2 | 10 |

The test defaults are a quick workflow check, not long enough to estimate
liquid properties. The molecule count and durations can also be supplied with
`--molecules`, `--nvt-ns`, `--npt-ns`, `--production-ns`, and `--threads`.
For performance, start with 4 threads and compare against another setting on
the same short test; more threads do not always mean a faster simulation.

When test mode is selected, LiqMix displays measured reference results for
pure methanol, seed **12001** (3,000 molecules at 298.15 K and 0.1 MPa),
using the test defaults:

| Reference stage | Mean temperature (K) | Mean pressure (bar) | Potential in GROMACS log (kJ/mol system) |
| --- | ---: | ---: | ---: |
| NVT, 0.1 ns | 297.639 | 27.1425 | -109602 |
| NPT, 0.1 ns | 298.603 | 8.04631 | -109176 |
| Production, 0.2 ns | 298.579 | 0.402223 | -109229 |

The production summary for this run reports density **0.78319980 g/cm^3**,
enthalpy **-27.71808108 kJ/mol molecule**, and potential **-36.40976297 kJ/mol
molecule**. Since the production stage is only 0.2 ns, it has no complete 1 ns
blocks and no block standard error.

A matching pure-water reference is also available: TIP4P/2005, DIPPR **1921**,
3,000 molecules, seed **12001**, at the same state point and test durations:

| Reference stage | Mean temperature (K) | Mean pressure (bar) | Potential in GROMACS log (kJ/mol system) |
| --- | ---: | ---: | ---: |
| NVT, 0.1 ns | 297.402 | -1738.76 | -142289 |
| NPT, 0.1 ns | 299.116 | -22.8501 | -143460 |
| Production, 0.2 ns | 297.840 | 17.4816 | -143499 |

The water production summary reports density **0.99692988 g/cm^3**, enthalpy
**-40.40337531 kJ/mol molecule**, and potential **-47.83307499 kJ/mol molecule**.
It also has no complete 1 ns blocks or block standard error. Treat both
single-seed references as illustrative, not exact pass/fail targets.

A matching 50 wt% methanol/water reference is available as well: TraPPE-UA/
TIP4P/2005, DIPPR **1101/1921**, 3,000 molecules, seed **12001**, at the same
state point and test durations. The realized setup was 1,080 methanol + 1,920
water molecules (50.011469 wt% methanol; methanol mole fraction 0.36):

| Reference stage | Mean temperature (K) | Mean pressure (bar) | Potential in GROMACS log (kJ/mol system) |
| --- | ---: | ---: | ---: |
| NVT, 0.1 ns | 297.529 | -920.378 | -130506 |
| NPT, 0.1 ns | 298.377 | -28.1124 | -133252 |
| Production, 0.2 ns | 298.118 | -8.11255 | -133338 |

The mixture production summary reports density **0.91045771 g/cm^3**, enthalpy
**-36.56255252 kJ/mol molecule**, and potential **-44.44608740 kJ/mol molecule**.
It has no complete 1 ns blocks or block standard error. Treat this and the pure
component references as illustrative, not exact pass/fail targets.

Students do not need to invent a random seed: enter their assigned positive
student/replica number. LiqMix maps 1 to seed 12001, 2 to 12002, and so on,
then prints the generated seed. Assign a different number to each independent
replica. The number must be between 1 and 2147471647.

The currently parameterized DIPPR IDs are:

| DIPPR ID | Compound | GROMACS molecule type |
| --- | --- | --- |
| 1101 | Methanol | `METHANOL` |
| 1102 | Ethanol | `ETHANOL` |
| 1105 | 1-butanol | `NBUTANOL` |
| 1132 | 1-octanol | `NOCTANOL` |
| 1921 | Water | `SOL` (TIP4P/2005) |

These are the only compounds with both a configured coordinate template and
the required bundled `.itp` parameters. Other DIPPR IDs are rejected with a
list of supported choices before a simulation starts; the full external DIPPR
table is not required on student computers. Having parameters does not
validate every possible mixture: the included mixture references cover only
specific alcohol/water models and conditions. Initial densities and barostat
compressibilities for the additional custom combinations are estimates and
should be checked against pure-fluid and mixture data.

For example, an advanced user can run the 50 wt% methanol/water composition
with an explicit seed using `--seed`:

```powershell
python -m winpygromacs LiqMix --component1-id 1101 --component2-id 1921 --weight-percent-1 50 --temperature-k 298.15 --pressure-mpa 0.1 --seed 12001
```

A pure methanol run omits component 2 and the composition:

```powershell
python -m winpygromacs LiqMix --component1-id 1101 --temperature-k 298.15 --pressure-mpa 0.1 --seed 12002
```

The generated seed is used for both Packmol's initial placement and GROMACS'
generated velocities; reusing the same system, composition, and seed repeats
the same initialization. The advanced `--seed` option accepts an exact seed
instead of prompting for a student/replica number. Each run writes its seed,
DIPPR IDs, realized composition, and property summary to
`replica_summary.csv` in its unique WSL results directory. The default system
size, equilibration, production length, temperature, pressure, and thread count
are 3,000 molecules, 1 ns NVT + 2 ns NPT equilibration, 10 ns production,
298.15 K, 0.1 MPa, and four threads. `liquid-batch` runs the original serial
benchmark of all three systems and three replicas per system.

LiqMix and `liquid-batch` stream GROMACS output to the original Miniconda3 prompt
as each stage runs, so students do not need to switch log monitors between
NVT, NPT, and production. They print each results directory and stage log in
both WSL and Windows Explorer paths. To monitor production from another
terminal, run `MonitorCurRun.bat` from Command Prompt, or
`.\MonitorCurRun.bat` from PowerShell, in the repository folder. The script
selects the most recently created `LiqMix-*` or `liquid-batch-*` run, finds its
replica, waits for `prod.log` to appear, then displays recent lines and follows
updates. Pressing Ctrl+C in the monitoring window stops only the monitor, not
the simulation. Keep the original simulation terminal open and the laptop
awake.

### Summarize completed LiqMix runs

Double-click `SimSumUpdate.bat` for one update. From a Windows prompt in
this repository, run `SimSumUpdate.bat --watch` to refresh every minute
until Ctrl+C. Open `~/gromacs-work/SimSum.txt` in WSL or import it into Excel
as tab-separated text. Each refresh rebuilds the table from
`LiqMix-*/replica_summary.csv`, one row per replica. Keep those folders
to retain history. New pure runs also update earlier mixtures.

SimSum lists LiqMix rows first, followed by one row per changed state in
each replica's `Rerun-*/mbar_summary.csv`. It also reads older `mbar-kij-*`
and `mbar-epsilon-*` folders. Prefix a rerun folder with `86` to hide just
that analysis. Archiving the parent LiqMix folder hides all its reruns.

The `ns_or_ESS%` column shows complete 1 ns blocks for simulations. For
rows marked `rerun` in the seed column it shows MBAR effective sample size
as a percentage of selected frames. Low percentages indicate that few
frames carry most of the weight. The notes column lists parameter changes
from the reference. SimSum applies the MBAR changes to production means
and uses the same pure references as the production rows, which can differ
from those chosen interactively.

For H (kJ/mol) and V (cm³/mol), the excess is the mixture value minus
the mole-fraction-weighted pure values at matching target T and P.
Mole fractions use molecule counts. V uses molar mass divided by mean
density. Each pure reference averages qualifying runs equally. Runs with
at least one complete 1 ns block take precedence. If only shorter runs
exist, the status flags the provisional result. Missing references give
`NA`. Check that runs use compatible force fields. Older summaries without
Kij fields show `NA` in those columns.

`H_GMX` is the recorded liquid enthalpy. To calculate H−Hig, supply
`~/gromacs-work/ideal_gas.csv` with header
`temperature_K,dippr_id,Hig_kJ_mol` and one row per temperature and
compound using the same energy convention as the liquid simulation.
Without these inputs H−Hig is `NA`. The ideal-gas terms cancel in excess
enthalpy, so that calculation needs only liquid runs.

For compatibility, `liquid-run` remains an alias for `LiqMix`, and
`liquid-production` remains an alias for `liquid-batch`.

The protocol follows the model choices and key production settings of Cruz
Sanchez et al. (TraPPE-UA methanol + TIP4P/2005 water, 298.15 K, 1 bar,
Lorentz-Berthelot mixing, 1.4 nm nonbonded cutoff, PME, van der Waals tail
correction, 2 fs timestep, V-rescale thermostat, and Parrinello-Rahman
barostat): [Cruz Sanchez et al. (2019)](https://doi.org/10.5488/CMP.22.13602).
Their study used 3,000 molecules and at least 70 ns of sampling; this
workflow's three 10 ns replicas provide only 30 ns per system. It is an
executable, replicated protocol, not a claim that the calculations are converged or that
the repository's force-field files have been independently validated.
Compare pure-component densities and inspect block/replica agreement before
interpreting mixture excess properties. The initial box densities are only
packing estimates; NPT equilibration determines the simulated volume.

## Literature interpolation
Create a source CSV manually by transcribing verified values from the appropriate published table (or carefully documented figure digitization), using `x1` for mole fraction of the **first named component** and other columns for property values; e.g., `x1,rho_g_cm3`. Record the publication, model, temperature, pressure, original units, and digitization details in your lab notes. **Do not combine data from different model variants or state conditions.**

Then:

`python -m winpygromacs literature --input ethanol_reference.csv --component1 ethanol --component2 water --out ethanol_weight.csv`

This uses PCHIP interpolation within source composition bounds only; it does not extrapolate to 450 K or new pressures. The output is an adapted literature reference, **not a new simulation**.

## Next engineering milestones
1. Validate the included TraPPE-UA and TIP4P/2005 `.itp` files against the cited parameter tables and pure-component properties.
2. Compare replicated pure-component densities against experiment and test convergence with longer trajectories.
3. Assess finite-size and sampling effects for the methanol/water excess properties.
4. Evaluate phase behavior and size/time limitations before interpreting mixture results.

## Publicly available comparison data

The methanol/water and ethanol/water systems have already been simulated in
published studies at ambient conditions. The cited methanol study uses
TraPPE-UA methanol with TIP4P/2005 water; the cited ethanol study also reports
TraPPE ethanol with TIP4P/2005 water. These publications provide relevant
property results, but that does not imply their raw trajectories are public.

One open trajectory archive was identified: M. A. Caro's [Zenodo dataset,
“Methanol-water mixtures obtained with the OPLS force field and SPCE water
model”](https://doi.org/10.5281/zenodo.567867). Its description says it
includes ten 20 ps GROMACS trajectories of a 2:1 molar water:methanol mixture
(400 water + 200 methanol molecules per system), plus pure-fluid trajectories.
This is about 47 wt% methanol, but it uses OPLS/SPC/E rather than this
repository's TraPPE-UA/TIP4P/2005 models and is far too short to validate the
longer production workflow.

The [Materials Cloud Archive](https://archive.materialscloud.org/about) is
another relevant general research-data repository;
its archive documentation says files are stored at the Swiss National
Supercomputing Centre and backed up at Jülich in Germany and CINECA in Italy.
Searches there for `TraPPE` and `TIP4P/2005` did not find matching records.
The Zenodo and Materials Cloud searches did not identify matching bulk-liquid
trajectory archives for ethanol/water, butanol/water, octanol/water,
methanol/1-butanol, or methanol/1-octanol. These are bounded searches, not
proof that no other archive contains such data.

## Sources

### Models and mixture studies
- B. Chen, J. J. Potoff, and J. I. Siepmann, “Monte Carlo Calculations for
  Alcohols and Their Mixtures with Alkanes. Transferable Potentials for Phase
  Equilibria. 5. United-Atom Description of Primary, Secondary, and Tertiary
  Alcohols,” *Journal of Physical Chemistry B* 105 (2001), 3093–3104.
  https://doi.org/10.1021/jp003882x
- B. L. Eggimann, A. J. Sunnarborg, H. D. Stern, A. P. Bliss, and J. I.
  Siepmann, “An online parameter and property database for the TraPPE force
  field,” *Molecular Simulation* 40 (2014), 101–105.
  https://doi.org/10.1080/08927022.2013.842994
- J. L. F. Abascal and C. Vega, “A general purpose model for the condensed
  phases of water: TIP4P/2005,” *Journal of Chemical Physics* 123 (2005),
  234505. https://doi.org/10.1063/1.2121687
- M. Cruz Sanchez, H. Dominguez, and O. Pizio, “Molecular dynamics simulations
  of the properties of water-methanol mixtures. Effects of force fields,”
  *Condensed Matter Physics* 22(1) (2019), 13602.
  https://doi.org/10.5488/CMP.22.13602
- M. Cruz Sanchez, M. Aguilar, and O. Pizio, “On the apparent molar volume of
  methanol in water-methanol mixtures. Composition and temperature effects from
  molecular dynamics study,” *Condensed Matter Physics* 23(3) (2020), 34601.
  https://doi.org/10.5488/CMP.23.34601
- D. Benavides Bautista, M. Aguilar, and O. Pizio, “Molecular dynamics
  simulations of water-ethanol mixtures. I. Composition trends in
  thermodynamic properties,” *Condensed Matter Physics* 27(2) (2024), 23201.
  https://doi.org/10.5488/cmp.27.23201

### Simulation and analysis software
- L. Martínez, R. Andrade, E. G. Birgin, and J. M. Martínez, “PACKMOL: A
  package for building initial configurations for molecular dynamics
  simulations,” *Journal of Computational Chemistry* 30(13) (2009), 2157–2164.
  https://doi.org/10.1002/jcc.21224
- M. J. Abraham et al., “GROMACS: High performance molecular simulations
  through multi-level parallelism from laptops to supercomputers,” *SoftwareX*
  1–2 (2015), 19–25. https://doi.org/10.1016/j.softx.2015.06.001
- M. R. Shirts and J. D. Chodera, “Statistically optimal analysis of samples
  from multiple equilibrium states,” *Journal of Chemical Physics* 129 (2008),
  124105. https://doi.org/10.1063/1.2978177
- GROMACS 2025.4 documentation:
  https://manual.gromacs.org/2025.4/user-guide/index.html
- PyMBAR documentation: https://pymbar.org/
- Microsoft, “Install Linux on Windows with WSL”:
  https://learn.microsoft.com/en-us/windows/wsl/install
- Microsoft, “File storage and performance across file systems”:
  https://learn.microsoft.com/en-us/windows/wsl/filesystems

The cited methanol/water and ethanol/water studies report simulations and
property comparisons; see the archive note above for the distinction between
published findings and downloadable trajectories.
MIT license applies to original code bundled here. Third-party force fields,
models, and published data retain their own terms. No third-party force-field
files are redistributed.
