"""Reproducible liquid methanol/water NPT production workflow."""
import csv
import io
import math
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from statistics import fmean, stdev

from . import wsl
from .composition import MW, molecule_counts

TEMPERATURE_K = 298.15
PRESSURE_MPA = 0.1
PRESSURE_BAR = PRESSURE_MPA * 10.0
DEFAULT_NVT_NS = 1.0
DEFAULT_NPT_NS = 2.0
DEFAULT_PRODUCTION_NS = 10.0
SMOKE_NVT_NS = 0.1
SMOKE_NPT_NS = 0.1
SMOKE_PRODUCTION_NS = 0.2
STUDENT_SEED_OFFSET = 12000
MAX_RANDOM_SEED = 2147483647
DT_PS = 0.002
ENERGY_INTERVAL_PS = 1.0
BLOCK_LENGTH_NS = 1.0
AVOGADRO = 6.02214076e23

SYSTEM_NAMES = ("methanol", "water", "mixture")
INITIAL_DENSITIES_G_CM3 = {
    "methanol": 0.7866,
    "water": 0.90,
    "mixture": 0.85,
}
COMPRESSIBILITY_BAR_INV = {
    "methanol": 1.2e-4,
    "water": 4.5e-5,
    "mixture": 4.5e-5,
}
GMX = wsl.GMX


@dataclass(frozen=True)
class KijMatrix:
    ch3_ch2: float = 0.0
    ch3_water: float = 0.0
    ch2_water: float = 0.0

    def validate(self, carbon_count: int | None = None) -> None:
        values = (self.ch3_ch2, self.ch3_water, self.ch2_water)
        if any(not math.isfinite(value) or value >= 1.0 for value in values):
            raise ValueError("Each kij value must be finite and less than 1.0")
        if carbon_count == 1 and (self.ch3_ch2 != 0.0 or self.ch2_water != 0.0):
            raise ValueError(
                "Methanol has no CH2 sites; kij(CH3,CH2) and kij(CH2,H2O) "
                "must remain zero"
            )


_KIJ_OVERRIDE_MARKER = "; WinPyGromacs-generated Kij overrides"


def format_kij_matrix(kij: KijMatrix) -> str:
    rows = (
        ("CH3", (0.0, kij.ch3_ch2, kij.ch3_water)),
        ("CH2", (kij.ch3_ch2, 0.0, kij.ch2_water)),
        ("H2O", (kij.ch3_water, kij.ch2_water, 0.0)),
    )
    output = ["       CH3      CH2      H2O"]
    output.extend(
        f"{label:>4} " + " ".join(f"{value:8.4f}" for value in values)
        for label, values in rows
    )
    return "\n".join(output)


def _parse_forcefield_parameters(text: str) -> dict[str, tuple[float, float]]:
    section = ""
    combination_rule = None
    atomtypes = {}
    for raw_line in text.splitlines():
        line = raw_line.split(";", 1)[0].strip()
        if not line:
            continue
        if line.startswith("[") and line.endswith("]"):
            section = line[1:-1].strip().lower()
            continue
        fields = line.split()
        if section == "defaults" and combination_rule is None:
            if len(fields) < 2:
                raise ValueError("Could not read the force-field combination rule")
            combination_rule = fields[1]
        elif section == "atomtypes" and len(fields) >= 6:
            atomtypes[fields[0]] = (float(fields[4]), float(fields[5]))

    if combination_rule != "2":
        raise ValueError(
            "Kij production and MBAR reruns require comb-rule = 2 "
            "(Lorentz-Berthelot)"
        )
    if "T4P_OW" not in atomtypes:
        raise ValueError("T4P_OW parameters were not found in forcefield.itp")
    return atomtypes


def _carbon_count_set(carbon_counts: int | set[int]) -> set[int]:
    counts = {carbon_counts} if isinstance(carbon_counts, int) else set(carbon_counts)
    if not counts or any(count < 1 for count in counts):
        raise ValueError("At least one valid alcohol carbon count is required")
    return counts


def _interaction_atomtypes(
    carbon_counts: int | set[int],
) -> tuple[tuple[str, ...], tuple[str, ...]]:
    ch3_types = []
    ch2_types = []
    for carbon_count in sorted(_carbon_count_set(carbon_counts)):
        ch3_type = "CH3_O" if carbon_count == 1 else "CH3_C"
        if ch3_type not in ch3_types:
            ch3_types.append(ch3_type)
        if carbon_count >= 2 and "CH2_O" not in ch2_types:
            ch2_types.append("CH2_O")
        if carbon_count >= 3 and "CH2_C" not in ch2_types:
            ch2_types.insert(0, "CH2_C")
    return tuple(ch3_types), tuple(ch2_types)


def _forcefield_without_kij_overrides(forcefield: str) -> str:
    lines = forcefield.splitlines()
    cleaned = []
    index = 0
    while index < len(lines):
        if lines[index].strip().lower() != "[ nonbond_params ]":
            cleaned.append(lines[index])
            index += 1
            continue

        end = index + 1
        while end < len(lines):
            candidate = lines[end].strip()
            if candidate.startswith("[") and candidate.endswith("]"):
                break
            end += 1
        section = lines[index + 1 : end]
        if not any(_KIJ_OVERRIDE_MARKER in line for line in section):
            raise ValueError(
                "The force field already has unmanaged [ nonbond_params ] overrides"
            )
        index = end
    return "\n".join(cleaned).rstrip()


def _forcefield_with_kij(
    forcefield: str,
    atomtypes: dict[str, tuple[float, float]],
    carbon_count: int | set[int],
    kij: KijMatrix,
    *,
    has_water: bool = True,
) -> str:
    carbon_counts = _carbon_count_set(carbon_count)
    has_ch2_sites = any(count > 1 for count in carbon_counts)
    kij.validate(None if has_ch2_sites else 1)
    base_forcefield = _forcefield_without_kij_overrides(forcefield)
    if kij == KijMatrix():
        return base_forcefield + "\n"

    ch3_types, ch2_types = _interaction_atomtypes(carbon_counts)
    water_types = ("T4P_OW",)
    pairs = []
    if ch2_types:
        pairs.append((ch3_types, ch2_types, kij.ch3_ch2))
    if has_water:
        pairs.append((ch3_types, water_types, kij.ch3_water))
        if ch2_types:
            pairs.append((ch2_types, water_types, kij.ch2_water))
    overrides = [
        "[ nonbond_params ]",
        _KIJ_OVERRIDE_MARKER,
        "; i         j         funct  sigma (nm)  epsilon (kJ/mol)",
    ]
    for left_types, right_types, kij_value in pairs:
        for left_type in left_types:
            for right_type in right_types:
                if left_type not in atomtypes:
                    raise ValueError(
                        f"Atom type {left_type} was not found in forcefield.itp"
                    )
                if right_type not in atomtypes:
                    raise ValueError(
                        f"Atom type {right_type} was not found in forcefield.itp"
                    )
                left_sigma, left_epsilon = atomtypes[left_type]
                right_sigma, right_epsilon = atomtypes[right_type]
                sigma_cross = 0.5 * (left_sigma + right_sigma)
                epsilon_cross = (
                    math.sqrt(left_epsilon * right_epsilon) * (1.0 - kij_value)
                )
                overrides.append(
                    f"{left_type:<10} {right_type:<10} 1  "
                    f"{sigma_cross:.8f}  {epsilon_cross:.8f}"
                )

    lines = base_forcefield.splitlines()
    atomtypes_indices = [
        index for index, line in enumerate(lines)
        if line.strip().lower() == "[ atomtypes ]"
    ]
    if len(atomtypes_indices) != 1:
        raise ValueError("Expected exactly one [ atomtypes ] section in forcefield.itp")
    insert_at = len(lines)
    for index in range(atomtypes_indices[0] + 1, len(lines)):
        if lines[index].strip().startswith("["):
            insert_at = index
            break
    lines[insert_at:insert_at] = ["", *overrides, ""]
    return "\n".join(lines).rstrip() + "\n"


def _prompt_kij_value(pair_label: str, default: float) -> float:
    answer = input(f"kij({pair_label}) [{default:g}]: ").strip()
    value = float(answer) if answer else default
    if not math.isfinite(value) or value >= 1.0:
        raise ValueError("Each kij value must be finite and less than 1.0")
    return value


def _prompt_kij_values(
    carbon_count: int | set[int],
    reference_kij: KijMatrix,
    *,
    has_water: bool = True,
) -> KijMatrix:
    carbon_counts = _carbon_count_set(carbon_count)
    has_ch2_sites = any(count > 1 for count in carbon_counts)
    if not has_water:
        print("Enter the CH3-CH2 Kij value; blank keeps the reference value.")
        candidate = KijMatrix(
            ch3_ch2=_prompt_kij_value("CH3,CH2", reference_kij.ch3_ch2)
        )
    elif not has_ch2_sites:
        print("Methanol has no CH2 sites; enter only kij(CH3,H2O).")
        candidate = KijMatrix(
            ch3_water=_prompt_kij_value("CH3,H2O", reference_kij.ch3_water)
        )
    else:
        print("Enter upper-triangle values; blank keeps the reference value.")
        candidate = KijMatrix(
            ch3_ch2=_prompt_kij_value("CH3,CH2", reference_kij.ch3_ch2),
            ch3_water=_prompt_kij_value("CH3,H2O", reference_kij.ch3_water),
            ch2_water=_prompt_kij_value("CH2,H2O", reference_kij.ch2_water),
        )
    candidate.validate(None if has_ch2_sites else 1)
    return candidate


def prompt_production_kij(
    carbon_count: int | set[int],
    *,
    has_water: bool = True,
) -> KijMatrix:
    carbon_counts = _carbon_count_set(carbon_count)
    has_ch2_sites = any(count > 1 for count in carbon_counts)
    default = KijMatrix()
    print("Reference Kij matrix (Lorentz-Berthelot):")
    print(format_kij_matrix(default))
    answer = input("Change Kij matrix? [y/N]: ").strip().lower()
    if answer in ("", "n"):
        return default
    if answer != "y":
        raise ValueError("Enter y or n to choose whether to change the Kij matrix")
    candidate = _prompt_kij_values(
        carbon_counts,
        default,
        has_water=has_water,
    )
    print("Updated Kij matrix:")
    print(format_kij_matrix(candidate))
    return candidate


def _production_monitor_command(run_dir: str) -> str:
    production_log = f"{run_dir}/prod.log"
    return (
        "wsl.exe -- bash -lc "
        f"'while [ ! -f \"{production_log}\" ]; do sleep 2; done; "
        f"tail -n 20 -f \"{production_log}\"'"
    )


def student_number_to_seed(student_number: int) -> int:
    max_student_number = MAX_RANDOM_SEED - STUDENT_SEED_OFFSET
    if (
        not isinstance(student_number, int)
        or isinstance(student_number, bool)
        or not 1 <= student_number <= max_student_number
    ):
        raise ValueError(
            f"Student/replica number must be from 1 to {max_student_number}"
        )
    return STUDENT_SEED_OFFSET + student_number


def pressure_mpa_to_bar(pressure_mpa: float) -> float:
    if not math.isfinite(pressure_mpa) or pressure_mpa <= 0:
        raise ValueError("Pressure must be a finite positive value in MPa")
    return pressure_mpa * 10.0


def validate_state_point(temperature_k: float, pressure_mpa: float) -> float:
    if not math.isfinite(temperature_k) or temperature_k <= 0:
        raise ValueError("Temperature must be a finite positive value in K")
    return pressure_mpa_to_bar(pressure_mpa)


def validate_run_durations(
    nvt_ns: float,
    npt_ns: float,
    production_ns: float,
) -> None:
    if any(
        not math.isfinite(duration) or duration <= 0
        for duration in (nvt_ns, npt_ns, production_ns)
    ):
        raise ValueError("All run durations must be finite and greater than zero")


def _find_packmol() -> str:
    executable = shutil.which("packmol")
    if executable:
        return executable
    conda_executable = Path(sys.prefix) / "Library" / "bin" / "packmol.exe"
    if conda_executable.is_file():
        return str(conda_executable)
    raise RuntimeError(
        "Packmol was not found. Activate the Miniconda3 wpg environment "
        'and update it with: conda env update -p "%USERPROFILE%\\miniconda3\\envs\\wpg" '
        "-f environment.yml"
    )


@dataclass(frozen=True)
class CompoundSpec:
    dippr_id: int
    key: str
    display_name: str
    molecule_type: str
    pdb_residue: str
    topology_file: str
    carbon_count: int | None
    initial_density_g_cm3: float
    compressibility_bar_inv: float


SUPPORTED_COMPOUNDS = {
    1101: CompoundSpec(
        1101, "methanol", "Methanol", "METHANOL", "MEO",
        "alcohols.itp", 1, 0.7866, 1.2e-4,
    ),
    1102: CompoundSpec(
        1102, "ethanol", "Ethanol", "ETHANOL", "ETH",
        "alcohols.itp", 2, 0.789, 1.2e-4,
    ),
    1105: CompoundSpec(
        1105, "butanol", "1-butanol", "NBUTANOL", "NBU",
        "alcohols.itp", 4, 0.81, 1.2e-4,
    ),
    1132: CompoundSpec(
        1132, "octanol", "1-octanol", "NOCTANOL", "NOC",
        "alcohols.itp", 8, 0.827, 1.2e-4,
    ),
    1921: CompoundSpec(
        1921, "water", "Water", "SOL", "SOL",
        "tip4p2005.itp", None, 0.90, 4.5e-5,
    ),
}


@dataclass(frozen=True)
class ComponentAmount:
    compound: CompoundSpec
    count: int


@dataclass(frozen=True)
class LiquidSystem:
    name: str
    components: tuple[ComponentAmount, ...]
    initial_density_g_cm3: float
    compressibility_bar_inv: float

    @property
    def molecule_count(self) -> int:
        return sum(component.count for component in self.components)

    def count_for(self, key: str) -> int:
        return sum(
            component.count
            for component in self.components
            if component.compound.key == key
        )

    @property
    def methanol_count(self) -> int:
        return self.count_for("methanol")

    @property
    def water_count(self) -> int:
        return self.count_for("water")

    @property
    def methanol_mole_fraction(self) -> float:
        return self.methanol_count / self.molecule_count

    @property
    def methanol_weight_fraction(self) -> float:
        total_mass = sum(
            component.count * MW[component.compound.key]
            for component in self.components
        )
        if not total_mass:
            return 0.0
        return self.methanol_count * MW["methanol"] / total_mass

    @property
    def first_weight_fraction(self) -> float:
        first = self.components[0]
        total_mass = sum(
            component.count * MW[component.compound.key]
            for component in self.components
        )
        return first.count * MW[first.compound.key] / total_mass

    @property
    def first_mole_fraction(self) -> float:
        return self.components[0].count / self.molecule_count


def resolve_compound(dippr_id: int) -> CompoundSpec:
    compound = SUPPORTED_COMPOUNDS.get(dippr_id)
    if compound is None:
        supported = ", ".join(
            f"{item.dippr_id} ({item.display_name})"
            for item in SUPPORTED_COMPOUNDS.values()
        )
        raise ValueError(
            f"DIPPR ID {dippr_id} has no configured GROMACS topology in this "
            f"project. Parameterized choices are: {supported}."
        )

    forcefield_dir = (
        Path(__file__).resolve().parents[1]
        / "forcefields"
        / "trappeua_tip4p2005"
    )
    required_files = (
        forcefield_dir / "forcefield.itp",
        forcefield_dir / compound.topology_file,
    )
    missing = [str(path) for path in required_files if not path.is_file()]
    if missing:
        raise ValueError(
            f"Missing GROMACS topology/parameter file(s) for DIPPR ID "
            f"{dippr_id} ({compound.display_name}): {', '.join(missing)}"
        )
    return compound


def create_custom_system(
    component1_id: int,
    component2_id: int | None,
    weight_percent_1: float | None,
    molecule_total: int,
) -> LiquidSystem:
    if not isinstance(molecule_total, int) or molecule_total < 2:
        raise ValueError("At least two molecules are required")

    first = resolve_compound(component1_id)
    if component2_id is None:
        if weight_percent_1 not in (None, 100, 100.0):
            raise ValueError(
                "A pure-component run contains 100 wt% of component 1; "
                "omit --weight-percent-1."
            )
        components = (ComponentAmount(first, molecule_total),)
        name = f"{first.key}-pure"
        density = first.initial_density_g_cm3
        compressibility = first.compressibility_bar_inv
    else:
        second = resolve_compound(component2_id)
        if first.dippr_id == second.dippr_id:
            raise ValueError("Choose two different DIPPR IDs for a mixture")
        if weight_percent_1 is None or not 0 < weight_percent_1 < 100:
            raise ValueError(
                "For a binary mixture, component 1 must be between 0 and "
                "100 wt% (exclusive)."
            )
        count1, count2, _ = molecule_counts(
            weight_percent_1 / 100.0,
            first.key,
            second.key,
            molecule_total,
        )
        components = (
            ComponentAmount(first, count1),
            ComponentAmount(second, count2),
        )
        name = (
            f"{first.key}-{second.key}-"
            f"{weight_percent_1:g}wt-component1"
        )
        mass1 = count1 * MW[first.key]
        mass2 = count2 * MW[second.key]
        density = (mass1 + mass2) / (
            mass1 / first.initial_density_g_cm3
            + mass2 / second.initial_density_g_cm3
        )
        compressibility = (
            COMPRESSIBILITY_BAR_INV["mixture"]
            if "water" in (first.key, second.key)
            else COMPRESSIBILITY_BAR_INV["methanol"]
        )

    return LiquidSystem(
        name=name,
        components=components,
        initial_density_g_cm3=density,
        compressibility_bar_inv=compressibility,
    )


def create_system(name: str, molecule_total: int) -> LiquidSystem:
    if name not in SYSTEM_NAMES:
        raise ValueError(f"Unknown liquid system: {name}")
    if name == "methanol":
        return create_custom_system(1101, None, None, molecule_total)
    if name == "water":
        return create_custom_system(1921, None, None, molecule_total)
    mixture = create_custom_system(1101, 1921, 50.0, molecule_total)
    return LiquidSystem(
        name=name,
        components=mixture.components,
        initial_density_g_cm3=INITIAL_DENSITIES_G_CM3[name],
        compressibility_bar_inv=COMPRESSIBILITY_BAR_INV[name],
    )


def box_length_nm(system: LiquidSystem) -> float:
    total_molar_mass_g = sum(
        component.count * MW[component.compound.key]
        for component in system.components
    )
    volume_nm3 = (
        total_molar_mass_g
        / AVOGADRO
        / system.initial_density_g_cm3
        * 1.0e21
    )
    return volume_nm3 ** (1.0 / 3.0)


def _pdb_atom(serial: int, name: str, residue: str, xyz: tuple[float, float, float], element: str) -> str:
    x, y, z = xyz
    return (
        f"HETATM{serial:5d} {name:>4s} {residue:>3s} A{1:4d}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{0.0:6.2f}"
        f"          {element:>2s}\n"
    )


def _template_atoms(compound: CompoundSpec) -> tuple[tuple[str, tuple[float, float, float], str], ...]:
    if compound.carbon_count is None:
        half_hydrogen_separation = 0.75695
        hydrogen_bisector = math.sqrt(0.9572**2 - half_hydrogen_separation**2)
        return (
            ("OW", (0.0000, 0.0000, 0.0000), "O"),
            ("HW1", (half_hydrogen_separation, hydrogen_bisector, 0.0000), "H"),
            ("HW2", (-half_hydrogen_separation, hydrogen_bisector, 0.0000), "H"),
            ("MW", (0.0000, 0.1572, 0.0000), "M"),
        )

    coordinates = [(0.0, 0.0, 0.0)]
    last_angle = 0.0
    for bond_index in range(compound.carbon_count - 1):
        last_angle = math.radians(33.0 if bond_index % 2 == 0 else -33.0)
        x, y, z = coordinates[-1]
        coordinates.append(
            (x + 1.54 * math.cos(last_angle), y + 1.54 * math.sin(last_angle), z)
        )

    oxygen_angle = 0.0
    if compound.carbon_count > 1:
        turn = math.radians(-70.53 if last_angle > 0 else 70.53)
        oxygen_angle = last_angle + turn
    x, y, z = coordinates[-1]
    oxygen = (x + 1.43 * math.cos(oxygen_angle), y + 1.43 * math.sin(oxygen_angle), z)
    hydrogen_angle = oxygen_angle + math.radians(
        71.5 if oxygen_angle <= 0 else -71.5
    )
    hydrogen = (
        oxygen[0] + 0.945 * math.cos(hydrogen_angle),
        oxygen[1] + 0.945 * math.sin(hydrogen_angle),
        oxygen[2],
    )

    atoms = [
        (f"C{index}", point, "C")
        for index, point in enumerate(coordinates, 1)
    ]
    atoms.extend((("O", oxygen, "O"), ("H", hydrogen, "H")))
    return tuple(atoms)


def _template_filename(compound: CompoundSpec) -> str:
    return f"component-{compound.dippr_id}.pdb"


def _write_templates(directory: Path, system: LiquidSystem) -> None:
    written: set[int] = set()
    for component in system.components:
        compound = component.compound
        if compound.dippr_id in written:
            continue
        atom_lines = [
            _pdb_atom(index, name, compound.pdb_residue, xyz, element)
            for index, (name, xyz, element) in enumerate(
                _template_atoms(compound), 1
            )
        ]
        (directory / _template_filename(compound)).write_text(
            "".join(atom_lines) + "TER\nEND\n", encoding="ascii"
        )
        written.add(compound.dippr_id)


def _packmol_input(system: LiquidSystem, box_nm: float, seed: int) -> str:
    box_angstrom = box_nm * 10.0
    lines = [
        "tolerance 2.0",
        "filetype pdb",
        "output packed.pdb",
        f"seed {seed}",
        f"pbc {box_angstrom:.4f} {box_angstrom:.4f} {box_angstrom:.4f}",
    ]
    for component in system.components:
        lines.extend(
            [
                f"structure {_template_filename(component.compound)}",
                f"  number {component.count}",
                "end structure",
            ]
        )
    return "\n".join(lines) + "\n"


def _mdp_text(
    stage: str,
    system: LiquidSystem,
    steps: int,
    seed: int,
    nstlist: int,
    *,
    temperature_k: float = TEMPERATURE_K,
    pressure_bar: float = PRESSURE_BAR,
) -> str:
    lines = [
        "cutoff-scheme = Verlet",
        f"nstlist = {nstlist}",
        "rlist = 1.4",
        "coulombtype = PME",
        "rcoulomb = 1.4",
        "pme-order = 4",
        "fourierspacing = 0.12",
        "ewald-rtol = 1e-5",
        "vdwtype = cut-off",
        "rvdw = 1.4",
        "DispCorr = EnerPres",
        "pbc = xyz",
        "constraints = all-bonds",
        "constraint_algorithm = lincs",
        "lincs_iter = 1",
        "lincs_order = 4",
    ]

    if stage == "em":
        lines.extend(
            [
                "integrator = steep",
                "nsteps = 50000",
                "emtol = 100.0",
                "emstep = 0.001",
                "nstenergy = 100",
                "nstlog = 1000",
            ]
        )
        return "\n".join(lines) + "\n"

    lines.extend(
        [
            "integrator = md",
            f"dt = {DT_PS}",
            f"nsteps = {steps}",
            "tcoupl = v-rescale",
            "tc-grps = System",
            "tau-t = 0.5",
            f"ref-t = {temperature_k}",
            "nstenergy = 500",
            "nstcalcenergy = 500",
            "nstlog = 5000",
            "nstxout-compressed = 5000",
            "compressed-x-precision = 1000",
            "comm-mode = Linear",
            "nstcomm = 500",
        ]
    )
    if stage == "nvt":
        lines.extend(
            [
                "continuation = no",
                "gen-vel = yes",
                f"gen-temp = {temperature_k}",
                f"gen-seed = {seed}",
                "pcoupl = no",
            ]
        )
    else:
        pcoupl = "C-rescale" if stage == "npt" else "Parrinello-Rahman"
        lines.extend(
            [
                "continuation = yes",
                "gen-vel = no",
                f"pcoupl = {pcoupl}",
                "pcoupltype = isotropic",
                "tau-p = 2.0",
                f"ref-p = {pressure_bar}",
                f"compressibility = {system.compressibility_bar_inv}",
            ]
        )
    return "\n".join(lines) + "\n"


def _topology_text(system: LiquidSystem) -> str:
    lines = ['#include "forcefield.itp"']
    if any(
        component.compound.topology_file == "alcohols.itp"
        for component in system.components
    ):
        lines.append('#include "alcohols.itp"')
    if any(
        component.compound.topology_file == "tip4p2005.itp"
        for component in system.components
    ):
        lines.append('#include "tip4p2005.itp"')
    lines.extend(["", "[ system ]", f"Liquid {system.name}", "", "[ molecules ]"])
    for component in system.components:
        lines.append(
            f"{component.compound.molecule_type:<10}{component.count}"
        )
    return "\n".join(lines) + "\n"


def _xvg_values(content: str) -> list[float]:
    values = []
    for line in content.splitlines():
        line = line.strip()
        if not line or line.startswith(("#", "@")):
            continue
        columns = line.split()
        if len(columns) >= 2:
            values.append(float(columns[1]))
    if not values:
        raise RuntimeError("GROMACS energy extraction produced no numeric samples")
    return values


def _block_statistics(values: list[float]) -> tuple[float, float | None, list[float]]:
    block_size = int(BLOCK_LENGTH_NS * 1000.0 / ENERGY_INTERVAL_PS)
    blocks = [
        fmean(values[start : start + block_size])
        for start in range(0, len(values) - block_size + 1, block_size)
    ]
    error = stdev(blocks) / math.sqrt(len(blocks)) if len(blocks) > 1 else None
    return fmean(values), error, blocks


def _standard_error(values: list[float]) -> float | None:
    return stdev(values) / math.sqrt(len(values)) if len(values) > 1 else None


def _methanol_summary_fields(system: LiquidSystem) -> dict[str, object]:
    if system.methanol_count == 0:
        return {
            "methanol_molecules": "",
            "methanol_mole_fraction": "",
            "methanol_weight_fraction": "",
        }
    return {
        "methanol_molecules": system.methanol_count,
        "methanol_mole_fraction": f"{system.methanol_mole_fraction:.8f}",
        "methanol_weight_fraction": f"{system.methanol_weight_fraction:.8f}",
    }


def _extract_term(run_dir: str, term: str) -> list[float]:
    filename = f"{term.lower()}.xvg"
    wsl.invoke(
        GMX,
        "energy",
        "-f",
        "prod.edr",
        "-o",
        filename,
        "-xvg",
        "none",
        cwd=run_dir,
        input_text=f"{term}\n0\n",
    )
    return _xvg_values(wsl.invoke("cat", filename, cwd=run_dir).stdout)


def _csv_text(fieldnames: list[str], rows: list[dict[str, object]]) -> str:
    output = io.StringIO(newline="")
    writer = csv.DictWriter(output, fieldnames=fieldnames)
    writer.writeheader()
    writer.writerows(rows)
    return output.getvalue()


def run_liquid_production(
    *,
    molecule_total: int = 3000,
    replicas: int = 3,
    production_ns: float = DEFAULT_PRODUCTION_NS,
    nvt_ns: float = DEFAULT_NVT_NS,
    npt_ns: float = DEFAULT_NPT_NS,
    threads: int = 4,
    systems: tuple[str, ...] = SYSTEM_NAMES,
    custom_system: LiquidSystem | None = None,
    random_seed: int | None = None,
    temperature_k: float = TEMPERATURE_K,
    pressure_mpa: float = PRESSURE_MPA,
    kij: KijMatrix = KijMatrix(),
) -> str:
    pressure_bar = validate_state_point(temperature_k, pressure_mpa)
    validate_run_durations(nvt_ns, npt_ns, production_ns)
    kij.validate()
    packmol = _find_packmol()
    if molecule_total < 2 or replicas < 1 or threads < 1:
        raise ValueError("molecule_total, replicas, and threads must be positive")
    if custom_system is None and (
        not systems or any(name not in SYSTEM_NAMES for name in systems)
    ):
        raise ValueError(f"systems must be chosen from {', '.join(SYSTEM_NAMES)}")
    if custom_system is not None and (
        random_seed is None or not 1 <= random_seed <= 2147483647
    ):
        raise ValueError("The random seed must be an integer from 1 to 2147483647")
    custom_seed = random_seed if custom_system is not None else None

    repo_root = Path(__file__).resolve().parents[1]
    linux_repo = wsl.invoke("wslpath", "-a", repo_root.as_posix()).stdout.strip()
    home = wsl.home_directory()
    if not linux_repo.startswith("/"):
        raise RuntimeError("Could not resolve the repository or home directory in WSL")
    if custom_system is None:
        run_names = systems
        systems_by_name = {
            name: create_system(name, molecule_total) for name in run_names
        }
        replica_total = replicas
    else:
        run_names = (custom_system.name,)
        systems_by_name = {custom_system.name: custom_system}
        replica_total = 1
    alcohol_carbon_counts = {
        component.compound.carbon_count
        for system in systems_by_name.values()
        for component in system.components
        if component.compound.carbon_count is not None
    }
    if kij != KijMatrix() and not alcohol_carbon_counts:
        raise ValueError("Non-zero Kij values require an alcohol-containing system")
    if alcohol_carbon_counts:
        kij.validate(
            None if any(count > 1 for count in alcohol_carbon_counts) else 1
        )
    else:
        kij.validate()
    run_label = "LiqMix" if custom_system is not None else "liquid-batch"
    output_root = (
        f"{home}/gromacs-work/{run_label}-"
        f"{datetime.now().strftime('%Y%m%d-%H%M%S-%f')}"
        + (
            f"-{custom_system.name}-seed{random_seed}"
            if custom_system is not None
            else ""
        )
    )
    wsl.invoke("mkdir", "-p", output_root)
    windows_output_root = wsl.windows_path(output_root)
    print(f"Results directory (WSL): {output_root}", flush=True)
    print(
        f"Results directory (Windows Explorer): {windows_output_root}",
        flush=True,
    )
    print(
        f"State point: {temperature_k:g} K, {pressure_mpa:g} MPa",
        flush=True,
    )
    print(
        f"Run durations: NVT {nvt_ns:g} ns, NPT {npt_ns:g} ns, "
        f"production {production_ns:g} ns",
        flush=True,
    )

    replica_rows: list[dict[str, object]] = []
    blocks_by_system: dict[str, dict[str, list[float]]] = {
        name: {
            metric: []
            for metric in ("density", "enthalpy", "potential", "temperature", "pressure")
        }
        for name in run_names
    }
    means_by_system: dict[str, dict[str, list[float]]] = {
        name: {
            metric: []
            for metric in ("density", "enthalpy", "potential", "temperature", "pressure")
        }
        for name in run_names
    }

    for system_index, name in enumerate(run_names):
        system = systems_by_name[name]
        box_nm = box_length_nm(system)
        # Frequent neighbor-list updates reduce the Verlet buffer needed in small boxes.
        nstlist = 20 if box_nm < 3.5 else 100
        for replica in range(1, replica_total + 1):
            seed = custom_seed if custom_seed is not None else (
                12001 + system_index * 1000 + replica
            )
            component_description = " + ".join(
                f"{component.count} {component.compound.display_name}"
                for component in system.components
            )
            run_dir = f"{output_root}/{name}/replica-{replica:02d}"
            print(
                f"{name}, replica {replica}/{replica_total}, seed {seed}: "
                f"packing {component_description} molecules in a "
                f"{box_nm:.3f} nm initial box",
                flush=True,
            )

            with tempfile.TemporaryDirectory(prefix="wpg-packmol-") as temporary:
                stage_dir = Path(temporary)
                _write_templates(stage_dir, system)
                packmol_input = _packmol_input(system, box_nm, seed)
                (stage_dir / "packmol.inp").write_text(packmol_input, encoding="ascii")
                packed = subprocess.run(
                    [packmol],
                    cwd=stage_dir,
                    input=packmol_input,
                    capture_output=True,
                    text=True,
                )
                (stage_dir / "packmol.log").write_text(
                    packed.stdout + packed.stderr, encoding="utf-8"
                )
                if packed.returncode:
                    raise RuntimeError(
                        f"Packmol failed for {name} replica {replica} "
                        f"(exit {packed.returncode}):\n"
                        + packed.stdout[-4000:]
                        + "\n"
                        + packed.stderr[-4000:]
                    )
                if not (stage_dir / "packed.pdb").is_file():
                    raise RuntimeError(
                        f"Packmol reported success but did not create packed.pdb "
                        f"for {name} replica {replica}"
                    )

                for filename, text in (
                    ("topol.top", _topology_text(system)),
                    ("em.mdp", _mdp_text("em", system, 50000, seed, nstlist)),
                    (
                        "nvt.mdp",
                        _mdp_text(
                            "nvt",
                            system,
                            round(nvt_ns * 1000.0 / DT_PS),
                            seed,
                            nstlist,
                            temperature_k=temperature_k,
                            pressure_bar=pressure_bar,
                        ),
                    ),
                    (
                        "npt.mdp",
                        _mdp_text(
                            "npt",
                            system,
                            round(npt_ns * 1000.0 / DT_PS),
                            seed,
                            nstlist,
                            temperature_k=temperature_k,
                            pressure_bar=pressure_bar,
                        ),
                    ),
                    (
                        "prod.mdp",
                        _mdp_text(
                            "prod",
                            system,
                            round(production_ns * 1000.0 / DT_PS),
                            seed,
                            nstlist,
                            temperature_k=temperature_k,
                            pressure_bar=pressure_bar,
                        ),
                    ),
                ):
                    (stage_dir / filename).write_text(text, encoding="utf-8")

                linux_stage = wsl.invoke(
                    "wslpath", "-a", stage_dir.as_posix()
                ).stdout.strip()
                wsl.invoke("mkdir", "-p", run_dir)
                windows_run_dir = wsl.windows_path(run_dir)
                template_files = list(
                    dict.fromkeys(
                        _template_filename(component.compound)
                        for component in system.components
                    )
                )
                staged_files = [
                    "packed.pdb",
                    "packmol.inp",
                    "packmol.log",
                    *template_files,
                    "topol.top",
                    "em.mdp",
                    "nvt.mdp",
                    "npt.mdp",
                    "prod.mdp",
                ]
                wsl.invoke(
                    "cp",
                    *(f"{linux_stage}/{filename}" for filename in staged_files),
                    run_dir,
                )

            includes = [f"{linux_repo}/forcefields/trappeua_tip4p2005/forcefield.itp"]
            if any(
                component.compound.topology_file == "alcohols.itp"
                for component in system.components
            ):
                includes.append(
                    f"{linux_repo}/forcefields/trappeua_tip4p2005/alcohols.itp"
                )
            if any(
                component.compound.topology_file == "tip4p2005.itp"
                for component in system.components
            ):
                includes.append(
                    f"{linux_repo}/forcefields/trappeua_tip4p2005/tip4p2005.itp"
                )
            wsl.invoke("cp", *includes, run_dir)
            alcohol_carbon_counts = {
                component.compound.carbon_count
                for component in system.components
                if component.compound.carbon_count is not None
            }
            if kij != KijMatrix() and alcohol_carbon_counts:
                forcefield_path = (
                    repo_root
                    / "forcefields"
                    / "trappeua_tip4p2005"
                    / "forcefield.itp"
                )
                forcefield_text = forcefield_path.read_text(encoding="utf-8")
                atomtypes = _parse_forcefield_parameters(forcefield_text)
                wsl.invoke(
                    "tee",
                    f"{run_dir}/forcefield.itp",
                    input_text=_forcefield_with_kij(
                        forcefield_text,
                        atomtypes,
                        alcohol_carbon_counts,
                        kij,
                        has_water=system.water_count > 0,
                    ),
                )

            wsl.invoke(
                GMX,
                "editconf",
                "-f",
                "packed.pdb",
                "-o",
                "start.gro",
                "-box",
                f"{box_nm:.6f}",
                f"{box_nm:.6f}",
                f"{box_nm:.6f}",
                cwd=run_dir,
            )

            stages = (
                ("em", "start.gro", None),
                ("nvt", "em.gro", None),
                ("npt", "nvt.gro", "nvt.cpt"),
                ("prod", "npt.gro", "npt.cpt"),
            )
            for stage, coordinates, checkpoint in stages:
                stage_name = {
                    "em": "energy minimization",
                    "nvt": f"{nvt_ns:g} ns NVT equilibration",
                    "npt": f"{npt_ns:g} ns NPT equilibration",
                    "prod": f"{production_ns:g} ns NPT production",
                }[stage]
                print(
                    f"{name}, seed {seed}: preparing {stage_name}",
                    flush=True,
                )
                grompp_args = [
                    GMX,
                    "grompp",
                    "-f",
                    f"{stage}.mdp",
                    "-c",
                    coordinates,
                    "-p",
                    "topol.top",
                    "-o",
                    f"{stage}.tpr",
                ]
                if checkpoint:
                    grompp_args.extend(["-t", checkpoint])
                wsl.invoke(*grompp_args, cwd=run_dir)
                stage_log = f"{run_dir}/{stage}.log"
                print(
                    f"{name}, seed {seed}: {stage_name} running",
                    flush=True,
                )
                print(
                    f"Stage log (WSL): {stage_log}",
                    flush=True,
                )
                print(
                    f"Stage log (Windows Explorer): "
                    f"{windows_run_dir}\\{stage}.log",
                    flush=True,
                )
                print(
                    "Monitor production from another PowerShell/Conda Prompt "
                    "(waits until prod.log exists): "
                    f"{_production_monitor_command(run_dir)}",
                    flush=True,
                )
                wsl.invoke_live(
                    GMX,
                    "mdrun",
                    "-s",
                    f"{stage}.tpr",
                    "-deffnm",
                    stage,
                    "-nt",
                    str(threads),
                    "-cpt",
                    "15",
                    cwd=run_dir,
                )
                print(
                    f"{name}, seed {seed}: {stage_name} completed",
                    flush=True,
                )

            energy_series = {
                term: _extract_term(run_dir, term)
                for term in (
                    "Density",
                    "Enthalpy",
                    "Potential",
                    "Temperature",
                    "Pressure",
                )
            }
            total = system.molecule_count
            density_mean, density_error, density_blocks = _block_statistics(
                energy_series["Density"]
            )
            enthalpy_series = [value / total for value in energy_series["Enthalpy"]]
            potential_series = [value / total for value in energy_series["Potential"]]
            enthalpy_mean, enthalpy_error, enthalpy_blocks = _block_statistics(
                enthalpy_series
            )
            potential_mean, potential_error, potential_blocks = _block_statistics(
                potential_series
            )
            temperature_mean, temperature_error, temperature_blocks = (
                _block_statistics(energy_series["Temperature"])
            )
            pressure_mean, pressure_error, pressure_blocks = _block_statistics(
                energy_series["Pressure"]
            )
            means_by_system[name]["density"].append(density_mean / 1000.0)
            means_by_system[name]["enthalpy"].append(enthalpy_mean)
            means_by_system[name]["potential"].append(potential_mean)
            means_by_system[name]["temperature"].append(temperature_mean)
            means_by_system[name]["pressure"].append(pressure_mean)
            blocks_by_system[name]["density"].extend(
                value / 1000.0 for value in density_blocks
            )
            blocks_by_system[name]["enthalpy"].extend(enthalpy_blocks)
            blocks_by_system[name]["potential"].extend(potential_blocks)
            blocks_by_system[name]["temperature"].extend(temperature_blocks)
            blocks_by_system[name]["pressure"].extend(pressure_blocks)
            replica_rows.append(
                {
                    "system": name,
                    "replica": replica,
                    "seed": seed,
                    "component1_dippr_id": (
                        system.components[0].compound.dippr_id
                    ),
                    "component1_name": system.components[0].compound.display_name,
                    "component1_molecules": system.components[0].count,
                    "component2_dippr_id": (
                        system.components[1].compound.dippr_id
                        if len(system.components) > 1
                        else ""
                    ),
                    "component2_name": (
                        system.components[1].compound.display_name
                        if len(system.components) > 1
                        else ""
                    ),
                    "component2_molecules": (
                        system.components[1].count
                        if len(system.components) > 1
                        else ""
                    ),
                    "weight_percent_component1": (
                        f"{100 * system.first_weight_fraction:.6f}"
                    ),
                    "mole_fraction_component1": (
                        f"{system.first_mole_fraction:.8f}"
                    ),
                    "temperature_K": f"{temperature_k:.6f}",
                    "pressure_MPa": f"{pressure_mpa:.8f}",
                    "temperature_mean_K": f"{temperature_mean:.6f}",
                    "temperature_1ns_block_se_K": (
                        f"{temperature_error:.6f}"
                        if temperature_error is not None
                        else ""
                    ),
                    "pressure_mean_bar": f"{pressure_mean:.6f}",
                    "pressure_1ns_block_se_bar": (
                        f"{pressure_error:.6f}"
                        if pressure_error is not None
                        else ""
                    ),
                    "kij_ch3_ch2": f"{kij.ch3_ch2:.6f}",
                    "kij_ch3_water": f"{kij.ch3_water:.6f}",
                    "kij_ch2_water": f"{kij.ch2_water:.6f}",
                    **_methanol_summary_fields(system),
                    "water_molecules": system.water_count,
                    "density_mean_kg_m3": f"{density_mean:.6f}",
                    "density_1ns_block_se_kg_m3": (
                        f"{density_error:.6f}" if density_error is not None else ""
                    ),
                    "enthalpy_mean_kJ_mol_molecule": f"{enthalpy_mean:.8f}",
                    "enthalpy_1ns_block_se": (
                        f"{enthalpy_error:.8f}" if enthalpy_error is not None else ""
                    ),
                    "potential_mean_kJ_mol_molecule": f"{potential_mean:.8f}",
                    "potential_1ns_block_se": (
                        f"{potential_error:.8f}" if potential_error is not None else ""
                    ),
                    "complete_1ns_blocks": len(density_blocks),
                }
            )
            print(f"{name}, replica {replica}: completed", flush=True)

    system_rows: list[dict[str, object]] = []
    grouped: dict[str, dict[str, float | None]] = {}
    for name in run_names:
        system = systems_by_name[name]
        data = blocks_by_system[name]
        density_blocks = data["density"]
        enthalpy_blocks = data["enthalpy"]
        potential_blocks = data["potential"]
        temperature_blocks = data["temperature"]
        pressure_blocks = data["pressure"]
        density_means = density_blocks or means_by_system[name]["density"]
        enthalpy_means = enthalpy_blocks or means_by_system[name]["enthalpy"]
        potential_means = potential_blocks or means_by_system[name]["potential"]
        temperature_means = (
            temperature_blocks or means_by_system[name]["temperature"]
        )
        pressure_means = pressure_blocks or means_by_system[name]["pressure"]
        density_mean = fmean(density_means)
        enthalpy_mean = fmean(enthalpy_means)
        potential_mean = fmean(potential_means)
        temperature_mean = fmean(temperature_means)
        pressure_mean = fmean(pressure_means)
        density_error = _standard_error(density_blocks)
        enthalpy_error = _standard_error(enthalpy_blocks)
        potential_error = _standard_error(potential_blocks)
        temperature_error = _standard_error(temperature_blocks)
        pressure_error = _standard_error(pressure_blocks)
        density_replica_error = _standard_error(means_by_system[name]["density"])
        enthalpy_replica_error = _standard_error(means_by_system[name]["enthalpy"])
        potential_replica_error = _standard_error(means_by_system[name]["potential"])
        temperature_replica_error = _standard_error(
            means_by_system[name]["temperature"]
        )
        pressure_replica_error = _standard_error(means_by_system[name]["pressure"])
        grouped[name] = {
            "density_g_cm3": density_mean,
            "density_se_g_cm3": density_error,
            "enthalpy_kJ_mol_molecule": enthalpy_mean,
            "enthalpy_se": enthalpy_error,
            "potential_kJ_mol_molecule": potential_mean,
            "potential_se": potential_error,
        }
        system_rows.append(
            {
                "system": name,
                "molecules_per_replica": system.molecule_count,
                "replicas": replica_total,
                "temperature_K": f"{temperature_k:.6f}",
                "pressure_MPa": f"{pressure_mpa:.8f}",
                "mean_temperature_K": f"{temperature_mean:.6f}",
                "temperature_1ns_block_se_K": (
                    f"{temperature_error:.6f}"
                    if temperature_error is not None
                    else ""
                ),
                "temperature_replica_se_K": (
                    f"{temperature_replica_error:.6f}"
                    if temperature_replica_error is not None
                    else ""
                ),
                "mean_pressure_bar": f"{pressure_mean:.6f}",
                "pressure_1ns_block_se_bar": (
                    f"{pressure_error:.6f}" if pressure_error is not None else ""
                ),
                "pressure_replica_se_bar": (
                    f"{pressure_replica_error:.6f}"
                    if pressure_replica_error is not None
                    else ""
                ),
                "kij_ch3_ch2": f"{kij.ch3_ch2:.6f}",
                "kij_ch3_water": f"{kij.ch3_water:.6f}",
                "kij_ch2_water": f"{kij.ch2_water:.6f}",
                "mean_density_g_cm3": f"{density_mean:.8f}",
                "density_1ns_block_se_g_cm3": (
                    f"{density_error:.8f}" if density_error is not None else ""
                ),
                "density_replica_se_g_cm3": (
                    f"{density_replica_error:.8f}"
                    if density_replica_error is not None
                    else ""
                ),
                "mean_enthalpy_kJ_mol_molecule": f"{enthalpy_mean:.8f}",
                "enthalpy_1ns_block_se": (
                    f"{enthalpy_error:.8f}" if enthalpy_error is not None else ""
                ),
                "enthalpy_replica_se_kJ_mol_molecule": (
                    f"{enthalpy_replica_error:.8f}"
                    if enthalpy_replica_error is not None
                    else ""
                ),
                "mean_potential_kJ_mol_molecule": f"{potential_mean:.8f}",
                "potential_1ns_block_se": (
                    f"{potential_error:.8f}" if potential_error is not None else ""
                ),
                "potential_replica_se_kJ_mol_molecule": (
                    f"{potential_replica_error:.8f}"
                    if potential_replica_error is not None
                    else ""
                ),
                "complete_1ns_blocks": len(density_blocks),
            }
        )

    if {"methanol", "water", "mixture"}.issubset(grouped):
        mix = create_system("mixture", molecule_total)
        x_methanol = mix.methanol_mole_fraction
        x_water = 1.0 - x_methanol
        density_methanol = grouped["methanol"]["density_g_cm3"]
        density_water = grouped["water"]["density_g_cm3"]
        density_mix = grouped["mixture"]["density_g_cm3"]
        molar_mass_mix = x_methanol * MW["methanol"] + x_water * MW["water"]
        molar_volume_excess = (
            molar_mass_mix / density_mix
            - x_methanol * MW["methanol"] / density_methanol
            - x_water * MW["water"] / density_water
        )
        mix_density_error = grouped["mixture"]["density_se_g_cm3"]
        methanol_density_error = grouped["methanol"]["density_se_g_cm3"]
        water_density_error = grouped["water"]["density_se_g_cm3"]
        volume_error = None
        if (
            mix_density_error is not None
            and methanol_density_error is not None
            and water_density_error is not None
        ):
            volume_error = math.sqrt(
                (
                    molar_mass_mix
                    / density_mix**2
                    * mix_density_error
                )
                ** 2
                + (
                    x_methanol
                    * MW["methanol"]
                    / density_methanol**2
                    * methanol_density_error
                )
                ** 2
                + (
                    x_water
                    * MW["water"]
                    / density_water**2
                    * water_density_error
                )
                ** 2
            )
        enthalpy_excess = (
            grouped["mixture"]["enthalpy_kJ_mol_molecule"]
            - x_methanol * grouped["methanol"]["enthalpy_kJ_mol_molecule"]
            - x_water * grouped["water"]["enthalpy_kJ_mol_molecule"]
        )
        mix_enthalpy_error = grouped["mixture"]["enthalpy_se"]
        methanol_enthalpy_error = grouped["methanol"]["enthalpy_se"]
        water_enthalpy_error = grouped["water"]["enthalpy_se"]
        enthalpy_error = None
        if (
            mix_enthalpy_error is not None
            and methanol_enthalpy_error is not None
            and water_enthalpy_error is not None
        ):
            enthalpy_error = math.sqrt(
                mix_enthalpy_error**2
                + (x_methanol * methanol_enthalpy_error) ** 2
                + (x_water * water_enthalpy_error) ** 2
            )
        excess_rows = [
            {
                "temperature_K": temperature_k,
                "pressure_MPa": pressure_mpa,
                "methanol_weight_fraction": f"{mix.methanol_weight_fraction:.8f}",
                "methanol_mole_fraction": f"{x_methanol:.8f}",
                "excess_molar_volume_cm3_mol": f"{molar_volume_excess:.8f}",
                "excess_molar_volume_block_se_cm3_mol": (
                    f"{volume_error:.8f}" if volume_error is not None else ""
                ),
                "excess_molar_enthalpy_kJ_mol": f"{enthalpy_excess:.8f}",
                "excess_molar_enthalpy_block_se_kJ_mol": (
                    f"{enthalpy_error:.8f}" if enthalpy_error is not None else ""
                ),
            }
        ]
    else:
        excess_rows = []

    wsl.invoke(
        "tee",
        f"{output_root}/replica_summary.csv",
        input_text=_csv_text(
            [
                "system",
                "replica",
                "seed",
                "component1_dippr_id",
                "component1_name",
                "component1_molecules",
                "component2_dippr_id",
                "component2_name",
                "component2_molecules",
                "weight_percent_component1",
                "mole_fraction_component1",
                "temperature_K",
                "pressure_MPa",
                "temperature_mean_K",
                "temperature_1ns_block_se_K",
                "pressure_mean_bar",
                "pressure_1ns_block_se_bar",
                "kij_ch3_ch2",
                "kij_ch3_water",
                "kij_ch2_water",
                "methanol_molecules",
                "water_molecules",
                "methanol_mole_fraction",
                "methanol_weight_fraction",
                "density_mean_kg_m3",
                "density_1ns_block_se_kg_m3",
                "enthalpy_mean_kJ_mol_molecule",
                "enthalpy_1ns_block_se",
                "potential_mean_kJ_mol_molecule",
                "potential_1ns_block_se",
                "complete_1ns_blocks",
            ],
            replica_rows,
        ),
    )
    wsl.invoke(
        "tee",
        f"{output_root}/system_summary.csv",
        input_text=_csv_text(
            [
                "system",
                "molecules_per_replica",
                "replicas",
                "temperature_K",
                "pressure_MPa",
                "mean_temperature_K",
                "temperature_1ns_block_se_K",
                "temperature_replica_se_K",
                "mean_pressure_bar",
                "pressure_1ns_block_se_bar",
                "pressure_replica_se_bar",
                "kij_ch3_ch2",
                "kij_ch3_water",
                "kij_ch2_water",
                "mean_density_g_cm3",
                "density_1ns_block_se_g_cm3",
                "density_replica_se_g_cm3",
                "mean_enthalpy_kJ_mol_molecule",
                "enthalpy_1ns_block_se",
                "enthalpy_replica_se_kJ_mol_molecule",
                "mean_potential_kJ_mol_molecule",
                "potential_1ns_block_se",
                "potential_replica_se_kJ_mol_molecule",
                "complete_1ns_blocks",
            ],
            system_rows,
        ),
    )
    if excess_rows:
        wsl.invoke(
            "tee",
            f"{output_root}/mixture_excess.csv",
            input_text=_csv_text(list(excess_rows[0]), excess_rows),
        )
    return output_root


def run_custom_liquid(
    system: LiquidSystem,
    *,
    seed: int,
    molecule_total: int = 3000,
    production_ns: float = DEFAULT_PRODUCTION_NS,
    nvt_ns: float = DEFAULT_NVT_NS,
    npt_ns: float = DEFAULT_NPT_NS,
    threads: int = 4,
    temperature_k: float = TEMPERATURE_K,
    pressure_mpa: float = PRESSURE_MPA,
    kij: KijMatrix = KijMatrix(),
) -> str:
    if system.molecule_count != molecule_total:
        raise ValueError("The custom system molecule count does not match molecule_total")
    return run_liquid_production(
        molecule_total=molecule_total,
        replicas=1,
        production_ns=production_ns,
        nvt_ns=nvt_ns,
        npt_ns=npt_ns,
        threads=threads,
        systems=(),
        custom_system=system,
        random_seed=seed,
        temperature_k=temperature_k,
        pressure_mpa=pressure_mpa,
        kij=kij,
    )
