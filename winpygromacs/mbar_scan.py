"""Reweight Lennard-Jones cross-interaction variations with MBAR."""
import csv
import io
import math
import re
from dataclasses import dataclass
from datetime import datetime
from pathlib import PurePosixPath
import numpy as np

from . import wsl
from .composition import MW
from .production import (
    CompoundSpec,
    KijMatrix,
    SUPPORTED_COMPOUNDS,
    _forcefield_with_kij,
    _parse_forcefield_parameters,
    _prompt_kij_values,
    format_kij_matrix,
    resolve_compound,
)

R_KJ_MOL_K = 0.00831446261815324
BAR_NM3_TO_KJ_MOL = 0.0602214076
DENSITY_DENOMINATOR = 602.214076


@dataclass(frozen=True)
class ParameterState:
    label: str
    kij: KijMatrix


def prompt_kij_matrix(run_dir: str) -> KijMatrix:
    _, metadata, components, _, reference_kij = _replica_metadata(run_dir)
    carbon_counts = {
        component.carbon_count
        for component in components
        if component.carbon_count is not None
    }
    has_water = any(component.key == "water" for component in components)
    print("Reference Kij matrix:")
    print(format_kij_matrix(reference_kij))
    mixture_label = metadata.get("components") or " + ".join(
        component.display_name for component in components
    )
    print(f"Mixture: {mixture_label}")
    candidate = _prompt_kij_values(
        carbon_counts,
        reference_kij,
        has_water=has_water,
    )
    print("Updated Kij matrix:")
    print(format_kij_matrix(candidate))
    return candidate


def prompt_excess_reference_paths(run_dir: str) -> tuple[str, str]:
    _, _, components, _, _ = _replica_metadata(run_dir)
    paths = []
    for component in components:
        path = input(
            f"Absolute path to pure {component.display_name} system/replica-NN: "
        ).strip()
        if not path:
            raise ValueError(
                f"A pure {component.display_name} reference run is required "
                "to calculate mixture excess properties"
            )
        paths.append(wsl.to_linux_path(path))
    return paths[0], paths[1]


def _read_replica_summary_row(
    run_dir: str,
) -> tuple[str, str, dict[str, str], str]:
    path = PurePosixPath(run_dir)
    if not path.is_absolute() or "\n" in run_dir:
        raise ValueError("--run-dir must be an absolute WSL/Linux path")
    match = re.fullmatch(r"replica-(\d+)", path.name)
    if match is None:
        raise ValueError("--run-dir must point to a system/replica-NN directory")

    system_name = path.parent.name
    replica_number = int(match.group(1))
    output_root = str(path.parents[1])
    summary_path = f"{output_root}/replica_summary.csv"
    summary = wsl.invoke("cat", summary_path).stdout
    rows = csv.DictReader(io.StringIO(summary))
    row = next(
        (
            candidate for candidate in rows
            if candidate["system"] == system_name
            and int(candidate["replica"]) == replica_number
        ),
        None,
    )
    if row is None:
        raise ValueError(
            f"No summary row for {system_name}, replica {replica_number} "
            f"in {summary_path}"
        )
    return str(path), system_name, row, output_root


def _replica_metadata(
    run_dir: str,
) -> tuple[str, dict[str, str], tuple[CompoundSpec, ...], tuple[int, ...], 






























































































