#!/usr/bin/env bash
set -euo pipefail

work_dir="$HOME/gromacs-work"
if [[ ! -d "$work_dir" ]]; then
    printf 'WSL work directory not found: %s\n' "$work_dir" >&2
    exit 1
fi

latest_run="$(find "$work_dir" -mindepth 1 -maxdepth 1 -type d \( -name 'LiqMix-*' -o -name 'liquid-batch-*' \) -printf '%T@ %p\n' | sort -n | tail -n 1)"
run_dir="${latest_run#* }"
if [[ -z "$run_dir" ]]; then
    printf 'No liquid simulation run found in %s\n' "$work_dir" >&2
    exit 1
fi

production_mdp="$(find "$run_dir" -type f -path '*/replica-*/prod.mdp' -print | sort | tail -n 1)"
if [[ -z "$production_mdp" ]]; then
    printf 'No production replica found in latest run: %s\n' "$run_dir" >&2
    exit 1
fi

production_log="${production_mdp%/prod.mdp}/prod.log"
printf 'Waiting for production log: %s\n' "$production_log"
while [[ ! -f "$production_log" ]]; do
    sleep 2
done

exec tail -n 20 -f "$production_log"
