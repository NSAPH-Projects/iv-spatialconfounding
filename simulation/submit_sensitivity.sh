#!/bin/bash
set -euo pipefail

# Sensitivity runs (Mechanism 1, linear outcome): cross-fitting and
# tau = 0.25, 0.75.
# Usage: bash submit_sensitivity.sh

run_label="${1:-sens}"
nsims="${2:-1000}"
IFS=',' read -r -a wanted_runs <<< "${3:-xfit,tau0.25,tau0.75}"

# run | extra run_sim.R arguments | chunk | cores | memory (MB) | time limit
runs=(
  "xfit|crossfit=TRUE tau=0.5|100|8|8000|12:00:00"
  "tau0.25|tau=0.25|250|8|6000|12:00:00"
  "tau0.75|tau=0.75|250|8|8000|24:00:00"
)

sim_dir="$(pwd)"
if [[ ! -f "${sim_dir}/sim.rds" ]]; then
  echo "sim.rds not found in ${sim_dir}; copy it from your local preprocessing run." >&2
  exit 1
fi

for spec in "${runs[@]}"; do
  IFS='|' read -r run extra chunk cores mem time_limit <<< "$spec"
  [[ " ${wanted_runs[*]} " == *" ${run} "* ]] || continue
  (( chunk > nsims )) && chunk=$nsims
  results_dir="${sim_dir}/results_${run_label}_${run}"
  output_dir="${sim_dir}/output_${run_label}_${run}"
  error_dir="${sim_dir}/error_${run_label}_${run}"
  mkdir -p "$results_dir" "$output_dir" "$error_dir"
  echo "Submitting ${run}: nsims=${nsims} in chunks of ${chunk} into ${results_dir}"
  for method in IV-TPS IV-GL; do
    group=$(echo "$method" | tr -d '-' | tr '[:upper:]' '[:lower:]')   # ivtps / ivgl
    for (( start = 1; start <= nsims; start += chunk )); do
      n=$(( nsims - start + 1 < chunk ? nsims - start + 1 : chunk ))
      file_tag="${group}_r${start}"
      # shellcheck disable=SC2086
      sbatch --job-name="sens_${run}_${file_tag}_${run_label}" \
          -c "$cores" --mem="$mem" -t "$time_limit" \
          --output="${output_dir}/LS_linear_${file_tag}.out" \
          --error="${error_dir}/LS_linear_${file_tag}.err" \
          run_job.sh nsims="$n" rep_start="$start" scenarios=LS options=linear \
          methods="$method" results="$results_dir" tag="$file_tag" $extra
      sleep 1 # pause to be kind to the scheduler
    done
  done
done
