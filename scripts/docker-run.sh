#!/usr/bin/env bash
set -euo pipefail

# ── Parse --results-dir/-r and --work-dir/-w from args ──────────────────────
results_dir="results"
work_dir="work"

args=("$@")
i=0
while [[ $i -lt ${#args[@]} ]]; do
  case "${args[$i]}" in
    --results-dir | -r) results_dir="${args[$((i + 1))]}"; i=$((i + 2)) ;;
    --work-dir | -w)    work_dir="${args[$((i + 1))]}";    i=$((i + 2)) ;;
    *)                  i=$((i + 1)) ;;
  esac
done

# ── Resolve paths and compute container-side mount targets ───────────────────
cwd="$(pwd)"

container_path() {
  # Paths inside cwd map to /work/<relative>; absolute paths outside map to
  # the same absolute path inside the container.
  local abs
  abs="$(mkdir -p "$1" && realpath "$1")"
  if [[ "$abs" == "$cwd"/* || "$abs" == "$cwd" ]]; then
    echo "/work/$(realpath --relative-to="$cwd" "$abs")"
  else
    echo "$abs"
  fi
}

results_abs="$(mkdir -p "$results_dir" && realpath "$results_dir")"
work_abs="$(mkdir -p "$work_dir" && realpath "$work_dir")"
results_cpath="$(container_path "$results_dir")"
work_cpath="$(container_path "$work_dir")"

# ── Build image and run ──────────────────────────────────────────────────────
docker build --target runtime -t ref-collapse .

docker run --rm \
  --user "$(id -u):$(id -g)" \
  -v "$cwd:/work:ro" \
  -v "$results_abs:$results_cpath" \
  -v "$work_abs:$work_cpath" \
  ref-collapse "$@"
