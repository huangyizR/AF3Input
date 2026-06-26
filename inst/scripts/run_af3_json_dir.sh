#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'EOF'
Usage:
  run_af3_json_dir.sh [options] <input_json_dir> <output_root>

Create one AlphaFold AF_HOME directory per JSON file:
  <output_root>/<json_stem>/af_input/fold_input.json
  <output_root>/<json_stem>/af_output/

Modes:
  --dry-run       Print planned actions without creating files. Default.
  --prepare-only  Create per-JSON AF_HOME folders, but do not run AlphaFold.
  --run           Create folders and run AlphaFold serially for each JSON.

Options:
  --alphafold-dir PATH  AlphaFold software directory.
                        Default: /varidata/research/software/alphafold
  --overwrite           Overwrite existing af_input/fold_input.json files.
  --include-fold-input  Also process an input file named fold_input.json.
                        By default it is skipped because it is usually a
                        wrapper-staged copy rather than an original job file.
  --limit N             Process only the first N JSON files after sorting.
  -h, --help            Show this help.

Notes:
  The VAI AlphaFold wrapper currently runs only:
    $AF_HOME/af_input/fold_input.json

  Therefore this script stages each source JSON into its own AF_HOME folder.
  Use --run only inside an appropriate GPU allocation, GPU partition job, or
  alphafold partition job.
EOF
}

mode="dry-run"
alphafold_dir="/varidata/research/software/alphafold"
overwrite=0
include_fold_input=0
limit=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --dry-run)
            mode="dry-run"
            shift
            ;;
        --prepare-only)
            mode="prepare-only"
            shift
            ;;
        --run)
            mode="run"
            shift
            ;;
        --alphafold-dir)
            alphafold_dir="${2:?Missing value for --alphafold-dir}"
            shift 2
            ;;
        --overwrite)
            overwrite=1
            shift
            ;;
        --include-fold-input)
            include_fold_input=1
            shift
            ;;
        --limit)
            limit="${2:?Missing value for --limit}"
            shift 2
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        --)
            shift
            break
            ;;
        -*)
            echo "Unknown option: $1" >&2
            usage >&2
            exit 2
            ;;
        *)
            break
            ;;
    esac
done

if [[ $# -ne 2 ]]; then
    usage >&2
    exit 2
fi

input_json_dir="$1"
output_root="$2"

if [[ ! -d "$input_json_dir" ]]; then
    echo "Input JSON directory does not exist: $input_json_dir" >&2
    exit 1
fi

if [[ "$mode" == "run" && ! -x "$alphafold_dir/run_alphafold.sh" ]]; then
    echo "Cannot execute AlphaFold wrapper: $alphafold_dir/run_alphafold.sh" >&2
    exit 1
fi

if [[ -n "$limit" && ! "$limit" =~ ^[0-9]+$ ]]; then
    echo "--limit must be a non-negative integer." >&2
    exit 1
fi

if [[ "$include_fold_input" -eq 1 ]]; then
    mapfile -d '' json_files < <(
        find "$input_json_dir" -maxdepth 1 -type f -name '*.json' -print0 |
            sort -z
    )
else
    mapfile -d '' json_files < <(
        find "$input_json_dir" -maxdepth 1 -type f -name '*.json' \
            ! -name 'fold_input.json' -print0 |
            sort -z
    )
fi

if [[ ${#json_files[@]} -eq 0 ]]; then
    echo "No JSON files found in: $input_json_dir" >&2
    exit 1
fi

if [[ -n "$limit" && "$limit" -lt "${#json_files[@]}" ]]; then
    json_files=("${json_files[@]:0:$limit}")
fi

echo "Mode: $mode"
echo "Input JSON directory: $input_json_dir"
echo "Output root: $output_root"
echo "AlphaFold directory: $alphafold_dir"
echo "JSON files: ${#json_files[@]}"

prepare_job_home() {
    local json_path="$1"
    local stem
    stem="$(basename "$json_path" .json)"

    local job_home="$output_root/$stem"
    local af_input="$job_home/af_input"
    local af_output="$job_home/af_output"
    local logs="$job_home/logs"
    local staged_json="$af_input/fold_input.json"
    local job_runner="$job_home/run_alphafold_job.sh"

    if [[ "$mode" == "dry-run" ]]; then
        echo "[dry-run] $json_path -> $staged_json" >&2
        echo "[dry-run] AF_HOME=$job_home" >&2
        echo "$job_home"
        return 0
    fi

    mkdir -p "$af_input" "$af_output" "$logs"

    if [[ -e "$staged_json" ]]; then
        if cmp -s "$json_path" "$staged_json"; then
            :
        elif [[ "$overwrite" -eq 1 ]]; then
            cp "$json_path" "$staged_json"
        else
            echo "Refusing to overwrite different staged JSON: $staged_json" >&2
            echo "Use --overwrite if this replacement is intended." >&2
            exit 1
        fi
    else
        cp "$json_path" "$staged_json"
    fi

    cat > "$job_runner" <<EOF
#!/usr/bin/env bash
set -euo pipefail
export AF_HOME="$job_home"
cd "$alphafold_dir"
./run_alphafold.sh
EOF
    chmod 750 "$job_runner"

    echo "$job_home"
}

run_job_home() {
    local job_home="$1"
    local log_file="$job_home/logs/run_alphafold_$(date +%Y%m%d_%H%M%S).log"

    echo "Running AF_HOME=$job_home"
    (
        export AF_HOME="$job_home"
        cd "$alphafold_dir"
        ./run_alphafold.sh
    ) 2>&1 | tee "$log_file"
}

for json_path in "${json_files[@]}"; do
    job_home="$(prepare_job_home "$json_path")"
    if [[ "$mode" == "run" ]]; then
        run_job_home "$job_home"
    fi
done

echo "Done."
