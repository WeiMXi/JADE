#!/usr/bin/env bash
set -euo pipefail

root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
default_bin=$root/build/bin
if [[ ! -d $default_bin && -d $root/../../bin ]]; then
    default_bin=$(cd -- "$root/../../bin" && pwd)
fi
bin=${DDSCAN_BIN_DIR:-$default_bin}
data=${DDSCAN_INPUT_DIR:-$root/data}
[[ -d $data ]] || [[ $data != "$root/data" ]] || data=$root
inputs=$data/inputs
matched=$data/matched
model=(--data "$inputs/observation.root" --nl "$inputs/nonlinearity.root"
       --leakage "$inputs/leakage.root" --flux-dir "$data/flux"
       --model-config "$matched/model.tsv"
       --dyb-prompt-file "$matched/dyb_prompt_operator.dat"
       --low "$matched/low_energy_correction.tsv")
launcher=${MPI_LAUNCHER:-mpiexec}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

usage() {
    printf '%s\n' \
        'run.sh solar OUT [matched-model options]' \
        'run.sh spectra PREFIX --parameters FILE [matched-model options]' \
        'run.sh replay --parameters FILE [matched-model options]' \
        'run.sh dd OUT [DATA_DIR JUNO_ROOT TAO_ROOT NL_ROOT LEAKAGE_ROOT DETECTOR_CONFIG]' \
        'run.sh check-dd' \
        'run.sh verify'
}

case ${1:-} in
  solar)
    out=${2:?output directory required}; shift 2
    exec "$launcher" -n "${MPI_RANKS:-8}" "$bin/StandardOscMatchedScanMPI" \
        --dataset 207d --ordering NO --source-width .04 --inner-tol 1e-6 --inner-maxiter 5000 \
        --seeds 2 --max-calls 6000 --sin2-min .28 --sin2-max .33 --sin2-steps 11 \
        --dm21-min 7.2 --dm21-max 7.8 --dm21-steps 25 --output "$out" "${model[@]}" "$@"
    ;;
  spectra)
    out=${2:?output prefix required}; shift 2
    exec "$bin/StandardOscSpectrumDump" --output "$out" "${model[@]}" "$@"
    ;;
  replay)
    shift 1
    exec "$bin/StandardOscMatchedReplay" "${model[@]}" "$@"
    ;;
  verify)
    cd -- "$data"
    release_id=$(while IFS= read -r file; do
        sha256sum -- "$file" || exit 1
    done < FILES | sha256sum)
    [[ ${release_id:0:32} == "808bef692b0204eaf218455ea70816c9" ]] || { echo "Release inputs differ" >&2; exit 1; }
    if [[ -f ./inputs/leakage.root ]]; then
        leakage_sha=$(sha256sum -- ./inputs/leakage.root)
        [[ ${leakage_sha%% *} == "330a9311845af867e5c84e6933c2a6c0436fe5613a82d80cb08f681d916389d0" ]] || { echo "External inputs/leakage.root differs" >&2; exit 1; }
        echo "Release inputs verified (including inputs/leakage.root)"
    else
        echo "Bundled release inputs verified (inputs/leakage.root not present; download separately before running fits)"
    fi
    ;;
  check-dd)
    export DDSCAN_DATA_DIR="$data"
    exec "$bin/ddscan" --check-only --data-mode real --modes 40 \
      --juno-input "$inputs/observation.root" --tao-input "$inputs/observation.root" \
      --juno-nl-input "$inputs/nonlinearity.root" --tao-leakage-input "$inputs/leakage.root" \
      --detector-config "$inputs/detector.json"
    ;;
  dd)
    if [[ $# == 2 ]]; then
        set -- "$@" "$data" "$inputs/observation.root" "$inputs/observation.root" \
            "$inputs/nonlinearity.root" "$inputs/leakage.root" "$inputs/detector.json"
    fi
    [[ $# == 8 ]] || { usage >&2; exit 2; }
    out=$(realpath -m -- "$2")
    DDSCAN_DATA_DIR=$(realpath -e -- "$3")
    [[ -d $DDSCAN_DATA_DIR/experiments ]] || { echo "Missing experiment directory" >&2; exit 2; }
    export DDSCAN_DATA_DIR
    juno=$(realpath -e -- "$4"); tao=$(realpath -e -- "$5"); nl=$(realpath -e -- "$6")
    leak=$(realpath -e -- "$7"); detector=$(realpath -e -- "$8")
    for f in "$juno" "$tao" "$nl" "$leak" "$detector"; do
        [[ -f $f && -r $f ]] || { printf 'Unreadable input: %s\n' "$f" >&2; exit 2; }
    done
    test -x "$bin/ddscan"
    mkdir -p -- "$(dirname -- "$out")"
    mkdir -- "$out"
    groups=()
    for ordering in NO IO; do
        for case in massless half-mass all-mass; do
            for dataset in juno tao joint; do
                dir="$out/$ordering/$case/$dataset"
                mkdir -p -- "$dir"
                groups+=(--batch-group "$ordering" "$case" "$dataset" "$dir/profile" "$dir/spectra")
            done
        done
    done
    common=(--data-mode real --modes 40 --seed-policy full --max-function-calls 5000
            --R-min .1 --R-max 40 --R-steps "${R_STEPS:-20}"
            --mu-min 1e-4 --mu-max 1 --mu-steps "${MU_STEPS:-20}"
            --flux-prior model --source-bin-width .04 --flux-prior-scale 1 --flux-tail-sigma .5
            --tao-stat-model pull-stat --juno-input "$juno" --tao-input "$tao" --juno-nl-input "$nl"
            --tao-leakage-input "$leak" --detector-config "$detector")
    "$launcher" -n "${SM_RANKS:-8}" "$bin/ddscan" \
        "${common[@]}" "${groups[@]}" --prepare-references "$out/sm.json" > "$out/prepare.log" 2>&1
    exec "$launcher" -n "${MPI_RANKS:-8}" "$bin/ddscan" \
        "${common[@]}" "${groups[@]}" --reference-cache "$out/sm.json" > "$out/scan.log" 2>&1
    ;;
  -h|--help) usage ;;
  *) usage >&2; exit 2 ;;
esac
