#!/usr/bin/env bash
set -euo pipefail

# output directory
OUTDIR="${1:-BH/data/datasets}"   # or pass another folder
mkdir -p "${OUTDIR}"

# layout‐specific flags
declare -A LAYOUT_FLAGS=(
  [cube]="--half-size 0.5"
  [sphere]="--radius    0.5"
  [shell]="--radius    0.5"
  [clusters]="--k 3 --radius 0.5 --spread 0.1"
)

# mass‐distribution flags
declare -A MASS_FLAGS=(
  # uniform tiny masses in [1e-6, 1e-4]
  [cube]="--mass uniform    --m-min 1e-6  --m-max 1e-4"
  # loguniform between 1e-9 and 1e-5
  [sphere]="--mass loguniform --m-min 1e-9  --m-max 1e-5"
  # bimodal: “tiny”=1e-6, “huge”=1e-3
  [shell]="--mass bimodal    --m1 1e-6     --m2 1e-3     --frac-big 0.5"
  # uniform in [1e-5, 1e-3]
  [clusters]="--mass uniform   --m-min 1e-5  --m-max 1e-3"
)

SIZE=5000000
for layout in cube sphere shell clusters; do
  BASE="${layout}_${SIZE}"

  # raw in [-0.5,+0.5]^3
  python3 "$(dirname "$0")/nbody_initgen.py" \
    "${SIZE}" "${layout}" \
    ${LAYOUT_FLAGS[$layout]} \
    ${MASS_FLAGS[$layout]} \
    --vmax 0.0 \
    --out "${OUTDIR}/${BASE}.ic"

  # shifted into [0,1]^3
  awk 'NR<=5{print;next}{printf("%s %+e %+e %+e %s %s %s\n",$1,$2+0.5,$3+0.5,$4+0.5,$5,$6,$7)}' \
    "${OUTDIR}/${BASE}.ic" > "${OUTDIR}/${BASE}_01.ic"

  echo "Wrote ${OUTDIR}/${BASE}.ic and ${OUTDIR}/${BASE}_01.ic"
done
