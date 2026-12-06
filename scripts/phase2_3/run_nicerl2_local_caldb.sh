#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
WORK="${PHASE2_3_NICER_WORK:-$ROOT/data/phase2_3/reprocessed/NICER/6557010301}"
CAL="$ROOT/data/phase2_3/caldb/CALDB"
GEOMAG_SOURCE="$ROOT/data/phase2_3/geomag"
GEOMAG_PATH="${PHASE2_3_GEOMAG_WORK:-$HOME/.cache/mamba/phase2_3/geomag}"
MM="$ROOT/tools/phase2_3/bin/bin/micromamba"
ENV_PREFIX="/home/oscar/.cache/mamba/phase2_3/heasoft-6.36-core"

if [[ ! -d "$WORK/xti/event_uf" ]]; then
  printf 'Missing complete NICER working copy under %s\n' "$WORK" >&2
  printf 'Copy the verified package from data/phase2_3/raw/NICER/6557010301 first.\n' >&2
  exit 1
fi
for mpu in 0 1 2 3 4 5 6; do
  if [[ ! -f "$WORK/xti/event_uf/ni6557010301_0mpu${mpu}_uf.evt.gz" ]]; then
    printf 'Missing NICER MPU%d unfiltered event file in %s\n' "$mpu" "$WORK" >&2
    exit 1
  fi
done
if [[ ! -f "$CAL/data/nicer/xti/caldb.indx" ]]; then
  printf 'Missing local NICER XTI CALDB index under %s\n' "$CAL" >&2
  exit 1
fi
for file in solarphi_oulu.fits kp_potsdam.fits; do
  if [[ ! -f "$GEOMAG_SOURCE/$file" ]]; then
    printf 'Missing NICER geomagnetic file %s; run nigeodown first.\n' "$GEOMAG_SOURCE/$file" >&2
    exit 1
  fi
done

mkdir -p "$GEOMAG_PATH"
cp -u "$GEOMAG_SOURCE/solarphi_oulu.fits" "$GEOMAG_PATH/solarphi_oulu.fits"
cp -u "$GEOMAG_SOURCE/kp_potsdam.fits" "$GEOMAG_PATH/kp_potsdam.fits"

export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/.cache/mamba}"
eval "$("$MM" shell hook --shell=bash)"
micromamba activate "$ENV_PREFIX"
export CALDBCONFIG="$CAL/software/tools/caldb.config"
export CALDBALIAS="$CAL/software/tools/alias_config.fits"
export CALDB="$CAL"
export GEOMAG_PATH

nicerl2 indir="$WORK" clobber=YES 2>&1 \
  | tee "$WORK/nicerl2_phase2_3_localcaldb.log"
