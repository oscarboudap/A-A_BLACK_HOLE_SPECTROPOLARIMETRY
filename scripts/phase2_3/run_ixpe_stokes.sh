#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
RAW="$ROOT/data/phase2_2/raw/IXPE/02250601"
MFACT="$ROOT/data/phase2_2/raw/IXPE-CALDB/02250601"
OUT="$ROOT/data/phase2_3/reprocessed/IXPE/02250601"
MM="$ROOT/tools/phase2_3/bin/bin/micromamba"
ENV_PREFIX="/home/oscar/.cache/mamba/phase2_3/heasoft-6.36-core"

for path in \
  "$RAW/ixpe02250601_det1_evt2_v01.fits.gz" \
  "$RAW/ixpe02250601_det2_evt2_v01.fits.gz" \
  "$RAW/ixpe02250601_det3_evt2_v01.fits.gz" \
  "$MFACT/ixpe_d1_20230101_mfact_01.fits" \
  "$MFACT/ixpe_d2_20230101_mfact_01.fits" \
  "$MFACT/ixpe_d3_20230101_mfact_01.fits" \
  "$ROOT/data/phase2_3/regions/source_60arcsec.reg" \
  "$ROOT/data/phase2_3/regions/background_100_180arcsec.reg"; do
  if [[ ! -f "$path" ]]; then
    printf 'Missing required IXPE input: %s\n' "$path" >&2
    exit 1
  fi
done

export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/.cache/mamba}"
eval "$("$MM" shell hook --shell=bash)"
micromamba activate "$ENV_PREFIX"
export CALDBCONFIG="$ROOT/data/phase2_3/caldb/CALDB/software/tools/caldb.config"
export CALDBALIAS="$ROOT/data/phase2_3/caldb/CALDB/software/tools/alias_config.fits"
export CALDB='https://heasarc.gsfc.nasa.gov/FTP/caldb'
mkdir -p "$OUT"

common=(
  "infile1=$RAW/ixpe02250601_det1_evt2_v01.fits.gz"
  "infile2=$RAW/ixpe02250601_det2_evt2_v01.fits.gz"
  "infile3=$RAW/ixpe02250601_det3_evt2_v01.fits.gz"
  "t_lo=195421895.0"
  "t_up=195423397.0"
  "weight_scheme=unweighted"
  "modfact1=$MFACT/ixpe_d1_20230101_mfact_01.fits"
  "modfact2=$MFACT/ixpe_d2_20230101_mfact_01.fits"
  "modfact3=$MFACT/ixpe_d3_20230101_mfact_01.fits"
  "clobber=yes"
)

for region in source background; do
  if [[ "$region" == source ]]; then
    regfile="$ROOT/data/phase2_3/regions/source_60arcsec.reg"
  else
    regfile="$ROOT/data/phase2_3/regions/background_100_180arcsec.reg"
  fi
  for band in 2_8 fek; do
    if [[ "$band" == 2_8 ]]; then
      pi_lo=50
      pi_up=199
    else
      pi_lo=160
      pi_up=179
    fi
    ixpepolarization \
      "${common[@]}" \
      "regfile=$regfile" \
      "outfile=$OUT/ixpe_stokes_unweighted_${region}_${band}_halfopen.fits" \
      "pi_lo=$pi_lo" \
      "pi_up=$pi_up"
  done
done
