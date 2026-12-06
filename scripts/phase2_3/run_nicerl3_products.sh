#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
WORK="${PHASE2_3_NICER_WORK:-$ROOT/data/phase2_3/reprocessed/NICER/6557010301}"
export PHASE2_3_NICER_WORK="$WORK"
CAL="$ROOT/data/phase2_3/caldb/CALDB"
MM="$ROOT/tools/phase2_3/bin/bin/micromamba"
ENV_PREFIX="/home/oscar/.cache/mamba/phase2_3/heasoft-6.36-core"
PYTHON="/home/oscar/.cache/mamba/phase2_3/ixpeobssim-33.2.1/bin/python"
GTI="$WORK/ixpe_nicer_common_target.gti"

if [[ ! -f "$WORK/xti/event_cl/ni6557010301_0mpu7_cl.evt" ]]; then
  printf 'Run nicerl2 first; cleaned NICER event list is missing from %s\n' "$WORK" >&2
  exit 1
fi

export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/.cache/mamba}"
eval "$("$MM" shell hook --shell=bash)"
micromamba activate "$ENV_PREFIX"
export CALDBCONFIG="$CAL/software/tools/caldb.config"
export CALDBALIAS="$CAL/software/tools/alias_config.fits"
export CALDB="$CAL"

"$PYTHON" "$ROOT/scripts/phase2_3/make_reprocessed_common_gti.py"
PROJECT_GTI="$ROOT/data/phase2_3/reprocessed/NICER/6557010301/ixpe_nicer_common_target.gti"
if [[ ! -f "$PROJECT_GTI" ]]; then
  printf 'Common IXPE/NICER GTI was not created: %s\n' "$PROJECT_GTI" >&2
  exit 1
fi
cp "$PROJECT_GTI" "$GTI"

run_matched_spectrum() {
  local tag="$1"
  local gti_file="$2"
  shift
  shift
  local log="$WORK/${tag}.log"
  local status
  if nicerl3-spect "$WORK" gtifile="$gti_file" "$@" \
    grouptype=NONE incremental=NO cleanup=NO clobber=YES chatter=3 >"$log" 2>&1; then
    cat "$log"
    return 0
  else
    status=$?
  fi

  cat "$log"
  if ! grep -q 'ERROR: outmode=.*outwt\.lis not recognized' "$log"; then
    return "$status"
  fi

  local pha
  local arf
  local rmf
  local weightlist
  local event_cl
  pha="$(sed -n 's/^[[:space:]]*Create PHA \(.*\)$/\1/p' "$log" | head -1)"
  arf="$(sed -n 's/^[[:space:]]*Create Target ARF \(.*\)$/\1/p' "$log" | head -1)"
  rmf="$(sed -n 's/^[[:space:]]*Create RMF \(.*\)$/\1/p' "$log" | head -1)"
  weightlist="${arf}-outwt.lis"
  event_cl="$(dirname "$pha")"
  if [[ -z "$pha" || -z "$arf" || -z "$rmf" || ! -s "$weightlist" ]]; then
    printf 'Cannot recover RMF generation; expected PHA, ARF and weights from %s\n' "$log" >&2
    return 1
  fi

  cp "$weightlist" "$event_cl/outwt.lis"
  (
    cd "$event_cl"
    nicerrmf infile="$pha" mkfile="$WORK/auxil/ni6557010301.mkf" \
      outfile="$rmf" outmode=RMF detlist=@outwt.lis \
      updatepha=NO clobber=YES cleanup=NO chatter=3
  )
  nicerl3-spect "$WORK" gtifile="$gti_file" "$@" \
    grouptype=NONE incremental=YES cleanup=NO clobber=YES chatter=3
  rm -f "$event_cl/outwt.lis"
}

run_matched_spectrum scorpeon_spectrum "$GTI" bkgmodeltype=scorpeon

MATCHED_EVENT="$WORK/xti/event_cl/ni6557010301_matched.evt"
niextract-events \
  filename="$WORK/xti/event_cl/ni6557010301_0mpu7_cl.evt" \
  eventsout="$MATCHED_EVENT" timefile="$GTI" fpmsel=YES cleanup=YES \
  history=YES clobber=YES chatter=2
run_matched_spectrum 3c50_spectrum NONE bkgmodeltype=3c50 \
  bkgformat=file suffix=_matched_3c50 clfile="$MATCHED_EVENT"

MATCHED_PHA="$WORK/xti/event_cl/ni6557010301_matchedmpu7_sr_matched_3c50.pha"
niextspect infile="$MATCHED_EVENT" outfile="$MATCHED_PHA" timefile=NONE \
  cleanup=NO clobber=YES chatter=3
niphasyserr infile="$MATCHED_PHA" syserrfile=CALDB syserrfactor=1 \
  cleanup=NO clobber=YES chatter=3
niphaquality infile="$MATCHED_PHA" noticerange=22:1500 badquality=1 \
  cleanup=NO clobber=YES chatter=3

nicerl3-lc "$WORK" pirange=200:800 timebin=60.08 gtifile="$GTI" \
  bkgmodeltype=none suffix=_broad clobber=YES doplot=YES
nicerl3-lc "$WORK" pirange=200:600 timebin=60.08 gtifile="$GTI" \
  bkgmodeltype=none suffix=_soft clobber=YES doplot=YES
nicerl3-lc "$WORK" pirange=600:800 timebin=60.08 gtifile="$GTI" \
  bkgmodeltype=none suffix=_hard clobber=YES doplot=YES
