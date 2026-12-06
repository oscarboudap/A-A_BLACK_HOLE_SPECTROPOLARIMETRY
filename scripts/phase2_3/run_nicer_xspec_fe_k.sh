#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
MM="$ROOT/tools/phase2_3/bin/bin/micromamba"
ENV_PREFIX="${PHASE2_3_HEASOFT_PREFIX:-$HOME/.cache/mamba/phase2_3/heasoft-6.36-core}"
SPEC="$ROOT/data/phase2_3/reprocessed/NICER/6557010301/spectral_products"
SIMULATIONS="${PHASE2_3_SIMULATIONS:-1000}"
XCM="$ROOT/data/phase2_3/PHASE2_3_NICER_FEK_FIT.xcm"
SIMFILE="$ROOT/data/phase2_3/PHASE2_3_FEK_LRT_SIMULATIONS.txt"
LOG="$ROOT/results/reports/PHASE2_3_NICER_FEK_XSPEC.log"
NOBKG_XCM="$ROOT/data/phase2_3/PHASE2_3_NICER_FEK_NO_BACKGROUND.xcm"
NOBKG_LOG="$ROOT/results/reports/PHASE2_3_NICER_FEK_NO_BACKGROUND_XSPEC.log"

for product in \
  ni6557010301_matchedmpu7_sr_matched_3c50.pha \
  ni6557010301_matchedmpu7_bg_matched_3c50.pha \
  ni6557010301_matchedmpu7_matched_3c50.rmf \
  ni6557010301_matchedmpu7_matched_3c50.arf; do
  [[ -s "$SPEC/$product" ]] || { printf 'Missing spectral product: %s\n' "$SPEC/$product" >&2; exit 1; }
done

export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/.cache/mamba}"
eval "$("$MM" shell hook --shell=bash)"
micromamba activate "$ENV_PREFIX"
export CALDBCONFIG="$ROOT/data/phase2_3/caldb/CALDB/software/tools/caldb.config"
export CALDBALIAS="$ROOT/data/phase2_3/caldb/CALDB/software/tools/alias_config.fits"
export CALDB="$ROOT/data/phase2_3/caldb/CALDB"

mkdir -p "$(dirname "$LOG")"
cat > "$XCM" <<XCM
query yes
data 1:1 $SPEC/ni6557010301_matchedmpu7_sr_matched_3c50.pha
resp 1 $SPEC/ni6557010301_matchedmpu7_matched_3c50.rmf
arf 1 $SPEC/ni6557010301_matchedmpu7_matched_3c50.arf
back 1 $SPEC/ni6557010301_matchedmpu7_bg_matched_3c50.pha
ignore bad
ignore **-2.0 10.0-**
statistic chi
model tbabs*(diskbb+powerlaw)*gabs
7.0 0.01 0.1 0.1 20.0 20.0
1.9 0.01 0.1 0.1 5.0 5.0
100.0 1.0 0.001 0.001 1e6 1e6
2.2 0.01 0.5 0.5 4.0 4.0
0.1 0.01 1e-7 1e-7 100.0 100.0
6.7 0.01 6.4 6.4 7.2 7.2
0.15 0.01 0.05 0.05 0.5 0.5
0.05 0.01 0.0 0.0 3.0 3.0
fit 1000
error 2.706 8
show fit
simftest 4 $SIMULATIONS $SIMFILE 0
show fit
exit
XCM

xspec - "$XCM" > "$LOG" 2>&1

cat > "$NOBKG_XCM" <<XCM
query yes
data 1:1 $SPEC/ni6557010301_matchedmpu7_sr_matched_3c50.pha
resp 1 $SPEC/ni6557010301_matchedmpu7_matched_3c50.rmf
arf 1 $SPEC/ni6557010301_matchedmpu7_matched_3c50.arf
ignore bad
ignore **-2.0 10.0-**
statistic chi
model tbabs*(diskbb+powerlaw)*gabs
7.0 0.01 0.1 0.1 20.0 20.0
1.9 0.01 0.1 0.1 5.0 5.0
100.0 1.0 0.001 0.001 1e6 1e6
2.2 0.01 0.5 0.5 4.0 4.0
0.1 0.01 1e-7 1e-7 100.0 100.0
6.7 0.01 6.4 6.4 7.2 7.2
0.15 0.01 0.05 0.05 0.5 0.5
0.05 0.01 0.0 0.0 3.0 3.0
fit 1000
show fit
exit
XCM

xspec - "$NOBKG_XCM" > "$NOBKG_LOG" 2>&1
printf 'XSPEC log: %s\nNo-background comparison: %s\nSimulation results: %s\n' \
  "$LOG" "$NOBKG_LOG" "$SIMFILE"
