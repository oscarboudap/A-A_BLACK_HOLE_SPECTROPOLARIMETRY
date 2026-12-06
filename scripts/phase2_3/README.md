# Phase 2.3 reproducibility

## Validated target and current status

Target: IXPE `02250601` and NICER `6557010301`, 2023-03-12 19:51:35–20:16:37 UTC (exact common GTI, 1,502 s). The current NICER pipeline, exact matched event list, PHA/response products, broad-band light-curve diagnostics, and 3C50 Fe-K fit/null simulation have been run. The scientific conclusion is **NO-GO** for linked-wind inference from this interval: the source is variable, the tested Fe-K absorption component is unsupported, the SCORPEON model fit is unavailable, and a joint recovery test was not justified. See the scientific validation report and GO/NO-GO report.

The 2022 data remain an independent comparison sample. They were used for GTI audit, not a full calibrated reduction. No physical wind model was implemented; no proprietary 2026 data were used.

## Software and calibration versions

| Component | Version / state |
|---|---|
| HEASoft | 6.36 (`fversion`: `26Sep2025_V6.36`) |
| NICERDAS `nicerl2` | 1.41 |
| NICERDAS `nicerl3-spect` | 1.14 |
| NICERDAS `nicerrmf` | 1.7 |
| NICERDAS `nicerl3-lc` | 2.4 |
| `nibackgen3C50` | 1.4 |
| XSPEC | 12.15.1 |
| NICER XTI CALDB | `xti20240206` |
| Processed NICER event software header | `Hea_26Sep2025_V6.36_NICER_2025-09-05_V015` |
| IXPE checked CALDB indices | GPD `20260610`; XRT `20260609` |
| IXPE archived event processing | `evt2_v01`, `PROCVER=00.02`, archived CALDB `20221020` |
| Existing audit Python environment | Python 3.12.0, Astropy 8.0.3, NumPy 2.5.4, SciPy 1.18.1 |

The NICER reprocessing environment is project-specific WSL/micromamba at `/home/oscar/.cache/mamba/phase2_3/heasoft-6.36-core`. The IXPE polarization tool environment is `/home/oscar/.cache/mamba/phase2_3/ixpeobssim-33.2.1`. No global installation is required. FITS download and reprocessed-product SHA-256 provenance is recorded in the archive and product manifests.

## Public input data and current NICER reduction

PowerShell download commands (public HEASARC products only):

```powershell
powershell.exe -ExecutionPolicy Bypass -File .\scripts\phase2_3\download_target_nicer_package.ps1
powershell.exe -ExecutionPolicy Bypass -File .\scripts\phase2_3\download_current_nicer_caldb.ps1
```

NICER archive manifest: `data/PHASE2_3_NICER_ARCHIVE_MANIFEST.csv`. CALDB/download manifest: `data/PHASE2_3_NICER_CALDB_MANIFEST.csv`. IXPE archive/calibration audit, including Level-2 `DATE`, archive processing date, software, and GPD/XRT indices: `data/PHASE2_3_CALIBRATION_AUDIT.csv`.

The public NICER package includes the unfiltered merged and per-MPU event files, housekeeping, attitude, orbit, filter, catalog, and archived cleaned event products. Run from WSL after the download and project-specific HEASoft/CALDB setup:

```bash
ROOT='/mnt/c/Users/oscar/Documents/A&A_BLACK_HOLE_SPECTROPOLARIMETRY'
RAW="$ROOT/data/phase2_3/raw/NICER/6557010301"
WORK="$ROOT/data/phase2_3/reprocessed/NICER/6557010301"
cd "$ROOT"
mkdir -p "$WORK"
cp -a "$RAW/." "$WORK/"
bash scripts/phase2_3/run_nicerl2_local_caldb.sh
bash scripts/phase2_3/run_nicerl3_products.sh
```

The copy step is for initializing a fresh working directory only; do not overlay or replace a prior processed work directory. The archived raw directory is not modified. `run_nicerl2_local_caldb.sh` checks for the seven unfiltered MPU event files, local CALDB index, and geomagnetic files before invoking `nicerl2`. `run_nicerl3_products.sh` computes the GTI intersection from the current `nicerl2` event GTI and all three IXPE detector GTIs, runs the matched SCORPEON and 3C50 Level-3 products, extracts the 25-minute matched event sample, checks light curves, and records the common GTI. It preserves source states and generates 60.08-s broad/soft/hard diagnostics. It contains narrowly scoped workarounds for NICERDAS relative detector-weight-list handling and a 3C50 event-extraction parameter change; the matched 3C50 source PHA is re-extracted from the exact selected event file so PHA counts agree exactly with event PI counts.

Do not run `nicerl2` over a previously processed working directory unless intentionally regenerating products. Keep the downloaded `data/phase2_3/raw` archive copy unchanged. PHA exposure of 1,502 s is GTI exposure, not a detector-weighted deadtime-corrected effective exposure.

## Fe-K fit, null simulations, and count/product audit

Run the 3C50 continuum plus bounded broad `gabs` model and null simulations from WSL:

```bash
ROOT='/mnt/c/Users/oscar/Documents/A&A_BLACK_HOLE_SPECTROPOLARIMETRY'
cd "$ROOT"
PHASE2_3_SIMULATIONS=200 bash scripts/phase2_3/run_nicer_xspec_fe_k.sh
```

This writes the XSPEC fit and no-background diagnostic logs and `data/phase2_3/PHASE2_3_FEK_LRT_SIMULATIONS.txt`. The 3C50 background PHA is a non-Poisson rate estimate (`POISSERR=False`); the fit uses χ². `simftest` is used instead of an F-test for a component whose normalization is bounded at zero. The current result has no absorption support. The no-background fit is only a sensitivity diagnostic, and it is **not** a SCORPEON-vs-3C50 comparison. The SCORPEON fit is not accepted unless the external XSPEC APEC v3.1.3 model files are present and validated; they were absent in this run.

Regenerate the count table and FITS checksums using the project Python environment:

```powershell
& .\.venv_phase2_2\Scripts\python.exe scripts\phase2_3\summarize_nicer_spectral_products.py
```

The script validates that the matched PHA total and band counts equal the selected event-list counts and checks every FITS product. It writes:

* `data/PHASE2_3_NICER_SPECTRAL_RESULTS.csv`
* `data/PHASE2_3_NICER_REPROCESSED_PRODUCT_MANIFEST.csv`

The PHA exposure column is not an interval-specific deadtime-corrected live time. 3C50 expected counts and net count-rate diagnostics are estimates derived from its rate/background PHA; raw observed event counts are not evidence of an absorption feature.

## IXPE Stokes extraction and independent audit commands

Run the per-DU and combined `ixpepolarization` extraction from WSL using the archived Level-2 event lists, date-valid per-DU modulation-factor files, exact GTI MET limits, and source/background regions:

```bash
ROOT='/mnt/c/Users/oscar/Documents/A&A_BLACK_HOLE_SPECTROPOLARIMETRY'
cd "$ROOT"
bash scripts/phase2_3/run_ixpe_stokes.sh
```

Then summarize the four energy/region combinations per detector using the project Python environment:

```powershell
& .\.venv_phase2_2\Scripts\python.exe scripts\phase2_3\summarize_ixpe_stokes.py
```

The effective exposure is deliberately blank because the event-list LIVETIME/ONTIME/DEADC header values describe the full observation and cannot be allocated reliably to this interval from those headers.

Run archive-GTI/MDP audit and the archived-event stationarity cross-check:

```powershell
& .\.venv_phase2_2\Scripts\python.exe scripts\phase2_3\audit_phase2_2_and_target.py
& .\.venv_phase2_2\Scripts\python.exe scripts\phase2_3\nicer_raw_stationarity.py
```

Current-screened NICER stationarity output is `data/PHASE2_3_NICER_REPROCESSED_STATIONARITY.csv`; its plot is `results/figures/phase2_3/nicer_reprocessed_stationarity.png`. Spectral quicklooks are `results/figures/phase2_3/nicer_scorpeon_spectrum_quicklook.png` and `results/figures/phase2_3/nicer_3c50_spectrum_quicklook.png`.

## Principal outputs

* `results/reports/PHASE2_3_SCIENTIFIC_VALIDATION.md`
* `results/reports/PHASE2_3_GO_NO_GO.md`
* `results/reports/PHASE2_3_NICER_FEK_XSPEC.log`
* `results/reports/PHASE2_3_NICER_FEK_NO_BACKGROUND_XSPEC.log`
* `data/PHASE2_3_IXPE_STOKES_RESULTS.csv`
* `data/PHASE2_3_NICER_SPECTRAL_RESULTS.csv`
* `data/PHASE2_3_FEK_PARAMETER_CONSTRAINTS.csv`
* `data/PHASE2_3_CALIBRATION_AUDIT.csv`
* `models/PHASE2_3_INJECTION_RECOVERY.md`

No response-folded linked-parameter injection/recovery is claimed. It is deferred because the selected interval is strongly variable, the absorption feature is unsupported, SCORPEON data are unavailable, and the matched IXPE effective exposure has not been determined.
