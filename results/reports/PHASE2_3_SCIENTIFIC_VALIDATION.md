# Phase 2.3 — Targeted Scientific Validation

## Executive result

**Decision: NO-GO for linked IXPE–NICER wind inference from the selected 2023 interval.** Do not begin implementing the physical disk-wind model. This decision describes the evidence available in this pilot; it is not evidence that the source has no wind or no polarization.

The target is IXPE ObsID `02250601` and NICER ObsID `6557010301`, over the exact common interval 2023-03-12 19:51:35–20:16:37 UTC (1,502 s). Current NICER screening and the exact matched event sample confirm strong variability within the interval. The NICER spectrum contains high counting statistics, but a bounded broad absorption search in a simple continuum fit provides no Fe-K absorption evidence: the added `gabs` model worsens χ² by 0.003486, its strength collapses to zero, and 50 of 200 null simulations yield likelihood-ratio statistics below the observed value (XSPEC `simftest` probability that data are consistent with no added component = 0.75). The no-background fit is close to the 3C50-background fit, but this is only a sensitivity diagnostic; SCORPEON fitting could not be validated because XSPEC APEC v3.1.3 model files are absent.

IXPE mission-tool Stokes extraction is available for DU1, DU2, DU3, and their shared-GTI combination. The apparent combined 2–8 keV polarization degree is 5.62% with a delta-method statistical error of 1.68 percentage points and MDP99 of 5.08%. Its approximate Q/U-null p-value is 0.0036, but this is not a calibrated systematics-aware detection claim; Q/U covariance and calibration systematics are not included. In the broad 6.4–7.2 keV band the apparent degree is 23.09% ± 8.02%, while MDP99 is 24.36%: this is not a 99%-confidence polarization detection and is not line-resolved. IXPE cannot separate Fe XXV and Fe XXVI near 6.7–7.0 keV.

The observed data therefore fail the Phase 2.3 GO requirements: a sufficiently stationary common state, statistically supported NICER Fe-K absorption, and realistic recovery of a shared wind parameter have not been established. A response-folded joint injection/recovery was appropriately deferred; simulating a successful signal without a justified fitted feature and stable state would not test identifiability.

## Exact interval and timing

| Quantity | Value |
|---|---|
| IXPE / NICER | `02250601` / `6557010301` |
| Common interval (UTC) | 2023-03-12 19:51:35–20:16:37 |
| Duration | 1,502 s |
| NICER event time system | TT; `MJDREF=56658.0007775925926`, `TIMEZERO=-1` |
| IXPE event time system | TT; `MJDREFI=57754`, `MJDREFF=0.00080074074074`, `TIMEZERO=0` |
| NICER processed GTI | One segment, MET 290116298–290117800 |

Both missions' GTIs were placed on their declared TT references and intersected; the selected interval is the same for NICER and each of the three IXPE detector units. NICER PHA/GTI exposure is 1,502 s. This is not a detector-weighted deadtime-corrected effective exposure. The proper interval-specific IXPE effective exposure is unavailable from the archived event LIVETIME/ONTIME/DEADC values, which describe the full observation; it is left blank rather than inferred from the GTI.

The independent Phase 2.2 archive audit still reproduces disjoint event-file-GTI intersection totals:

| IXPE observation | Pairwise NICER overlap sum | Segments | Duplicate overlap excess |
|---|---:|---:|---:|
| 01250401 (2022) | 12,609.241143 s | 54 | 0 s |
| 02250601 (2023) | 21,359.977574 s | 69 | 0 s |

These are sums of separate intersections, not continuous exposures or counts. The 2022 observations remain a comparison sample; the archive-wide calibrated reduction was not expanded.

## IXPE processing and Stokes diagnostics

The archived Level-2 event file was processed with the mission `ixpepolarization` workflow over the exact shared interval, per DU and combined. The current checked GPD CALDB index is `20260610`; date-valid modulation-factor files were used for each DU. Modulation factor is not detector efficiency. The results are unweighted and use the nominal PI selections documented in the CSV; the reported effective modulation factor is calculated from event modulation values. The same GTI was applied to all three DUs before combination.

| Band | Source-region counts | Raw background-region counts | Scaled background | Net counts | Effective μ | MDP99 | Apparent combined PD |
|---|---:|---:|---:|---:|---:|---:|---:|
| 2–8 keV | 63,621 | 5,060 | 813.21 | 62,807.79 | 0.33918 | 5.0795% | 5.6228 ± 1.6763% |
| 6.4–7.2 keV broad Fe-K | 1,324 | 81 | 13.02 | 1,310.98 | 0.48876 | 24.3619% | 23.0934 ± 8.0170% |

Combined net normalized moments are Q = 0.032482 ± 0.016763 and U = 0.045896 ± 0.016763 in 2–8 keV; in broad Fe-K Q = 0.218778 ± 0.080150 and U = −0.073937 ± 0.080347. Apparent position angles are 27.36° ± 8.54° and 170.66° ± 9.96°, respectively. These are point estimates with statistical delta-method errors; they are not debiased intervals and omit calibration systematic and Q/U covariance terms.

Per-DU consistency statistics are χ²/dof = 2.075/4 (p = 0.722) in 2–8 keV and 2.293/4 (p = 0.682) in broad Fe-K. This is a consistency check, not proof of detector calibration validity. The 2–8 keV apparent PD exceeds MDP99, but the incomplete covariance/systematics treatment precludes treating the approximate Q/U null probability (~0.0036) as the final scientific detection significance. Broad Fe-K apparent PD is below its MDP99; it is not detected at 99% confidence. Neither band resolves Fe XXV/XXVI polarization.

The preliminary Phase 2.2 MDP values independently reproduce: 5.076394% (2–8 keV) and 24.363642% (6.4–7.2 keV). The mission-tool values in this exact interval are 5.079465% and 24.361887%, respectively. The differences are +0.00307 and −0.00176 percentage points. Treat the older estimates as sensitivity estimates, not measured PDs. MDP99 uses

`4.29 / (mu_eff * S_net) * sqrt(S_net + B_scaled)`.

The exact per-DU and combined diagnostics, counts, background, GTI, modulation files/checksums, and caveats are in [`PHASE2_3_IXPE_STOKES_RESULTS.csv`](../../data/PHASE2_3_IXPE_STOKES_RESULTS.csv). The independent MDP audit is [`PHASE2_3_MDP_REPRODUCTION.csv`](../../data/PHASE2_3_MDP_REPRODUCTION.csv).

## NICER current processing and count validation

The complete public NICER observation package and current XTI CALDB were used for isolated current reprocessing. `nicerl2` ran with HEASoft 6.36, NICERDAS `nicerl2 1.41`, and XTI CALDB `xti20240206`. Processed event provenance reports `SOFTVER=Hea_26Sep2025_V6.36_NICER_2025-09-05_V015`. Level-3 spectral products were generated with `nicerl3-spect 1.14`, `nicerrmf 1.7`, and `nibackgen3C50 1.4`; XSPEC is 12.15.1.

The exact matched current-screened NICER event list contains 1,860,890 events. Its validated PHA has the same total and reproduces the matched event PI counts:

| Band | Observed counts | Rate | 3C50 expected background counts | Background fraction of observed |
|---|---:|---:|---:|---:|
| 2–8 keV | 1,758,766 | 1,170.949 cps | 879.57 | 0.050% |
| 2–6 keV | 1,572,677 | 1,047.055 cps | 652.60 | 0.042% |
| 6–8 keV | 186,089 | 123.894 cps | 226.97 | 0.122% |
| Fe-K 6.4–7.2 keV | 82,407 | 54.865 cps | 91.70 | 0.111% |
| 2–10 keV | 1,797,906 | 1,197.008 cps | 1,082.93 | 0.060% |

Counts are event/PHA counts, not deadtime-corrected counts. The PHA exposure is the 1,502-s GTI; interval effective live exposure was not asserted because detector-weighted deadtime could not be validated. The 3C50 background PHA is a rate estimate with `POISSERR=False`, so the fit used χ², not a Poisson C-statistic. Background contributions are numerically small, but that alone does not validate background-model systematics. See [`PHASE2_3_NICER_SPECTRAL_RESULTS.csv`](../../data/PHASE2_3_NICER_SPECTRAL_RESULTS.csv) and the hashed product manifest [`PHASE2_3_NICER_REPROCESSED_PRODUCT_MANIFEST.csv`](../../data/PHASE2_3_NICER_REPROCESSED_PRODUCT_MANIFEST.csv).

SCORPEON source products were created, but the model fit is **not accepted**: XSPEC reports missing APEC v3.1.3 data. Do not treat SCORPEON as an independently fitted background or claim a validated SCORPEON-vs-3C50 sensitivity comparison. The no-background fit is only a diagnostic comparison.

## Fe-K model test

The 3C50 source spectrum, background rate PHA, RMF, and ARF were fit in XSPEC from 2–10 keV with the diagnostic continuum `tbabs*(diskbb+powerlaw)`. A bounded broad `gabs` absorption search was then tested over line energy 6.4–7.2 keV and width 0.05–0.5 keV. The background file is a non-Poisson rate estimate and χ² was used.

| Fit | χ² | dof | Interpretation |
|---|---:|---:|---|
| Continuum-only reference | 636.9555464 | 794 | Diagnostic fit; not a claim that continuum systematics are fully modeled |
| Continuum plus bounded `gabs` | 636.9590328 | 791 | Δχ² (absorption minus continuum) = +0.003486; no improvement |
| No-background comparison | 637.36 | 791 | Diagnostic only; close to the fit with the 3C50 estimate |

The added component collapses to effectively zero strength (~1.2 × 10⁻⁸ keV); energy approaches the upper search boundary (~7.197 keV) and width is pegged at the 0.05-keV lower boundary. XSPEC covariance/errors for energy and width are enormous and invalid at this zero-strength boundary. Therefore no equivalent width, line-energy/width interval, column-density constraint, or ionization constraint is justified. The numerical fit minimum is not evidence for a physical absorption feature.

XSPEC `simftest` ran 200 null simulations over the same bounded component search. Fifty simulated likelihood ratios were below the observed one; XSPEC reports probability 0.75 that the data are consistent with no extra component (Monte Carlo uncertainty is about 0.03). The observed improvement is negative, so there is no evidence for added absorption. The test is not an F-test. Full fit output is in [`PHASE2_3_NICER_FEK_XSPEC.log`](PHASE2_3_NICER_FEK_XSPEC.log), with the no-background diagnostic in [`PHASE2_3_NICER_FEK_NO_BACKGROUND_XSPEC.log`](PHASE2_3_NICER_FEK_NO_BACKGROUND_XSPEC.log). The null simulation sample is [`PHASE2_3_FEK_LRT_SIMULATIONS.txt`](../../data/phase2_3/PHASE2_3_FEK_LRT_SIMULATIONS.txt), and the machine-readable limits are [`PHASE2_3_FEK_PARAMETER_CONSTRAINTS.csv`](../../data/PHASE2_3_FEK_PARAMETER_CONSTRAINTS.csv).

## Source stationarity

The 25 equal NICER bins are 60.08 s each, calculated from the current `nicerl2`-screened event list inside the exact GTI. The 2–8 keV observed rate ranges from 1,037.23 to 1,289.55 cps (mean 1,170.95 cps; max–min range / mean = 21.55%). The constant-rate test is χ² = 4,958.98 for 24 dof (p underflows numerically to 0). Hardness 6–8 / 2–6 keV spans 0.112595–0.123283, with χ² = 109.21/24 and p = 7.74 × 10⁻¹³. These are observed rates, not background-subtracted, but the variability is much larger than the estimated 3C50 background contribution.

The full 25-minute interval is not stationary. No shorter state-homogeneous overlap was selected and validated in this run. Any further comparison must identify stable subintervals using calibrated, time-resolved NICER data and recompute the IXPE/NICER intersections; shorter duration will further weaken the broad Fe-K polarimetric sensitivity.

## Injection/recovery

No response-folded joint injection/recovery was performed. There is no statistically supported Fe-K feature, no validated SCORPEON fit, and no stable matched source state. The interval-specific IXPE live exposure also remains unavailable. Proceeding with a synthetic linked-parameter recovery here would require unjustified assumptions and would not establish identifiability at actual data quality. See [`PHASE2_3_INJECTION_RECOVERY.md`](../../models/PHASE2_3_INJECTION_RECOVERY.md).

## Reproducibility

See [`phase2_3 README`](../../scripts/phase2_3/README.md) for exact commands, software/CALDB versions, reduction notes, provenance products, and checksums. The analysis does not implement the physical wind model and does not use 2026 proprietary data.
