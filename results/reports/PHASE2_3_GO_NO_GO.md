# Phase 2.3 — GO / NO-GO

## Decision: NO-GO

Do **not** begin a linked IXPE–NICER physical disk-wind model from the selected 2023 interval. The Phase 2.3 GO criteria are not met:

| Requirement | Result | Pass? |
|---|---|---|
| Reliable, calibrated IXPE continuum Stokes constraints | Mission-tool per-DU and combined Stokes extraction exists. Combined 2–8 keV apparent PD is 5.62% ± 1.68% with MDP99 5.08%, but the reported errors omit Q/U covariance and calibration systematics; the apparent result is not yet a robust systematics-aware detection. | No |
| Statistically credible NICER Fe-K absorption | Bounded `gabs` worsens χ² by 0.003486; strength collapses to zero. XSPEC `simftest` gives p = 0.75 from 200 null simulations. Energy and width are unidentifiable. | No |
| Sufficiently stationary matched source state | Current-screened 2–8 keV rate varies 1,037–1,290 cps over 25 minutes; χ²/dof = 4,958.98/24. Hardness constancy p = 7.74 × 10⁻¹³. | No |
| Recovery of a common physical parameter | Not tested: no supported Fe-K feature, no stable source state, SCORPEON model data unavailable, and exact IXPE matched-interval effective exposure not established. | No |

The broad Fe-K IXPE value is a band-integrated sensitivity diagnostic, not line-resolved polarization: apparent PD 23.09% ± 8.02%, MDP99 24.36%. IXPE cannot resolve individual Fe XXV/XXVI lines. The 5.08% broadband MDP is a threshold, not a measured PD.

The continuum-plus-absorption test uses current matched NICER products and a 3C50 background rate estimate. A no-background diagnostic is numerically similar, but it does not replace a validated SCORPEON-vs-3C50 analysis. The SCORPEON fit is unavailable because XSPEC APEC v3.1.3 files are missing. No equivalent-width, column-density, or ionization constraint is justified.

## Most important next research action

Select and validate a shorter stable common GTI using calibrated, time-resolved NICER light curves, then rerun the interval-specific IXPE Stokes and NICER spectral analysis with complete background-model validation. If no stable interval supports a Fe-K feature and robust IXPE Stokes information, close the historical linked-wind inference as unsupported; do not rescue it with synthetic injections or a more complex physical model.

The 2022 observations remain an independent comparison sample and do not remedy the deficiencies of the selected 2023 interval. No 2026 proprietary data were used.
