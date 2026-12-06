# Phase 2.3 — Injection/Recovery

## Status: deferred; no recovery claim

No response-folded joint injection/recovery was run. The observed data do not provide the prerequisites for a meaningful test:

1. The matched NICER interval is strongly non-stationary: 2–8 keV rate 1,037–1,290 cps and χ²/dof = 4,958.98/24; hardness constancy p = 7.74 × 10⁻¹³.
2. The bounded Fe-K `gabs` search has no supported feature: Δχ² (absorption minus continuum) = +0.003486, strength collapses to zero, and XSPEC `simftest` reports p = 0.75 from 200 null simulations.
3. SCORPEON fitting is not validated because the XSPEC APEC v3.1.3 model files are missing.
4. The IXPE interval-specific effective exposure is not available from event headers covering the full observation.

An idealized response simulation or a synthetic success without the observed state, GTIs, backgrounds, and calibrated responses would not demonstrate recovery at actual data quality. The existing `simftest` is only a null test for an added NICER absorption component; it is **not** a joint wind-parameter injection/recovery.

## Requirements before a future test

First select a source-state-homogeneous GTI from calibrated NICER light curves and recompute its intersection with the three IXPE DUs. Validate the NICER continuum and background using SCORPEON and 3C50 (including the XSPEC APEC model data) and establish actual interval exposure for IXPE. Only then should a broad continuum polarization perturbation and a plausible unresolved Fe-K absorption signature be forward-folded through the real IXPE and NICER responses.

Use literature- and architecture-motivated parameter ranges set before simulations. Fit injected and real data with the same procedure and nuisance/background treatment. Report bias, interval coverage, uncertainty, degeneracy, and failure rate. IXPE’s energy resolution near 6.7–7.0 keV does not support separate Fe XXV and Fe XXVI polarization channels.

## Decision implication

The absence of injection/recovery is not proof that a common parameter is unrecoverable. It means recovery has not been demonstrated, and—because the Fe-K component is unsupported and this interval is variable—there is currently no basis to claim identifiability or proceed to the physical wind model.
