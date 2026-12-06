#!/usr/bin/env python3
"""Summarize matched-interval IXPE Stokes extractions with scaled background."""

from __future__ import annotations

import csv
import hashlib
import math
from pathlib import Path
from typing import Any

from astropy.io import fits


ROOT = Path(__file__).resolve().parents[2]
OBS_ID = "02250601"
NICER_OBS_ID = "6557010301"
START_UTC = "2023-03-12T19:51:35.000Z"
STOP_UTC = "2023-03-12T20:16:37.000Z"
START_MET = 195421895.0
STOP_MET = 195423397.0
DURATION_S = STOP_MET - START_MET
SOURCE_RADIUS_ARCSEC = 60.0
BACKGROUND_INNER_ARCSEC = 100.0
BACKGROUND_OUTER_ARCSEC = 180.0
BACKGROUND_SCALE = SOURCE_RADIUS_ARCSEC**2 / (
    BACKGROUND_OUTER_ARCSEC**2 - BACKGROUND_INNER_ARCSEC**2
)
GPD_CALDB_INDEX = "20260610"


def read_result(path: Path, detector_index: int | None) -> dict[str, float]:
    with fits.open(path, memmap=False) as hdus:
        if detector_index is None:
            hdu = next(item for item in hdus if item.name.upper() == "COMBINED")
        else:
            if len(hdus) <= detector_index:
                raise ValueError(f"Missing detector HDU {detector_index} in {path}")
            hdu = hdus[detector_index]
            if f"DET{detector_index}" not in hdu.name.upper():
                raise ValueError(
                    f"Unexpected detector extension {hdu.name!r} in {path}"
                )
        if hdu.data is None or len(hdu.data) != 1:
            raise ValueError(f"Expected one result row in {path}[{hdu.name}]")
        row = hdu.data[0]
        return {
            name: float(row[name])
            for name in (
                "Q",
                "U",
                "Q_ERR",
                "U_ERR",
                "N_EVTS",
                "MDP99",
                "P_MAG",
                "THETA",
                "MODFACT",
            )
        }


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def make_result(
    source: dict[str, float],
    background: dict[str, float],
    detector: str,
    band: str,
    pi_selection: str,
    modfact_paths: list[Path],
) -> dict[str, Any]:
    source_counts = int(source["N_EVTS"])
    background_counts = int(background["N_EVTS"])
    background_scaled = BACKGROUND_SCALE * background_counts
    net_counts = source_counts - background_scaled
    if net_counts <= 0:
        raise ValueError(f"Non-positive net counts for {detector} {band}")

    q_net = (
        source_counts * source["Q"]
        - BACKGROUND_SCALE * background_counts * background["Q"]
    ) / net_counts
    u_net = (
        source_counts * source["U"]
        - BACKGROUND_SCALE * background_counts * background["U"]
    ) / net_counts
    sigma_q = math.sqrt(
        (source_counts * source["Q_ERR"]) ** 2
        + (BACKGROUND_SCALE * background_counts * background["Q_ERR"]) ** 2
    ) / net_counts
    sigma_u = math.sqrt(
        (source_counts * source["U_ERR"]) ** 2
        + (BACKGROUND_SCALE * background_counts * background["U_ERR"]) ** 2
    ) / net_counts

    mu_eff = source["MODFACT"]
    mdp99 = (
        4.29
        / (mu_eff * net_counts)
        * math.sqrt(net_counts + background_scaled)
    )
    pd = math.hypot(q_net, u_net)
    pa = (0.5 * math.degrees(math.atan2(u_net, q_net))) % 180.0
    if pd > 0:
        pd_error = math.sqrt(
            (q_net * sigma_q) ** 2 + (u_net * sigma_u) ** 2
        ) / pd
        pa_error = math.degrees(
            0.5
            * math.sqrt((u_net * sigma_q) ** 2 + (q_net * sigma_u) ** 2)
            / (pd**2)
        )
    else:
        pd_error = math.nan
        pa_error = math.nan

    return {
        "ixpe_obsid": OBS_ID,
        "nicer_obsid": NICER_OBS_ID,
        "detector": detector,
        "energy_band": band,
        "start_utc": START_UTC,
        "stop_utc": STOP_UTC,
        "start_met_s": START_MET,
        "stop_met_s": STOP_MET,
        "gti_duration_s": DURATION_S,
        "effective_exposure_s": "",
        "effective_exposure_status": (
            "not available per matched interval; event LIVETIME/ONTIME/DEADC "
            "headers cover the full observation"
        ),
        "pi_selection": pi_selection,
        "source_counts_raw": source_counts,
        "background_counts_raw": background_counts,
        "background_scale": BACKGROUND_SCALE,
        "background_scaled_counts": background_scaled,
        "net_source_counts": net_counts,
        "source_q_fraction": source["Q"],
        "source_u_fraction": source["U"],
        "source_q_err": source["Q_ERR"],
        "source_u_err": source["U_ERR"],
        "background_q_fraction": background["Q"],
        "background_u_fraction": background["U"],
        "background_q_err": background["Q_ERR"],
        "background_u_err": background["U_ERR"],
        "q_net_fraction": q_net,
        "u_net_fraction": u_net,
        "q_net_err": sigma_q,
        "u_net_err": sigma_u,
        "pd_apparent_percent": 100.0 * pd,
        "pd_delta_error_percent": 100.0 * pd_error,
        "pa_apparent_deg": pa,
        "pa_delta_error_deg": pa_error,
        "mu_eff_current_mfact": mu_eff,
        "mdp99_tool_source_only_percent": 100.0 * source["MDP99"],
        "mdp99_background_adjusted_percent": 100.0 * mdp99,
        "mdp99_formula": "4.29/(mu_eff*S_net)*sqrt(S_net+B_scaled)",
        "gpd_caldb_index": GPD_CALDB_INDEX,
        "modfact_files": ";".join(
            str(path.relative_to(ROOT)) for path in modfact_paths
        ),
        "modfact_sha256": ";".join(sha256(path) for path in modfact_paths),
        "weight_scheme": "unweighted; W_MOM not used",
        "systematic_or_covariance": (
            "Q/U covariance and calibration systematics not included; "
            "PD/PA are apparent point estimates, not debiased confidence intervals"
        ),
        "status": (
            "mission ixpepolarization extraction; broad-band polarization is "
            "not a line-resolved Fe XXV/XXVI measurement"
        ),
    }


def chi_square_survival_df4(value: float) -> float:
    return math.exp(-value / 2.0) * (1.0 + value / 2.0)


def main() -> None:
    work = ROOT / "data" / "phase2_3" / "reprocessed" / "IXPE" / OBS_ID
    modfact_dir = ROOT / "data" / "phase2_2" / "raw" / "IXPE-CALDB" / OBS_ID
    rows: list[dict[str, Any]] = []
    for band, suffix, pi_selection in (
        ("2-8 keV", "2_8", "PI=50..199; 0.04 keV nominal channel scale; upper edge excluded"),
        ("6.4-7.2 keV broad Fe-K", "fek", "PI=160..179; 0.04 keV nominal channel scale; upper edge excluded"),
    ):
        for detector_index in (1, 2, 3, None):
            detector = f"DU{detector_index}" if detector_index else "DU_COMBINED"
            source = read_result(
                work / f"ixpe_stokes_unweighted_source_{suffix}_halfopen.fits",
                detector_index,
            )
            background = read_result(
                work / f"ixpe_stokes_unweighted_background_{suffix}_halfopen.fits",
                detector_index,
            )
            if detector_index is None:
                modfact_paths = [
                    modfact_dir / f"ixpe_d{index}_20230101_mfact_01.fits"
                    for index in (1, 2, 3)
                ]
                row = make_result(
                    source, background, detector, band, pi_selection, modfact_paths
                )
                du_rows = [item for item in rows if item["energy_band"] == band]
                q_weights = [
                    1.0 / float(item["q_net_err"]) ** 2 for item in du_rows
                ]
                u_weights = [
                    1.0 / float(item["u_net_err"]) ** 2 for item in du_rows
                ]
                q_mean = sum(
                    weight * float(item["q_net_fraction"])
                    for weight, item in zip(q_weights, du_rows, strict=True)
                ) / sum(q_weights)
                u_mean = sum(
                    weight * float(item["u_net_fraction"])
                    for weight, item in zip(u_weights, du_rows, strict=True)
                ) / sum(u_weights)
                chi2 = sum(
                    (
                        (float(item["q_net_fraction"]) - q_mean) ** 2
                        / float(item["q_net_err"]) ** 2
                    )
                    + (
                        (float(item["u_net_fraction"]) - u_mean) ** 2
                        / float(item["u_net_err"]) ** 2
                    )
                    for item in du_rows
                )
                row["du_consistency_chi2"] = chi2
                row["du_consistency_dof"] = 4
                row["du_consistency_pvalue"] = chi_square_survival_df4(chi2)
                rows.append(row)
            else:
                modfact_paths = [
                    modfact_dir / f"ixpe_d{detector_index}_20230101_mfact_01.fits"
                ]
                row = make_result(
                    source, background, detector, band, pi_selection, modfact_paths
                )
                row["du_consistency_chi2"] = ""
                row["du_consistency_dof"] = ""
                row["du_consistency_pvalue"] = ""
                rows.append(row)

    output = ROOT / "data" / "PHASE2_3_IXPE_STOKES_RESULTS.csv"
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {len(rows)} IXPE Stokes rows to {output}")


if __name__ == "__main__":
    main()
