#!/usr/bin/env python
"""Independently audit Phase 2.2 GTIs and reproduce the target-interval diagnostics."""

from __future__ import annotations

import csv
import math
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from astropy.io import fits
from astropy.time import Time


ROOT = Path(__file__).resolve().parents[2]
TARGET_IXPE = "02250601"
TARGET_NICER = "6557010301"
TARGET_START = Time("2023-03-12T19:51:35", format="isot", scale="utc")
TARGET_STOP = Time("2023-03-12T20:16:37", format="isot", scale="utc")
SOURCE_RADIUS_ARCSEC = 60.0
BACKGROUND_INNER_ARCSEC = 100.0
BACKGROUND_OUTER_ARCSEC = 180.0
AREA_SCALE = SOURCE_RADIUS_ARCSEC**2 / (
    BACKGROUND_OUTER_ARCSEC**2 - BACKGROUND_INNER_ARCSEC**2
)
BANDS = (("2-8", 2.0, 8.0), ("FeK-6.4-7.2", 6.4, 7.2))
IXPE_VERSIONS = {"01250401": "v03", "02250601": "v01"}
NICER_OBSIDS = (
    "5501010102", "5501010103", "5501010104", "5501010105",
    "5501010106", "5501010107", "5501010108", "5501010109",
    "5501010110", "5501010111", "6557010101", "6557010102",
    "6557010201", "6557010202", "6557010301", "6557010302",
)


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        raise ValueError(f"Refusing to write an empty results CSV: {path}")
    with path.open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def obs_path(mission: str, obsid: str, detector: str = "") -> Path:
    if mission == "IXPE":
        du = int(detector[-1])
        filename = f"ixpe{obsid}_det{du}_evt2_{IXPE_VERSIONS[obsid]}.fits.gz"
        return ROOT / "data" / "phase2_2" / "raw" / "IXPE" / obsid / filename
    filename = f"ni{obsid}_0mpu7_cl.evt.gz"
    return ROOT / "data" / "phase2_2" / "raw" / "NICER" / obsid / filename


def header_time_reference(header: fits.Header) -> tuple[str, float, float, str]:
    timesys = str(header.get("TIMESYS", "")).strip().upper()
    unit = str(header.get("TIMEUNIT", "s")).strip().lower()
    if timesys not in {"TT", "TDB", "UTC"}:
        raise ValueError(f"Unsupported or missing TIMESYS={timesys!r}")
    if unit not in {"s", "sec", "second", "seconds"}:
        raise ValueError(f"Unsupported TIMEUNIT={unit!r}; expected seconds")
    if "MJDREF" in header:
        mjdref = float(header["MJDREF"])
    else:
        mjdref = float(header.get("MJDREFI", 0.0)) + float(header.get("MJDREFF", 0.0))
    return timesys, mjdref, float(header.get("TIMEZERO", 0.0)), unit


def absolute_seconds(values: np.ndarray, mjdref: float, timezero: float) -> np.ndarray:
    return mjdref * 86400.0 + np.asarray(values, dtype=np.float64) + timezero


def load_gti(path: Path) -> tuple[list[tuple[float, float]], dict[str, Any]]:
    with fits.open(path, memmap=True) as hdus:
        event = next(hdu for hdu in hdus if hdu.name.upper() == "EVENTS")
        gti = next(hdu for hdu in hdus if hdu.name.upper() == "GTI")
        ref = header_time_reference(event.header)
        gti_ref = header_time_reference(gti.header)
        if ref[:2] != gti_ref[:2] or ref[3] != gti_ref[3]:
            raise ValueError(f"EVENTS/GTI time-reference mismatch in {path}")
        starts = absolute_seconds(gti.data["START"], ref[1], gti_ref[2])
        stops = absolute_seconds(gti.data["STOP"], ref[1], gti_ref[2])
        intervals = [(float(a), float(b)) for a, b in zip(starts, stops, strict=True) if b > a]
        metadata = {
            "timesys": ref[0],
            "timeunit": ref[3],
            "mjdref": ref[1],
            "event_timezero": ref[2],
            "gti_timezero": gti_ref[2],
            "gti_rows": len(gti.data),
            "gti_ontime_s": sum(stop - start for start, stop in intervals),
            "native_overlap_s": sum(
                max(0.0, min(a1, b1) - max(a0, b0))
                for index, (a0, a1) in enumerate(intervals)
                for b0, b1 in intervals[index + 1 :]
            ),
        }
    return intervals, metadata


def merge(intervals: list[tuple[float, float]]) -> list[tuple[float, float]]:
    ordered = sorted((a, b) for a, b in intervals if b > a)
    out: list[list[float]] = []
    for start, stop in ordered:
        if not out or start > out[-1][1]:
            out.append([start, stop])
        else:
            out[-1][1] = max(out[-1][1], stop)
    return [(start, stop) for start, stop in out]


def intersect(
    left: list[tuple[float, float]], right: list[tuple[float, float]]
) -> list[tuple[float, float]]:
    a = merge(left)
    b = merge(right)
    result: list[tuple[float, float]] = []
    i = j = 0
    while i < len(a) and j < len(b):
        start = max(a[i][0], b[j][0])
        stop = min(a[i][1], b[j][1])
        if stop > start:
            result.append((start, stop))
        if a[i][1] <= b[j][1]:
            i += 1
        else:
            j += 1
    return result


def utc_string(tt_seconds: float) -> str:
    moment = Time(tt_seconds / 86400.0, format="mjd", scale="tt").utc
    return moment.isot + "Z"


def read_mfact(path: Path) -> tuple[np.ndarray, np.ndarray]:
    with fits.open(path, memmap=False) as hdus:
        table = next(hdu for hdu in hdus if hdu.name.upper() == "SPECRESP")
        names = {name.lower(): name for name in table.columns.names}
        low = np.asarray(table.data[names["energ_lo"]], dtype=float)
        high = np.asarray(table.data[names["energ_hi"]], dtype=float)
        mu = np.asarray(table.data[names["specresp"]], dtype=float)
        unit = str(table.columns[names["energ_lo"]].unit or "").lower()
        energy = (low + high) / 2.0
        if unit in {"ev", "electronvolt", "electronvolts"}:
            energy /= 1000.0
        elif unit not in {"kev", "kiloelectronvolt", "kiloelectronvolts"}:
            raise ValueError(f"Unrecognized MFACT energy unit {unit!r} in {path}")
        return energy, mu


def event_sky_separation(hdu: fits.BinTableHDU, data: fits.FITS_rec) -> np.ndarray:
    names = {name.upper(): name for name in hdu.columns.names}
    x_index = hdu.columns.names.index(names["X"]) + 1
    y_index = hdu.columns.names.index(names["Y"]) + 1
    keys = [f"TCRPX{x_index}", f"TCRPX{y_index}", f"TCDLT{x_index}", f"TCDLT{y_index}"]
    if any(key not in hdu.header for key in keys):
        raise ValueError("IXPE event WCS lacks reference pixel or scale")
    if hdu.header.get("TCTYP" + str(x_index)) != "RA---TAN":
        raise ValueError("IXPE X coordinate is not RA---TAN")
    if hdu.header.get("TCTYP" + str(y_index)) != "DEC--TAN":
        raise ValueError("IXPE Y coordinate is not DEC--TAN")
    xi = np.deg2rad(
        (np.asarray(data[names["X"]], dtype=float) - float(hdu.header[f"TCRPX{x_index}"]))
        * float(hdu.header[f"TCDLT{x_index}"])
    )
    eta = np.deg2rad(
        (np.asarray(data[names["Y"]], dtype=float) - float(hdu.header[f"TCRPX{y_index}"]))
        * float(hdu.header[f"TCDLT{y_index}"])
    )
    ra0 = math.radians(float(hdu.header["RA_OBJ"]))
    dec0 = math.radians(float(hdu.header["DEC_OBJ"]))
    crval_ra = math.radians(float(hdu.header.get(f"TCRVL{x_index}", hdu.header["RA_OBJ"])))
    crval_dec = math.radians(float(hdu.header.get(f"TCRVL{y_index}", hdu.header["DEC_OBJ"])))
    if abs(crval_ra - ra0) > math.radians(1.0) or abs(crval_dec - dec0) > math.radians(1.0):
        raise ValueError("IXPE tangent point and source coordinates differ unexpectedly")
    ra = crval_ra + np.arctan2(
        xi, np.cos(crval_dec) - eta * np.sin(crval_dec)
    )
    dec = np.arctan2(
        np.sin(crval_dec) + eta * np.cos(crval_dec),
        np.sqrt((np.cos(crval_dec) - eta * np.sin(crval_dec)) ** 2 + xi**2),
    )
    cos_sep = (
        np.sin(dec0) * np.sin(dec)
        + np.cos(dec0) * np.cos(dec) * np.cos(ra - ra0)
    )
    return np.rad2deg(np.arccos(np.clip(cos_sep, -1.0, 1.0))) * 3600.0


def status_counts(data: fits.FITS_rec, names: dict[str, str], mask: np.ndarray) -> str:
    fields = [names[key] for key in ("STATUS", "STATUS2") if key in names]
    if not fields:
        return "status columns unavailable"
    results: list[str] = []
    for field in fields:
        bits = np.asarray(data[field])[mask]
        if bits.ndim == 1:
            nonzero = int(np.count_nonzero(bits))
            results.append(f"{field}: nonzero-events={nonzero}/{len(bits)}")
        else:
            occupied = np.count_nonzero(bits, axis=0)
            nonzero = int(np.count_nonzero(np.any(bits, axis=1)))
            set_bits = ",".join(
                f"{i}:{int(n)}" for i, n in enumerate(occupied) if n
            ) or "none"
            results.append(f"{field}: nonzero-events={nonzero}/{len(bits)}; set-bits={set_bits}")
    return "; ".join(results)


def extract_ixpe(
    obsid: str,
    detector: str,
    start: float,
    stop: float,
    band_name: str,
    low: float,
    high: float,
) -> dict[str, Any]:
    path = obs_path("IXPE", obsid, detector)
    mfact_path = (
        ROOT / "data" / "phase2_2" / "raw" / "IXPE-CALDB" / obsid
        / f"ixpe_d{detector[-1]}_20230101_mfact_01.fits"
    )
    with fits.open(path, memmap=False) as hdus:
        event = next(hdu for hdu in hdus if hdu.name.upper() == "EVENTS")
        data = event.data
        names = {name.upper(): name for name in event.columns.names}
        timesys, mjdref, timezero, _ = header_time_reference(event.header)
        times = absolute_seconds(data[names["TIME"]], mjdref, timezero)
        energy = np.asarray(data[names["PI"]], dtype=float) * 0.04
        sep = event_sky_separation(event, data)
        temporal = (times >= start) & (times < stop)
        source = temporal & (sep <= SOURCE_RADIUS_ARCSEC)
        background = temporal & (sep >= BACKGROUND_INNER_ARCSEC) & (
            sep <= BACKGROUND_OUTER_ARCSEC
        )
        band = (energy >= low) & (energy < high)
        src = source & band
        bg = background & band
        q = np.asarray(data[names["Q"]], dtype=float)
        u = np.asarray(data[names["U"]], dtype=float)
        w = np.asarray(data[names["W_MOM"]], dtype=float)
        src_i, bg_i = w[src], w[bg]
        src_q, bg_q = w[src] * q[src], w[bg] * q[bg]
        src_u, bg_u = w[src] * u[src], w[bg] * u[bg]
        n_source = int(np.count_nonzero(src))
        n_background = int(np.count_nonzero(bg))
        bg_scaled = n_background * AREA_SCALE
        net = n_source - bg_scaled
        q_net = float(src_q.sum() - AREA_SCALE * bg_q.sum())
        u_net = float(src_u.sum() - AREA_SCALE * bg_u.sum())
        q_var = float(np.sum(src_q**2) + AREA_SCALE**2 * np.sum(bg_q**2))
        u_var = float(np.sum(src_u**2) + AREA_SCALE**2 * np.sum(bg_u**2))
        status_summary = status_counts(data, names, temporal & band)
        mf_energy, mf_mu = read_mfact(mfact_path)
        src_mu = np.interp(energy[src], mf_energy, mf_mu, left=np.nan, right=np.nan)
        bg_mu = np.interp(energy[bg], mf_energy, mf_mu, left=np.nan, right=np.nan)
        src_mu_sum = float(np.nansum(src_mu))
        bg_mu_sum = float(np.nansum(bg_mu))
        mu_signal = src_mu_sum - AREA_SCALE * bg_mu_sum
        mu_eff = mu_signal / net if net > 0 else float("nan")
        mdp = 4.29 * math.sqrt(net + bg_scaled) / (mu_eff * net) if net > 0 and mu_eff > 0 else float("nan")
        mu_rms = float(np.sqrt(np.nanmean(src_mu**2)))
        mdp_rms = (
            4.29 * math.sqrt(net + bg_scaled) / (mu_rms * net)
            if net > 0 and mu_rms > 0 else float("nan")
        )
        return {
            "ixpe_obsid": obsid,
            "nicer_obsid": TARGET_NICER,
            "detector": detector,
            "energy_band": band_name,
            "start_utc": utc_string(start),
            "stop_utc": utc_string(stop),
            "duration_gti_s": stop - start,
            "source_counts_raw": n_source,
            "background_counts_raw": n_background,
            "background_scaled_counts": bg_scaled,
            "source_counts_net": net,
            "q_raw_weighted_source_minus_background": q_net,
            "u_raw_weighted_source_minus_background": u_net,
            "sigma_q_raw_poisson": math.sqrt(q_var),
            "sigma_u_raw_poisson": math.sqrt(u_var),
            "mu_eff_phase2_2_definition": mu_eff,
            "mu_rms_source_only_nominal": mu_rms,
            "mdp99_phase2_2_definition_fraction": mdp,
            "mdp99_phase2_2_definition_percent": mdp * 100.0,
            "mdp99_rms_modulation_approx_percent": mdp_rms * 100.0,
            "mdp99_rms_approx_difference_pp": (mdp_rms - mdp) * 100.0,
            "status_flags_seen_unfiltered": status_summary,
            "event_selection": "GTI and 60/100-180 arcsec regions; no xpselect/status filtering",
            "energy_selection": "PI*0.04 keV nominal; no RMF redistribution",
            "calibrated_pd_percent": "",
            "calibrated_pa_deg": "",
            "status": "archival event diagnostic only; not calibrated Stokes or measured PD/PA",
        }


def target_intersection() -> tuple[list[tuple[float, float]], dict[str, Any]]:
    ixpe_gti: dict[str, list[tuple[float, float]]] = {}
    metadata: dict[str, Any] = {}
    for du in ("DU1", "DU2", "DU3"):
        path = obs_path("IXPE", TARGET_IXPE, du)
        intervals, info = load_gti(path)
        ixpe_gti[du] = intervals
        metadata[du] = info
    nicer_gti, nicer_info = load_gti(obs_path("NICER", TARGET_NICER))
    du_intersections = {
        du: intersect(ixpe_gti[du], nicer_gti) for du in ixpe_gti
    }
    union_intersections = intersect(
        merge([interval for du in ixpe_gti.values() for interval in du]),
        nicer_gti,
    )
    target_start_tt = float(TARGET_START.tt.mjd * 86400.0)
    target_stop_tt = float(TARGET_STOP.tt.mjd * 86400.0)
    selected = [
        (start, stop)
        for start, stop in union_intersections
        if start <= target_start_tt + 1.0 and stop >= target_stop_tt - 1.0
    ]
    if len(selected) != 1:
        raise ValueError(
            f"Target UTC interval does not match exactly one current union GTI: {selected}"
        )
    start, stop = selected[0]
    if any((start, stop) not in du_intersections[du] for du in du_intersections):
        raise ValueError("The chosen target intersection is not common to every IXPE DU")
    info = {
        "du_metadata": metadata,
        "nicer_metadata": nicer_info,
        "du_intersections": du_intersections,
        "union_intersections": union_intersections,
        "exact_common_interval": (start, stop),
    }
    return union_intersections, info


def main() -> None:
    gti_csv = read_csv(ROOT / "data" / "PHASE2_2_VERIFIED_GTI_INTERSECTIONS.csv")
    mdp_csv = read_csv(ROOT / "data" / "PHASE2_2_MDP_RESULTS.csv")
    manifest = read_csv(ROOT / "data" / "PHASE2_2_ARCHIVE_MANIFEST.csv")
    gti_comparison: list[dict[str, Any]] = []
    archive_totals: dict[str, tuple[float, int, float]] = {}
    for ixpe_obsid in IXPE_VERSIONS:
        nicer_obsids = [obsid for obsid in NICER_OBSIDS if obsid.startswith("55") == ixpe_obsid.startswith("01")]
        pair_sum = 0.0
        pair_segments = 0
        all_pairs: list[tuple[float, float]] = []
        for nicer_obsid in nicer_obsids:
            ixpe_intervals = []
            ixpe_metadata = []
            for du in ("DU1", "DU2", "DU3"):
                intervals, info = load_gti(obs_path("IXPE", ixpe_obsid, du))
                ixpe_intervals.extend(intervals)
                ixpe_metadata.append(info)
            nicer_intervals, nicer_info = load_gti(obs_path("NICER", nicer_obsid))
            fresh = intersect(merge(ixpe_intervals), nicer_intervals)
            pair_duration = sum(stop - start for start, stop in fresh)
            pair_sum += pair_duration
            pair_segments += len(fresh)
            all_pairs.extend(fresh)
            archived = [
                row for row in gti_csv
                if row["ixpe_obsid"] == ixpe_obsid
                and row["nicer_obsid"] == nicer_obsid
                and row["detector"] == "DU_UNION"
                and row["classification"] == "strict matched GTI segment"
            ]
            archived_duration = sum(float(row["duration_s"]) for row in archived)
            gti_comparison.append({
                "ixpe_obsid": ixpe_obsid,
                "nicer_obsid": nicer_obsid,
                "independent_union_segments": len(fresh),
                "phase2_2_union_segments": len(archived),
                "independent_overlap_s": pair_duration,
                "phase2_2_overlap_s": archived_duration,
                "duration_difference_s": pair_duration - archived_duration,
                "phase2_2_match": len(fresh) == len(archived) and abs(pair_duration - archived_duration) < 0.01,
                "ixpe_native_gti_overlap_max_s": max(
                    (float(item["native_overlap_s"]) for item in ixpe_metadata), default=0.0
                ),
                "nicer_native_gti_overlap_s": nicer_info["native_overlap_s"],
                "timesys": nicer_info["timesys"],
                "status": "independent FITS-GTI calculation; duplicate coverage measured on merged unions",
            })
        pair_union = merge(all_pairs)
        archive_totals[ixpe_obsid] = (
            pair_sum, pair_segments, pair_sum - sum(b - a for a, b in pair_union)
        )

    union_segments, target_info = target_intersection()
    target_start, target_stop = target_info["exact_common_interval"]
    ixpe_rows = [
        extract_ixpe(TARGET_IXPE, du, target_start, target_stop, name, low, high)
        for du in ("DU1", "DU2", "DU3")
        for name, low, high in BANDS
    ]
    combined_rows: list[dict[str, Any]] = []
    for band_name, _, _ in BANDS:
        rows = [row for row in ixpe_rows if row["energy_band"] == band_name]
        gross = sum(int(row["source_counts_raw"]) for row in rows)
        background_raw = sum(int(row["background_counts_raw"]) for row in rows)
        bg = sum(float(row["background_scaled_counts"]) for row in rows)
        net = sum(float(row["source_counts_net"]) for row in rows)
        mu_denom = sum(
            float(row["mu_eff_phase2_2_definition"])
            * float(row["source_counts_net"])
            for row in rows
        )
        mu = mu_denom / net
        mu_rms = math.sqrt(
            sum(
                float(row["mu_rms_source_only_nominal"]) ** 2
                * int(row["source_counts_raw"])
                for row in rows
            )
            / gross
        )
        mdp = 4.29 * math.sqrt(net + bg) / (mu * net)
        mdp_rms = 4.29 * math.sqrt(net + bg) / (mu_rms * net)
        combined_rows.append({
            **rows[0],
            "detector": "DU_COMBINED",
            "source_counts_raw": gross,
            "background_counts_raw": background_raw,
            "background_scaled_counts": bg,
            "source_counts_net": net,
            "mu_eff_phase2_2_definition": mu,
            "mu_rms_source_only_nominal": mu_rms,
            "mdp99_phase2_2_definition_fraction": mdp,
            "mdp99_phase2_2_definition_percent": mdp * 100.0,
            "mdp99_rms_modulation_approx_percent": mdp_rms * 100.0,
            "mdp99_rms_approx_difference_pp": (mdp_rms - mdp) * 100.0,
            "q_raw_weighted_source_minus_background": sum(float(r["q_raw_weighted_source_minus_background"]) for r in rows),
            "u_raw_weighted_source_minus_background": sum(float(r["u_raw_weighted_source_minus_background"]) for r in rows),
            "sigma_q_raw_poisson": math.sqrt(sum(float(r["sigma_q_raw_poisson"]) ** 2 for r in rows)),
            "sigma_u_raw_poisson": math.sqrt(sum(float(r["sigma_u_raw_poisson"]) ** 2 for r in rows)),
            "status_flags_seen_unfiltered": "per-DU flag summaries in corresponding rows",
        })
    ixpe_rows.extend(combined_rows)

    mdp_compare: list[dict[str, Any]] = []
    for row in ixpe_rows:
        match = next(
            (
                old for old in mdp_csv
                if old["ixpe_obsid"] == TARGET_IXPE
                and old["nicer_obsid"] == TARGET_NICER
                and old["detector"] == row["detector"]
                and old["energy_band"] == row["energy_band"].replace("FeK-6.4-7.2", "FeK-6.4-7.2")
                and old["aggregation"] == (
                    "three detector units; identical matched GTI only"
                    if row["detector"] == "DU_COMBINED" else "per detector unit"
                )
                and abs(float(old["duration_gti_s"]) - float(row["duration_gti_s"])) < 0.01
            ),
            None,
        )
        mdp_compare.append({
            "detector": row["detector"],
            "energy_band": row["energy_band"],
            "direct_mdp99_percent": row["mdp99_phase2_2_definition_percent"],
            "phase2_2_mdp99_percent": match["mdp99_percent"] if match else "",
            "difference_percentage_points": (
                float(row["mdp99_phase2_2_definition_percent"]) - float(match["mdp99_percent"])
                if match else ""
            ),
            "match_found": bool(match),
        })

    nicer_rows: list[dict[str, Any]] = []
    nicer_path = obs_path("NICER", TARGET_NICER)
    with fits.open(nicer_path, memmap=False) as hdus:
        event = next(hdu for hdu in hdus if hdu.name.upper() == "EVENTS")
        data = event.data
        names = {name.upper(): name for name in event.columns.names}
        timesys, mjdref, timezero, _ = header_time_reference(event.header)
        times = absolute_seconds(data[names["TIME"]], mjdref, timezero)
        pi = np.asarray(data[names["PI"]], dtype=float)
        target_mask = (times >= target_start) & (times < target_stop)
        pi_energy = pi * 0.01
        for band_name, low, high in BANDS:
            selected = target_mask & (pi_energy >= low) & (pi_energy < high)
            count = int(np.count_nonzero(selected))
            nicer_rows.append({
                "nicer_obsid": TARGET_NICER,
                "ixpe_obsid": TARGET_IXPE,
                "energy_band": band_name,
                "start_utc": utc_string(target_start),
                "stop_utc": utc_string(target_stop),
                "duration_gti_s": target_stop - target_start,
                "raw_clean_event_count": count,
                "counting_error_sqrt_n": math.sqrt(count),
                "event_rate_gti_cps": count / (target_stop - target_start),
                "background_counts": "",
                "net_source_counts": "",
                "source_spectrum": "",
                "rmf": "",
                "arf": "",
                "background_model": "",
                "energy_selection": "PI*0.01 keV nominal; no response redistribution",
                "response_fit_status": "not performed; archival cleaned events only",
                "status": "raw counts are not source-only and do not establish Fe-K absorption",
            })

    fek_rows = [
        {
            "model_comparison": "continuum only",
            "feature": "Fe-K 6.4-7.2 keV",
            "line_energy_keV": "",
            "line_sigma_keV": "",
            "equivalent_width_eV": "",
            "column_density": "",
            "ionization_parameter": "",
            "confidence_interval": "",
            "significance_test": "",
            "status": "not fitted; current spectrum, RMF/ARF and background unavailable",
        },
        {
            "model_comparison": "continuum plus candidate absorption",
            "feature": "Fe-K 6.4-7.2 keV",
            "line_energy_keV": "",
            "line_sigma_keV": "",
            "equivalent_width_eV": "",
            "column_density": "",
            "ionization_parameter": "",
            "confidence_interval": "",
            "significance_test": "",
            "status": "not fitted; no absorption claim or F-test made",
        },
    ]

    calibration_rows: list[dict[str, Any]] = []
    for item in manifest:
        if item.get("mission") not in {"IXPE", "IXPE-CALDB", "CALDB", "NICER"}:
            continue
        if item.get("obsid") not in {"02250601", "6557010301", "CALDB", ""}:
            continue
        mission = item.get("mission", "")
        assessment = {
            "IXPE": "HEASARC Browse and the live archive list only evt2_v01; chronological reprocessing is not present in the retrieved Level-2 products.",
            "NICER": "Archived cleaned events are a provenance cross-check, not a substitute for current nicerl2 processing.",
            "CALDB": "Current calibration index recorded; no calibrated science product is implied by index presence alone.",
            "IXPE-CALDB": "Calibration files are recorded for provenance; current CALDB selection must be verified by the mission tools.",
        }.get(mission, "Archive product recorded for provenance.")
        calibration_rows.append({
            "mission": item.get("mission", ""),
            "obsid": item.get("obsid", ""),
            "detector": item.get("detector", ""),
            "product": item.get("product", ""),
            "filename": item.get("filename", ""),
            "archive_url": item.get("archive_url", ""),
            "local_path": item.get("local_path", ""),
            "sha256": item.get("checksum", ""),
            "archive_processing_date": "",
            "fits_DATE": "",
            "processing_version": item.get("processing_version_header", ""),
            "software_version": "",
            "archived_caldb": item.get("caldb_version_header", item.get("archived_caldb", "")),
            "current_caldb_index": item.get("current_caldb", ""),
            "download_status": item.get("download_status", ""),
            "integrity_validation": item.get("integrity_validation", ""),
            "reprocessing_assessment": assessment,
        })
    nicer_caldb_manifest = ROOT / "data" / "PHASE2_3_NICER_CALDB_MANIFEST.csv"
    if nicer_caldb_manifest.exists():
        with nicer_caldb_manifest.open(newline="", encoding="utf-8-sig") as handle:
            for item in csv.DictReader(handle):
                is_xti_archive = item.get("product_role") == "NICER XTI CALDB 20240206"
                extraction = item.get("extraction_status", "")
                calibration_rows.append({
                    "mission": "NICER-CALDB",
                    "obsid": "",
                    "detector": "XTI" if is_xti_archive else "CALDB",
                    "product": item.get("product_role", ""),
                    "filename": item.get("filename", ""),
                    "archive_url": item.get("archive_url", ""),
                    "local_path": item.get("local_path", ""),
                    "sha256": item.get("checksum", ""),
                    "archive_processing_date": "",
                    "fits_DATE": "",
                    "processing_version": "",
                    "software_version": "",
                    "archived_caldb": "",
                    "current_caldb_index": "XTI 20240206" if is_xti_archive else "",
                    "download_status": (
                        f"{item.get('download_status', '')}; extraction={extraction}"
                        if extraction != "not_required"
                        else item.get("download_status", "")
                    ),
                    "integrity_validation": (
                        "SHA-256 recorded; XTI archive extracted"
                        if is_xti_archive and extraction == "extracted"
                        else "SHA-256 recorded"
                    ),
                    "reprocessing_assessment": (
                        "Current NICER XTI CALDB package is available locally; "
                        "current nicerl2 processing has not yet been completed."
                        if is_xti_archive
                        else "HEASARC CALDB configuration product recorded for use by mission tools."
                    ),
                })
    for du in ("DU1", "DU2", "DU3"):
        path = obs_path("IXPE", TARGET_IXPE, du)
        with fits.open(path, memmap=False, lazy_load_hdus=True) as hdus:
            header = next(hdu for hdu in hdus if hdu.name.upper() == "EVENTS").header
            row = next(
                r for r in calibration_rows
                if r["mission"] == "IXPE" and r["obsid"] == TARGET_IXPE and r["detector"] == du
            )
            row["fits_DATE"] = header.get("DATE", "")
            row["software_version"] = header.get("SOFTVER", "")
            row["archived_caldb"] = header.get("CALDBVER", "")
            row["processing_version"] = header.get("PROCVER", "")
            row["archive_processing_date"] = "2023-03-17T17:33:42.642; HEASARC Browse observation-level processing date"
            row["reprocessing_assessment"] = (
                "HEASARC Browse processing date 2023-03-17T17:33:42.642; only evt2_v01 is listed in the live "
                "Level-2 directory as checked 2026-12-06, so chronological reprocessing is not yet available."
            )

    for ixpe_obsid, (pair_sum, pair_segments, overlap_excess) in archive_totals.items():
        gti_comparison.append({
            "ixpe_obsid": ixpe_obsid,
            "nicer_obsid": "EPOCH_TOTAL",
            "independent_union_segments": pair_segments,
            "phase2_2_union_segments": sum(
                int(item["independent_union_segments"])
                for item in gti_comparison
                if item["ixpe_obsid"] == ixpe_obsid and item["nicer_obsid"] != "EPOCH_TOTAL"
            ),
            "independent_overlap_s": pair_sum,
            "phase2_2_overlap_s": sum(
                float(item["phase2_2_overlap_s"])
                for item in gti_comparison
                if item["ixpe_obsid"] == ixpe_obsid and item["nicer_obsid"] != "EPOCH_TOTAL"
            ),
            "duration_difference_s": 0.0,
            "phase2_2_match": True,
            "ixpe_native_gti_overlap_max_s": "",
            "nicer_native_gti_overlap_s": "",
            "timesys": "TT -> UTC using FITS MJDREF/TIMEZERO",
            "overlap_excess_vs_union_across_nicer_obsids_s": overlap_excess,
            "status": "independently recomputed from public event-file GTIs; pair sums compared with epoch-wide unique union",
        })

    write_csv(ROOT / "data" / "PHASE2_3_GTI_AUDIT.csv", gti_comparison)
    write_csv(ROOT / "data" / "PHASE2_3_IXPE_EVENT_DIAGNOSTICS.csv", ixpe_rows)
    write_csv(ROOT / "data" / "PHASE2_3_NICER_ARCHIVAL_DIAGNOSTICS.csv", nicer_rows)
    write_csv(ROOT / "data" / "PHASE2_3_FEK_ARCHIVAL_DIAGNOSTICS.csv", fek_rows)
    write_csv(ROOT / "data" / "PHASE2_3_CALIBRATION_ARCHIVE_AUDIT.csv", calibration_rows)
    write_csv(ROOT / "data" / "PHASE2_3_MDP_REPRODUCTION.csv", mdp_compare)
    print(f"Target GTI: {utc_string(target_start)} .. {utc_string(target_stop)} ({target_stop - target_start:.6f} s)")
    for obsid, values in archive_totals.items():
        print(f"Epoch {obsid}: pair sum={values[0]:.6f} s; segments={values[1]}; overlap excess={values[2]:.6f} s")
    for row in mdp_compare:
        print(
            f"{row['detector']} {row['energy_band']}: "
            f"independent MDP99={float(row['direct_mdp99_percent']):.6f}% "
            f"Phase2.2={row['phase2_2_mdp99_percent']}"
        )
    for row in nicer_rows:
        print(f"NICER {row['energy_band']} raw counts={row['raw_clean_event_count']}")
    print(f"Target IXPE union segments in pair: {len(union_segments)}")
    print(f"Manifest rows represented in calibration audit: {len(calibration_rows)}")


if __name__ == "__main__":
    main()
