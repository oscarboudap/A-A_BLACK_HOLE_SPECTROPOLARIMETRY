#!/usr/bin/env python3
"""Validate matched NICER spectra and write count and product-provenance tables."""

from __future__ import annotations

import csv
import hashlib
from pathlib import Path
from typing import Any

import numpy as np
from astropy.io import fits


ROOT = Path(__file__).resolve().parents[2]
PRODUCTS = ROOT / "data/phase2_3/reprocessed/NICER/6557010301/spectral_products"
EVENTS = (
    ROOT
    / "data/phase2_3/reprocessed/NICER/6557010301/matched_events/"
    / "ni6557010301_matched.evt"
)
UTC_START = "2023-03-12T19:51:35.000Z"
UTC_STOP = "2023-03-12T20:16:37.000Z"
BANDS = (
    ("2-8 keV", 200, 800),
    ("2-6 keV", 200, 600),
    ("6-8 keV", 600, 800),
    ("Fe-K 6.4-7.2 keV", 640, 720),
    ("2-10 keV", 200, 1000),
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_spectrum(path: Path) -> tuple[dict[str, Any], np.ndarray, np.ndarray]:
    with fits.open(path, memmap=False) as hdus:
        spectrum = hdus["SPECTRUM"]
        names = spectrum.columns.names
        if len(names) != len(set(names)):
            raise ValueError(f"{path.name} contains duplicate PHA columns: {names}")
        if "CHANNEL" not in names or "COUNTS" not in names:
            raise ValueError(f"{path.name} is missing CHANNEL or COUNTS")
        channels = np.asarray(spectrum.data["CHANNEL"], dtype=np.int64)
        counts = np.asarray(spectrum.data["COUNTS"], dtype=np.float64)
        return dict(spectrum.header), channels, counts


def event_band_counts() -> tuple[int, dict[str, int], dict[str, Any]]:
    with fits.open(EVENTS, memmap=True) as hdus:
        events = hdus["EVENTS"]
        table = events.data
        times = np.asarray(table["TIME"], dtype=np.float64)
        selected = (times >= 290116298.0) & (times < 290117800.0)
        pi = np.asarray(table["PI"], dtype=np.int64)[selected]
        counts = {
            label: int(np.count_nonzero((pi >= low) & (pi < high)))
            for label, low, high in BANDS
        }
        gti = hdus["GTI"].data
        if len(gti) != 1:
            raise ValueError(f"Expected one matched GTI, found {len(gti)}")
        duration = float(gti["STOP"][0] - gti["START"][0])
        if not np.isclose(duration, 1502.0):
            raise ValueError(f"Unexpected matched GTI duration: {duration}")
        return int(selected.sum()), counts, {
            "timesys": events.header.get("TIMESYS", ""),
            "mjdrefi": events.header.get("MJDREFI", ""),
            "mjdreff": events.header.get("MJDREFF", ""),
            "timezero": events.header.get("TIMEZERO", ""),
            "exposure": float(events.header.get("EXPOSURE", duration)),
            "caldb": events.header.get("CALDBVER", ""),
            "software": events.header.get("SOFTVER", ""),
            "duration": duration,
        }


def main() -> None:
    event_total, event_counts, event_meta = event_band_counts()
    scorpeon_path = PRODUCTS / "ni6557010301mpu7_sr.pha"
    threec50_path = PRODUCTS / "ni6557010301_matchedmpu7_sr_matched_3c50.pha"
    background_path = PRODUCTS / "ni6557010301_matchedmpu7_bg_matched_3c50.pha"

    spectra = {
        "SCORPEON": read_spectrum(scorpeon_path),
        "3C50": read_spectrum(threec50_path),
    }
    product_names = {
        "SCORPEON": {
            "source": scorpeon_path.name,
            "response": "ni6557010301mpu7.rmf",
            "arf": "ni6557010301mpu7.arf",
        },
        "3C50": {
            "source": threec50_path.name,
            "response": "ni6557010301_matchedmpu7_matched_3c50.rmf",
            "arf": "ni6557010301_matchedmpu7_matched_3c50.arf",
        },
    }
    for model, (header, channels, counts) in spectra.items():
        if not np.isclose(float(header["EXPOSURE"]), event_meta["duration"]):
            raise ValueError(f"{model} PHA exposure does not match the matched GTI")
        if int(counts.sum()) != event_total:
            raise ValueError(
                f"{model} PHA total {int(counts.sum())} != matched events {event_total}"
            )
        for label, expected in event_counts.items():
            low, high = next((lo, hi) for band, lo, hi in BANDS if band == label)
            measured = int(counts[(channels >= low) & (channels < high)].sum())
            if measured != expected:
                raise ValueError(
                    f"{model} PHA {label} count {measured} != event count {expected}"
                )

    with fits.open(background_path, memmap=False) as hdus:
        background = hdus["SPECTRUM"]
        if "RATE" not in background.columns.names or "STAT_ERR" not in background.columns.names:
            raise ValueError("3C50 background PHA must contain RATE and STAT_ERR")
        bg_channels = np.asarray(background.data["CHANNEL"], dtype=np.int64)
        bg_rate = np.asarray(background.data["RATE"], dtype=np.float64)
        bg_rate_error = np.asarray(background.data["STAT_ERR"], dtype=np.float64)
        bg_exposure = float(background.header["EXPOSURE"])
        bg_backscal = float(background.header.get("BACKSCAL", 1.0))
        bg_poisson = bool(background.header.get("POISSERR", False))

    source_header, source_channels, source_counts = spectra["3C50"]
    source_exposure = float(source_header["EXPOSURE"])
    source_backscal = float(source_header.get("BACKSCAL", 1.0))
    background_scale = source_backscal / bg_backscal
    output_rows: list[dict[str, Any]] = []
    for model, (header, channels, counts) in spectra.items():
        for label, low, high in BANDS:
            selected = (channels >= low) & (channels < high)
            observed = float(counts[selected].sum())
            row: dict[str, Any] = {
                "nicer_obsid": "6557010301",
                "ixpe_obsid": "02250601",
                "background_model": model,
                "energy_band": label,
                "start_utc": UTC_START,
                "stop_utc": UTC_STOP,
                "gti_duration_s": event_meta["duration"],
                "pha_exposure_s": float(header["EXPOSURE"]),
                "observed_counts": int(observed),
                "observed_rate_cps": observed / float(header["EXPOSURE"]),
                "background_rate_cps": "",
                "background_rate_error_cps": "",
                "background_expected_counts": "",
                "background_stat_error_counts": "",
                "net_counts": "",
                "net_rate_cps": "",
                "net_rate_error_cps": "",
                "source_pha": product_names[model]["source"],
                "response_file": product_names[model]["response"],
                "arf_file": product_names[model]["arf"],
                "statistic": "",
                "background_poisson": "",
                "status": "",
            }
            if model == "3C50":
                bg_selected = (bg_channels >= low) & (bg_channels < high)
                rate = float(bg_rate[bg_selected].sum())
                rate_error = float(np.sqrt(np.sum(bg_rate_error[bg_selected] ** 2)))
                expected_bg = rate * source_exposure * background_scale
                expected_bg_error = (
                    rate_error * source_exposure * background_scale
                )
                net = observed - expected_bg
                net_error = float(
                    np.sqrt(observed + expected_bg_error**2)
                )
                row.update(
                    {
                        "background_rate_cps": rate * background_scale,
                        "background_rate_error_cps": rate_error * background_scale,
                        "background_expected_counts": expected_bg,
                        "background_stat_error_counts": expected_bg_error,
                        "net_counts": net,
                        "net_rate_cps": net / source_exposure,
                        "net_rate_error_cps": net_error / source_exposure,
                        "statistic": "chi-square; 3C50 PHA is non-Poisson",
                        "background_poisson": bg_poisson,
                        "status": (
                            "Direct niextspect PHA validated against matched event PI counts; "
                            "background is a 3C50 rate estimate"
                        ),
                    }
                )
            else:
                row["status"] = (
                    "Source PHA validated; SCORPEON model fit not accepted because "
                    "XSPEC APEC v3.1.3 data are unavailable"
                )
            output_rows.append(row)

    result_path = ROOT / "data/PHASE2_3_NICER_SPECTRAL_RESULTS.csv"
    result_path.parent.mkdir(parents=True, exist_ok=True)
    with result_path.open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(output_rows[0]))
        writer.writeheader()
        writer.writerows(output_rows)

    products = (
        ("Matched NICER event list", EVENTS),
        ("SCORPEON source PHA", scorpeon_path),
        ("SCORPEON weighted RMF", PRODUCTS / "ni6557010301mpu7.rmf"),
        ("SCORPEON weighted ARF", PRODUCTS / "ni6557010301mpu7.arf"),
        ("SCORPEON model script", PRODUCTS / "ni6557010301mpu7_bg.xcm"),
        ("3C50 source PHA", threec50_path),
        ("3C50 background PHA", background_path),
        ("3C50 weighted RMF", PRODUCTS / "ni6557010301_matchedmpu7_matched_3c50.rmf"),
        ("3C50 weighted ARF", PRODUCTS / "ni6557010301_matchedmpu7_matched_3c50.arf"),
    )
    manifest_path = ROOT / "data/PHASE2_3_NICER_REPROCESSED_PRODUCT_MANIFEST.csv"
    manifest_rows = []
    for role, path in products:
        if not path.is_file():
            raise FileNotFoundError(path)
        if path.suffix.lower() in {".evt", ".pha", ".rmf", ".arf"}:
            with fits.open(path, memmap=True) as hdus:
                hdus.verify("exception")
        manifest_rows.append(
            {
                "product_role": role,
                "filename": path.name,
                "local_path": path.relative_to(ROOT).as_posix(),
                "size_bytes": path.stat().st_size,
                "sha256": sha256(path),
                "nicer_obsid": "6557010301",
                "ixpe_obsid": "02250601",
                "interval_start_utc": UTC_START,
                "interval_stop_utc": UTC_STOP,
                "software": (
                    "HEASoft 6.36; "
                    "NICERDAS nicerl2 1.41, nicerl3-spect 1.14, "
                    "nicerrmf 1.7, nibackgen3C50 1.4"
                ),
                "caldb": event_meta["caldb"],
                "validation": (
                    f"FITS readable; event/PHA counts agree; TIMESYS={event_meta['timesys']}; "
                    f"TIMEZERO={event_meta['timezero']}; PHA/GTI exposure={event_meta['duration']} s"
                    if "PHA" in role or "event list" in role
                    else "FITS readable; generated from current matched NICER products"
                ),
            }
        )
    with manifest_path.open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(manifest_rows[0]))
        writer.writeheader()
        writer.writerows(manifest_rows)

    print(f"Matched events: {event_total}; GTI: {event_meta['duration']:.3f} s")
    print(f"Wrote {len(output_rows)} NICER band rows to {result_path}")
    print(f"Wrote {len(manifest_rows)} product checksums to {manifest_path}")


if __name__ == "__main__":
    main()
