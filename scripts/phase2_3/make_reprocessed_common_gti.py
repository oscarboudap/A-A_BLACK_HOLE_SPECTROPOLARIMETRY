#!/usr/bin/env python3
"""Write the post-nicerl2 GTI shared by all IXPE DUs and NICER."""

from __future__ import annotations

import csv
import os
from pathlib import Path

import numpy as np
from astropy.io import fits

from audit_phase2_2_and_target import (
    ROOT,
    TARGET_NICER,
    TARGET_START,
    TARGET_STOP,
    absolute_seconds,
    header_time_reference,
    intersect,
    load_gti,
    merge,
    obs_path,
    utc_string,
)

NICER_WORK = Path(
    os.environ.get(
        "PHASE2_3_NICER_WORK",
        str(
            ROOT
            / "data"
            / "phase2_3"
            / "reprocessed"
            / "NICER"
            / TARGET_NICER
        ),
    )
)


def main() -> None:
    nicer_path = (
        NICER_WORK
        / "xti"
        / "event_cl"
        / f"ni{TARGET_NICER}_0mpu7_cl.evt"
    )
    if not nicer_path.exists():
        raise FileNotFoundError(
            f"Run nicerl2 first; expected cleaned event file at {nicer_path}"
        )

    ixpe_gti = []
    for detector in ("DU1", "DU2", "DU3"):
        intervals, metadata = load_gti(obs_path("IXPE", "02250601", detector))
        if metadata["timesys"] != "TT":
            raise ValueError(f"{detector} timestamps are {metadata['timesys']}, not TT")
        ixpe_gti.append(merge(intervals))
    nicer_gti, nicer_metadata = load_gti(nicer_path)
    if nicer_metadata["timesys"] != "TT":
        raise ValueError(
            f"Reprocessed NICER timestamps are {nicer_metadata['timesys']}, not TT"
        )

    common = ixpe_gti[0]
    for detector_gti in ixpe_gti[1:]:
        common = intersect(common, detector_gti)
    common = intersect(common, nicer_gti)
    target_bounds = [
        (float(TARGET_START.tt.mjd * 86400.0), float(TARGET_STOP.tt.mjd * 86400.0))
    ]
    selected = merge(intersect(common, target_bounds))
    if not selected:
        raise ValueError("No current NICER/IXPE common GTI remains in the target window")

    with fits.open(nicer_path, memmap=True) as hdus:
        event = next(hdu for hdu in hdus if hdu.name.upper() == "EVENTS")
        source_gti = next(hdu for hdu in hdus if hdu.name.upper() == "GTI")
        event_ref = header_time_reference(event.header)
        gti_ref = header_time_reference(source_gti.header)
        if event_ref[:2] != gti_ref[:2] or event_ref[3] != gti_ref[3]:
            raise ValueError("NICER EVENTS and GTI headers have incompatible time references")
        mjdref = event_ref[1]
        timezero = gti_ref[2]
        starts = np.asarray(
            [start - mjdref * 86400.0 - timezero for start, _ in selected],
            dtype=np.float64,
        )
        stops = np.asarray(
            [stop - mjdref * 86400.0 - timezero for _, stop in selected],
            dtype=np.float64,
        )
        gti_hdu = fits.BinTableHDU.from_columns(
            [
                fits.Column(name="START", format="D", unit="s", array=starts),
                fits.Column(name="STOP", format="D", unit="s", array=stops),
            ],
            name="GTI",
        )
        for key in (
            "TIMESYS",
            "TIMEUNIT",
            "MJDREF",
            "MJDREFI",
            "MJDREFF",
            "TIMEZERO",
            "TIMEPIXR",
            "TIMEREF",
            "TELESCOP",
            "INSTRUME",
            "OBS_ID",
        ):
            if key in source_gti.header:
                gti_hdu.header[key] = source_gti.header[key]
        gti_hdu.header["ONTIME"] = sum(stop - start for start, stop in selected)
        gti_hdu.header["TSTART"] = float(starts.min())
        gti_hdu.header["TSTOP"] = float(stops.max())

    output_dir = ROOT / "data" / "phase2_3" / "reprocessed" / "NICER" / TARGET_NICER
    output_dir.mkdir(parents=True, exist_ok=True)
    gti_path = output_dir / "ixpe_nicer_common_target.gti"
    fits.HDUList([fits.PrimaryHDU(), gti_hdu]).writeto(gti_path, overwrite=True)
    csv_path = ROOT / "data" / "PHASE2_3_REPROCESSED_COMMON_GTI.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=("segment", "start_utc", "stop_utc", "duration_s"),
        )
        writer.writeheader()
        for index, (start, stop) in enumerate(selected, start=1):
            writer.writerow(
                {
                    "segment": index,
                    "start_utc": utc_string(start),
                    "stop_utc": utc_string(stop),
                    "duration_s": stop - start,
                }
            )
    exposure = sum(stop - start for start, stop in selected)
    print(f"Common post-reprocessing GTI: {exposure:.6f}s across {len(selected)} segment(s)")
    print(f"FITS GTI: {gti_path}")
    print(f"Segment audit: {csv_path}")


if __name__ == "__main__":
    main()
