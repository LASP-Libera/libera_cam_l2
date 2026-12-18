#!/usr/bin/env python3
"""Whole-orbit CF-CAM driver (Sebastian, 2026-12-08).

Walks every near-nadir scan-cycle point across a RAD-4CH orbit, reusing
pick_tile_overview.py's already-proven, non-interactive track/geometry
code (load_radiometer_track/reduce_to_center_track/load_era5_windspeed/
sample_era5_at/load_land_ocean_mask/classify_land_ocean -- no new orbital
mechanics needed). For each day-side point (sza_deg <= --sza-max-deg,
default 85 to match the registered CF-CAM spec's Quality_Flag bit 5
convention), invokes the EXISTING, unchanged, already-validated
single-tile pipeline (run_dev_step1.py) as a subprocess, with
--pad-to-orbit so each tile's own output is already a full-orbit-length,
mostly-fill NetCDF (see write_cf_cam_output.build_cf_cam_arrays_padded's
docstring). Each tile writes into its own scratch subdirectory so N
tiles' same-named output files never collide.

After all tiles run, merges every tile's non-fill rows into ONE final
orbit-spanning CF-CAM file. Night-side rows (sza_deg > --sza-max-deg)
were never run through RT at all -- they keep the spec's own _FillValue
in every science field, with Quality_Flag bit 5 set, per the registered
CF-CAM spec ("[b5] = 1: night-time pixel (SZA > 85 deg)") rather than
being dropped from the file entirely.

CT-only for now (Sebastian, 2026-12-08): RAPS segments need a different
chop() procedure not yet implemented. This script does NOT yet detect or
exclude RAPS stretches -- if your orbit/manifest spans a RAPS segment,
those tiles will currently be attempted like any other (TODO: wire in
whatever per-sample mode/ObsID field distinguishes CT from RAPS, once
located, and skip those track points the same way night ones are
skipped).

Usage (small test first -- strongly recommended before a full orbit,
since real per-tile SHDOM cost on this machine is not yet known):
    python l2/run_orbit.py --input-manifest l2/data/LIBERA_INPUT_MANIFEST_....json \
        --out-dir l2/data/orbit_run --max-tiles 5

Then, once that looks right, drop --max-tiles for the full orbit.
"""
import argparse
import datetime
import glob
import json
import os
import shutil
import subprocess
import threading
from concurrent.futures import ThreadPoolExecutor
import sys

import numpy as np
import netCDF4
import yaml

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
_REPO_ROOT = os.path.dirname(_THIS_DIR)
if _THIS_DIR not in sys.path:
    sys.path.insert(0, _THIS_DIR)

import pick_tile_overview as pto  # noqa: E402
import run_dev_step1  # noqa: E402
import run_tile_rt  # noqa: E402
import write_cf_cam_output  # noqa: E402
from libera_utils import Manifest  # noqa: E402
from libera_utils.io.filenaming import LiberaDataProductFilename  # noqa: E402

DEFAULT_SZA_MAX_DEG = 85.0  # registered CF-CAM spec's Quality_Flag bit 5 threshold
QUALITY_BIT_NIGHT = 5

_FILL_F32 = np.float32(-999.0)
_RADIANCE_FILL = np.float32(-999.0)
# (variable name -> its own fill value, matching write_cf_cam_output.py's
# own per-variable _FillValue choices -- pixel counts are genuinely 0
# outside a tile, not an unknown placeholder, so they fill with 0, not -999)
_FILL_BY_VAR = {
    "n_camera_pixels_total": np.uint16(0),
    "n_camera_pixels_valid": np.uint16(0),
    "cam_cloud_fraction": _FILL_F32,
    "cam_cloud_fraction_uncertainty": _FILL_F32,
    "psf_coverage_fraction": _FILL_F32,
    "cam_radiance_footprint": _RADIANCE_FILL,
}
_MERGE_VARS = list(_FILL_BY_VAR.keys())
_PASSTHROUGH_VARS = (
    "Latitude", "Longitude", "Altitude", "Solar_Zenith_Surface",
    "Viewing_Zenith_Surface", "Relative_Azimuth_Surface",
    "Viewing_Azimuth_Surface_WRT_North", "Solar_Azimuth_Surface_WRT_North",
)

# Duplicated from write_cf_cam_output.py's own _EPOCH_1958/_EPOCH_1970/
# _NS_1970_MINUS_1958/_ns1970_to_ns1958 (this repo's established
# per-file-duplication convention for small helpers like this) -- needed
# by merge_tiles() below (2026-12-16 fix) to build RADIOMETER_TIME
# directly from the rad_l1b file's own CF-decoded (1970-epoch) time,
# independent of whether any tile actually produced output.
_EPOCH_1958 = datetime.datetime(1958, 1, 1, tzinfo=datetime.timezone.utc)
_EPOCH_1970 = datetime.datetime(1970, 1, 1, tzinfo=datetime.timezone.utc)
_NS_1970_MINUS_1958 = int((_EPOCH_1970 - _EPOCH_1958).total_seconds() * 1e9)


def _ns1970_to_ns1958(t_ns_1970):
    """Convert this codebase's internal 1970-epoch nanosecond timestamps
    (xarray-decoded) to the 1958 CCSDS-epoch nanoseconds RADIOMETER_TIME
    must be written in."""
    return int(t_ns_1970) + _NS_1970_MINUS_1958


def build_track(roles, l2_cam_root, sza_max_deg):
    print("=== building the full near-nadir track (pick_tile_overview's "
          "own geometry code, non-interactive, no GUI) ===")
    lat, lon, sza, vza, elevation, time_utc = pto.load_radiometer_track(roles["rad_l1b"])
    c = pto.reduce_to_center_track(lat, lon, sza, vza, time_utc)

    era5 = pto.load_era5_windspeed(roles["era5"])
    windspeed = pto.sample_era5_at(era5, c["lat"], c["lon"], c["time_utc"])

    mask = pto.load_land_ocean_mask(l2_cam_root)
    sfc_codes = pto.classify_land_ocean(mask, c["lat"], c["lon"])
    sfc_name_by_code = {pto.SFC_LAND: "land", pto.SFC_OCEAN: "ocean",
                        pto.SFC_COAST: "coast", pto.SFC_FILL: "unclassified"}
    if sfc_codes is not None:
        surface_type = [sfc_name_by_code.get(int(code), "unclassified")
                         for code in sfc_codes]
    else:
        surface_type = ["unclassified"] * len(c["lat"])

    n = len(c["lat"])
    is_day = c["sza"] <= sza_max_deg
    print("  %d near-nadir track points total (one per ~5.5s scan cycle), "
          "%d day-side (sza<=%.1f deg), %d night-side"
          % (n, int(is_day.sum()), sza_max_deg, int((~is_day).sum())))
    return dict(lat=c["lat"], lon=c["lon"], sza=c["sza"], vza=c["vza"],
                time_utc=c["time_utc"], windspeed=windspeed,
                surface_type=surface_type, is_day=is_day)


def summarize_camera_coverage_categories(track, has_camera, sza_max_deg,
                                          twilight_max_deg=95.0):
    """Five-way breakdown of every near-nadir track point (Sebastian,
    2026-12-11). Categories 1 and 2 are two views of the SAME underlying
    signature -- confirmed 2026-12-11 directly against the real
    V0-4-1/V0-6-1 files: when the camera is off, the frame is simply
    ABSENT from CAMERA_TIME (a multi-minute gap), never a zero/NaN-filled
    frame at nominal cadence. Category 1 is that gap rate across the
    WHOLE track; category 2 is the same gap rate restricted to
    radiometer day-side (sza<=sza_max_deg) points -- i.e. exactly the
    'camera night-side gap' / zero_pooled_pixels failures seen in real
    orbit runs (2026-12-11 overnight run: 57/134 attempted tiles, all
    the SAME root cause). Categories 3/4/5 split the camera-PRESENT
    points by SZA; only category 5 should ever reach the RT tile loop
    below -- categories 1/2 are excluded from tile selection entirely
    (not even SZA-filtered, since there's no camera data to filter)."""
    n_total = track["is_day"].size
    is_day = track["is_day"]
    sza = track["sza"]

    no_camera = ~has_camera
    day_no_camera = no_camera & is_day
    has_cam_and_day = has_camera & is_day
    has_cam_and_twilight = has_camera & (~is_day) & (sza <= twilight_max_deg)
    has_cam_and_night = has_camera & (~is_day) & (sza > twilight_max_deg)

    n_day = int(is_day.sum())
    cat1_pct = 100.0 * no_camera.sum() / n_total
    cat2_pct = (100.0 * day_no_camera.sum() / n_day) if n_day else float("nan")
    cat3_pct = 100.0 * has_cam_and_twilight.sum() / n_total
    cat4_pct = 100.0 * has_cam_and_night.sum() / n_total
    cat5_pct = 100.0 * has_cam_and_day.sum() / n_total

    print("\n=== camera coverage / duty-cycle categories (%d track points "
          "total, before striding) ===" % n_total)
    print("  1. data gaps (no camera frame near this time, any SZA):     "
          "%6.1f%% of ALL points      (%d / %d)"
          % (cat1_pct, int(no_camera.sum()), n_total))
    print("  2. radiometer day-side (sza<=%.0f) but camera off:          "
          "%6.1f%% of DAY-SIDE points (%d / %d)"
          % (sza_max_deg, cat2_pct, int(day_no_camera.sum()), n_day))
    print("  3. camera on, SZA in (%.0f, %.0f] (dawn/dusk):              "
          "%6.1f%% of ALL points      (%d / %d)"
          % (sza_max_deg, twilight_max_deg, cat3_pct,
             int(has_cam_and_twilight.sum()), n_total))
    print("  4. camera on, SZA > %.0f (night):                           "
          "%6.1f%% of ALL points      (%d / %d)"
          % (twilight_max_deg, cat4_pct, int(has_cam_and_night.sum()), n_total))
    print("  5. camera on, SZA <= %.0f -- VALID, only this goes to RT:   "
          "%6.1f%% of ALL points      (%d / %d)"
          % (sza_max_deg, cat5_pct, int(has_cam_and_day.sum()), n_total))
    return dict(
        cat1_pct=cat1_pct, cat2_pct=cat2_pct, cat3_pct=cat3_pct,
        cat4_pct=cat4_pct, cat5_pct=cat5_pct,
        n_total=n_total, n_day=n_day,
        n_no_camera=int(no_camera.sum()), n_day_no_camera=int(day_no_camera.sum()),
        n_twilight=int(has_cam_and_twilight.sum()),
        n_night=int(has_cam_and_night.sum()),
        n_valid=int(has_cam_and_day.sum()))


def write_tile_pick_yml(track, i, out_yml):
    picked = {
        "lat": float(track["lat"][i]),
        "lon": float(track["lon"][i]),
        "sza_deg": float(track["sza"][i]),
        "vza_deg": float(track["vza"][i]),
        "time_utc": str(track["time_utc"][i]),
        "era5_windspeed_ms": float(track["windspeed"][i]),
        "surface_type": track["surface_type"][i],
    }
    with open(out_yml, "w") as f:
        yaml.safe_dump({"tile_pick": picked}, f, default_flow_style=False)


# Held while appending to the shared orbit_stats.jsonl and while printing
# a finished tile's captured log, so tiles running at the same time
# (--tile-workers > 1) never interleave either.
_OUTPUT_LOCK = threading.Lock()


def run_one_tile(manifest_path, tile_pick_yml, tile_out_dir, niter, ncpu,
                  stats_path, capture_output=False):
    """Subprocess-invokes the EXISTING, unchanged, already-validated
    single-tile pipeline -- the same command Sebastian ran by hand
    yesterday, just with --tile-pick/--l2-output-dir/--out pointed at
    this step's own scratch files, so N tiles' outputs never collide.

    Every tile in the orbit is pointed at the SAME shared stats_path
    (<out_dir>/orbit_stats.jsonl) rather than its own result.json --
    changed 2026-12-10 per Sebastian: one file per tile meant hundreds
    of small files cluttering a full orbit run's output directory, for
    no benefit over one shared JSON-Lines file.

    Changed 2026-12-16 so tiles can run at the same time (--tile-workers):
    the subprocess writes its line to its own <tile_out_dir>/result.jsonl,
    and this function appends that line to the shared stats_path under
    _OUTPUT_LOCK. The subprocess's SHDOM working files go to
    <tile_out_dir>/tmp-data instead of the tmp-data every tile shared
    before, which tiles running at the same time would overwrite. With
    capture_output, the subprocess's console output goes to
    <tile_out_dir>/run_dev_step1.log and is printed as one block when the
    tile finishes, instead of interleaving with other tiles' output.

    Returns (nc_path_or_None, result_record) -- result_record is the
    per-tile JSON dict run_dev_step1.py appends via --result-json
    (added 2026-12-10, Sebastian: feeds RUN_SUMMARY.md), read back
    regardless of success/failure so a tile's failure reason survives
    past this subprocess call instead of being discarded as before."""
    os.makedirs(tile_out_dir, exist_ok=True)
    tile_stats_path = os.path.join(os.path.abspath(tile_out_dir), "result.jsonl")
    if os.path.exists(tile_stats_path):
        os.remove(tile_stats_path)
    cmd = [sys.executable, os.path.join(_THIS_DIR, "run_dev_step1.py"),
           "--input-manifest", manifest_path,
           "--tile-pick", tile_pick_yml,
           "--write-l2-output", "--pad-to-orbit",
           "--l2-output-dir", tile_out_dir,
           "--out", os.path.join(tile_out_dir, "dev_step1_result.yml"),
           "--result-json", tile_stats_path,
           "--shdom-out-root", os.path.join(os.path.abspath(tile_out_dir), "tmp-data")]
    if niter is not None:
        cmd += ["--niter", str(niter)]
    if ncpu is not None:
        cmd += ["--ncpu", str(ncpu)]
    print("  -> %s" % " ".join(cmd))
    if capture_output:
        log_path = os.path.join(tile_out_dir, "run_dev_step1.log")
        with open(log_path, "w") as log:
            result = subprocess.run(cmd, cwd=_REPO_ROOT, stdout=log,
                                    stderr=subprocess.STDOUT)
        with open(log_path) as log, _OUTPUT_LOCK:
            print("\n===== tile %s finished (returncode=%d), its output: =====\n%s"
                  "===== end of tile %s =====" % (tile_out_dir, result.returncode,
                                                  log.read(), tile_out_dir),
                  flush=True)
    else:
        result = subprocess.run(cmd, cwd=_REPO_ROOT)

    record = None
    if os.path.exists(tile_stats_path):
        try:
            with open(tile_stats_path) as f:
                new_lines = [ln for ln in f.read().splitlines() if ln.strip()]
            if new_lines:
                # this tile's run_dev_step1.py appends exactly one line.
                record = json.loads(new_lines[0])
                with _OUTPUT_LOCK, open(stats_path, "a") as f:
                    f.write(new_lines[0] + "\n")
        except Exception as _exc:
            print("  !! could not parse this tile's line in %s: %r"
                  % (tile_stats_path, _exc))
    if record is None:
        # subprocess crashed before it could append its own result line
        # (e.g. an import/argparse error) -- synthesize a minimal record
        # so this tile still shows up in RUN_SUMMARY.md's tally rather
        # than silently vanishing.
        record = {
            "success": False, "status": "crashed",
            "error_category": "no_result_json",
            "error_message": ("subprocess exited rc=%d and appended no "
                               "--result-json line" % result.returncode),
            "phase_times_s": {}, "output_files": [],
        }
    record.setdefault("tile_out_dir", tile_out_dir)

    if result.returncode != 0:
        print("  !! tile at %s failed (returncode=%d, category=%s) -- "
              "skipping, this stretch stays fill-valued in the merged "
              "output" % (tile_pick_yml, result.returncode,
                          record.get("error_category")))
        return None, record

    matches = sorted(glob.glob(os.path.join(tile_out_dir, "LIBERA_*CF-CAM*.nc")))
    if not matches:
        print("  !! no CF-CAM NetCDF found in %s -- skipping" % tile_out_dir)
        record["success"] = False
        record.setdefault("error_category", "no_cf_cam_output")
        return None, record
    return matches[-1], record


def merge_tiles(nc_paths, out_path, rad_l1b_path):
    """Each nc_paths entry is one tile's own full-orbit-padded CF-CAM
    file -- same RADIOMETER_TIME length and geometry every time, since
    every tile's run read the SAME rad_l1b (see
    write_cf_cam_output.build_cf_cam_arrays_padded's docstring). Only the
    camera-derived fields in _MERGE_VARS differ per tile, each real only
    at that tile's own 'inside' footprints. Unions those non-fill rows
    together; a row more than one tile claims (shouldn't happen for
    non-overlapping tiles -- printed as a warning if it does) goes to
    whichever tile comes LAST in nc_paths.

    rad_l1b_path (2026-12-16, per Sebastian: "the output file should have
    the same temporal dimension as the input L1B file from the
    radiometer ... always"): RADIOMETER_TIME and the passthrough
    geometry fields are now read DIRECTLY from the radiometer L1B file
    itself (same run_tile_rt.read_rad4ch_full_geometry() call
    write_cf_cam_output.build_cf_cam_arrays_padded() already uses, so
    these can never disagree with what any tile file itself contains),
    rather than from nc_paths[0]. This makes a merged file unconditional:
    previously, if nc_paths was empty (e.g. the entire radiometer file is
    night-side, or every day-side point happened to be camera-off), there
    was no tile file left to read the base geometry from, so
    merge_tiles() raised SystemExit and NO merged output was ever
    written. Now the full-orbit RADIOMETER_TIME/geometry arrays come from
    the input file regardless of whether any tile succeeded, so an
    all-night (or all-camera-off) orbit still gets a real merged file --
    every science field at its spec _FillValue, Quality_Flag correctly
    marking which rows are night, exactly as if a tile HAD been attempted
    there and found nothing. nc_paths=[] is therefore an expected,
    ordinary input to this function now, not an error."""
    full = run_tile_rt.read_rad4ch_full_geometry(rad_l1b_path)
    n = full["t_ns"].size
    base = {
        "radiometer_time": np.array(
            [_ns1970_to_ns1958(int(t)) for t in full["t_ns"]], dtype=np.int64),
        "Latitude": full["lat"], "Longitude": full["lon"],
        "Altitude": full["alt"], "Solar_Zenith_Surface": full["sza"],
        "Viewing_Zenith_Surface": full["vza"],
        "Relative_Azimuth_Surface": full["raa"],
        "Viewing_Azimuth_Surface_WRT_North": full["vaa"],
        "Solar_Azimuth_Surface_WRT_North": full["saa"],
    }
    if not nc_paths:
        print("  no tile produced real data for this orbit (all-night and/or "
              "all-camera-off) -- writing a merged file anyway, every "
              "science field at its spec _FillValue across all %d "
              "radiometer records, spanning the same RADIOMETER_TIME as "
              "%s" % (n, rad_l1b_path))

    merged = {v: np.full(n, _FILL_BY_VAR[v], dtype=_FILL_BY_VAR[v].dtype)
              for v in _MERGE_VARS}
    claimed_by = np.full(n, -1, dtype=np.int64)

    for tile_i, path in enumerate(nc_paths):
        with netCDF4.Dataset(path, "r") as ds:
            for v in _MERGE_VARS:
                vals = np.asarray(ds.variables[v][:])
                fill = _FILL_BY_VAR[v]
                if v in ("n_camera_pixels_total", "n_camera_pixels_valid"):
                    populated = vals > 0
                else:
                    populated = ~np.isclose(vals, float(fill), equal_nan=False)
                collide = populated & (claimed_by >= 0) & (claimed_by != tile_i)
                if collide.any():
                    print("  !! %d row(s) claimed by more than one tile "
                          "(overlapping tiles?) -- last tile wins: %s"
                          % (int(collide.sum()), path))
                merged[v] = np.where(populated, vals, merged[v])
                claimed_by = np.where(populated, tile_i, claimed_by)

    quality_flag = np.zeros(n, dtype=np.uint32)
    quality_flag[base["Solar_Zenith_Surface"] > DEFAULT_SZA_MAX_DEG] |= (
        np.uint32(1) << QUALITY_BIT_NIGHT)

    os.makedirs(os.path.dirname(out_path) or ".", exist_ok=True)
    with netCDF4.Dataset(out_path, "w", format="NETCDF4") as ds:
        ds.createDimension("RADIOMETER_TIME", n)
        tvar = ds.createVariable("radiometer_time", "i8", ("RADIOMETER_TIME",),
                                 **write_cf_cam_output.COMPRESSION)
        tvar.units = "nanoseconds since 1958-01-01"
        tvar.calendar = "standard"
        tvar.long_name = ("Time of each measurement (UTC) against a base "
                           "reference of the CCSDS Epoch (January 1, 1958).")
        tvar[:] = base["radiometer_time"]
        for name in _PASSTHROUGH_VARS:
            var = ds.createVariable(name, "f4", ("RADIOMETER_TIME",),
                                     fill_value=np.float32(-999.0),
                                     **write_cf_cam_output.COMPRESSION)
            var[:] = base[name]
        for v in _MERGE_VARS:
            dtype = "u2" if "pixels" in v else "f4"
            var = ds.createVariable(v, dtype, ("RADIOMETER_TIME",),
                                     fill_value=_FILL_BY_VAR[v],
                                     **write_cf_cam_output.COMPRESSION)
            if v == "cam_cloud_fraction":
                # FMATCH-CAM reads this file and requires the fraction's units
                var.units = "1"
            var[:] = merged[v]
        qvar = ds.createVariable("Quality_Flag", "u4", ("RADIOMETER_TIME",),
                                 **write_cf_cam_output.COMPRESSION)
        qvar.long_name = "Bit flags indicating the quality of the CF-CAM retrieval"
        qvar.value_meaning = (
            "[b5] = 1: night-time pixel (SZA > %.0f deg); other bits "
            "reserved/not yet implemented by this driver"
            % DEFAULT_SZA_MAX_DEG)
        qvar[:] = quality_flag
        ds.ProductID = "L2_CF-CAM"
        ds.summary = (
            "Whole-orbit CF-CAM, merged from %d single-tile dev-step-1 runs "
            "(l2/run_orbit.py, 2026-12-08). CT-only; RAPS segments not yet "
            "detected/excluded -- see module docstring. Night-side "
            "(SZA>%.0f deg) rows carry _FillValue science fields and "
            "Quality_Flag bit %d set, per the registered CF-CAM spec; no RT "
            "was run for those rows. DEV-STAGE, NOT for science use."
            % (len(nc_paths), DEFAULT_SZA_MAX_DEG, QUALITY_BIT_NIGHT))
    print("\nWrote merged orbit CF-CAM: %s (%d records, %d tile(s) contributed "
          "real data)" % (out_path, n, len(nc_paths)))


def write_run_summary(track, day_idx, tile_results, roles, manifest_path,
                       merged_nc_path, merged_manifest_path, stats_path,
                       out_dir, args, merge_error=None,
                       camera_track_csv=None, camera_track_png=None,
                       camera_track_batch_csv=None, camera_track_batch_timing=None,
                       camera_track_error=None, coverage_stats=None):
    """Writes RUN_SUMMARY.md into out_dir -- a plain-language recap of
    what this orbit run actually did (requested by Sebastian,
    2026-12-09): tile/surface/day-night counts, retrieval success by
    surface type, a tally of error kinds, input/output files, and a
    timing breakdown (SHDOM vs. everything else), built from the
    per-tile --result-json records run_dev_step1.py now writes."""
    n_track = len(track["is_day"])
    n_day_whole_orbit = int(track["is_day"].sum())
    n_night_whole_orbit = n_track - n_day_whole_orbit

    whole_orbit_surface_counts = {}
    for sfc in track["surface_type"]:
        whole_orbit_surface_counts[sfc] = whole_orbit_surface_counts.get(sfc, 0) + 1

    n_attempted = len(tile_results)
    n_success = sum(1 for r in tile_results if r.get("success"))
    n_skipped_night = sum(1 for r in tile_results if r.get("status") == "skipped_night")
    n_failed = n_attempted - n_success - n_skipped_night

    by_surface = {}  # surface_type -> {success, failed, skipped_night}
    error_category_counts = {}
    phase_totals_s = {}
    wall_total_s = 0.0
    all_output_files = []

    for r in tile_results:
        sfc = r.get("surface_type") or "unclassified"
        bucket = by_surface.setdefault(
            sfc, {"success": 0, "failed": 0, "skipped_night": 0})
        if r.get("success"):
            bucket["success"] += 1
        elif r.get("status") == "skipped_night":
            bucket["skipped_night"] += 1
        else:
            bucket["failed"] += 1
            cat = r.get("error_category") or "other"
            error_category_counts[cat] = error_category_counts.get(cat, 0) + 1

        for phase, secs in (r.get("phase_times_s") or {}).items():
            phase_totals_s[phase] = phase_totals_s.get(phase, 0.0) + float(secs)
        wall_total_s += float(r.get("wall_time_s") or 0.0)
        all_output_files.extend(r.get("output_files") or [])

    # Revised 2026-12-10 per Sebastian: SHDOM's own number must be ONLY
    # the measured rt_shdom() call duration, never inflated by folding
    # in anything else -- and any time this accounting can't place in a
    # named phase must show up explicitly as its own "untracked" line,
    # not get silently absorbed into either SHDOM or "other per-tile
    # operations". As of 2026-12-10, run_dev_step1.py times EVERY
    # section of a tile's run (startup, chop, footprints_feeding_tile,
    # tile, footprint_fill_fraction, rt_noatm, rt_shdom[_thin_atm_diag],
    # bin_measured_radiance_to_grid, crop_tile_margin,
    # postprocess_and_output), so untracked_s should now be ~0 (the only
    # thing it can still include is this process's own Python-interpreter
    # startup/import time, which happens before main()'s own wall-clock
    # timer starts) -- if it is NOT ~0, that is itself worth
    # investigating, which is exactly why it's shown rather than hidden.
    shdom_s = (phase_totals_s.get("rt_shdom", 0.0)
               + phase_totals_s.get("rt_shdom_thin_atm_diag", 0.0))
    tracked_other_s = sum(v for k, v in phase_totals_s.items()
                          if k not in ("rt_shdom", "rt_shdom_thin_atm_diag"))
    untracked_s = max(0.0, wall_total_s - shdom_s - tracked_other_s)
    shdom_pct = (100.0 * shdom_s / wall_total_s) if wall_total_s > 0 else 0.0
    tracked_other_pct = (100.0 * tracked_other_s / wall_total_s
                        if wall_total_s > 0 else 0.0)
    untracked_pct = (100.0 * untracked_s / wall_total_s
                    if wall_total_s > 0 else 0.0)

    lines = []
    lines.append("# Orbit run summary")
    lines.append("")
    if merge_error is not None:
        # added 2026-12-10, Sebastian's first real test run hit this:
        # merge_tiles() raises SystemExit when zero tiles succeeded, and
        # main() now catches that so this file still gets written --
        # the per-tile tally below is exactly what explains why.
        lines.append("> **No merged orbit output was produced:** %s"
                      % str(merge_error))
        lines.append("")
    lines.append("Input manifest: `%s`" % manifest_path)
    lines.append("")
    lines.append("## Whole-orbit track (before striding)")
    lines.append("")
    lines.append("- %d near-nadir track points total (one per ~5.5s scan "
                  "cycle)" % n_track)
    lines.append("- Day-side (sza<=%.1f deg): %d"
                  % (args.sza_max_deg, n_day_whole_orbit))
    lines.append("- Night-side: %d" % n_night_whole_orbit)
    lines.append("- Surface type, whole orbit: " + ", ".join(
        "%s=%d" % (k, v) for k, v in sorted(whole_orbit_surface_counts.items())))
    lines.append("")
    if coverage_stats is not None:
        lines.append("## Camera coverage / duty-cycle categories (per Sebastian, 2026-12-11)")
        lines.append("")
        lines.append("Categories 1 and 2 are two views of the same signature: a real camera "
                      "data gap (frame absent from CAMERA_TIME, never a zero/NaN-filled frame "
                      "at nominal cadence). Only category 5 is attempted below; 1/2 are "
                      "excluded from tile selection before striding, not even SZA-filtered.")
        lines.append("")
        lines.append("| category | % | count |")
        lines.append("|---|---|---|")
        lines.append("| 1. data gaps (no camera frame, any SZA) | %.1f%% of all points | %d / %d |"
                      % (coverage_stats["cat1_pct"], coverage_stats["n_no_camera"], coverage_stats["n_total"]))
        lines.append("| 2. day-side (sza<=%.0f) but camera off | %.1f%% of day-side points | %d / %d |"
                      % (args.sza_max_deg, coverage_stats["cat2_pct"], coverage_stats["n_day_no_camera"], coverage_stats["n_day"]))
        lines.append("| 3. camera on, dawn/dusk twilight | %.1f%% of all points | %d / %d |"
                      % (coverage_stats["cat3_pct"], coverage_stats["n_twilight"], coverage_stats["n_total"]))
        lines.append("| 4. camera on, night | %.1f%% of all points | %d / %d |"
                      % (coverage_stats["cat4_pct"], coverage_stats["n_night"], coverage_stats["n_total"]))
        lines.append("| 5. camera on, day-side -- VALID (fed to RT) | %.1f%% of all points | %d / %d |"
                      % (coverage_stats["cat5_pct"], coverage_stats["n_valid"], coverage_stats["n_total"]))
        lines.append("")
    lines.append("## This run's tiles (stride=%d%s%s)" % (
        args.stride,
        ", skip_tiles=%d" % args.skip_tiles if args.skip_tiles else "",
        ", max_tiles=%d" % args.max_tiles if args.max_tiles is not None else ""))
    lines.append("")
    lines.append("- Tiles attempted: %d" % n_attempted)
    lines.append("- Succeeded: %d" % n_success)
    lines.append("- Failed: %d" % n_failed)
    lines.append("- Skipped (night-side): %d" % n_skipped_night)
    lines.append("")
    lines.append("### By surface type")
    lines.append("")
    lines.append("| surface_type | success | failed | skipped_night |")
    lines.append("|---|---|---|---|")
    for sfc in sorted(by_surface):
        b = by_surface[sfc]
        lines.append("| %s | %d | %d | %d |"
                      % (sfc, b["success"], b["failed"], b["skipped_night"]))
    lines.append("")
    lines.append("### Error categories (failed tiles only)")
    lines.append("")
    if error_category_counts:
        lines.append("| category | count |")
        lines.append("|---|---|")
        for cat, cnt in sorted(error_category_counts.items(),
                                key=lambda kv: -kv[1]):
            lines.append("| %s | %d |" % (cat, cnt))
    else:
        lines.append("(none)")
    lines.append("")
    lines.append("## Timing")
    lines.append("")
    lines.append("- Total wall time across all tile subprocesses: %.1f s "
                  "(%.2f h)" % (wall_total_s, wall_total_s / 3600.0))
    lines.append("- SHDOM time (%s): %.1f s (%.1f%% of total) -- this "
                  "line is ONLY the measured rt_shdom() call, never "
                  "anything else" % (
        "rt_shdom + rt_shdom_thin_atm_diag"
        if "rt_shdom_thin_atm_diag" in phase_totals_s else "rt_shdom",
        shdom_s, shdom_pct))
    lines.append("- Other per-tile operations (chop, pooling, footprint "
                  "classification, binning, etc. -- see the per-phase "
                  "table below): %.1f s (%.1f%% of total)"
                  % (tracked_other_s, tracked_other_pct))
    lines.append("- Untracked (should be ~0 -- anything here is NOT "
                  "SHDOM and NOT a named per-tile operation, likely "
                  "process-launch overhead outside this script's own "
                  "timers): %.1f s (%.1f%% of total)"
                  % (untracked_s, untracked_pct))
    lines.append("")
    lines.append("| phase | total seconds |")
    lines.append("|---|---|")
    for phase, secs in sorted(phase_totals_s.items(), key=lambda kv: -kv[1]):
        lines.append("| %s | %.1f |" % (phase, secs))
    lines.append("")
    lines.append("## Input files (from the manifest)")
    lines.append("")
    for role, filename in sorted(roles.items()):
        lines.append("- %s: `%s`" % (role, filename))
    lines.append("")
    lines.append("## Output files")
    lines.append("")
    lines.append("- Merged orbit CF-CAM: `%s`"
                  % (merged_nc_path or "(not written -- see warning above)"))
    lines.append("- Output manifest: `%s`"
                  % (merged_manifest_path or "(not written -- see warning above)"))
    lines.append("- Per-tile CF-CAM files contributed to the merge: %d"
                  % len([f for f in all_output_files if str(f).endswith(".nc")]))
    lines.append("- Raw per-tile records (one JSON line per tile): `%s`"
                  % stats_path)
    lines.append("")
    lines.append("## Camera exposure track diagnostics")
    lines.append("")
    lines.append("(added 2026-12-10, per Sebastian's request: overlap/gap "
                  "between adjacent camera exposures at the sub-satellite "
                  "track, along-track stripe width at FOV center, and "
                  "image-to-image distance -- one pass over EVERY real "
                  "camera frame in the granule, independent of the "
                  "RT-tile stride/day-side selection above.)")
    lines.append("")
    if camera_track_error is not None:
        lines.append("> **Camera track diagnostics were not produced:** %s"
                      % str(camera_track_error))
    else:
        lines.append("- Time series CSV: `%s`"
                      % (camera_track_csv or "(not written)"))
        lines.append("- Diagnostic plot: `%s`"
                      % (camera_track_png or "(not written)"))
        lines.append("- Per-batch processing-time CSV: `%s`"
                      % (camera_track_batch_csv or "(not written)"))
        _spf = [b.get("s_per_frame") for b in (camera_track_batch_timing or [])
                if b.get("s_per_frame") is not None]
        if _spf:
            lines.append("- Processing time (raw per-frame Lat/Lon/VZA "
                          "read + boresight/window extraction, this pass "
                          "only -- %d batch(es), s/frame-requested, NOT "
                          "pool_stripe_pixels() -- rewritten 2026-12-10): "
                          "[min,median,p90,max] = [%.3f, %.3f, %.3f, %.3f]"
                          % (len(_spf), min(_spf), float(np.median(_spf)),
                             float(np.percentile(_spf, 90)), max(_spf)))
    lines.append("")

    summary_path = os.path.join(out_dir, "RUN_SUMMARY.md")
    with open(summary_path, "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\nWrote run summary: %s" % summary_path)
    return summary_path


def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input-manifest", required=True)
    p.add_argument("--l2-cam-root", default=run_dev_step1.DEFAULT_L2_CAM_ROOT)
    p.add_argument("--sza-max-deg", type=float, default=DEFAULT_SZA_MAX_DEG)
    p.add_argument("--out-dir", default="l2/data/orbit_run")
    p.add_argument("--niter", type=int, default=None)
    p.add_argument("--ncpu", type=int, default=None)
    p.add_argument("--stride", type=int, default=4,
                    help="process every Nth day-side near-nadir track point "
                         "(default 4 -- consecutive points are only ~5.5s/"
                         "~41km apart at typical ground speed, so running "
                         "every single one would heavily overlap adjacent "
                         "100km tiles; tune alongside --tile-km)")
    p.add_argument("--max-tiles", type=int, default=None,
                   help="process only the first N (post-stride) day-side "
                        "tiles -- use this for a quick test before "
                        "committing to a full orbit")
    p.add_argument("--tile-workers", type=int, default=1,
                   help="how many tiles to run at the same time, each as "
                        "its own run_dev_step1.py subprocess (default 1, "
                        "one at a time). A full-day tile peaks at ~3.5 GB "
                        "of memory, and its SHDOM step uses --ncpu "
                        "processes (4 by default) for ~5-20 s")
    p.add_argument("--skip-tiles", type=int, default=0,
                   help="skip the first N (post-stride) day-side tiles "
                        "before applying --max-tiles -- e.g. the radiometer "
                        "L1B can start recording several minutes before the "
                        "camera L1B does, so the very first tiles in a track "
                        "may have zero camera coverage by construction; use "
                        "this to jump past a known gap for a quick test "
                        "(2026-12-08, Sebastian)")
    p.add_argument("--camera-track-max-frames", type=int, default=None,
                   help="cap camera_track_diagnostics() (added 2026-12-10) "
                        "to the first N real camera frames of the granule, "
                        "instead of walking all of them -- that pass is "
                        "independent of --stride/--skip-tiles/--max-tiles "
                        "above (it processes EVERY real frame, not the "
                        "RT-tile selection), so without this it always "
                        "costs the same regardless of how small an RT-tile "
                        "test you ask for. ~1.3-1.4 s/frame measured "
                        "2026-12-10 on the DITL2 fixture. None (default) "
                        "processes the whole granule -- use that for a real "
                        "full-orbit run, a small number for a quick smoke "
                        "test.")
    p.add_argument("--camera-track-window-su", type=int, default=20,
                   help="camera_track_diagnostics()'s stripe-width window "
                        "(added 2026-12-10, after Sebastian's rewrite "
                        "request; split into asymmetric su/sd the same "
                        "day, after a second rewrite, to match the real "
                        "camera stripe table's own su/sd naming -- see "
                        "docs/wfov_tables/icie_tbl_wfov_stripe.csv): how "
                        "many real pixels on the +index side of each "
                        "frame's own true boresight, along whichever raw "
                        "FPA axis best matches the local ground-track "
                        "bearing, the linear-fit width calculation "
                        "extrapolates to. Default 20 matches that table's "
                        "CURRENT nadir su; pass su=24 to test Sebastian's "
                        "proposed table change directly.")
    p.add_argument("--camera-track-window-sd", type=int, default=20,
                   help="Same as --camera-track-window-su but for the "
                        "-index side. Default 20 matches the table's "
                        "CURRENT nadir sd; pass sd=25 to test Sebastian's "
                        "proposed table change directly.")
    args = p.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    stats_path = os.path.join(args.out_dir, "orbit_stats.jsonl")
    if os.path.exists(stats_path):
        # fresh start every run -- a stale file from a previous run in
        # the same --out-dir must never bleed into this run's tally
        # (added 2026-12-10, alongside the move to one shared file).
        print("  (removing stale %s from a previous run)" % stats_path)
        os.remove(stats_path)

    # Added 2026-12-10, caught from Sebastian's first all-tiles-succeed
    # test run: Manifest.write() (libera_utils) opens its output file in
    # EXCLUSIVE-create mode ("x") and never overwrites, unlike
    # merge_tiles()'s own netCDF4.Dataset(..., "w", ...) a few lines
    # below, which truncates/recreates just fine on a re-run. The output
    # manifest's filename is deterministic (built from the INPUT
    # manifest's own ULID, not anything unique to this particular run),
    # so re-running into the SAME --out-dir a second time always hit
    # FileExistsError here once a first run had gotten far enough to
    # write one. Same "fresh start every run" fix as orbit_stats.jsonl
    # above -- only ever touches a manifest sitting directly in
    # --out-dir, never anything under tiles/.
    for _stale_manifest in sorted(glob.glob(
            os.path.join(args.out_dir, "LIBERA_OUTPUT_MANIFEST_*.json"))):
        print("  (removing stale %s from a previous run)" % _stale_manifest)
        os.remove(_stale_manifest)

    # Added 2026-12-10, caught in the SAME test run as the fix just
    # above: tiles/tile_NNNN/ directories were never cleared between
    # runs into the same --out-dir, so a re-run's fresh NetCDF just
    # piled up NEXT TO the previous run's NetCDF (and, from before the
    # write_manifest=False fix, its manifest too) under the same
    # directory, each run's own new LiberaDataProductFilename getting a
    # distinct name -- confirmed via Sebastian's test run (two CF-CAM
    # NetCDFs plus one stale manifest sitting in each tile_NNNN/
    # directory). merge_tiles() happens to pick the alphabetically-last
    # match, which this filename scheme keeps in sync with "newest", so
    # this was never a correctness bug for the merge itself -- but it's
    # exactly the file-overhead/clutter this whole feature is trying to
    # reduce, so start every run with an empty tiles/ scratch tree.
    scratch_root = os.path.join(args.out_dir, "tiles")
    if os.path.isdir(scratch_root):
        print("  (removing stale %s from a previous run)" % scratch_root)
        shutil.rmtree(scratch_root)

    manifest_path = os.path.abspath(args.input_manifest)
    manifest = Manifest.from_file(manifest_path)
    roles = run_dev_step1.classify_manifest_files(manifest)

    # Per Sebastian (2026-12-11): what's actually IN these two input
    # files, and for how long, is the very first thing printed -- before
    # build_track()'s own output, before anything else.
    print("\n=== obs_id / Operational_Mode summary (what's actually in "
          "these input files) ===")
    cam_obs_id_summary = pto.summarize_obs_id_durations(
        roles["cam_l1b"], pto.CAMERA_OBS_ID_FIELDS, "Camera",
        time_field="CAMERA_TIME")
    rad_obs_id_summary = pto.summarize_obs_id_durations(
        roles["rad_l1b"], pto.RADIOMETER_OBS_ID_FIELDS, "Radiometer",
        time_field="radiometer_time")

    track = build_track(roles, args.l2_cam_root, args.sza_max_deg)

    # Real camera recording-gap check (pto.load_camera_coverage/
    # camera_covered_mask -- the SAME --cam-l1b machinery
    # pick_tile_overview.py has had since 2026-12-10, not new/duplicated
    # here) against every track point, day AND night. Per Sebastian
    # (2026-12-11): a point with no real camera frame nearby should not
    # even be attempted, let alone SZA-filtered -- there's no camera
    # data to filter.
    cov_start, cov_end = pto.load_camera_coverage(roles["cam_l1b"])
    has_camera = pto.camera_covered_mask(track["time_utc"], cov_start, cov_end)
    track["has_camera"] = has_camera
    coverage_stats = summarize_camera_coverage_categories(
        track, has_camera, args.sza_max_deg)

    day_idx = np.flatnonzero(track["is_day"] & has_camera)[::args.stride]
    if args.skip_tiles:
        day_idx = day_idx[args.skip_tiles:]
    if args.max_tiles is not None:
        day_idx = day_idx[:args.max_tiles]
    print("\n=== running %d tile(s) (stride=%d%s%s, %d day-side points "
          "excluded up front as camera-off) ===" % (
        len(day_idx), args.stride,
        ", skip_tiles=%d" % args.skip_tiles if args.skip_tiles else "",
        ", max_tiles=%d" % args.max_tiles if args.max_tiles is not None else "",
        coverage_stats["n_day_no_camera"]))

    scratch_root = os.path.join(args.out_dir, "tiles")
    nc_paths = []
    tile_results = []
    def _run_tile(k_i):
        k, i = k_i
        print("\n--- tile %d/%d (track index %d, %s, sza=%.2f) ---"
              % (k + 1, len(day_idx), i, track["time_utc"][i], track["sza"][i]),
              flush=True)
        tile_out_dir = os.path.join(scratch_root, "tile_%04d" % i)
        tile_pick_yml = os.path.join(tile_out_dir, "tile_pick.yml")
        os.makedirs(tile_out_dir, exist_ok=True)
        write_tile_pick_yml(track, i, tile_pick_yml)
        return run_one_tile(manifest_path, tile_pick_yml, tile_out_dir,
                            args.niter, args.ncpu, stats_path,
                            capture_output=args.tile_workers > 1)

    # --tile-workers (2026-12-16): tiles are independent subprocesses, so
    # several can run at once; results come back in track order either way.
    print("  running tiles %d at a time" % max(args.tile_workers, 1))
    if args.tile_workers > 1:
        # Every tile's SHDOM run reads one shared Mie table that er3t
        # writes only if missing; write it once here so no tile reads a
        # partial one.
        mie_path = run_tile_rt.make_shdom_mie_table(
            args.l2_cam_root, run_dev_step1.DEFAULT_WAVELENGTH_NM)
        print("  SHDOM Mie table: %s" % mie_path)
        with ThreadPoolExecutor(max_workers=args.tile_workers) as pool:
            results = list(pool.map(_run_tile, enumerate(day_idx)))
    else:
        results = [_run_tile(k_i) for k_i in enumerate(day_idx)]
    for nc_path, tile_result in results:
        tile_results.append(tile_result)
        if nc_path is not None:
            nc_paths.append(nc_path)

    # 2026-12-16, per Gavin/SDC: the merged orbit file's name was a plain
    # hardcoded string, never built via LiberaDataProductFilename like the
    # per-tile files already are. Fixed by building it the same way --
    # utc_start/utc_end span the WHOLE radiometer file, same as every
    # per-tile file's own --pad-to-orbit naming (see merge_tiles()'s
    # docstring above) -- this IS the one file where that's correct,
    # since it's the real merged deliverable, not a per-tile scratch file.
    _full_for_naming = run_tile_rt.read_rad4ch_full_geometry(roles["rad_l1b"])
    _utc_start = datetime.datetime.fromtimestamp(
        int(_full_for_naming["t_ns"][0]) / 1e9, tz=datetime.timezone.utc)
    _utc_end = datetime.datetime.fromtimestamp(
        int(_full_for_naming["t_ns"][-1]) / 1e9, tz=datetime.timezone.utc)
    _merged_filename = LiberaDataProductFilename.from_filename_parts(
        product_name="CF-CAM",
        version=os.environ.get("ALGORITHM_VERSION", "0.1.0"),
        utc_start=_utc_start, utc_end=_utc_end,
        basepath=os.path.abspath(args.out_dir))
    merged_nc_path = str(_merged_filename.path)
    merged_manifest_path = None
    merge_error = None
    # Split into two separate try/excepts (2026-12-10, after Sebastian's
    # test run hit exactly this): merge_tiles() can succeed -- the
    # merged NetCDF is really written to disk -- while the SEPARATE
    # manifest-writing step below still fails (its own real failure
    # mode: Manifest.write() opens in exclusive-create mode and refuses
    # to overwrite a stale manifest from an earlier run -- see the
    # tiles/ and stale-manifest cleanup added above this same day).
    # One shared try/except used to null out merged_nc_path on EITHER
    # failure, so RUN_SUMMARY.md wrongly reported "not written" for a
    # file that was actually sitting on disk the whole time.
    try:
        merge_tiles(nc_paths, merged_nc_path, roles["rad_l1b"])
    except BaseException as _exc:
        # UPDATED 2026-12-16: merge_tiles() used to raise SystemExit (a
        # BaseException, same pattern as every failure site in
        # run_tile_rt.py) whenever nc_paths was empty -- added
        # 2026-12-10 after Sebastian's first real test run hit exactly
        # this (all 5 tiles landed in the camera/radiometer granule-edge
        # gap at the start of the pass), and without this try/except,
        # that SystemExit used to abort main() before RUN_SUMMARY.md was
        # ever written, discarding the one artifact that would have
        # explained why every tile failed. As of 2026-12-16, nc_paths
        # being empty is no longer an error at all (see merge_tiles()'s
        # own docstring) -- a real merged file, all-_FillValue, is
        # written either way. This try/except stays as a genuine safety
        # net for anything else unexpected (a malformed rad_l1b file,
        # etc.), just no longer for that specific, now-expected case.
        merge_error = _exc
        merged_nc_path = None
        print("\n!! could not produce a merged orbit output: %r -- "
              "writing RUN_SUMMARY.md anyway so the per-tile tally "
              "above isn't lost" % (_exc,))

    if merge_error is None:
        try:
            # One output manifest for the one orbit-level L2 file (added
            # 2026-12-09, Sebastian: SDC expects exactly one manifest
            # alongside one L2 deliverable, not the N per-tile manifests
            # under tiles/, which are scratch/debug artifacts of reusing
            # run_dev_step1.py's single-tile driver per tile and are not
            # part of the delivery).
            #
            # 2026-12-16, per Gavin/SDC: a real Step-Function-triggered
            # run has to deliver into PROCESSING_PATH (an S3 prefix the
            # Batch job hands in as an env var), not leave everything
            # sitting in this container's local --out-dir, which
            # disappears the moment the task stops -- and the manifest
            # itself needs to list that S3 destination, not a local
            # path. When PROCESSING_PATH is unset (every local/
            # dockerized test so far, including this repo's own
            # run_docker_*.sh scripts), behavior is exactly as before
            # this fix: everything stays local.
            processing_path = os.environ.get("PROCESSING_PATH")
            nc_dest_path = (
                processing_path.rstrip("/") + "/" + os.path.basename(merged_nc_path)
                if processing_path else os.path.abspath(merged_nc_path))
            if processing_path:
                # Upload the merged NetCDF to S3 BEFORE add_files() below.
                # First real AWS run (2026-12-17) hit FileNotFoundError
                # here: add_files() requires the file to already exist at
                # the path it's given, and for an s3:// destination that
                # means it must already be uploaded there -- a local path
                # already exists on disk by this point (write_cf_cam /
                # merge_tiles already wrote it), but an s3:// one does not
                # until we actually PUT it, so the upload has to happen
                # first, not after add_files()/write() as before. Uses
                # cloudpathlib's own universal local-or-cloud path
                # interface via AnyPath -- the same one
                # run_aws_entrypoint.py already relies on for reading an
                # s3:// manifest -- rather than a libera_utils-specific
                # upload helper. write_bytes()/read_bytes() are the
                # lowest-common-denominator methods cloudpathlib
                # promises for every backend, picked over a possibly
                # version-specific upload_from()-style method.
                from cloudpathlib import AnyPath
                print("  uploading %s -> %s" % (merged_nc_path, nc_dest_path))
                with open(merged_nc_path, "rb") as _fh:
                    AnyPath(nc_dest_path).write_bytes(_fh.read())
            output_manifest = Manifest.output_manifest_from_input_manifest(manifest)
            output_manifest.add_files(nc_dest_path)
            merged_manifest_path = output_manifest.write(
                out_path=os.path.abspath(args.out_dir))
            print("Wrote orbit output manifest: %s" % merged_manifest_path)
            if processing_path:
                manifest_dest_path = (processing_path.rstrip("/") + "/"
                                      + os.path.basename(merged_manifest_path))
                print("  uploading %s -> %s" % (merged_manifest_path, manifest_dest_path))
                with open(merged_manifest_path, "rb") as _fh:
                    AnyPath(manifest_dest_path).write_bytes(_fh.read())
        except BaseException as _exc:
            merge_error = _exc
            print("\n!! could not write/upload the orbit output manifest: %r "
                  "-- writing RUN_SUMMARY.md anyway (the merged NetCDF above "
                  "WAS written successfully, at least locally)" % (_exc,))

    camera_track_csv = None
    camera_track_png = None
    camera_track_batch_csv = None
    camera_track_batch_timing = None
    camera_track_error = None
    try:
        print("\n=== camera_track_diagnostics(): one pass over every real "
              "camera frame in the granule (independent of the RT-tile "
              "stride/day-side selection above) ===")
        camera_track_records, camera_track_batch_timing = (
            run_tile_rt.camera_track_diagnostics(
                roles["cam_l1b"], max_frames=args.camera_track_max_frames,
                window_su=args.camera_track_window_su,
                window_sd=args.camera_track_window_sd))
        camera_track_batch_csv = run_tile_rt.write_camera_track_batch_timing_csv(
            camera_track_batch_timing,
            os.path.join(args.out_dir, "camera_track_batch_timing.csv"))
        if camera_track_records:
            camera_track_csv = run_tile_rt.write_camera_track_diagnostics_csv(
                camera_track_records,
                os.path.join(args.out_dir, "camera_track_diagnostics.csv"))
            camera_track_png = run_tile_rt.plot_camera_track_diagnostics(
                camera_track_records,
                os.path.join(args.out_dir, "camera_track_diagnostics.png"))
            print("Wrote camera track diagnostics: %s, %s, %s"
                  % (camera_track_csv, camera_track_png, camera_track_batch_csv))
        else:
            camera_track_error = "fewer than 2 usable camera frames -- nothing to compare"
    except BaseException as _exc:
        camera_track_error = repr(_exc)
        print("\n!! could not produce camera track diagnostics: %r -- "
              "writing RUN_SUMMARY.md anyway" % (_exc,))

    write_run_summary(track, day_idx, tile_results, roles, manifest_path,
                       merged_nc_path, merged_manifest_path, stats_path,
                       args.out_dir, args, merge_error=merge_error,
                       camera_track_csv=camera_track_csv,
                       camera_track_png=camera_track_png,
                       camera_track_batch_csv=camera_track_batch_csv,
                       camera_track_batch_timing=camera_track_batch_timing,
                       camera_track_error=camera_track_error,
                       coverage_stats=coverage_stats)

    if merge_error is not None:
        raise merge_error


if __name__ == "__main__":
    main()
