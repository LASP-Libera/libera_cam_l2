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
import glob
import os
import subprocess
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
from libera_utils import Manifest  # noqa: E402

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


def run_one_tile(manifest_path, tile_pick_yml, tile_out_dir, niter, ncpu):
    """Subprocess-invokes the EXISTING, unchanged, already-validated
    single-tile pipeline -- the same command Sebastian ran by hand
    yesterday, just with --tile-pick/--l2-output-dir/--out pointed at
    this step's own scratch files, so N tiles' outputs never collide."""
    os.makedirs(tile_out_dir, exist_ok=True)
    cmd = [sys.executable, os.path.join(_THIS_DIR, "run_dev_step1.py"),
           "--input-manifest", manifest_path,
           "--tile-pick", tile_pick_yml,
           "--write-l2-output", "--pad-to-orbit",
           "--l2-output-dir", tile_out_dir,
           "--out", os.path.join(tile_out_dir, "dev_step1_result.yml")]
    if niter is not None:
        cmd += ["--niter", str(niter)]
    if ncpu is not None:
        cmd += ["--ncpu", str(ncpu)]
    print("  -> %s" % " ".join(cmd))
    result = subprocess.run(cmd, cwd=_REPO_ROOT)
    if result.returncode != 0:
        print("  !! tile at %s failed (returncode=%d) -- skipping, this "
              "stretch stays fill-valued in the merged output"
              % (tile_pick_yml, result.returncode))
        return None
    matches = sorted(glob.glob(os.path.join(tile_out_dir, "LIBERA_*CF-CAM*.nc")))
    if not matches:
        print("  !! no CF-CAM NetCDF found in %s -- skipping" % tile_out_dir)
        return None
    return matches[-1]


def merge_tiles(nc_paths, out_path):
    """Each nc_paths entry is one tile's own full-orbit-padded CF-CAM
    file -- same RADIOMETER_TIME length and geometry every time, since
    every tile's run read the SAME rad_l1b (see
    write_cf_cam_output.build_cf_cam_arrays_padded's docstring). Only the
    camera-derived fields in _MERGE_VARS differ per tile, each real only
    at that tile's own 'inside' footprints. Unions those non-fill rows
    together; a row more than one tile claims (shouldn't happen for
    non-overlapping tiles -- printed as a warning if it does) goes to
    whichever tile comes LAST in nc_paths."""
    if not nc_paths:
        raise SystemExit("merge_tiles(): no successful tiles to merge -- "
                          "nothing written. Check the per-tile output above "
                          "for why each one failed.")

    with netCDF4.Dataset(nc_paths[0], "r") as ds0:
        n = ds0.dimensions["RADIOMETER_TIME"].size
        base = {"radiometer_time": ds0.variables["radiometer_time"][:].copy()}
        for name in _PASSTHROUGH_VARS:
            base[name] = ds0.variables[name][:].copy()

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
        tvar = ds.createVariable("radiometer_time", "i8", ("RADIOMETER_TIME",))
        tvar.units = "nanoseconds since 1958-01-01"
        tvar.calendar = "standard"
        tvar.long_name = ("Time of each measurement (UTC) against a base "
                           "reference of the CCSDS Epoch (January 1, 1958).")
        tvar[:] = base["radiometer_time"]
        for name in _PASSTHROUGH_VARS:
            var = ds.createVariable(name, "f4", ("RADIOMETER_TIME",),
                                     fill_value=np.float32(-999.0))
            var[:] = base[name]
        for v in _MERGE_VARS:
            dtype = "u2" if "pixels" in v else "f4"
            var = ds.createVariable(v, dtype, ("RADIOMETER_TIME",),
                                     fill_value=_FILL_BY_VAR[v])
            var[:] = merged[v]
        qvar = ds.createVariable("Quality_Flag", "u4", ("RADIOMETER_TIME",))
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
    p.add_argument("--skip-tiles", type=int, default=0,
                   help="skip the first N (post-stride) day-side tiles "
                        "before applying --max-tiles -- e.g. the radiometer "
                        "L1B can start recording several minutes before the "
                        "camera L1B does, so the very first tiles in a track "
                        "may have zero camera coverage by construction; use "
                        "this to jump past a known gap for a quick test "
                        "(2026-12-08, Sebastian)")
    args = p.parse_args()

    manifest_path = os.path.abspath(args.input_manifest)
    manifest = Manifest.from_file(manifest_path)
    roles = run_dev_step1.classify_manifest_files(manifest)

    track = build_track(roles, args.l2_cam_root, args.sza_max_deg)

    day_idx = np.flatnonzero(track["is_day"])[::args.stride]
    if args.skip_tiles:
        day_idx = day_idx[args.skip_tiles:]
    if args.max_tiles is not None:
        day_idx = day_idx[:args.max_tiles]
    print("\n=== running %d tile(s) (stride=%d%s%s) ===" % (
        len(day_idx), args.stride,
        ", skip_tiles=%d" % args.skip_tiles if args.skip_tiles else "",
        ", max_tiles=%d" % args.max_tiles if args.max_tiles is not None else ""))

    scratch_root = os.path.join(args.out_dir, "tiles")
    nc_paths = []
    for k, i in enumerate(day_idx):
        print("\n--- tile %d/%d (track index %d, %s, sza=%.2f) ---"
              % (k + 1, len(day_idx), i, track["time_utc"][i], track["sza"][i]))
        tile_out_dir = os.path.join(scratch_root, "tile_%04d" % i)
        tile_pick_yml = os.path.join(tile_out_dir, "tile_pick.yml")
        os.makedirs(tile_out_dir, exist_ok=True)
        write_tile_pick_yml(track, i, tile_pick_yml)
        nc_path = run_one_tile(manifest_path, tile_pick_yml, tile_out_dir,
                                args.niter, args.ncpu)
        if nc_path is not None:
            nc_paths.append(nc_path)

    merged_nc_path = os.path.join(args.out_dir, "LIBERA_L2_CF-CAM_ORBIT_merged.nc")
    merge_tiles(nc_paths, merged_nc_path)

    # One output manifest for the one orbit-level L2 file (added
    # 2026-12-09, Sebastian: SDC expects exactly one manifest alongside
    # one L2 deliverable, not the N per-tile manifests under tiles/,
    # which are scratch/debug artifacts of reusing run_dev_step1.py's
    # single-tile driver per tile and are not part of the delivery).
    output_manifest = Manifest.output_manifest_from_input_manifest(manifest)
    output_manifest.add_files(os.path.abspath(merged_nc_path))
    merged_manifest_path = output_manifest.write(out_path=os.path.abspath(args.out_dir))
    print("Wrote orbit output manifest: %s" % merged_manifest_path)


if __name__ == "__main__":
    main()
