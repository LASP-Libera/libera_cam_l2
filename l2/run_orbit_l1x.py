#!/usr/bin/env python3
"""
l2/run_orbit_l1x.py

Task 1 of docs/L2A_validation_pipeline_dev.md: generalize the single-
tile L1X pipeline (fetch_proxy_scene.py -> build_l1x.py ->
build_input_manifest.py, already orchestrated per-tile by
run_full_pipeline.py) to run across every day-side tile of a full
orbit, and -- new, not built before this -- download the matching
cloud product (fetch_cloud_product.py) for each tile's radiance
candidate alongside it.

Modeled directly on run_orbit.py's own per-tile dispatch pattern (build
the near-nadir day-side track via pick_tile_overview, then walk it with
--stride/--skip-tiles/--max-tiles), reusing run_orbit.build_track() and
run_orbit.write_tile_pick_yml() UNCHANGED rather than re-deriving the
track. Where run_orbit.py subprocesses run_dev_step1.py per tile, this
script instead calls run_full_pipeline.py's own per-tile step functions
IN-PROCESS (find_and_download_candidate, build_l1x_file, the BRDF
auto-fetch, build_manifest) -- same functions, same per-tile BRDF/
manifest logic, just without run_full_pipeline.py's own step 4 (running
RT against the tile) -- that is task 2, deliberately NOT done here (see
docs/L2A_validation_pipeline_dev.md: "Task 2 (after task 1): run L2
against L1X").

Per tile this produces:
  - an L1X file (build_l1x.py, nadir-stripe-only by default)
  - a matching cloud-product file (fetch_cloud_product.py; see that
    module's docstring for the mask-vs-prop/MODIS-vs-VIIRS choice and
    what is still UNVERIFIED about the VIIRS product names/collection)
  - a BRDF file for the proxy date (fetch_brdf.py, auto-fetched once per
    distinct proxy date; NOT de-duplicated across tiles here -- see
    "Known gaps" below)
  - a fresh per-tile input manifest (build_input_manifest.py's Manifest
    logic) pointing at that tile's own L1X file

...and an orbit-level ledger (<out-dir>/orbit_l1x_log.jsonl) recording,
per tile: the picked candidate, and the L1X/cloud-product/manifest
paths (or None + why, for a tile that failed) -- modeled on
run_full_pipeline.py's own proxy_run_log.jsonl, one line per tile
instead of one line per standalone run. A tile's failure does NOT abort
the orbit (same resilience convention as run_orbit.py's run_one_tile):
it is logged and skipped, so one bad MODIS lookup doesn't lose the rest
of an overnight run.

**MODIS-only for a REAL L1X build, even after 2026-12-08's VIIRS-download
update.** fetch_proxy_scene.py's candidate search/download now supports
both --instrument modis and --instrument viirs (tags ported from the
working ~/projects/arcsix_lagrange_tracking implementation). BUT
build_l1x_file() below (via inspect_proxy_scene.inspect_crop ->
libcam.modis.ModisGeo/ModisL1B) can only read MODIS's HDF-EOS5 swath
layout -- a VIIRS VNP02MOD/VNP03MOD file has a different internal
schema and fails there with a KeyError, not a silent misread, but it
does fail. So --radiance-instrument viirs is NOT yet a working L1X path
end to end; it downloads real VIIRS files (useful on its own -- you can
inspect them, verify EARTHDATA_TOKEN/er3t connectivity for VIIRS through
this codebase) but build_l1x_file() will raise once it gets there. A
VIIRS-capable L1X build needs either a new libcam.viirs reader (mirror
libcam.modis's approach against VIIRS's geolocation_data/observation_data
groups) or reusing er3t's own viirs_03/viirs_l1b -- if the latter, call
viirs_l1b with f03=None, auto_mask=False, same as arcsix_lagrange_tracking
does, to dodge its two known upstream bugs (see that repo's
LAGRANGE_ER3T_PATCH.md). Not attempted here -- real follow-up work, not
a quick wire-up.

This script defaults --cloud-instrument to match --radiance-instrument
(so the cloud-product granule comes from the SAME swath as whatever
radiance got spliced in, which is the only way task 3's comparison is
self-consistent) -- pass --cloud-instrument explicitly only if you
deliberately want a cross-instrument comparison, a different, weaker
validation than same-swath.

**Known gaps, not addressed here:**
  - Per-tile proxy_imagery/cloud_product downloads are NOT de-duplicated
    across tiles even when adjacent tiles' search windows overlap (each
    tile gets its own scratch subdirectory, same isolation convention
    run_orbit.py uses for RT output -- just not bandwidth-optimal here).
    Worth revisiting given task 1 step 4's own bandwidth/overnight-job
    concern, but not fixed in this first pass.
  - The archived L2 product only ever carries aggregated, radiometer-
    footprint-scale cam_cloud_fraction -- no per-camera-pixel detection
    record. That is a task 2/3 design question (see
    fetch_cloud_product.py's own docstring), not something this script
    can address by itself.

**This script is UNTESTED as of 2026-12-08** -- no EARTHDATA_TOKEN,
network, or the libera_utils/er3t/netCDF4 dependency stack were
available where it was written. Run a small --max-tiles test (as
run_orbit.py's own module docstring recommends for the RT side) before
trusting it with a full overnight orbit.

Usage
-----
    # quick test: 3 day-side tiles, default MODIS radiance + matching
    # MODIS cloud mask
    python l2/run_orbit_l1x.py \\
        --input-manifest l2/data/LIBERA_INPUT_MANIFEST_....json \\
        --out-dir l2/data/l1x_orbit --max-tiles 3

    # full orbit, cloud PROPERTIES product instead of just the mask
    python l2/run_orbit_l1x.py \\
        --input-manifest l2/data/LIBERA_INPUT_MANIFEST_....json \\
        --out-dir l2/data/l1x_orbit --cloud-family prop
"""
import argparse
import datetime
import json
import os
import sys

import numpy as np

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
if _THIS_DIR not in sys.path:
    sys.path.insert(0, _THIS_DIR)

import run_dev_step1                             # noqa: E402
import run_orbit                                  # noqa: E402  (build_track, write_tile_pick_yml -- reused, unchanged)
import run_full_pipeline as rfp                   # noqa: E402  (per-tile step 1/2/3 functions)
import fetch_cloud_product as fcp                 # noqa: E402
import fetch_brdf                                 # noqa: E402
from libera_utils import Manifest                 # noqa: E402

DEFAULT_OUT_DIR = "l2/data/l1x_orbit"
LOG_FILENAME = "orbit_l1x_log.jsonl"


class _Args:
    """A tiny stand-in for run_full_pipeline.py's own argparse Namespace
    -- its step functions (find_and_download_candidate, build_l1x_file,
    build_manifest) read particular attributes off `args`, and
    reproducing that exact attribute set in one plain object here (vs.
    re-deriving each step's logic) keeps this script from silently
    drifting out of sync with run_full_pipeline.py's own per-tile
    behavior. Built fresh per tile (tile_pick path and l1x/manifest
    output dirs vary tile-to-tile; everything else is this script's own
    CLI passthrough)."""

    def __init__(self, **kw):
        self.__dict__.update(kw)


def build_tile_args(top, tile_pick_yml, tile_out_dir, cam_l1b, rad_l1b, era5):
    return _Args(
        tile_pick=tile_pick_yml,
        l2_cam_root=top.l2_cam_root,
        instrument=top.radiance_instrument,
        proxy_date=None,            # always the tile's OWN time_utc -- this
                                     # is a full-orbit real-geometry run, not
                                     # a --proxy-date substitution experiment
        search_window_min=top.search_window_min,
        download_index=None,        # always auto-pick (geometry-closest) --
                                     # no human in the loop across a whole orbit
        proxy_out_dir=os.path.join(tile_out_dir, "proxy_imagery"),
        cam_l1b=cam_l1b, rad_l1b=rad_l1b, era5=era5,
        brdf_land=None, no_brdf_auto_fetch=top.no_brdf_auto_fetch,
        window_s=top.window_s, scan_pad_s=top.scan_pad_s,
        proxy_tile_km=top.proxy_tile_km, band=top.band,
        components=top.components, table_dir=None,
        l1x_out=None, manifest_out_dir=os.path.join(tile_out_dir, "manifest"),
        no_checksum_cache=top.no_checksum_cache,
    )


def run_one_tile(top, roles, track, i, tile_out_dir):
    """Does this tile's share of task 1: radiance candidate search +
    download, matching cloud-product download, BRDF auto-fetch, L1X
    build, fresh per-tile manifest. Returns a dict for the orbit log;
    never raises -- every failure is caught, logged, and returns with
    the remaining fields set to None so one bad tile doesn't stop the
    orbit (same convention as run_orbit.py's own run_one_tile)."""
    os.makedirs(tile_out_dir, exist_ok=True)
    tile_pick_yml = os.path.join(tile_out_dir, "tile_pick.yml")
    run_orbit.write_tile_pick_yml(track, i, tile_pick_yml)

    record = dict(track_index=int(i), time_utc=str(track["time_utc"][i]),
                 lat=float(track["lat"][i]), lon=float(track["lon"][i]),
                 sza_deg=float(track["sza"][i]),
                 tile_out_dir=tile_out_dir,
                 candidate=None, cloud_product=None, brdf=None,
                 l1x_path=None, manifest_path=None, error=None)

    tile_args = build_tile_args(top, tile_pick_yml, tile_out_dir,
                               roles["cam_l1b"], roles["rad_l1b"], roles["era5"])

    try:
        (modis_geo, modis_l1b, tile_pick, t_center, had_time,
         chosen) = rfp.find_and_download_candidate(tile_args)
    except Exception as exc:
        record["error"] = "radiance candidate search/download: %r" % exc
        print("  !! tile %d: %s -- skipping (no L1X this tile)" % (i, record["error"]))
        return record

    record["candidate"] = dict(
        satellite=chosen.get("satellite"), filename_tag=chosen.get("filename_tag"),
        granule_dt=str(chosen.get("granule_dt")), vza_deg=chosen.get("vza_deg"),
        sza_deg=chosen.get("sza_deg"))
    proxy_tag = t_center.strftime("%Y%m%dT%H%M")

    # New vs. run_full_pipeline.py: the matching cloud product, from the
    # SAME satellite/granule as the radiance candidate just picked (see
    # module docstring on why --cloud-instrument defaults to match
    # --radiance-instrument).
    cloud_instrument = top.cloud_instrument or top.radiance_instrument
    cloud_path = fcp.fetch_cloud_product(
        chosen["satellite"], cloud_instrument, chosen["filename_tag"],
        chosen["granule_dt"], family=top.cloud_family,
        out_dir=os.path.join(tile_out_dir, "cloud_product"),
        l2_cam_root=top.l2_cam_root, verbose=True)
    record["cloud_product"] = cloud_path
    if cloud_path is None:
        print("  !! tile %d: no matching cloud product (see message above) "
             "-- continuing anyway, this tile's L1X is still useful, it "
             "just has no task-3 comparison file" % i)

    try:
        l1x_path = rfp.build_l1x_file(tile_args, modis_geo, modis_l1b,
                                      tile_pick, proxy_tag)
    except Exception as exc:
        record["error"] = "build_l1x: %r" % exc
        print("  !! tile %d: build_l1x failed (%r) -- skipping" % (i, exc))
        return record
    record["l1x_path"] = l1x_path

    if not tile_args.no_brdf_auto_fetch:
        if t_center.date() >= fetch_brdf.VIIRS_JPSS1_LAUNCH_DATE:
            brdf_path = fetch_brdf.fetch_brdf_for_date(
                t_center.date(), l2_cam_root=top.l2_cam_root,
                out_dir=top.brdf_cache_dir, verbose=True)
            if brdf_path is not None:
                tile_args.brdf_land = brdf_path
                record["brdf"] = brdf_path
        else:
            print("  (tile %d: proxy date %s predates VIIRS/JPSS-1 launch -- "
                 "no real BRDF for this date, see fetch_brdf.py)"
                 % (i, t_center.date()))

    try:
        manifest_path = rfp.build_manifest(tile_args, l1x_path)
    except Exception as exc:
        record["error"] = "build_manifest: %r" % exc
        print("  !! tile %d: build_manifest failed (%r)" % (i, exc))
        return record
    record["manifest_path"] = manifest_path

    return record


def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input-manifest", required=True,
                  help="REAL orbit baseline manifest (cam_l1b/rad_l1b/era5) "
                       "-- same one run_orbit.py takes")
    p.add_argument("--l2-cam-root", default=run_dev_step1.DEFAULT_L2_CAM_ROOT)
    p.add_argument("--sza-max-deg", type=float, default=run_orbit.DEFAULT_SZA_MAX_DEG)
    p.add_argument("--out-dir", default=DEFAULT_OUT_DIR)
    p.add_argument("--stride", type=int, default=4,
                  help="same meaning as run_orbit.py's --stride")
    p.add_argument("--max-tiles", type=int, default=None,
                  help="process only the first N (post-stride) day-side "
                       "tiles -- use this for a quick test before "
                       "committing to a full orbit")
    p.add_argument("--skip-tiles", type=int, default=0)
    p.add_argument("--radiance-instrument", choices=["modis", "viirs"], default="modis",
                  help="--instrument passed to fetch_proxy_scene.py's per-"
                       "tile search/download. VIIRS download itself works "
                       "(as of 2026-12-08), but build_l1x_file() cannot yet "
                       "READ a VIIRS file (libcam.modis-only reader) -- "
                       "'viirs' here will download real files then fail at "
                       "the L1X-build step. See module docstring.")
    p.add_argument("--cloud-instrument", choices=["modis", "viirs"], default=None,
                  help="instrument for the matching cloud-product download "
                       "(default: same as --radiance-instrument, so the "
                       "cloud product comes from the SAME swath as the "
                       "spliced radiance -- see module docstring before "
                       "overriding this)")
    p.add_argument("--cloud-family", choices=["mask", "prop"], default="prop",
                  help="'prop' (default, VERIFIED): heritage MOD06/CLDPROP "
                       "cloud properties, includes its own mask-derived "
                       "flag. 'mask': heritage MOD35 cloud mask alone, "
                       "MODIS-only, UNVERIFIED (no VIIRS mask-alone tag -- "
                       "see fetch_cloud_product.py).")
    p.add_argument("--search-window-min", type=float, default=None)
    p.add_argument("--no-brdf-auto-fetch", action="store_true")
    p.add_argument("--brdf-cache-dir", default=fetch_brdf.DEFAULT_OUT_DIR)
    p.add_argument("--window-s", type=float, default=None)
    p.add_argument("--scan-pad-s", type=float, default=None)
    p.add_argument("--proxy-tile-km", type=float, default=None)
    p.add_argument("--band", type=int, default=None)
    p.add_argument("--components", default="nadir")
    p.add_argument("--no-checksum-cache", action="store_true")
    args = p.parse_args()

    # Pull proxy_radiance.py's/inspect_proxy_scene.py's own defaults for
    # the four knobs above when not given, same values run_full_pipeline.py's
    # own argparse defaults use -- read off rfp's already-imported pr/ips
    # modules rather than importing them a second time here just for four
    # constants.
    if args.window_s is None:
        args.window_s = rfp.pr.DEFAULT_WINDOW_S
    if args.scan_pad_s is None:
        args.scan_pad_s = rfp.pr.DEFAULT_SCAN_PAD_S
    if args.proxy_tile_km is None:
        args.proxy_tile_km = rfp.ips.DEFAULT_TILE_KM
    if args.band is None:
        args.band = rfp.ips.MODIS_BAND

    manifest_path = os.path.abspath(args.input_manifest)
    manifest = Manifest.from_file(manifest_path)
    roles = run_dev_step1.classify_manifest_files(manifest)

    track = run_orbit.build_track(roles, args.l2_cam_root, args.sza_max_deg)

    day_idx = np.flatnonzero(track["is_day"])[::args.stride]
    if args.skip_tiles:
        day_idx = day_idx[args.skip_tiles:]
    if args.max_tiles is not None:
        day_idx = day_idx[:args.max_tiles]
    print("\n=== full-orbit L1X generation: %d tile(s) (stride=%d%s%s), "
         "radiance=%s, cloud=%s/%s ===" % (
        len(day_idx), args.stride,
        ", skip_tiles=%d" % args.skip_tiles if args.skip_tiles else "",
        ", max_tiles=%d" % args.max_tiles if args.max_tiles is not None else "",
        args.radiance_instrument,
        args.cloud_instrument or args.radiance_instrument, args.cloud_family))

    os.makedirs(args.out_dir, exist_ok=True)
    log_path = os.path.join(args.out_dir, LOG_FILENAME)
    scratch_root = os.path.join(args.out_dir, "tiles")

    n_ok = 0
    with open(log_path, "a") as logf:
        for k, i in enumerate(day_idx):
            print("\n--- tile %d/%d (track index %d, %s, sza=%.2f) ---"
                 % (k + 1, len(day_idx), i, track["time_utc"][i], track["sza"][i]))
            tile_out_dir = os.path.join(scratch_root, "tile_%04d" % i)
            record = run_one_tile(args, roles, track, i, tile_out_dir)
            record["run_utc"] = datetime.datetime.now(datetime.timezone.utc).isoformat()
            logf.write(json.dumps(record) + "\n")
            logf.flush()
            if record["l1x_path"] is not None and record["manifest_path"] is not None:
                n_ok += 1

    print("\n=== done: %d/%d tile(s) produced a full L1X + manifest "
         "(see %s for every tile's detail, including failures) ==="
         % (n_ok, len(day_idx), log_path))


if __name__ == "__main__":
    main()
