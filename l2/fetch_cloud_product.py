"""
l2/fetch_cloud_product.py

Task 1, step 2 of the L1X full-orbit dev plan (see
docs/L2A_validation_pipeline_dev.md): for a proxy-radiance candidate
granule already picked by fetch_proxy_scene.py (same satellite,
filename_tag, granule_dt), download the matching HERITAGE CLOUD
PRODUCT for that exact granule -- so our own L2 cloud-fraction
retrieval can later be compared against an independent product at the
SAME time/place the proxy radiance came from (l2/run_orbit_l1x.py does
this once per tile, alongside the radiance fetch; the comparison script
itself is task 3, not here).

Two distinct heritage product families exist (both descend from the
MODIS atmosphere-team algorithms and both are served from NASA's LAADS
DAAC the same way fetch_proxy_scene.py already downloads MOD02/MOD03):

  - "prop" (DEFAULT, and the only VERIFIED option) -- heritage MOD06
    cloud (top/optical/microphysical) properties: cloud-top pressure/
    height/temperature, optical thickness, effective radius, phase,
    ..., AND a cloud-mask-derived flag of its own (built ON TOP of the
    mask product, not instead of it). Tags below are ported 2026-12-08
    from ~/projects/arcsix_lagrange_tracking/lagrange_tracking/
    satellite.py's `_VIIRS_DATASET`/`_MODIS_DATASET` -- a working
    implementation that downloads these exact products today (see that
    module's own docstring: "Both MODIS ... and VIIRS ... are wired
    up"). NOAA-21's VIIRS tag is flagged there as "not independently
    confirmed" (er3t's own dataset registry had it commented out as
    "not available yet") -- try it, but that tag is the first thing to
    check if a NOAA-21 fetch 404s.
      MODIS:  MOD06_L2 / MYD06_L2                 (collection 61)
      VIIRS:  CLDPROP_L2_VIIRS_SNPP/NOAA20/NOAA21  (collection 5111)

  - "mask" (MODIS only, UNVERIFIED) -- heritage MOD35 cloud mask alone:
    per-pixel mask + confidence (confident-clear / probably-clear /
    probably-cloudy / confident-cloudy), no optical/top properties.
    Lighter than "prop" if all you want is the mask, but
    arcsix_lagrange_tracking never uses this product (it goes straight
    to MOD06/CLDPROP, which already carries mask info), so -- unlike
    "prop" -- this path is NOT confirmed against a real download.
      MODIS:  MOD35_L2 / MYD35_L2    (collection 61, same collection as
              fetch_proxy_scene.py's already-proven MOD03/MOD02HKM)
      VIIRS:  not implemented -- no verified CLDMSK-alone tag found;
              use --family prop for VIIRS (it already carries the mask).

Sebastian asked (2026-12-08) whether a heritage CLDPROP-equivalent
exists -- yes, and (per the above) it is now a VERIFIED default here,
not a guess the way this module's first draft had it.

**Known gap, not addressed here (Sebastian, 2026-12-08):** our own
archived L2 output only ever carries the aggregated, radiometer-
footprint-scale cam_cloud_fraction -- the per-camera-pixel cloud/clear
detections that fed each footprint's CF are not retained anywhere in
the archived product today (see write_cf_cam_output.py / run_tile_rt.py
-- out of scope for this module). Sebastian's resolution (2026-12-08):
carry pixel-level cloud detections in the new L1Y-at-camera-scale
diagnostic output (task 2) alongside the clear-sky SHDOM radiance --
both our own per-pixel retrieval AND this script's own external
product, projected onto the same camera/L1X pixel grid. That only
makes sense once our retrieval runs on L1X rather than real/dark L1B
(Sebastian's own point) -- see docs/L2A_validation_pipeline_dev.md's
status section for the fuller writeup; not built here, this module
only fetches the comparison file.

Usage
-----
    # after fetch_proxy_scene.py (or run_full_pipeline.py) has already
    # picked a candidate dict (satellite, filename_tag, granule_dt) --
    # this module is meant to be called in-process (see
    # run_orbit_l1x.py), but also works standalone given those three
    # fields on the command line:
    python l2/fetch_cloud_product.py --satellite aqua \\
        --filename-tag A2026193.0325 --granule-dt 2026-07-12T03:25:00 \\
        --instrument modis --family prop
"""
import argparse
import datetime
import os
import sys

_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
if _THIS_DIR not in sys.path:
    sys.path.insert(0, _THIS_DIR)

import fetch_proxy_scene as fps  # noqa: E402  (_add_l2_cam_to_path, _download_or_find_cached)

DEFAULT_L2_CAM_ROOT = fps.DEFAULT_L2_CAM_ROOT
DEFAULT_OUT_DIR = "l2/data/cloud_product"

# --- MODIS side: same collection fetch_proxy_scene.py already uses for
# MOD03/MOD02HKM, so this carries over with lower risk than the VIIRS
# side below. "prop" (MOD06_L2) confirmed via arcsix_lagrange_tracking;
# "mask" (MOD35_L2) is this module's own addition, unverified. ---
MODIS_COLLECTION = fps.MODIS_COLLECTION  # "61" as of this writing
MODIS_DATASET_MASK = MODIS_COLLECTION + "/{prefix}35_L2"
MODIS_DATASET_PROP = MODIS_COLLECTION + "/{prefix}06_L2"

# --- VIIRS side: ported from arcsix_lagrange_tracking/lagrange_tracking/
# satellite.py's _VIIRS_DATASET (2026-12-08) -- collection 5111 for every
# satellite's cloud product (unlike the geo/L1B radiance products, whose
# collections DO vary per satellite -- see fetch_proxy_scene.py's own
# VIIRS_DATASET). NOAA-21 flagged there as not independently confirmed. ---
VIIRS_COLLECTION_PROP = "5111"
VIIRS_SHORT_NAME_PROP = {
    "snpp": "CLDPROP_L2_VIIRS_SNPP",
    "noaa20": "CLDPROP_L2_VIIRS_NOAA20",
    "noaa21": "CLDPROP_L2_VIIRS_NOAA21",  # unconfirmed, see module docstring
}


def dataset_tag_for(instrument, family, satellite):
    """-> (dataset_tag, glob_prefix, ext). glob_prefix/ext feed
    fetch_proxy_scene.py's _download_or_find_cached() cache-glob
    fallback unchanged (ext matters: MODIS HDF4 is .hdf, VIIRS/CLDPROP
    is netCDF4 .nc -- see that function's own 2026-12-08 ext= note)."""
    if instrument == "modis":
        prefix = "MYD" if satellite == "aqua" else "MOD"
        if family == "mask":
            return MODIS_DATASET_MASK.format(prefix=prefix), "%s35_L2" % prefix, "hdf"
        return MODIS_DATASET_PROP.format(prefix=prefix), "%s06_L2" % prefix, "hdf"
    if instrument == "viirs":
        if family != "prop":
            raise SystemExit(
                "fetch_cloud_product: --family mask has no verified VIIRS "
                "tag (see module docstring) -- use --family prop for VIIRS.")
        short_name = VIIRS_SHORT_NAME_PROP.get(satellite)
        if short_name is None:
            raise SystemExit("No VIIRS cloud-product short_name known for "
                             "satellite=%r (have: %s)"
                             % (satellite, sorted(VIIRS_SHORT_NAME_PROP)))
        return "%s/%s" % (VIIRS_COLLECTION_PROP, short_name), short_name, "nc"
    raise SystemExit("instrument must be 'modis' or 'viirs', got %r" % instrument)


def fetch_cloud_product(satellite, instrument, filename_tag, granule_dt,
                        family="prop", out_dir=DEFAULT_OUT_DIR,
                        l2_cam_root=DEFAULT_L2_CAM_ROOT, verbose=True):
    """Download (or find already-cached) the `family` ("prop", default,
    or "mask", MODIS-only) cloud product for the exact granule described
    by (satellite, filename_tag, granule_dt) -- the same three fields
    fetch_proxy_scene.find_candidates()/download_modis_candidate()/
    download_viirs_candidate() already carry for the RADIANCE candidate,
    so a caller that just picked a radiance granule can pass its
    candidate dict straight through (see run_orbit_l1x.py).

    Soft-fails: returns None (after printing why) rather than raising,
    same convention as fetch_brdf.fetch_brdf_for_date() -- a tile whose
    cloud-product download fails should not abort the whole orbit run;
    it just has no comparison target for task 3 later.
    """
    fps._add_l2_cam_to_path(l2_cam_root)
    try:
        from er3t.util import download_laads_https  # noqa: F401  (import-checked)
    except Exception as exc:
        if verbose:
            print("fetch_cloud_product: er3t not importable (%r) -- "
                 "check --l2-cam-root" % exc)
        return None

    try:
        dataset_tag, glob_prefix, ext = dataset_tag_for(instrument, family, satellite)
    except SystemExit as exc:
        if verbose:
            print("fetch_cloud_product: %s" % exc)
        return None

    os.makedirs(out_dir, exist_ok=True)
    try:
        files = fps._download_or_find_cached(
            granule_dt, dataset_tag, filename_tag, glob_prefix, out_dir,
            verbose=verbose, ext=ext)
    except Exception as exc:
        if verbose:
            print("fetch_cloud_product: download failed for %s %s (%r) -- "
                 "this tile will have no %s cloud-product comparison file. "
                 "If this is a 404/dataset-not-found, the collection/short-"
                 "name constants in this module likely need fixing -- see "
                 "its module docstring." % (dataset_tag, filename_tag, exc, family))
        return None

    if not files:
        if verbose:
            print("fetch_cloud_product: no file returned for %s %s (dataset "
                 "%s may not exist/be named as assumed here -- see module "
                 "docstring)" % (satellite, filename_tag, dataset_tag))
        return None
    return files[0]


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--satellite", required=True,
                  help="e.g. aqua/terra (modis) or snpp/noaa20/noaa21 (viirs)")
    p.add_argument("--instrument", choices=["modis", "viirs"], default="modis")
    p.add_argument("--family", choices=["mask", "prop"], default="prop")
    p.add_argument("--filename-tag", required=True,
                  help="e.g. 'A2026193.0325' -- same tag "
                       "fetch_proxy_scene.find_candidates() returns")
    p.add_argument("--granule-dt", required=True,
                  help="ISO datetime of the granule, e.g. "
                       "'2026-07-12T03:25:00'")
    p.add_argument("--out-dir", default=DEFAULT_OUT_DIR)
    p.add_argument("--l2-cam-root", default=DEFAULT_L2_CAM_ROOT)
    return p.parse_args()


def main():
    args = parse_args()
    granule_dt = datetime.datetime.fromisoformat(args.granule_dt)
    path = fetch_cloud_product(
        args.satellite, args.instrument, args.filename_tag, granule_dt,
        family=args.family, out_dir=args.out_dir,
        l2_cam_root=args.l2_cam_root, verbose=True)
    if path is None:
        raise SystemExit("Could not get a %s cloud product for %s %s -- see "
                         "messages above." % (args.family, args.satellite,
                                              args.filename_tag))
    print("\nWrote/found cloud product: %s" % path)


if __name__ == "__main__":
    main()
