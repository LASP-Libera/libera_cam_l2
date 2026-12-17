#!/usr/bin/env python3
"""Interactive orbit quicklook for hand-picking a dev-step-1 tile (Sebastian,
2026-10-20/21).

v1 plotted every (strided) radiometer footprint across the whole swath,
flooding the map. v2 reduced the swath per ~5.5 s scan cycle to three thin
traces (center/left/right). v3 fixed a NaN-driven cartopy crash and added
Latitude + land/ocean panels. v4 (this version), per feedback after v3:

- **Dropped the left/right swath envelope entirely.** Only the near-nadir
  ("center", min-VZA-per-scan-cycle) track is computed and plotted now --
  simpler maps, same SZA color scale as before.
- **Added click-to-pick on the three map panels themselves**, not just the
  bottom time-series panels. A click on any of the three Orthographic
  views is inverse-projected back to lon/lat (via that panel's own
  projection) and matched to the nearest near-nadir track point by
  great-circle distance. Both click paths (map or bottom panel) go
  through the same pick/save/close logic.
- **Added a color-coded link between the three maps and the bottom
  panels.** Each map gets its own accent color (title text + a colored
  globe border); the near-nadir track crosses in and out of that map's
  visible hemisphere (great-circle angle < 90 deg from the map's center
  point) one or more separate times as the orbit progresses -- each such
  pass is drawn as its own short horizontal bar, in that map's color, in
  a row stacked near the top of all three bottom panels (v7: v6 wrongly
  joined every visible pass into a single min-to-max span; now each
  contiguous in-view segment gets its own bar).

- **--time-start/--time-end (2026-12-10, Sebastian: "too crowded, too many
  orbits to pick anything meaningful")**: the 0.15/0.5/0.85 three-map split
  above was designed assuming --rad-l1b spans roughly one orbital pass
  (~4 hr) -- the three maps then show the beginning/middle/end of that
  ONE pass. Pointed at a full 24h RAD-4CH granule instead (as of the
  V0-4-1/V0-6-1 switch to real full-day data), those same three fractions
  just land on three arbitrary full-disk snapshots, each crossed by
  ~10+ separate orbit passes -- nothing wrong with the pick logic, the
  script just never had a reason to restrict itself to a sub-window
  before. These two new, optional flags restrict the loaded RAD-4CH
  track to a real UTC sub-window BEFORE reduce_to_center_track() ever
  runs, so the three-map split goes back to showing one pass's
  beginning/middle/end again. Omit both for the old full-file behavior
  (unchanged, still the right default for an already-short granule).

- **Fixed three-longitude maps + SZA<85 highlighting (2026-12-10, same
  day, Sebastian's actual fix for the crowding, superseding the
  time-window flags above as the default view -- those flags still work,
  for narrowing the bottom time-series panels' time range, but no longer
  drive where the three maps are centered)**: the real problem with
  0.15/0.5/0.85 wasn't the time split, it was centering each map ON THE
  ORBIT TRACK at all -- "we wanted to look at the globe from three
  different sides" is a property of the GLOBE, not of which orbit pass
  happens to be nearby in the track array. The three maps are now fixed
  at central_longitude = 0, +120, -120 deg (central_latitude = 0, the
  equator) -- three evenly-spaced, always-the-same views of the globe,
  independent of granule length. Each map also now only highlights (color
  by SZA, as before) the SZA < 85 deg points -- the day/usable subset --
  with the full track still drawn underneath as a thin light-gray scatter
  for context (not a connected line: at this point density -- one point
  per ~5.5s scan cycle, so tens of thousands across a full day -- a thin
  scatter reads as a continuous trace anyway, and a real connected line
  would draw ugly spurious segments across the whole globe every time the
  track crosses the +/-180 deg antimeridian). Map clicks now snap to the
  nearest SZA<85 point only (the bottom time-series panels' click
  behavior is unchanged -- those were never the crowding complaint).

- **--cam-l1b camera-coverage awareness (2026-12-10, same day --
  discovered the hard way: a pick with a perfect 0.00 km/VZA~0 radiometer
  match still gave "zero pooled camera pixels" downstream)**: the camera
  doesn't record on the night side at all (expected, confirmed by
  Sebastian -- it images reflected sunlight, nothing to capture in the
  dark), so it's off for a real, recurring chunk of every orbit. Measured
  directly against the real V0-4-1 granule: 44 such gaps, most ~34.6 min
  long recurring roughly once per orbit (~101 min period), totaling
  32.8% of a 24h granule with no camera frames at all. A ground site
  having a good SZA (sunlit) doesn't by itself guarantee the camera was
  past its own night-side-off window at that exact orbit phase -- which
  is exactly how the earlier pick (SZA=16.9 deg, a perfect 0.00 km
  radiometer match) still landed on dead air. This script previously
  never looked at the camera file at all (deliberately, per the original
  module docstring -- 90+ GB is expensive to open). But CAMERA_TIME
  alone is a tiny 1-D array (one int64 per frame, ~12k frames/day) --
  cheap to read even from a huge granule, since nothing here touches any
  actual per-pixel field. The new, optional --cam-l1b flag reads JUST
  that array, derives the camera's own real contiguous recording windows
  (same >3x-nominal-cadence gap test used to characterize the V0-4-1
  file above), and (a) restricts the maps' clickable SZA<85 highlight to
  points ALSO inside a real camera recording window, and (b) shades the
  night-side gap periods on the bottom panels so they're visible, not
  just invisible by omission. Omit --cam-l1b for the old behavior
  (SZA<85 only, no camera-coverage check) -- useful if you don't have
  the (large) camera file handy and are OK re-discovering a gap via
  run_dev_step1.py's own new, clearer gap error instead.

- **Orbit-direction arrows (2026-12-11, Sebastian's working theory: the
  camera duty cycle might be INVERTED -- mostly ON on the night side,
  mostly OFF on the day side, with a few still-unexplained day-side
  survivors)**: a short black arrow is drawn at every near-equator
  crossing of the FULL track (ascending/descending node), tangent to the
  track's actual direction of travel at that point, highest zorder so
  it's never hidden under the SZA/camera-coverage dots. Lets you read
  ascending vs. descending directly off the map instead of inferring it.

Per-~5.5s-scan-cycle reduction and the NaN-geo-validity filter (~22% of
this granule's RAD-4CH samples are NaN -- the mechanism sweeps past the
Earth's limb into space once per rotation; see elevation_sweep_timing.py
from earlier this project) are unchanged from v3. The land/ocean flag
(reusing l2_cam's own EASE2 mask / `cam_l2.cld.read_surface_mask`
convention: -1=ocean, 0=land, -2=coast, 101=unclassified/fill) is also
unchanged, shown as point color on the SZA and Latitude panels.

The figure closes itself automatically right after a pick (briefly
flashing the picked point first, on all three maps plus a vertical line on
each bottom panel).

Deliberately does NOT open the camera L1B (90+ GB for this orbit) or
attempt a surface-reflectance panel. The separate automated criteria-based
finder (find_site.py, find_glint_geometry.py) stays the tool for "find me
a specific geometric condition"; this is for eyeballing a scene by hand.

Run on Sebastian's own machine (interactive matplotlib window required; do
NOT matplotlib.use('Agg') here).

Ported into libera_cam_l2 2026-11-03 (was libera-cam-proxy's
apps/l2/pick_tile_overview.py; no logic changed). Two defaults updated
for this standalone repo's self-containment, per the apps/l2 -> l2
cleanup: --l2-cam-root now defaults to this repo's own root (where
the EASE2 surface mask already lives at data/sample/surface_mask/,
symlinked per docs/GETTING_STARTED.md section 5b) instead of the
sibling l2_cam checkout; --rad-l1b/--era5 now default to this repo's
own DITL2 convention (data/DITL2/...), same as build_input_manifest.py,
instead of being required with no default.
"""
import argparse
import os

import numpy as np
import xarray as xr
import matplotlib.pyplot as plt
import matplotlib.path as mpath

try:
    import cartopy.crs as ccrs
    import cartopy.feature as cfeature
    HAS_CARTOPY = True
except ImportError:
    HAS_CARTOPY = False

try:
    import yaml
    HAS_YAML = True
except ImportError:
    HAS_YAML = False

# Canonical obs_id/Operational_Mode -> human name table (Sebastian's own
# "months ago" table -- libcam.util.util.OBS_ID_WFOV, NOT lost, just not
# previously wired into any per-run summary). Imported here rather than
# duplicated so a future table fix only has one place to make it.
from libcam.util.util import OBS_ID_WFOV  # noqa: E402

# The same per-frame field has been renamed across camera L1B versions
# (Camera_Operational_Mode -> Camera_Observation_ID, confirmed in
# elevation_sweep_timing.py's col_first() fallback) and the plain RAD-4CH
# L1B file calls its own copy just "Operational_Mode" with no prefix at
# all. Per Sebastian (2026-12-11): allow every name we have actually
# seen, rather than hardcoding one and breaking on the next rename.
CAMERA_OBS_ID_FIELDS = ("Camera_Observation_ID", "Camera_Operational_Mode")
RADIOMETER_OBS_ID_FIELDS = ("Radiometer_Observation_ID",
                            "Radiometer_Operational_Mode", "Operational_Mode")

# Default location of the static EASE2 land/ocean mask (see module
# docstring -- this is real global geography, not orbit-date-specific
# sample data, so it's fine to reuse directly for any orbit/granule).
# Repo-root-relative (same convention as fetch_brdf.py/fetch_proxy_scene.py/
# run_dev_step1.py's own DEFAULT_L2_CAM_ROOT) rather than assuming a
# sibling l2_cam checkout -- data/sample/surface_mask/ is this repo's
# own symlinked copy, see docs/GETTING_STARTED.md section 5b.
DEFAULT_L2_CAM_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SFC_LAND, SFC_OCEAN, SFC_COAST, SFC_FILL = 0, -1, -2, 101


# Duplicated from elevation_sweep_timing.py's open_dataset_any() (see its
# own docstring -- this repo's established pattern for a small helper
# like this is to duplicate it per-file rather than centralize it).
# Added 2026-12-13: this file's four plain-xarray-open call sites had
# never been exercised against a real s3:// manifest path before the
# first real AWS Step-Function trigger -- summarize_obs_id_durations()
# (called first, per its own docstring) hit
# `OSError: [Errno -68] NetCDF: I/O failure: 's3://...'` because
# netCDF4/xarray's default backend can only open a real local path, not
# an s3:// URI. Fixing all four sites here proactively rather than
# waiting for the next three to fail one at a time on the next three AWS
# cycles -- load_radiometer_track/load_era5_windspeed/load_camera_coverage
# would otherwise hit the exact same error the moment each is reached
# later in the same run.
def open_dataset_any(path, variables=None):
    """Open a NetCDF/HDF granule from a manifest-listed path, local or
    remote, via libera_utils' smart_open. Materializes into memory
    (.load()) before the handle closes, rather than the lazy dataset a
    plain call would give for a local path.

    variables (added 2026-12-16, Gavin/SDC real-AWS finding): an
    optional list of candidate variable names. When given, the dataset
    is subset to only the names that actually exist in it BEFORE
    .load() is called -- the rest of the dataset's variables (which can
    be large per-pixel arrays, even against a 90+ GB real camera L1B
    granule) are dropped first and never materialized at all. Still has
    to happen inside the same smart_open() block, before its handle
    closes -- xarray's lazy dataset is backed by that handle, so
    subsetting it after the `with` block exits would already be too
    late. When variables is None (the default), the whole dataset is
    loaded, same as before this change -- existing callers that
    genuinely need most of a (small) file's fields are unaffected."""
    from libera_utils import smart_open
    with smart_open(str(path)) as fh:
        ds = xr.open_dataset(fh)
        if variables is not None:
            keep = [v for v in variables if v in ds]
            ds = ds[keep]
        ds.load()
    return ds


def decode_radiometer_time(ds):
    """`radiometer_time` carries real CF attrs (units='nanoseconds since
    1958-01-01', calendar='standard'), so xarray's default CF decoding
    already turns it into absolute UTC datetime64 on open -- correctly
    (checked directly against the raw ints + attrs: this granule really is
    2026-07-12, matching its filename). A bug in an earlier version of this
    script re-added the 1958 epoch on top of that already-decoded value,
    landing 12 years off (2014 instead of 2026) -- fixed here by using
    xarray's decoded value as-is, with a fallback only for the case where
    CF decoding didn't fire (see docs/L1B_TO_L2_ROADMAP.md)."""
    raw = ds["radiometer_time"].values
    if np.issubdtype(raw.dtype, np.datetime64):
        return raw
    return np.datetime64("1958-01-01T00:00:00") + raw.astype("timedelta64[ns]")


def load_radiometer_track(rad_l1b_path):
    """Full resolution -- RAD-4CH's own Latitude/Longitude/Solar_Zenith_Surface/
    Viewing_Zenith_Surface/Elevation/radiometer_time. Drops the ~20% of
    samples that are not geo-valid (NaN lat/lon/VZA -- mechanism pointed
    past the Earth's limb into space; see module docstring)."""
    ds = open_dataset_any(rad_l1b_path)
    lat = ds["Latitude"].values
    lon = ds["Longitude"].values
    sza = ds["Solar_Zenith_Surface"].values
    vza = ds["Viewing_Zenith_Surface"].values
    elevation = ds["Elevation"].values
    time_utc = decode_radiometer_time(ds)
    ds.close()

    valid = np.isfinite(lat) & np.isfinite(lon) & np.isfinite(vza) & np.isfinite(elevation)
    n_dropped = (~valid).sum()
    print("  dropping %d / %d samples (%.1f%%) that are not geo-valid "
          "(mechanism past the limb into space)"
          % (n_dropped, lat.size, 100.0 * n_dropped / lat.size))
    return (lat[valid], lon[valid], sza[valid], vza[valid], elevation[valid],
            time_utc[valid])


def reduce_to_center_track(lat, lon, sza, vza, time_utc, bin_seconds=5.5):
    """Per ~bin_seconds scan cycle, keep only the near-nadir (min VZA)
    footprint. (v4: left/right swath envelope dropped -- center only.)"""
    time_s = (time_utc - time_utc[0]) / np.timedelta64(1, "s")
    edges = np.arange(0.0, float(time_s[-1]) + bin_seconds, bin_seconds)
    starts = np.searchsorted(time_s, edges[:-1], side="left")
    ends = np.searchsorted(time_s, edges[1:], side="left")

    idx = []
    for s, e in zip(starts, ends):
        if e <= s:
            continue
        sl = slice(s, e)
        idx.append(s + int(np.argmin(vza[sl])))
    idx = np.array(idx, dtype=int)

    return dict(idx=idx, lat=lat[idx], lon=lon[idx], sza=sza[idx], vza=vza[idx],
                time_utc=time_utc[idx])


def load_era5_windspeed(era5_path):
    ds = open_dataset_any(era5_path)
    speed = np.hypot(ds["u10"].values, ds["v10"].values)  # (time, lat, lon)
    out = dict(speed=speed, lat=ds["latitude"].values, lon=ds["longitude"].values,
               time=ds["valid_time"].values)
    ds.close()
    return out


def sample_era5_at(era5, lat, lon, time_utc):
    """Nearest-neighbor ERA5 windspeed -- coarse (0.25 deg, hourly) by
    design, this is a quicklook, not RT input."""
    era5_lat, era5_lon = era5["lat"], era5["lon"]
    era5_lon_0_360 = np.mod(era5_lon, 360.0)
    lon_0_360 = np.mod(lon, 360.0)

    i_lat = np.abs(era5_lat[:, None] - lat[None, :]).argmin(axis=0)
    i_lon = np.abs(era5_lon_0_360[:, None] - lon_0_360[None, :]).argmin(axis=0)
    era5_time_s = era5["time"].astype("datetime64[s]").astype(np.int64)
    time_s = time_utc.astype("datetime64[s]").astype(np.int64)
    i_time = np.abs(era5_time_s[:, None] - time_s[None, :]).argmin(axis=0)

    return era5["speed"][i_time, i_lat, i_lon]


def load_land_ocean_mask(l2_cam_root):
    """l2_cam's own static EASE2 3 km land/ocean mask -- the same file
    cam_l2.cld.read_surface_mask / run_tile_rt.tile() use. Returns
    (lon_1d, lat_1d, sfc_2d) with sfc_2d indexed [lat_idx, lon_idx],
    matching cld.py's own reshape((4872, 11568)) convention."""
    sfc_dir = os.path.join(l2_cam_root, "data", "sample", "surface_mask")
    geo_fn = os.path.join(sfc_dir, "NSIDC0772_LatLon_EASE2_M03km_v1.1.nc")
    bin_fn = os.path.join(sfc_dir, "EASE2_M03km.LOCImask_land50_coast0km.11568x4872.bin")
    if not (os.path.exists(geo_fn) and os.path.exists(bin_fn)):
        print("  land/ocean mask not found under %s -- skipping land/ocean flag"
              % sfc_dir)
        return None
    import netCDF4
    f = netCDF4.Dataset(geo_fn, "r")
    lon_1d = f.variables["longitude"][0, :]
    lat_1d = f.variables["latitude"][:, 0]
    f.close()
    sfc_2d = np.fromfile(bin_fn, dtype="<i1").reshape((4872, 11568))
    return lon_1d, lat_1d, sfc_2d


def classify_land_ocean(mask, lat, lon):
    """Nearest-cell land/ocean classification. Returns an array of codes
    (SFC_LAND/SFC_OCEAN/SFC_COAST/SFC_FILL) or None if the mask couldn't
    be loaded."""
    if mask is None:
        return None
    lon_1d, lat_1d, sfc_2d = mask
    i_lat = np.abs(lat_1d[:, None] - lat[None, :]).argmin(axis=0)
    i_lon = np.abs(lon_1d[:, None] - lon[None, :]).argmin(axis=0)
    return sfc_2d[i_lat, i_lon]


def land_ocean_colors(codes):
    color_map = {SFC_LAND: "#54A24B", SFC_OCEAN: "#4C78A8",
                SFC_COAST: "#E45756", SFC_FILL: "0.6"}
    return [color_map.get(int(c), "0.6") for c in codes]


def save_pick(picked, out_yml):
    if HAS_YAML:
        with open(out_yml, "w") as f:
            yaml.safe_dump({"tile_pick": picked}, f, default_flow_style=False)
        print("Saved pick to %s" % out_yml)
    else:
        print("PyYAML not available -- pick NOT saved to file. Picked value:")
        print(picked)


def load_camera_coverage(cam_l1b_path, gap_factor=3.0):
    """Cheap pre-pass over ONLY the camera L1B's CAMERA_TIME array (a 1-D,
    one-int64-per-frame array -- no per-pixel field is ever touched, so
    this is cheap even against a 90+ GB real granule). Returns
    (cov_start, cov_end): two same-length np.datetime64[ns] arrays, one
    entry per contiguous REAL recording window (consecutive frames no
    more than gap_factor x the granule's own median cadence apart) --
    i.e. the complement of the camera's real duty-cycle gaps. See the
    module docstring's 2026-12-10 entry for why this exists."""
    import xarray as xr
    print("Loading CAMERA_TIME from %s (coverage check only -- no "
          "per-pixel data read) ..." % cam_l1b_path)
    ds = open_dataset_any(cam_l1b_path, variables=["CAMERA_TIME"])
    t = ds["CAMERA_TIME"].values.astype("datetime64[ns]")
    ds.close()
    dt_s = np.diff(t) / np.timedelta64(1, "s")
    nominal = float(np.median(dt_s))
    gap_after = np.flatnonzero(dt_s > nominal * gap_factor)
    starts = np.concatenate(([0], gap_after + 1))
    ends = np.concatenate((gap_after, [t.size - 1]))
    cov_start, cov_end = t[starts], t[ends]
    n_gaps = gap_after.size
    total_gap_s = float(np.sum(dt_s[gap_after])) if n_gaps else 0.0
    print("  camera cadence ~%.2fs, %d real gap(s) > %gx cadence found -- "
          "%.1f min (%.1f%%) of this granule has NO camera frames at all"
          % (nominal, n_gaps, gap_factor, total_gap_s / 60.0,
             100.0 * total_gap_s / ((t[-1] - t[0]) / np.timedelta64(1, "s"))))
    return cov_start, cov_end


def camera_covered_mask(times, cov_start, cov_end):
    """True where `times` (np.datetime64 array) falls inside one of the
    camera's own real contiguous recording windows (cov_start/cov_end,
    from load_camera_coverage), False where it falls in a real gap."""
    k = np.searchsorted(cov_start, times, side="right") - 1
    ok = k >= 0
    result = np.zeros(times.shape, dtype=bool)
    result[ok] = times[ok] <= cov_end[np.clip(k[ok], 0, cov_end.size - 1)]
    return result


def summarize_obs_id_durations(path, obs_id_field_candidates, label,
                                time_field="CAMERA_TIME"):
    """Print, for one L1B file, how many samples and how much real time
    (nominal-cadence x count, same gap-tolerant style as
    load_camera_coverage) each distinct obs_id/Operational_Mode value
    accounts for, named via OBS_ID_WFOV. Per Sebastian (2026-12-11):
    "analyze how long of what obsid you have" -- call this for BOTH the
    camera and radiometer L1B files, at the very top of a run's log,
    before anything else gets printed, so what's actually IN a run's
    inputs is the first thing anyone sees. Tries each name in
    obs_id_field_candidates in turn (see CAMERA_OBS_ID_FIELDS /
    RADIOMETER_OBS_ID_FIELDS above for why there's more than one)."""
    ds = open_dataset_any(path, variables=list(obs_id_field_candidates) + [time_field])
    field = next((c for c in obs_id_field_candidates if c in ds), None)
    if field is None:
        print("  %s obs_id summary: none of %s found in %s -- skipping"
              % (label, obs_id_field_candidates, os.path.basename(path)))
        ds.close()
        return None
    obs = ds[field].values
    t = None
    if time_field in ds:
        traw = ds[time_field].values
        t = traw if np.issubdtype(traw.dtype, np.datetime64) \
            else traw.astype("datetime64[ns]")
    ds.close()

    n = obs.size
    cadence_s = float("nan")
    if t is not None and t.size > 1:
        dt_s = np.diff(t) / np.timedelta64(1, "s")
        pos = dt_s[dt_s > 0]
        if pos.size:
            cadence_s = float(np.median(pos))

    print("  %s obs_id summary (%s, field=%s, n=%d%s):"
          % (label, os.path.basename(path), field, n,
             ", cadence~%.3gs" % cadence_s if np.isfinite(cadence_s) else ""))
    per_value = {}
    for val in sorted(np.unique(obs).tolist()):
        cnt = int((obs == val).sum())
        name = OBS_ID_WFOV.get(int(val), "unknown-%d" % val)
        pct = 100.0 * cnt / n
        if np.isfinite(cadence_s):
            dur_min = cnt * cadence_s / 60.0
            print("      obs_id=%4d (%-18s): %9d samples, ~%8.1f min (%5.1f%%)"
                  % (val, name, cnt, dur_min, pct))
            per_value[int(val)] = dict(name=name, count=cnt, duration_min=dur_min, pct=pct)
        else:
            print("      obs_id=%4d (%-18s): %9d samples (%5.1f%%)"
                  % (val, name, cnt, pct))
            per_value[int(val)] = dict(name=name, count=cnt, duration_min=None, pct=pct)
    return per_value


def nearest_index_by_time(c, elapsed_min_click):
    return int(np.argmin(np.abs(c["elapsed_min"] - elapsed_min_click)))


def true_runs(mask):
    """Contiguous runs of True in a 1D boolean array (time-ordered),
    as a list of (start_idx, end_idx) with end_idx exclusive. Used so a
    map's visible-hemisphere coverage -- which the orbit can cross in
    and out of more than once -- becomes one bar per pass, not one bar
    spanning first-to-last (which would wrongly bridge separate passes).
    """
    idx = np.flatnonzero(mask)
    if idx.size == 0:
        return []
    breaks = np.flatnonzero(np.diff(idx) > 1)
    starts = np.concatenate(([idx[0]], idx[breaks + 1]))
    ends = np.concatenate((idx[breaks] + 1, [idx[-1] + 1]))
    return list(zip(starts.tolist(), ends.tolist()))


def crossing_arrows(lat_full, lon_full, lat_target, win=3):
    """Short direction-of-travel arrows at every crossing of lat_target
    (0.0 for the equator; 70.0 for the 70N parallel) in the full track
    lat_full/lon_full. Each arrow is anchored at the (linearly
    interpolated) crossing point, with a unit (dlon, dlat) heading
    smoothed over the +/-win track points around the crossing -- same
    mechanism Sebastian asked for on the equator (2026-12-11), now
    reused for a second parallel so the new north-polar map (2026-12-11)
    can show orbit direction near 70N instead, where an equator-only
    arrow set would never show up at all.

    Returns a list of (anchor_lon, anchor_lat, dlon_unit, dlat_unit,
    ux, uy, uz) -- the last three are the crossing point's own unit
    vector, for a map (like the 3 fixed-longitude orthographic ones)
    that needs a hemisphere-visibility test; a map that clips by extent
    instead (the north-polar view) can just ignore them.
    """
    n_pts = lat_full.size
    cross_idx = np.flatnonzero(np.diff(np.sign(lat_full - lat_target)) != 0)
    arrows = []
    for i in cross_idx:
        lo = max(0, i - win)
        hi = min(n_pts - 1, i + 1 + win)
        dlat = lat_full[hi] - lat_full[lo]
        dlon = lon_full[hi] - lon_full[lo]
        if dlon > 180:
            dlon -= 360
        elif dlon < -180:
            dlon += 360
        mag = float(np.hypot(dlon, dlat))
        if mag < 1e-9:
            continue
        lat0, lat1 = lat_full[i], lat_full[i + 1]
        d0, d1 = abs(lat0 - lat_target), abs(lat1 - lat_target)
        f = d0 / (d0 + d1) if lat0 != lat1 else 0.5
        anchor_lat = float(lat0 + f * (lat1 - lat0))
        dlon_step = lon_full[i + 1] - lon_full[i]
        if dlon_step > 180:
            dlon_step -= 360
        elif dlon_step < -180:
            dlon_step += 360
        anchor_lon = float(((lon_full[i] + f * dlon_step + 180) % 360) - 180)
        alat_rad, alon_rad = np.radians(anchor_lat), np.radians(anchor_lon)
        arrows.append((anchor_lon, anchor_lat, dlon / mag, dlat / mag,
                       float(np.cos(alat_rad) * np.cos(alon_rad)),
                       float(np.cos(alat_rad) * np.sin(alon_rad)),
                       float(np.sin(alat_rad))))
    return arrows


def draw_direction_arrow(ax, anchor_lon, anchor_lat, dlon_unit, dlat_unit,
                         arrow_len_deg, has_cartopy):
    """Draw one short black direction-of-travel arrow on ax, anchored at
    (anchor_lon, anchor_lat) with unit heading (dlon_unit, dlat_unit).
    Factored out 2026-12-11 so the equator arrows (3 orthographic maps)
    and the new 70N arrows (north-polar map) share one implementation.
    For a cartopy GeoAxes, both endpoints are pre-projected via
    ax.projection.transform_point() and the arrow is drawn in the axes'
    own (already-projected) data coordinates -- robust across any
    projection, including ones (like the north-polar view) where a
    point can be finite-but-off-map; a plain (non-cartopy) axes just
    draws directly in lon/lat."""
    tail_lon = anchor_lon - 0.5 * arrow_len_deg * dlon_unit
    tail_lat = anchor_lat - 0.5 * arrow_len_deg * dlat_unit
    tip_lon = anchor_lon + 0.5 * arrow_len_deg * dlon_unit
    tip_lat = anchor_lat + 0.5 * arrow_len_deg * dlat_unit
    if has_cartopy:
        x0p, y0p = ax.projection.transform_point(
            tail_lon, tail_lat, ccrs.PlateCarree())
        x1p, y1p = ax.projection.transform_point(
            tip_lon, tip_lat, ccrs.PlateCarree())
        if not all(np.isfinite([x0p, y0p, x1p, y1p])):
            return
        ax.annotate("", xy=(x1p, y1p), xytext=(x0p, y0p),
                   arrowprops=dict(arrowstyle="-|>", color="black",
                                  lw=1.4, mutation_scale=10),
                   zorder=6)
    else:
        ax.annotate("", xy=(tip_lon, tip_lat), xytext=(tail_lon, tail_lat),
                   arrowprops=dict(arrowstyle="-|>", color="black",
                                  lw=1.4, mutation_scale=10),
                   zorder=6)


def nearest_index_by_lonlat(c, lon_click, lat_click, idx_subset=None):
    """Great-circle nearest neighbor (via unit-vector dot product -- robust
    to longitude wraparound, unlike a naive lon/lat Euclidean distance).
    idx_subset (added 2026-12-10, for the SZA<85 map-click restriction):
    an integer index array into c's arrays -- when given, search is
    restricted to just those points, and the returned index is still a
    plain index into c's FULL arrays (not into idx_subset)."""
    x0 = c["_xyz"][0]
    y0 = c["_xyz"][1]
    z0 = c["_xyz"][2]
    if idx_subset is not None:
        x0, y0, z0 = x0[idx_subset], y0[idx_subset], z0[idx_subset]
    lat0 = np.radians(lat_click)
    lon0 = np.radians(lon_click)
    xc = np.cos(lat0) * np.cos(lon0)
    yc = np.cos(lat0) * np.sin(lon0)
    zc = np.sin(lat0)
    dot = x0 * xc + y0 * yc + z0 * zc
    i = int(np.argmax(dot))
    return int(idx_subset[i]) if idx_subset is not None else i


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--rad-l1b",
                   default="data/DITL2/L1B/LIBERA_L1B_RAD-4CH_V0-7-0_20260712T001238_20260712T040726_R26281034503.nc",
                   help="RAD-4CH L1B granule (default: this repo's DITL2 "
                        "convention, same file build_input_manifest.py uses)")
    p.add_argument("--era5",
                   default="data/DITL2/ERA5/39cfa975852f21f218547a3706f8c128.nc",
                   help="ERA5 reanalysis file (default: this repo's DITL2 "
                        "convention, same file build_input_manifest.py uses)")
    p.add_argument("--l2-cam-root", default=DEFAULT_L2_CAM_ROOT,
                   help="for the static EASE2 land/ocean mask; pass --no-land-ocean "
                        "to skip if you don't have this checked out")
    p.add_argument("--no-land-ocean", action="store_true")
    p.add_argument("--bin-seconds", type=float, default=5.5,
                   help="one radiometer scan cycle, per the elevation-sweep "
                        "timing measured earlier this project (~4.5-5.7 s)")
    p.add_argument("--out-yml", default="tile_pick.yml")
    p.add_argument("--cam-l1b", default=None,
                   help="camera L1B granule (optional) -- if given, reads "
                        "ONLY its CAMERA_TIME array (cheap even for a 90+ "
                        "GB file -- no per-pixel data is touched) to find "
                        "the camera's own real recording gaps, and "
                        "restricts map picks to times with real camera "
                        "coverage, not just a good SZA/VZA radiometer "
                        "match. See the module docstring's 2026-12-10 "
                        "entry for why this matters -- the camera is "
                        "duty-cycled, not continuously recording.")
    p.add_argument("--time-start", default=None,
                   help="ISO8601 UTC (e.g. 2026-07-12T01:00:00) -- restrict "
                        "the loaded RAD-4CH track to this sub-window before "
                        "picking map centers, so a full-day granule doesn't "
                        "crowd the three maps with many orbit passes at "
                        "once. With --time-start but no --time-end, the "
                        "window is [--time-start, --time-start + --hours).")
    p.add_argument("--time-end", default=None,
                   help="ISO8601 UTC -- end of the sub-window (see "
                        "--time-start). Requires --time-start.")
    p.add_argument("--hours", type=float, default=4.0,
                   help="window length in hours when --time-start is given "
                        "without --time-end (default 4.0, matching the "
                        "~4hr granule this script was originally designed "
                        "around). Ignored if --time-end is given, or if "
                        "neither --time-start nor --time-end is given.")
    args = p.parse_args()
    if args.time_end is not None and args.time_start is None:
        raise SystemExit("--time-end requires --time-start")

    print("Loading RAD-4CH track from %s ..." % args.rad_l1b)
    lat, lon, sza, vza, elevation, time_utc = load_radiometer_track(args.rad_l1b)
    print("  %d geo-valid footprints, span %s .. %s" % (lat.size, time_utc[0], time_utc[-1]))

    if args.time_start is not None:
        t0 = np.datetime64(args.time_start)
        t1 = (np.datetime64(args.time_end) if args.time_end is not None
              else t0 + np.timedelta64(int(args.hours * 3600), "s"))
        in_window = (time_utc >= t0) & (time_utc < t1)
        if not in_window.any():
            raise SystemExit("--time-start/--time-end window [%s, %s) has no "
                             "geo-valid RAD-4CH samples in this granule -- "
                             "check the window is inside the granule's own "
                             "span printed just above" % (t0, t1))
        lat, lon, sza, vza, elevation, time_utc = (
            lat[in_window], lon[in_window], sza[in_window],
            vza[in_window], elevation[in_window], time_utc[in_window])
        print("  restricted to [%s, %s): %d / %d geo-valid footprints remain"
              % (t0, t1, lat.size, in_window.size))

    c = reduce_to_center_track(lat, lon, sza, vza, time_utc, bin_seconds=args.bin_seconds)
    print("  reduced to %d near-nadir scan-cycle points" % c["lat"].size)

    # precompute unit vectors for great-circle nearest-neighbor map clicks
    lat_rad = np.radians(c["lat"])
    lon_rad = np.radians(c["lon"])
    c["_xyz"] = (np.cos(lat_rad) * np.cos(lon_rad),
                np.cos(lat_rad) * np.sin(lon_rad),
                np.sin(lat_rad))

    print("Loading ERA5 from %s ..." % args.era5)
    era5 = load_era5_windspeed(args.era5)
    c["windspeed"] = sample_era5_at(era5, c["lat"], c["lon"], c["time_utc"])
    print("  windspeed range (near-nadir track): %.2f .. %.2f m/s"
          % (c["windspeed"].min(), c["windspeed"].max()))

    land_ocean_mask = None if args.no_land_ocean else load_land_ocean_mask(args.l2_cam_root)
    c["sfc_code"] = classify_land_ocean(land_ocean_mask, c["lat"], c["lon"])
    if c["sfc_code"] is not None:
        c["sfc_color"] = land_ocean_colors(c["sfc_code"])
        n_ocean = int((c["sfc_code"] == SFC_OCEAN).sum())
        n_land = int((c["sfc_code"] == SFC_LAND).sum())
        print("  land/ocean (near-nadir track): %d ocean, %d land, %d other"
              % (n_ocean, n_land, c["sfc_code"].size - n_ocean - n_land))
    else:
        c["sfc_color"] = "#4C78A8"

    c["elapsed_min"] = (c["time_utc"] - time_utc[0]) / np.timedelta64(1, "m")

    fig = plt.figure(figsize=(16, 10))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.3, 1.0], hspace=0.32, wspace=0.28)

    # --- top row: 3 orthographic viewpoints, near-nadir track only ---
    # Each map gets its own accent color; used for the map's title/border
    # AND for shading that map's visible-hemisphere time range on the
    # bottom panels (map_info, built below, carries this link).
    MAP_COLORS = ["#9467BD", "#FF7F0E", "#17BECF"]
    # Fixed, evenly-spaced views of the globe -- NOT tied to the orbit
    # track in any way (see docstring, 2026-12-10): three sides of the
    # globe, 120 deg apart, same regardless of granule length/content.
    FIXED_CENTER_LONS = [0.0, 120.0, -120.0]
    FIXED_CENTER_LAT = 0.0
    usable = c["sza"] < 85.0
    cam_cov = None
    if args.cam_l1b is not None:
        cov_start, cov_end = load_camera_coverage(args.cam_l1b)
        cam_cov = camera_covered_mask(c["time_utc"], cov_start, cov_end)
        n_lost = int((usable & ~cam_cov).sum())
        print("  of %d SZA<85 near-nadir points, %d (%.1f%%) fall inside a "
              "real camera recording gap -- excluded from the map "
              "highlight/pick" % (int(usable.sum()), n_lost,
                                  100.0 * n_lost / max(1, int(usable.sum()))))
        usable = usable & cam_cov
    day_idx = np.flatnonzero(usable)
    if day_idx.size == 0:
        print("  WARNING: no near-nadir points with SZA < 85 deg (and, if "
              "--cam-l1b was given, real camera coverage) in this "
              "track/window -- maps will show the full (unfiltered) track "
              "instead, since there's nothing to highlight")
        day_idx = np.arange(c["lat"].size)
    # Orbit-direction arrows (module docstring, 2026-12-11): a short black
    # arrow at every near-equator crossing of the FULL track, tangent to
    # the local direction of travel -- computed once here, filtered
    # per-map below by hemisphere visibility. A second set at the 70N
    # parallel (2026-12-11, same day: equator arrows obviously never show
    # up on the new north-polar map below) feeds that map instead.
    lat_full = c["lat"]
    lon_full = c["lon"]
    ARROW_WIN = 3        # points on each side, for a smoothed local heading
    ARROW_LEN_DEG = 7.0  # short, fixed-length arrow shaft (deg lon/lat)
    arrows = crossing_arrows(lat_full, lon_full, 0.0, win=ARROW_WIN)
    print("  %d equator crossing(s) in the full track -- drawing an orbit-"
          "direction arrow at each" % len(arrows))
    arrows_70n = crossing_arrows(lat_full, lon_full, 70.0, win=ARROW_WIN)
    print("  %d crossing(s) of the 70N parallel -- drawing an orbit-"
          "direction arrow at each on the north-polar map" % len(arrows_70n))

    map_axes = []
    map_info = []
    xyz = c["_xyz"]
    for col, center_lon in enumerate(FIXED_CENTER_LONS):
        color = MAP_COLORS[col % len(MAP_COLORS)]
        if HAS_CARTOPY:
            proj = ccrs.Orthographic(central_longitude=center_lon,
                                     central_latitude=FIXED_CENTER_LAT)
            ax = fig.add_subplot(gs[0, col], projection=proj)
            ax.set_global()
            ax.add_feature(cfeature.COASTLINE, linewidth=0.5, color="0.3")
            ax.add_feature(cfeature.LAND, facecolor="0.92")
            ax.add_feature(cfeature.OCEAN, facecolor="0.98")
            tfm = dict(transform=ccrs.PlateCarree())
            try:
                ax.spines["geo"].set_edgecolor(color)
                ax.spines["geo"].set_linewidth(3.5)
            except Exception:
                pass
        else:
            ax = fig.add_subplot(gs[0, col])
            ax.set_xlabel("Longitude [deg]")
            ax.set_ylabel("Latitude [deg]")
            tfm = {}
            for spine in ax.spines.values():
                spine.set_edgecolor(color)
                spine.set_linewidth(2.5)

        # Full track, thin and gray, just for context -- a scatter, not a
        # connected line, so the +/-180 deg antimeridian doesn't draw a
        # spurious line straight across the globe; at this point density
        # (~1 per 5.5s scan cycle) it reads as a continuous trace anyway.
        # Layer order (bottom -> top, Sebastian 2026-12-10): gray
        # radiometer-only track, then red camera-covered indicator, then
        # SZA color-coding on top so it's never hidden underneath the red.
        ax.scatter(c["lon"], c["lat"], color="0.8", s=3, zorder=2,
                  picker=False, **tfm)
        # Raw camera-presence indicator (added 2026-12-10, Sebastian: "only
        # one thing can be true" -- a direct ground-truth check, with NO
        # SZA filtering at all, of whether the camera genuinely has a frame
        # near this near-nadir radiometer point, so the SZA<85-gated view
        # below can't hide or misrepresent where real camera coverage is).
        # Drawn ABOVE the gray track but BELOW the SZA color-coding, so the
        # SZA colors stay visible on top (Sebastian 2026-12-10: the red was
        # drawn on top before this and hid the SZA colors underneath it).
        if cam_cov is not None:
            cam_idx = np.flatnonzero(cam_cov)
            ax.scatter(c["lon"][cam_idx], c["lat"][cam_idx], color="red",
                      s=4, zorder=3, picker=False, **tfm)
        # SZA<85 (day/usable) subset only, colored by SZA as before --
        # this is what's actually meant to be clicked. Drawn last/on top
        # (zorder=4) so it's never obscured by the red camera-indicator dots.
        sc = ax.scatter(c["lon"][day_idx], c["lat"][day_idx], c=c["sza"][day_idx],
                        s=12, cmap="viridis", zorder=4, picker=False, **tfm)

        # Orbit-direction arrows -- drawn last/on top (zorder=6) so they're
        # never hidden by anything else. Only on a map where the crossing
        # is actually in the visible hemisphere (same great-circle test as
        # the hemisphere-visible-passes bars computed below).
        _lat0_rad, _lon0_rad = np.radians(FIXED_CENTER_LAT), np.radians(center_lon)
        _mx0 = np.cos(_lat0_rad) * np.cos(_lon0_rad)
        _my0 = np.cos(_lat0_rad) * np.sin(_lon0_rad)
        _mz0 = np.sin(_lat0_rad)
        for _alon, _alat, _adlon, _adlat, _ux, _uy, _uz in arrows:
            if _ux * _mx0 + _uy * _my0 + _uz * _mz0 <= 0:
                continue  # crossing is on the far side of this map
            draw_direction_arrow(ax, _alon, _alat, _adlon, _adlat,
                                 ARROW_LEN_DEG, HAS_CARTOPY)

        ax.set_title("View centered at lon=%+.0f deg -- click to pick"
                     % center_lon, fontsize=10, color=color, fontweight="bold")
        map_axes.append(ax)

        # hemisphere-visible passes for this map (great-circle angle < 90
        # deg from the map's own FIXED center point) -- the orbit can
        # cross in and out of view more than once, so this is one
        # (tmin, tmax) per contiguous pass, not a single span over every
        # visible sample. Computed over the FULL track (not just the
        # SZA<85 subset) -- this is about geometric visibility, not
        # day/night.
        lat0_rad, lon0_rad = np.radians(FIXED_CENTER_LAT), np.radians(center_lon)
        x0 = np.cos(lat0_rad) * np.cos(lon0_rad)
        y0 = np.cos(lat0_rad) * np.sin(lon0_rad)
        z0 = np.sin(lat0_rad)
        visible = (xyz[0] * x0 + xyz[1] * y0 + xyz[2] * z0) > 0
        segments = [(float(c["elapsed_min"][s]), float(c["elapsed_min"][e - 1]))
                   for s, e in true_runs(visible)]
        map_info.append(dict(color=color, segments=segments))
    fig.colorbar(sc, ax=map_axes, orientation="horizontal", fraction=0.04,
                pad=0.06, label="Solar Zenith Angle [deg] (near-nadir track)",
                shrink=0.6)
    if not HAS_CARTOPY:
        print("  NOTE: cartopy not importable -- plain lon/lat scatter used "
              "instead of a real globe projection, and map-click picking is "
              "disabled (needs a projection to invert).")

    # --- bottom row: SZA, Latitude (near-nadir track; click to pick), and
    # a 4th map (north-polar) where the old windspeed panel used to be
    # (2026-12-11, Sebastian: "kick out the windspeed plot, replace with
    # another map" -- windspeed itself is still sampled/saved into the
    # pick, see do_pick() below, just no longer its own panel) ---
    ax_sza = fig.add_subplot(gs[1, 0])
    ax_sza.scatter(c["elapsed_min"], c["sza"], c=c["sfc_color"], s=10)
    ax_sza.set_xlabel("Elapsed time [min]")
    ax_sza.set_ylabel("SZA [deg]")
    ax_sza.set_title("SZA (color = land/ocean) -- click to pick")

    ax_lat = fig.add_subplot(gs[1, 1])
    ax_lat.scatter(c["elapsed_min"], c["lat"], c=c["sfc_color"], s=10)
    ax_lat.set_xlabel("Elapsed time [min]")
    ax_lat.set_ylabel("Latitude [deg]")
    ax_lat.set_title("Latitude, near-nadir track (color = land/ocean)")

    # North-polar map (2026-12-11): same three layers as the three
    # fixed-longitude orthographic maps above (gray full track, red
    # camera-covered, SZA<85 color-coded on top) -- high northern
    # latitudes barely show up on those equator-centered views, so this
    # is a dedicated view for them. Direction arrows use the 70N-parallel
    # crossings (arrows_70n), not the equator set -- the equator itself
    # is off this map entirely.
    if HAS_CARTOPY:
        ax_polar = fig.add_subplot(gs[1, 2], projection=ccrs.NorthPolarStereo())
        ax_polar.set_extent([-180, 180, 55, 90], crs=ccrs.PlateCarree())
        ax_polar.add_feature(cfeature.COASTLINE, linewidth=0.5, color="0.3")
        ax_polar.add_feature(cfeature.LAND, facecolor="0.92")
        ax_polar.add_feature(cfeature.OCEAN, facecolor="0.98")
        ax_polar.gridlines(color="0.6", linewidth=0.4)
        # standard cartopy recipe for a round (not square-clipped) polar plot
        _theta = np.linspace(0, 2 * np.pi, 100)
        _verts = np.vstack([np.sin(_theta), np.cos(_theta)]).T
        _circle = mpath.Path(_verts * 0.5 + [0.5, 0.5])
        ax_polar.set_boundary(_circle, transform=ax_polar.transAxes)
        tfm_polar = dict(transform=ccrs.PlateCarree())
    else:
        ax_polar = fig.add_subplot(gs[1, 2])
        ax_polar.set_xlabel("Longitude [deg]")
        ax_polar.set_ylabel("Latitude [deg]")
        ax_polar.set_ylim(55, 90)
        tfm_polar = {}

    ax_polar.scatter(c["lon"], c["lat"], color="0.8", s=3, zorder=2,
                     picker=False, **tfm_polar)
    if cam_cov is not None:
        _polar_cam_idx = np.flatnonzero(cam_cov)
        ax_polar.scatter(c["lon"][_polar_cam_idx], c["lat"][_polar_cam_idx],
                         color="red", s=4, zorder=3, picker=False, **tfm_polar)
    ax_polar.scatter(c["lon"][day_idx], c["lat"][day_idx], c=c["sza"][day_idx],
                     s=12, cmap="viridis", zorder=4, picker=False, **tfm_polar)
    for _alon, _alat, _adlon, _adlat, _ux, _uy, _uz in arrows_70n:
        draw_direction_arrow(ax_polar, _alon, _alat, _adlon, _adlat,
                             ARROW_LEN_DEG, HAS_CARTOPY)
    ax_polar.set_title("North polar view (70N arrows) -- click to pick",
                       fontsize=10, fontweight="bold")
    map_axes.append(ax_polar)

    if land_ocean_mask is not None:
        handles = [plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=col,
                              markersize=7, label=name)
                  for name, col in (("land", "#54A24B"), ("ocean", "#4C78A8"),
                                     ("coast", "#E45756"), ("other", "0.6"))]
        ax_lat.legend(handles=handles, loc="best", fontsize=7)

    pick_axes = (ax_sza, ax_lat)

    # Shade real camera recording gaps across the bottom panels (only when
    # --cam-l1b was given) -- true_runs() on the NEGATED coverage mask
    # gives one (start_idx, end_idx) per contiguous gap, same mechanism
    # already used for each map's visible-hemisphere passes below.
    if cam_cov is not None:
        gap_runs = true_runs(~cam_cov)
        for s, e in gap_runs:
            for ax in pick_axes:
                ax.axvspan(c["elapsed_min"][s], c["elapsed_min"][e - 1],
                          color="red", alpha=0.12, zorder=0, linewidth=0)
        if gap_runs:
            pick_axes[0].text(
                0.01, 0.02, "red = no camera coverage", transform=pick_axes[0].transAxes,
                fontsize=7, color="#B00000", va="bottom", ha="left")

    # draw each map's visible-hemisphere passes as horizontal bars -- one
    # bar per contiguous in-view segment (a map can come into view more
    # than once), all at the same stacked row per map/color, near the top
    # of all three bottom panels.
    for i, info in enumerate(map_info):
        y_level = 0.97 - 0.07 * i
        for ax in pick_axes:
            for tmin, tmax in info["segments"]:
                ax.hlines(y_level, tmin, tmax, colors=info["color"],
                         linewidth=4, alpha=0.9, zorder=5,
                         transform=ax.get_xaxis_transform(), clip_on=False)

    picked = {}

    def do_pick(i):
        sfc_name = {SFC_LAND: "land", SFC_OCEAN: "ocean", SFC_COAST: "coast"}.get(
            int(c["sfc_code"][i]) if c["sfc_code"] is not None else None, "unknown")
        picked.update(lat=float(c["lat"][i]), lon=float(c["lon"][i]),
                      time_utc=str(c["time_utc"][i]), sza_deg=float(c["sza"][i]),
                      vza_deg=float(c["vza"][i]),
                      era5_windspeed_ms=float(c["windspeed"][i]),
                      surface_type=sfc_name)
        print("\nPicked: lat=%.4f lon=%.4f time=%s SZA=%.2f deg VZA=%.2f deg "
              "windspeed=%.2f m/s surface=%s"
              % (picked["lat"], picked["lon"], picked["time_utc"],
                 picked["sza_deg"], picked["vza_deg"], picked["era5_windspeed_ms"],
                 picked["surface_type"]))
        save_pick(picked, args.out_yml)

        for ax in pick_axes:
            ax.axvline(c["elapsed_min"][i], color="k", linestyle="--", linewidth=1)
        for ax in map_axes:
            kw = dict(transform=ccrs.PlateCarree()) if HAS_CARTOPY else {}
            ax.scatter([c["lon"][i]], [c["lat"][i]], marker="*", s=250,
                      color="red", zorder=5, **kw)
        fig.canvas.draw()
        plt.pause(0.6)
        plt.close(fig)

    def on_click(event):
        if event.xdata is None or event.ydata is None:
            return
        if event.inaxes in pick_axes:
            i = nearest_index_by_time(c, event.xdata)
            do_pick(i)
        elif event.inaxes in map_axes:
            ax = event.inaxes
            if not HAS_CARTOPY:
                return
            try:
                lon_click, lat_click = ccrs.PlateCarree().transform_point(
                    event.xdata, event.ydata, ax.projection)
            except Exception:
                return
            if not (np.isfinite(lon_click) and np.isfinite(lat_click)):
                print("  (click fell outside the visible globe -- try again)")
                return
            i = nearest_index_by_lonlat(c, lon_click, lat_click, idx_subset=day_idx)
            do_pick(i)

    fig.canvas.mpl_connect("button_press_event", on_click)
    fig.suptitle("Orbit quicklook -- click any of the 4 map views OR the "
                "SZA/Latitude panels to pick a time/location (figure "
                "closes itself after the pick)", fontsize=12)

    plt.show()

    if not picked:
        print("\nNo pick made (closed without clicking) -- nothing saved.")


if __name__ == "__main__":
    main()
