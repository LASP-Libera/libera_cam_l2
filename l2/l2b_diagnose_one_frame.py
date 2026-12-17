"""One-frame L2B (CF-CAM-CAMTIME) diagnostic: retrieve the pixel mask for a
single CT-mode camera exposure, compute pseudo-footprint anchor locations
for CROSSTRACK_STRIPE / ALONGTRACK_STRIPE / FORWARD_STRIPE (from the static
VZA-sweep config) and ADM_CIRCLES (from the retrieval's own cells), and
render three diagnostic PNGs:

  1. mask_components.png -- every selected pixel colored by its retrieved
     component (nadir/forward/cross/adm), UNEXPLAINED ("ghost") pixels and
     MISSING (predicted but not selected in the data) pixels each in their
     own distinct color.
  2. pseudofootprints.png -- the same frame with every computed
     pseudo-footprint anchor drawn and colored by tag.
  3. vza_sweep_check.png -- the static radiometer VZA-sweep config plotted
     vs. time within its own sweep, to confirm (not just assert) it is one
     clean, homogeneous elevation scan, not stitched from more than one.
  4. footprint_ellipses_fpa.png -- every footprint's REAL radiance-
     averaging ellipse (same geometry footprints_feeding_tile() uses),
     outlined on top of the FPA mask-components image -- a sanity check
     of ellipse size/placement before any radiance is actually averaged.
  5. footprint_ellipses_map.png -- the same ellipses, true shape, on a
     local east/north-km map around the frame's own nadir point (the FPA
     view above distorts shape/size off-nadir; this one doesn't).

Added 2026-11-09 (ellipse geometry, per Sebastian: "the real ellipse
membership radiance averaging ... before then actually writing a file,
I'd like to see visualizations of the ellipse outlines ... for all the
elements (stripes, ADM samples)" plus a true-shape map view): every
stripe and ADM anchor gets footprint_ellipse_params() -- SAME
length/width/east-north-km math l2/run_tile_rt.py's
footprints_feeding_tile()/_ellipse_membership() already use for the real
averaging step, just not yet wired to actually average any radiance.
altitude_km is Libera's fixed nominal ORBITAL altitude (831.16 km, see
SATELLITE_ALTITUDE_KM), not the per-pixel ground-elevation "Altitude"
field. The local tangent-plane reference point (lat0, lon0) is this
frame's own nadir pixel (global min finite VZA) -- not tied to any tile,
since there is no tile here, just one frame.

Ellipse ORIENTATION: two rounds, 2026-11-10, per Sebastian.

Round 1 (wrong): one CROSSTRACK_STRIPE ellipse was rotated ~90deg off,
drifting along a stripe that should hold one constant orientation.
Diagnosed (wrongly) as the camera's real VAA field drifting from the
true bearing -- changed angle_deg to the GEOMETRIC bearing from lat0/lon0
to the anchor instead of -VAA.

Round 2 (the actual fix, after Sebastian pushed back -- "I'm not sure I
buy your argument about the wrong camera VAAs... the actual VAA reported
should actually be pretty close to that"): he was right. The "drift" was
an artifact of comparing VAA against haversine_bearing(lat0, lon0,
anchor) (nadir-TO-point) assuming it's simply 180deg from the correct
reciprocal -- true in flat-earth geometry, NOT on a sphere (forward/back
azimuths of a geodesic differ by the meridian-convergence term, which is
large at this frame's ~74.5N reference latitude and large VZA). Checked
properly against haversine_bearing(anchor, lat0, lon0) (point-TO-nadir --
what a ground point's azimuth toward an overhead satellite actually
equals, exactly, on a sphere): real camera VAA matches to within
~0.01-0.07deg. REVERTED to angle_deg=-vaa_deg (the camera's own field,
same convention as l2/run_tile_rt.py/apps/l2/plot_footprint_maps.py --
this was right all along). See footprint_ellipse_params()'s own
docstring for the full before/after.

The SEPARATE, real bug this surfaced: plot 4 (footprint_ellipses_fpa)
tested real FPA-pixel positions (converted to east/north km via the
SAME shared, frame-wide nadir reference used for position) against each
ellipse's true-VAA orientation -- but that shared reference is only
locally angle-preserving near its own center (the same meridian-
convergence effect above), so an ellipse's TRUE orientation, tested in
that off-center shared frame, comes out visibly wrong far from it --
worse for ADM (many different azimuths around the ring, each picking up
a different distortion) than for the two quasi-1-D stripes. Fixed by
testing each footprint's ellipse-membership in a LOCAL tangent plane
centered on ITS OWN anchor position (see ellipse_outline_segments()),
not the shared frame-wide one -- removes the distortion since the test
region is always small and close to its own reference point.

Anchor placement (fixed 2026-11-09, per Sebastian: anchors must sit on
each stripe's own CENTERLINE, not wherever a raw per-pixel VZA value
happens to match most closely -- the earlier version searched the whole
stripe width for the closest VZA, which let it wander off-centerline in
the perpendicular/azimuthal direction when two pixels at different
widths had near-identical VZA):

  CROSSTRACK_STRIPE (nadir, runs along FPA columns): for every column
  present in the component, the centerline row is the midpoint between
  that column's own min/max member row (so a tilt in the stripe is
  followed, not averaged away). The real pixel nearest that midpoint
  gives a clean column -> VZA curve; targets are matched against THAT
  curve, so the result always sits on the centerline. Sign is left/right
  of the column with the smallest centerline VZA (the nadir crossing).

  ALONGTRACK_STRIPE (cross, runs along FPA rows): identical, with rows
  and columns swapped -- centerline column per row, sign up/down.

  FORWARD_STRIPE: still inherits CROSSTRACK_STRIPE's matched COLUMN
  directly (parallel stripe on the FPA), but now looks up forward's OWN
  centerline row at that column, rather than nearest-matching by pixel
  index within forward's raw member set.

Explicitly ONE exposure only, per Sebastian's 2026-11-09 instruction, as a
checkpoint before looping this over a real range of exposures. Duplicates
(does not import) haversine_bearing/footprint_axes_km/_ellipse_membership
from l2/run_tile_rt.py -- same repo convention as elsewhere (that module
pulls in elevation_sweep_timing + brdf_kernels at import time, more than
this diagnostic needs).
"""

import argparse
import os
import sys

import numpy as np
import xarray as xr
import yaml
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.lines import Line2D

sys.path.insert(0, os.path.abspath("libcam"))
from libcam.mask.retrieve_mask import MaskRetriever, MASK_BITS, BIT_UNEXPLAINED

FILL_VAL = -999.0
EARTH_R_KM = 6371.0
COMPONENTS_ORDER = ("nadir", "forward", "cross", "raps", "limb", "adm")


# ─── duplicated from l2/run_tile_rt.py (pure numpy, see module docstring) ──

def haversine_bearing(lat0, lon0, lat, lon):
    lat0r, lon0r = np.radians(lat0), np.radians(lon0)
    latr, lonr = np.radians(lat), np.radians(lon)
    dlat = latr - lat0r
    dlon = lonr - lon0r
    a = np.sin(dlat / 2) ** 2 + np.cos(lat0r) * np.cos(latr) * np.sin(dlon / 2) ** 2
    dist = 2 * EARTH_R_KM * np.arcsin(np.minimum(1.0, np.sqrt(a)))
    y = np.sin(dlon) * np.cos(latr)
    x = np.cos(lat0r) * np.sin(latr) - np.sin(lat0r) * np.cos(latr) * np.cos(dlon)
    return dist, np.arctan2(y, x)


def footprint_axes_km(vza_deg, altitude_km, half_fov_deg=np.degrees(np.arctan(10.0 / 831.16)),
                      length_vza_cap_deg=80.0):
    phi_grid = np.linspace(1e-6, np.radians(40), 200000)
    RE, Rs = EARTH_R_KM, EARTH_R_KM + altitude_km
    r_grid = np.sqrt(RE ** 2 + Rs ** 2 - 2 * RE * Rs * np.cos(phi_grid))
    vza_grid = np.degrees(np.arcsin(np.clip(Rs * np.sin(phi_grid) / r_grid, -1, 1)))
    order = np.argsort(vza_grid)
    vza_sorted, r_sorted = vza_grid[order], r_grid[order]
    R = np.interp(vza_deg, vza_sorted, r_sorted)
    theta0 = np.radians(half_fov_deg)
    w = 2.0 * R * np.tan(theta0)
    vza_for_length = min(vza_deg, length_vza_cap_deg)
    l = w / np.cos(np.radians(vza_for_length))
    return w, l


def _ellipse_membership(x_km, y_km, center_east_km, center_north_km,
                        length_km, width_km, angle_deg):
    a_km, b_km = length_km / 2.0, width_km / 2.0
    ang = np.radians(angle_deg)
    dx, dy = x_km - center_east_km, y_km - center_north_km
    xl = dx * np.cos(ang) + dy * np.sin(ang)
    yl = -dx * np.sin(ang) + dy * np.cos(ang)
    return (xl / b_km) ** 2 + (yl / a_km) ** 2 <= 1.0


SATELLITE_ALTITUDE_KM = 831.16  # Libera's nominal orbital altitude -- matches
# l2/run_tile_rt.py's --altitude-km default, which footprint_axes_km()'s R
# (slant range) is built from. NOT the per-pixel "Altitude" field the CAM
# L1B file also carries -- that one is terrain height above the WGS84
# ellipsoid AT THE VIEWED GROUND POINT (valid_range [-1000, 30000] m), a
# different quantity that happens to share the field name.


def footprint_ellipse_params(lat0, lon0, anchor_lat, anchor_lon, vza_deg, vaa_deg,
                             altitude_km=SATELLITE_ALTITUDE_KM):
    """Ellipse geometry for one pseudo-footprint anchor: local east/north-km
    tangent-plane POSITION relative to the frame's own nadir reference
    point lat0/lon0 (exact -- haversine great-circle distance/bearing has
    no flat-earth approximation in it), plus length/width/ORIENTATION.

    angle_deg = -bearing_deg, where bearing_deg is the NADIR-TO-ANCHOR
    bearing (haversine_bearing(lat0, lon0, anchor_lat, anchor_lon) --
    the same bearing already used to place east_km/north_km), NOT the
    camera's raw Viewing_Azimuth_Surface_WRT_North field.

    CORRECTED 2026-11-10 (second pass -- the 2026-11-09 revert to
    angle_deg=-vaa_deg was itself wrong; apologies for the churn). The
    physical orientation of the footprint ellipse at the anchor is,
    correctly, tangent to the great circle joining the sub-satellite
    point and the anchor (that circle lies in the same vertical plane
    as the satellite-anchor-nadir-local-zenith geometry), and the
    camera's own Viewing_Azimuth_Surface_WRT_North field IS exactly that
    tangent direction expressed as a true-north-relative bearing AT THE
    ANCHOR -- so VAA itself is not wrong, and there is still no azimuth
    defect in that field (re-confirmed: it matches
    haversine_bearing(anchor_lat, anchor_lon, lat0, lon0), the
    point-to-nadir bearing, to ~0.01-0.07deg).

    The bug is in how that true direction gets drawn on THIS pipeline's
    map. east_km/north_km are built as
    (dist*sin(bearing_from_N), dist*cos(bearing_from_N)) -- an
    azimuthal-equidistant projection centered on the frame's nadir
    point lat0/lon0, not a true-north-up tangent plane at each anchor.
    That projection's defining property is that great circles THROUGH
    the center (nadir) map to straight radial lines -- so the N-anchor
    great circle (the true orientation direction, see above) must be
    drawn as the RADIAL direction through the anchor's plotted point,
    i.e. along bearing_from_N, not along VAA (true-north-at-the-anchor).
    VAA and bearing_from_N agree only where meridian convergence is
    zero (on the nadir meridian); elsewhere they diverge by the
    convergence angle, which grows with both VZA and distance from the
    nadir meridian and, at this frame's ~74.5N reference latitude,
    reaches ~27deg by VZA~74deg on the crosstrack stripe and ~91deg
    (literally perpendicular) by VZA~79deg on the alongtrack stripe --
    matching exactly the direction-dependent misorientation Sebastian
    flagged from the rendered plots. Feeding VAA directly into this
    nadir-centered coordinate system's rotation was the bug; using the
    already-computed bearing_rad (below) fixes it for both this
    function's angle_deg and _ellipse_membership (which operates in the
    same east_km/north_km system)."""
    dist_km, bearing_rad = haversine_bearing(lat0, lon0, anchor_lat, anchor_lon)
    bearing_deg = np.degrees(bearing_rad) % 360.0
    east_km = float(dist_km * np.sin(bearing_rad))
    north_km = float(dist_km * np.cos(bearing_rad))
    width_km, length_km = footprint_axes_km(vza_deg, altitude_km)
    return dict(east_km=east_km, north_km=north_km,
               width_km=float(width_km), length_km=float(length_km),
               angle_deg=float(-bearing_deg), vza_deg=float(vza_deg), vaa_deg=float(vaa_deg),
               anchor_lat=float(anchor_lat), anchor_lon=float(anchor_lon))


def _fpa(a):
    """L1B is (CAMERA_TIME, X, Y) FPA-column-major; retrieval wants FPA
    row-first -- same transpose as apps/l1b/inspect_l1b_mask.py /
    apps/l2/collocate_adm_footprints.py."""
    return np.asarray(a).T


# ─── frame selection + retrieval ───────────────────────────────────────────

def load_frame(granule, frame_index=None):
    ds = xr.open_dataset(granule, decode_timedelta=True)
    obsid = ds["Camera_Observation_ID"].values
    # "Azimuth" (plain) was renamed/split in the new V0-4-1 schema
    # (2026-12-10, Sebastian's new ~86GB AWS CAM file) into several
    # Azimuth_Motor_Position_* variants -- same fallback as
    # elevation_sweep_timing.py's frame_headers() (see its own comment for
    # why Azimuth_Motor_Position_SPICE specifically, not _FSW_Metadata or
    # the per-exposure _Int_Time_1/_Int_Time_2 splits).
    az_field = "Azimuth" if "Azimuth" in ds else "Azimuth_Motor_Position_SPICE"
    az_all = ds[az_field].values
    ct_idx = np.where(obsid == 128)[0]
    if frame_index is None:
        chosen = None
        for i in ct_idx:
            a = _fpa(ds["Latitude"].isel(CAMERA_TIME=int(i)).values)
            if np.isfinite(a).any() and np.nanmax(np.abs(a)) > 0:
                chosen = int(i)
                break
        if chosen is None:
            raise SystemExit("no geolocated CT frame found")
    else:
        chosen = frame_index

    # "valid_pixel_mask" was renamed "Camera_Mask" in the new V0-4-1 schema
    # (2026-12-10) -- same rename elevation_sweep_timing.py's MASK_FIELDS
    # list already falls back to. Read under whichever name the granule
    # actually has, but keep storing it under the "valid_pixel_mask" KEY
    # below (that literal key is what retrieve() reads back out) so no
    # downstream code needs to change.
    mask_field = "valid_pixel_mask" if "valid_pixel_mask" in ds else "Camera_Mask"
    fields = {}
    for name in [mask_field, "Radiance", "Latitude", "Longitude",
                 "Viewing_Zenith_Surface", "Viewing_Azimuth_Surface_WRT_North",
                 "Altitude"]:
        key = "valid_pixel_mask" if name == mask_field else name
        fields[key] = _fpa(ds[name].isel(CAMERA_TIME=chosen).values)
    header = dict(cam_obs_id=int(obsid[chosen]), pixel_mask_id=0)
    az = float(az_all[chosen])
    return chosen, fields, header, az


def retrieve(fields, header, az, index):
    r = MaskRetriever(table_dir=None, verbose=False)
    mask = fields["valid_pixel_mask"].astype(bool)
    res = r.process_frame(mask, header=header, index=index, az=az)
    return r, res


# ─── pseudo-footprint anchor selection (centerline-constrained) ───────────

def centerline_curve(rows, cols, vza):
    """For a stripe's member pixels, the running-axis position -> (centerline
    perpendicular-axis position, VZA there) mapping. The running axis is
    whichever of row/col has the larger index spread; the centerline at
    each running-axis position is the midpoint between the min and max
    perpendicular-axis member pixel there (follows a tilt, not just the
    stripe's single global mean row/col). VZA at that centerline position
    is taken from the real member pixel closest to the midpoint -- so the
    resulting curve only ever uses pixels that already belong to this
    component, never an interpolated/synthetic one.

    Returns (axis, run_values, center_perp, center_vza) where axis=0 means
    the stripe runs along rows (perpendicular axis = columns) and axis=1
    means it runs along columns (perpendicular axis = rows) -- i.e. axis
    is the PERPENDICULAR axis index (0=row, 1=col), matching stripe_axis's
    original convention (the axis along which rows/cols vary the LEAST)."""
    axis = 0 if np.std(rows) >= np.std(cols) else 1
    # axis here = the RUNNING axis per the old convention (bigger spread).
    # Rename for clarity below: running axis 0 => iterate over rows is
    # wrong; recompute explicitly instead of reusing the old helper.
    run_is_row = np.std(rows) >= np.std(cols)
    run_vals = rows if run_is_row else cols
    perp_vals = cols if run_is_row else rows

    uniq = np.unique(run_vals)
    center_perp = np.full(uniq.shape, np.nan)
    center_vza = np.full(uniq.shape, np.nan)
    center_row = np.full(uniq.shape, np.nan)
    center_col = np.full(uniq.shape, np.nan)
    for i, u in enumerate(uniq):
        m = run_vals == u
        p = perp_vals[m]
        mid = 0.5 * (p.min() + p.max())
        j = np.argmin(np.abs(p - mid))
        center_perp[i] = p[j]
        if run_is_row:
            r0, c0 = u, p[j]
        else:
            r0, c0 = p[j], u
        center_row[i], center_col[i] = r0, c0
        center_vza[i] = vza[r0, c0]
    return run_is_row, uniq, center_perp, center_row, center_col, center_vza


def crosstrack_or_alongtrack_anchors(rows, cols, vza, signed_vza_targets):
    """Match each target signed-VZA sample against the stripe's own
    CENTERLINE VZA curve (see centerline_curve) -- never the raw
    full-width pixel set -- so every anchor sits on the centerline by
    construction. Sign = which side of the centerline position with the
    smallest VZA (the nadir/along-track crossing)."""
    run_is_row, run_vals, center_perp, center_row, center_col, center_vza = \
        centerline_curve(rows, cols, vza)
    finite = np.isfinite(center_vza) & (center_vza > FILL_VAL)
    run_vals, center_row, center_col, center_vza = (
        run_vals[finite], center_row[finite], center_col[finite], center_vza[finite])

    center_i = np.argmin(center_vza)
    center_run = run_vals[center_i]
    signed = np.sign(run_vals.astype(float) - center_run) * center_vza

    out = []
    for target in signed_vza_targets:
        j = int(np.argmin(np.abs(signed - target)))
        out.append(dict(row=int(center_row[j]), col=int(center_col[j]),
                        run_is_row=run_is_row, run_val=float(run_vals[j]),
                        matched_vza=float(center_vza[j]), target_vza=float(target)))
    return out, run_is_row, run_vals, center_row, center_col


def forward_anchors(rows, cols, vza, crosstrack_anchors, crosstrack_run_is_row):
    """Inherit CROSSTRACK_STRIPE's own matched running-axis coordinate
    directly (parallel stripe on the FPA -- Sebastian's instruction,
    2026-11-09), then look up FORWARD_STRIPE's own centerline at that
    same coordinate (not nearest-pixel-index matching within forward's
    raw member set)."""
    run_is_row, run_vals, center_perp, center_row, center_col, center_vza = \
        centerline_curve(rows, cols, vza)
    assert run_is_row == crosstrack_run_is_row, \
        "forward stripe is not parallel to crosstrack stripe -- axis mismatch"

    out = []
    for a in crosstrack_anchors:
        j = int(np.argmin(np.abs(run_vals.astype(float) - a["run_val"])))
        out.append(dict(row=int(center_row[j]), col=int(center_col[j]),
                        run_is_row=run_is_row, run_val=float(run_vals[j]),
                        inherited_from_run_val=a["run_val"]))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cadence-stripe-vza", type=int, default=1,
                   help="Thin the STRIPE (crosstrack/alongtrack/forward) VZA "
                        "sampling: 1 = every sweep sample (default), 2 = "
                        "every other, etc. Speeds up early runs / makes "
                        "plots less crowded. Independent of "
                        "--cadence-adm-vza.")
    ap.add_argument("--cadence-adm-vza", type=int, default=1,
                   help="Thin the ADM_CIRCLES sampling by VZA RING: 1 = "
                        "every VZA ring the retrieval produced (default), "
                        "2 = every other ring, etc. All VAA (azimuth) "
                        "positions within a kept ring are still used -- "
                        "this thins rings, not azimuth. Independent of "
                        "--cadence-stripe-vza.")
    args = ap.parse_args()

    granule = "../Libera/camera/libera-cam/data/DITL2/L1B/LIBERA_L1B_CAM_V0-3-2_20260712T001717_20260712T040151_R26281034503.nc"
    out_dir = "l2/data"
    os.makedirs(out_dir, exist_ok=True)

    with open("l2/data/vza_sweep_config.yml") as f:
        vza_cfg = yaml.safe_load(f)
    signed_vza_targets = np.array(vza_cfg["signed_vza_deg"])
    if args.cadence_stripe_vza > 1:
        signed_vza_targets = signed_vza_targets[::args.cadence_stripe_vza]
    print("stripe VZA cadence=%d -> %d stripe sample locations (of %d in the sweep)"
         % (args.cadence_stripe_vza, len(signed_vza_targets), len(vza_cfg["signed_vza_deg"])))

    # ── plot 0: confirm the static VZA config is one clean sweep ──────────
    rad_path = ("../Libera/camera/libera-cam/data/DITL2/L1B/"
               "LIBERA_L1B_RAD-4CH_V0-7-0_20260712T001238_20260712T040726_R26281034503.nc")
    rds = xr.open_dataset(rad_path)
    s, e = vza_cfg["sweep_sample_index_range"]
    rt = rds["radiometer_time"].values[s:e + 1]
    rt_s = (rt.astype("datetime64[ns]").astype(np.int64)
            - rt.astype("datetime64[ns]").astype(np.int64)[0]) / 1e9
    r_cross = rds["Cross_Track_Angle"].values[s:e + 1]
    r_vza = rds["Viewing_Zenith_Surface"].values[s:e + 1]
    r_signed = np.sign(r_cross) * r_vza
    finite = np.isfinite(r_signed) & (r_vza > FILL_VAL)

    fig, axes = plt.subplots(2, 1, figsize=(8, 7), sharex=False)
    axes[0].plot(rt_s[finite], r_signed[finite], ".", markersize=3)
    axes[0].set_xlabel("time within sweep [s]")
    axes[0].set_ylabel("signed VZA [deg]")
    axes[0].set_title("Static VZA-sweep config source: one radiometer sweep\n"
                      "(source_granule=%s, samples %d..%d)"
                      % (vza_cfg["source_granule"], s, e))
    axes[0].grid(alpha=0.3)

    stored = np.array(vza_cfg["signed_vza_deg"])
    axes[1].plot(np.arange(len(stored)), stored, ".", markersize=3)
    axes[1].set_xlabel("stored sample index (sorted)")
    axes[1].set_ylabel("signed VZA [deg]")
    axes[1].set_title("Stored config (what the camera code reads)")
    axes[1].grid(alpha=0.3)
    fig.tight_layout()
    p0 = os.path.join(out_dir, "vza_sweep_check.png")
    fig.savefig(p0, dpi=150)
    plt.close(fig)
    print("wrote", p0, "- monotonic:", bool(np.all(np.diff(r_signed[finite]) > 0)))

    # ── retrieval ───────────────────────────────────────────────────────────
    index, fields, header, az = load_frame(granule)
    print("Frame %d, Camera_Observation_ID=%d, Azimuth=%.2f"
         % (index, header["cam_obs_id"], az))
    retriever, res = retrieve(fields, header, az, index)
    print(res.summary())
    if not res.status.ok:
        raise SystemExit("retrieval failed: %s" % res.status.code)

    # reconstruct the full predicted-pixel raster (same call process_frame
    # itself makes internally -- build() is already a public method, so no
    # library change was needed) to recover WHICH pixels are "missing"
    # (predicted but not selected in the data), not just the count.
    predicted_mask, _ = retriever.build(res.phase, res.az)
    predicted_mask = predicted_mask.astype(bool)
    obs_mask = fields["valid_pixel_mask"].astype(bool)
    missing_mask = predicted_mask & ~obs_mask
    print("missing pixel check: reconstructed=%d vs res.missing=%d"
         % (int(missing_mask.sum()), res.missing))

    membership = res.membership
    lat, lon = fields["Latitude"], fields["Longitude"]
    vza = fields["Viewing_Zenith_Surface"]
    vaa = fields["Viewing_Azimuth_Surface_WRT_North"]
    alt = fields["Altitude"]
    rad = fields["Radiance"]

    # built once, reused by plot 1, the missing-pixel zoom panels, and plot 2
    label_colors = {
        "nadir": "#1f77b4", "forward": "#2ca02c", "cross": "#d62728",
        "raps": "#9467bd", "limb": "#8c564b", "adm": "#ff7f0e",
        "unexplained": "#7f7f7f", "missing": "#e377c2", "none": "#eeeeee",
    }
    nx, ny = membership.shape
    rgb = np.zeros((nx, ny, 3))
    rgb[:] = mcolors.to_rgb(label_colors["none"])
    rgb[missing_mask] = mcolors.to_rgb(label_colors["missing"])
    for name in COMPONENTS_ORDER:
        bit = (membership & MASK_BITS[name]).astype(bool)
        rgb[bit] = mcolors.to_rgb(label_colors[name])
    unexp = (membership & BIT_UNEXPLAINED).astype(bool)
    rgb[unexp] = mcolors.to_rgb(label_colors["unexplained"])

    def comp_rc(name):
        rr, cc = np.where((membership & MASK_BITS[name]).astype(bool))
        return rr, cc

    nadir_rc = comp_rc("nadir")
    cross_rc = comp_rc("cross")
    forward_rc = comp_rc("forward")
    print("component pixel counts: nadir=%d forward=%d cross=%d"
         % (len(nadir_rc[0]), len(forward_rc[0]), len(cross_rc[0])))

    # which components does "missing" fall under? -- check overlap of
    # missing_mask against each component's own PREDICTED layer (not just
    # observed membership, since missing pixels are by definition not
    # observed/labelled at all).
    fams = {k: v for k, v in retriever.solution.enabled.items() if v}
    from libcam.mask.combine_masks import combine_masks
    _, counts = combine_masks(retriever._tbl(), fams, az=res.az, frame=res.phase,
                             nx=retriever.nx, ny=retriever.ny)
    missing_by_component = {}
    print("missing pixels by predicted component:")
    for name, layer in counts["layers"].items():
        comp_missing = layer.astype(bool) & missing_mask
        n = int(comp_missing.sum())
        if n:
            print("  %s: %d" % (name, n))
            missing_by_component[name] = comp_missing

    # ── zoom panels: missing pixels are invisible at full-FPA scale (a few
    # thousand single pixels against a 2048x2048 image) -- crop tightly
    # around where they actually are, one panel per component that has any.
    if missing_by_component:
        n_panels = len(missing_by_component)
        fig, axes = plt.subplots(1, n_panels, figsize=(6 * n_panels, 6))
        if n_panels == 1:
            axes = [axes]
        for ax, (name, comp_missing) in zip(axes, missing_by_component.items()):
            rr, cc = np.where(comp_missing)
            pad = 40
            r0, r1 = max(0, rr.min() - pad), min(nx, rr.max() + pad)
            c0, c1 = max(0, cc.min() - pad), min(ny, cc.max() + pad)
            ax.imshow(rgb[r0:r1, c0:c1], origin="upper",
                     extent=[c0, c1, r1, r0])
            # overplot missing pixels explicitly -- the base rgb image
            # already colors them, but a bold marker on top makes them
            # unambiguous at this zoom.
            ax.plot(cc, rr, "x", color="black", markersize=5, markeredgewidth=1.2,
                   label="missing (%d total)" % int(comp_missing.sum()))
            ax.set_title("'%s' component: %d missing pixels (zoom)"
                        % (name, int(comp_missing.sum())))
            ax.set_xlabel("FPA col (y)")
            ax.set_ylabel("FPA row (x)")
            ax.legend(loc="upper right", fontsize=8)
        fig.tight_layout()
        pz = os.path.join(out_dir, "l2b_frame%d_missing_zoom.png" % index)
        fig.savefig(pz, dpi=150)
        plt.close(fig)
        print("wrote", pz)

    nadir_anchors, nadir_run_is_row, _, _, _ = crosstrack_or_alongtrack_anchors(
        *nadir_rc, vza, signed_vza_targets)
    cross_anchors, cross_run_is_row, _, _, _ = crosstrack_or_alongtrack_anchors(
        *cross_rc, vza, signed_vza_targets)
    fwd_anchors = forward_anchors(*forward_rc, vza, nadir_anchors, nadir_run_is_row)

    print("nadir anchors: %d, cross anchors: %d, forward anchors: %d"
         % (len(nadir_anchors), len(cross_anchors), len(fwd_anchors)))

    adm_cells_all = list(res.cells())
    vza_ring_idxs = sorted(set(iv for iv, ia, cell in adm_cells_all))
    if args.cadence_adm_vza > 1:
        keep_vza_rings = set(vza_ring_idxs[::args.cadence_adm_vza])
    else:
        keep_vza_rings = set(vza_ring_idxs)
    adm_cells = [(iv, ia, cell) for iv, ia, cell in adm_cells_all if iv in keep_vza_rings]
    print("ADM VZA cadence=%d -> %d VZA rings kept (of %d), %d cells (of %d total)"
         % (args.cadence_adm_vza, len(keep_vza_rings), len(vza_ring_idxs),
            len(adm_cells), len(adm_cells_all)))

    # one anchor dict per ADM cell (row/col pulled out here, once, so plot 2
    # and the ellipse-geometry step below both read from the same list
    # instead of two separate re-derivations of the same anchor location).
    def adm_anchor_rowcol(cell, rr, cc):
        if cell.centre_obs is not None and np.isfinite(cell.centre_obs).all():
            return cell.centre_obs
        elif cell.centre_pred is not None and np.isfinite(cell.centre_pred).all():
            return cell.centre_pred
        else:
            return float(rr.mean()), float(cc.mean())

    adm_anchors = []
    for iv, ia, cell in adm_cells:
        rr, cc = np.unravel_index(cell.pixels, membership.shape)
        ar, ac = adm_anchor_rowcol(cell, rr, cc)
        adm_anchors.append(dict(iv=iv, ia=ia, cell=cell, pixel_rows=rr, pixel_cols=cc,
                                row=ar, col=ac, tag=cell.tag))

    # ── ellipse geometry for every footprint (stripes + ADM) ───────────────
    # Reference point for the local east/north-km tangent plane: this
    # FRAME's own nadir pixel (global min finite VZA) -- there's no "tile"
    # here (one frame only), so this is the natural analogue of
    # footprints_feeding_tile()'s lat0/lon0.
    valid_vza = np.isfinite(vza) & (vza > FILL_VAL) & np.isfinite(lat) & (lat > FILL_VAL)
    nadir_flat = int(np.argmin(np.where(valid_vza, vza, np.inf)))
    nadir_row, nadir_col = np.unravel_index(nadir_flat, vza.shape)
    lat0, lon0 = float(lat[nadir_row, nadir_col]), float(lon[nadir_row, nadir_col])
    print("frame nadir reference point: row=%d col=%d lat=%.4f lon=%.4f vza=%.3f"
         % (nadir_row, nadir_col, lat0, lon0, float(vza[nadir_row, nadir_col])))

    def attach_ellipse_params(anchors):
        for a in anchors:
            r, c = a["row"], a["col"]
            a.update(footprint_ellipse_params(
                lat0, lon0, float(lat[r, c]), float(lon[r, c]),
                float(vza[r, c]), float(vaa[r, c])))

    attach_ellipse_params(nadir_anchors)
    attach_ellipse_params(cross_anchors)
    attach_ellipse_params(fwd_anchors)

    # ADM ellipse sizing: use the REAL per-pixel vza/vaa at the anchor
    # (same convention as the stripe anchors), NOT the ADM table's own
    # nominal/bin-centre cell.vza/cell.vaa. Checked directly (2026-11-09):
    # cell.vza is the ADM table's DESIGN/commanded bin-centre angle, and it
    # diverges hugely from the real achieved per-pixel VZA at that same
    # anchor pixel -- e.g. ring iv=6 (nominal 69.34 deg) sits at REAL vza
    # 45-59 deg depending on azimuth (gap 10-24 deg); ring iv=8 (nominal
    # 89.34, i.e. supposedly near-limb) sits at REAL vza only ~50-67 deg
    # (gap up to ~40 deg). This is systematic (smooth in both ring index
    # and azimuth, confirmed stable across +-1..5 px neighbor baselines --
    # not pixel noise) and consistent with the already-tracked camera FSW
    # "ADM angle boundaries" defect (Jira LIBERA-559): real pointing does
    # not land where the ADM table design says it should. Since the actual
    # PSF footprint is set by where the camera REALLY looked, not where it
    # was nominally commanded, sizing the ellipse from cell.vza made ADM
    # footprints systematically too large/too elongated relative to their
    # true local geometry (badly so at outer rings) -- this was the root
    # cause of ADM ellipses looking wildly different from same-VZA stripe
    # footprints and from each other across azimuth.
    for a in adm_anchors:
        r = min(max(int(round(a["row"])), 0), nx - 1)
        c = min(max(int(round(a["col"])), 0), ny - 1)
        a.update(footprint_ellipse_params(
            lat0, lon0, float(lat[r, c]), float(lon[r, c]),
            float(vza[r, c]), float(vaa[r, c])))

    all_footprints = (
        [("CROSSTRACK_STRIPE", a) for a in nadir_anchors]
        + [("ALONGTRACK_STRIPE", a) for a in cross_anchors]
        + [("FORWARD_STRIPE", a) for a in fwd_anchors]
        + [("ADM_CIRCLES", a) for a in adm_anchors]
    )
    lengths = [a["length_km"] for _, a in all_footprints]
    print("ellipse geometry: %d footprints, length_km range [%.2f, %.2f] "
         "(altitude_km=%.2f fixed, nadir half-width~10km by construction)"
         % (len(all_footprints), min(lengths), max(lengths), SATELLITE_ALTITUDE_KM))

    def local_pixel_scale_km(row, col):
        """Rough km/pixel near (row, col) -- real-neighbor haversine
        distance, not a physical quantity in its own right, just used to
        size the crop window below."""
        r = min(max(row, 1), nx - 2)
        c = min(max(col, 1), ny - 2)
        d_row, _ = haversine_bearing(lat[r, c], lon[r, c], lat[r + 1, c], lon[r + 1, c])
        d_col, _ = haversine_bearing(lat[r, c], lon[r, c], lat[r, c + 1], lon[r, c + 1])
        return max(float(d_row), 1e-6), max(float(d_col), 1e-6)

    def ellipse_outline_segments(a, margin_factor=1.6, min_pad=15, max_pad=500):
        """Ellipse-membership test in a LOCAL tangent plane centered on
        THIS footprint's own anchor lat/lon (haversine distance/bearing
        from the anchor itself to each candidate pixel) -- NOT the
        shared, frame-wide nadir reference the rest of this script's
        east_km/north_km uses for POSITION.

        Why two different references: east_km/north_km (position) is a
        single azimuthal-equidistant-style projection centered on the
        frame's nadir point, and haversine makes that EXACT for distance
        and bearing *from that one center* to anywhere else. But it is
        NOT locally angle-preserving away from its own center (classic
        map-projection distortion, worse at high latitude/large
        separation -- exactly the meridian-convergence effect
        footprint_ellipse_params' docstring measures directly). An
        ellipse's SHAPE/orientation (real VAA-based, true to local north
        AT THE ANCHOR) tested against pixel positions expressed in that
        same shared, off-center frame comes out visibly wrong --
        non-elliptical or misshapen on the FPA -- for anchors far from
        the shared center (every ADM anchor, at a different azimuth
        around the ring, picks up a DIFFERENT distortion). Re-centering
        the tangent plane on each anchor's own position removes this:
        the test region is always small (a crop around the anchor, sized
        below), so the flat local-tangent-plane approximation is
        excellent there regardless of where on the frame the anchor is.

        Returns (x_coords, y_coords, cropped_bool) in full-frame pixel
        coordinates, or None if no pixel of this frame falls inside the
        ellipse at all."""
        row, col = a["row"], a["col"]
        r0_px = min(max(int(round(row)), 0), nx - 1)
        c0_px = min(max(int(round(col)), 0), ny - 1)
        d_row_km, d_col_km = local_pixel_scale_km(r0_px, c0_px)
        pad_rows = int(np.clip(a["length_km"] / d_row_km * margin_factor, min_pad, max_pad))
        pad_cols = int(np.clip(a["length_km"] / d_col_km * margin_factor, min_pad, max_pad))
        r0, r1 = max(0, r0_px - pad_rows), min(nx, r0_px + pad_rows + 1)
        c0, c1 = max(0, c0_px - pad_cols), min(ny, c0_px + pad_cols + 1)

        lat_crop, lon_crop = lat[r0:r1, c0:c1], lon[r0:r1, c0:c1]
        valid_crop = (np.isfinite(lat_crop) & (lat_crop > FILL_VAL)
                     & np.isfinite(lon_crop) & (lon_crop > FILL_VAL))
        dist_crop, bear_crop = haversine_bearing(
            a["anchor_lat"], a["anchor_lon"],
            np.where(valid_crop, lat_crop, a["anchor_lat"]),
            np.where(valid_crop, lon_crop, a["anchor_lon"]))
        east_crop = np.where(valid_crop, dist_crop * np.sin(bear_crop), np.nan)
        north_crop = np.where(valid_crop, dist_crop * np.cos(bear_crop), np.nan)

        in_ellipse = _ellipse_membership(east_crop, north_crop, 0.0, 0.0,
                                         a["length_km"], a["width_km"], a["angle_deg"])
        if not in_ellipse.any():
            return None
        return np.arange(c0, c1), np.arange(r0, r1), in_ellipse

    # ── plot 1: mask components + missing ──────────────────────────────────
    fig, ax = plt.subplots(figsize=(9, 9))
    ax.imshow(rgb, origin="upper")
    ax.set_title("Frame %d -- retrieved pixel components (CT mode)\n"
                "obs=%d explained=%d unexplained=%d missing=%d"
                % (index, res.observed, res.explained, res.unexplained, res.missing))
    handles = [Line2D([0], [0], marker="s", color="w", markerfacecolor=c,
                      markersize=12, label=n)
              for n, c in label_colors.items() if n != "none"]
    ax.legend(handles=handles, loc="upper right", fontsize=8)
    ax.set_xlabel("FPA col (y)")
    ax.set_ylabel("FPA row (x)")
    fig.tight_layout()
    p1 = os.path.join(out_dir, "l2b_frame%d_mask_components.png" % index)
    fig.savefig(p1, dpi=150)
    plt.close(fig)
    print("wrote", p1)

    # ── plot 2: pseudofootprints by object ─────────────────────────────────
    fig, ax = plt.subplots(figsize=(9, 9))
    ax.imshow(rgb, origin="upper", alpha=0.5)

    tag_colors = {"CROSSTRACK_STRIPE": "#1f77b4", "ALONGTRACK_STRIPE": "#d62728",
                 "FORWARD_STRIPE": "#2ca02c", "ADM_CIRCLES": "#ff7f0e"}

    ANCHOR_MARKER_COLOR = "black"  # deliberately NOT any tag_colors value --
    # the ADM anchor was previously plotted in the same orange as its own
    # scatter dots underneath and was invisible; every anchor (all 4
    # objects) now uses this one high-contrast color/style so it reads
    # against any background color.

    def draw_anchors(anchors):
        if not anchors:
            return
        rr = [a["row"] for a in anchors]
        cc = [a["col"] for a in anchors]
        ax.plot(cc, rr, "+", color=ANCHOR_MARKER_COLOR, markersize=7,
               markeredgewidth=1.3, zorder=5)

    draw_anchors(nadir_anchors)
    draw_anchors(cross_anchors)
    draw_anchors(fwd_anchors)

    for a in adm_anchors:
        ax.scatter(a["pixel_cols"], a["pixel_rows"], s=4,
                  color=tag_colors["ADM_CIRCLES"], alpha=0.4, zorder=2)
    ax.plot([a["col"] for a in adm_anchors], [a["row"] for a in adm_anchors],
           "x", color=ANCHOR_MARKER_COLOR, markersize=7, markeredgewidth=1.3, zorder=5)

    handles2 = [Line2D([0], [0], marker="o", color="w", markerfacecolor=c,
                       markersize=10, label=t) for t, c in tag_colors.items()]
    handles2.append(Line2D([0], [0], marker="+", color=ANCHOR_MARKER_COLOR,
                           linestyle="", markersize=10, label="anchor (any object)"))
    ax.legend(handles=handles2, loc="upper right", fontsize=8)
    ax.set_title("Frame %d -- pseudo-footprint anchors by object (centerline-fixed)\n"
                "cadence_stripe_vza=%d, cadence_adm_vza=%d: "
                "crosstrack=%d alongtrack=%d forward=%d adm_cells=%d (of %d)"
                % (index, args.cadence_stripe_vza, args.cadence_adm_vza,
                   len(nadir_anchors), len(cross_anchors),
                   len(fwd_anchors), len(adm_cells), len(adm_cells_all)))
    ax.set_xlabel("FPA col (y)")
    ax.set_ylabel("FPA row (x)")
    fig.tight_layout()
    p2 = os.path.join(out_dir, "l2b_frame%d_pseudofootprints_stripe%d_admvza%d.png"
                      % (index, args.cadence_stripe_vza, args.cadence_adm_vza))
    fig.savefig(p2, dpi=150)
    plt.close(fig)
    print("wrote", p2)

    # ── plot 3: pseudo-footprint ELLIPSE OUTLINES on the FPA ───────────────
    # Sanity check before any radiance is actually averaged: does each
    # footprint's real radiance-averaging ellipse land where/how large we
    # expect, relative to the mask components underneath it?
    fig, ax = plt.subplots(figsize=(9, 9))
    ax.imshow(rgb, origin="upper", alpha=0.6)

    # ADM_CIRCLES outlines are colored by VZA RING (not a single flat
    # orange) so different rings are visually distinguishable when they
    # overlap near nadir -- needed to tell whether an apparent shape
    # difference is two DIFFERENT rings sitting close together on the FPA,
    # or a real same-ring left/right asymmetry.
    adm_ring_idxs = sorted(set(a["iv"] for a in adm_anchors))
    ring_cmap = plt.get_cmap("plasma")
    ring_colors = {iv: ring_cmap(i / max(len(adm_ring_idxs) - 1, 1))
                  for i, iv in enumerate(adm_ring_idxs)}

    n_drawn, n_offframe = 0, 0
    for tag, a in all_footprints:
        seg = ellipse_outline_segments(a)
        if seg is None:
            n_offframe += 1
            continue
        xs, ys, crop = seg
        color = ring_colors[a["iv"]] if tag == "ADM_CIRCLES" else tag_colors[tag]
        ax.contour(xs, ys, crop.astype(float), levels=[0.5],
                  colors=[color], linewidths=1.0)
        n_drawn += 1

    handles3 = [Line2D([0], [0], color=c, lw=1.5, label=t)
               for t, c in tag_colors.items() if t != "ADM_CIRCLES"]
    handles3 += [Line2D([0], [0], color=ring_colors[iv], lw=1.5,
                       label="ADM ring iv=%d (vza~%.1f)"
                       % (iv, adm_anchors[[a["iv"] for a in adm_anchors].index(iv)]["cell"].vza))
                for iv in adm_ring_idxs]
    ax.legend(handles=handles3, loc="upper right", fontsize=7)
    ax.set_title("Frame %d -- pseudo-footprint ELLIPSE outlines on the FPA\n"
                "cadence_stripe_vza=%d, cadence_adm_vza=%d: %d outlines drawn, "
                "%d had no frame pixel inside their ellipse"
                % (index, args.cadence_stripe_vza, args.cadence_adm_vza,
                   n_drawn, n_offframe), fontsize=10)
    ax.set_xlabel("FPA col (y)")
    ax.set_ylabel("FPA row (x)")
    fig.tight_layout()
    p3 = os.path.join(out_dir, "l2b_frame%d_footprint_ellipses_fpa_stripe%d_admvza%d.png"
                      % (index, args.cadence_stripe_vza, args.cadence_adm_vza))
    fig.savefig(p3, dpi=150)
    plt.close(fig)
    print("wrote", p3, "- outlines drawn:", n_drawn, "no-pixel-inside:", n_offframe)

    # ── plot 4: pseudo-footprint ellipses, TRUE shape, on a local map ──────
    # The FPA view above is pixel space, which is NOT uniform in km
    # (especially off-nadir -- that's the whole bowtie effect), so ellipse
    # size/shape there is visually distorted. This view is the undistorted
    # one: true east/north-km position, length, width and orientation.
    from matplotlib.patches import Ellipse

    fig, ax = plt.subplots(figsize=(9, 9))
    for tag, a in all_footprints:
        e = Ellipse((a["east_km"], a["north_km"]), width=a["width_km"],
                   height=a["length_km"], angle=a["angle_deg"],
                   facecolor=tag_colors[tag], edgecolor="black",
                   linewidth=0.4, alpha=0.5)
        ax.add_patch(e)
    ax.plot(0, 0, "k*", markersize=14, zorder=5)

    all_e = [a["east_km"] for _, a in all_footprints]
    all_n = [a["north_km"] for _, a in all_footprints]
    all_half = [max(a["length_km"], a["width_km"]) / 2.0 for _, a in all_footprints]
    margin = max(all_half) if all_half else 10.0
    ax.set_xlim(min(all_e) - margin, max(all_e) + margin)
    ax.set_ylim(min(all_n) - margin, max(all_n) + margin)
    ax.set_aspect("equal")

    handles4 = [Line2D([0], [0], marker="o", color="w", markerfacecolor=c,
                       markersize=10, label=t) for t, c in tag_colors.items()]
    handles4.append(Line2D([0], [0], marker="*", color="k", linestyle="",
                           markersize=12, label="frame nadir (reference point)"))
    ax.legend(handles=handles4, loc="upper right", fontsize=8)
    ax.set_title("Frame %d -- pseudo-footprint ellipses, TRUE shape on a local map\n"
                "cadence_stripe_vza=%d, cadence_adm_vza=%d: %d footprints, "
                "altitude_km=%.2f (Libera nominal, fixed)"
                % (index, args.cadence_stripe_vza, args.cadence_adm_vza,
                   len(all_footprints), SATELLITE_ALTITUDE_KM), fontsize=10)
    ax.set_xlabel("local east [km]")
    ax.set_ylabel("local north [km]")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    p4 = os.path.join(out_dir, "l2b_frame%d_footprint_ellipses_map_stripe%d_admvza%d.png"
                      % (index, args.cadence_stripe_vza, args.cadence_adm_vza))
    fig.savefig(p4, dpi=150)
    plt.close(fig)
    print("wrote", p4)


if __name__ == "__main__":
    main()
