# L2A validation pipeline — dev handoff

Written 2026-12-08 by Sebastian + Claude, to hand this thread of work to a
fresh chat so it doesn't compete for attention with the barebones
L1B->L2 Docker/AWS push happening in parallel. If you are the new chat:
read this whole file before touching code. Nothing here is implemented yet
except what's explicitly marked "working today."

## Architecture: L1B / L1X / L1Y, and the two L1Y scales

- **L1B** — real camera measurements (or, pre-flight/pre-commissioning,
  real-format test data with placeholder/dark radiance values).
- **L1X** — a camera-shaped file with VIIRS-sourced radiance substituted
  in. Needed because the real/test L1B's orbit date is in the future
  (pre-commissioning), so no matching real-world ancillary data (VIIRS,
  BRDF, ERA5) exists for that date. L1X solves this with a time-shift:
  map each L1B observation's (lat, lon, time) to an equivalent *past*
  "proxy" date/time for which real ancillary data exists, then splice
  VIIRS-sourced radiance into the camera-shaped file at that pixel.
- **L1Y** — synthetic, SHDOM-computed clear-sky TOA radiance. Conceived
  at two distinct spatial scales:
  - *Radiometer-footprint scale* — already produced today as part of the
    existing L2 CF-CAM pipeline. **Important nuance, see next section**:
    what's produced today under this name is not yet what the name
    implies for final production.
  - *Camera/L1X native-pixel scale* — **not yet built**. A new, optional,
    diagnostic-only output for QA (checking SHDOM ran correctly,
    cell-by-cell comparison against substituted/measured radiance, etc).
- Baseline production pipeline is always **L1B -> L2** (real camera +
  real radiometer L1B in, SHDOM clear-sky RT per tile, L2 CF-CAM out at
  radiometer-footprint scale). L1X-substitution and L1Y-at-camera-scale
  output are both meant to be **yml-config-toggleable options** layered
  on top of this baseline, not separate pipelines. The yml master-config
  itself is still unimplemented (design-only; see "Known gaps" below) —
  don't assume it exists.

## Important nuance on what "L2 at radiometer-footprint scale" means TODAY

As of 2026-12-08, the main L2 CF-CAM output's `cam_radiance_footprint`
value is **not** real measured camera radiance aggregated to radiometer
footprints. It's the SHDOM-computed **clear-sky (synthetic)** radiance,
aggregated/binned to radiometer-footprint scale — i.e. what's produced
today is effectively "L1Y at radiometer-footprint scale," standing in as
a placeholder ("camera-radiance proxy", per `rt_shdom()`'s own in-code
label in `run_tile_rt.py`) for what will eventually be the real
measured-radiance-aggregated-to-footprint L2 product, once real flight
radiances are mature/usable.

Separately, `run_dev_step1.py`'s `bin_measured_radiance_to_grid()` bins
the camera's own *measured* L1B `Radiance` field onto the RT grid (NOT
footprint-scale) purely for a side-by-side bias/RMSE/corr comparison
against the SHDOM output — a sanity-check diagnostic, not a production
footprint-scale aggregation of measured data.

**Don't assume `cam_radiance_footprint` in today's output is "real"
camera radiance, footprint-averaged — it isn't, yet.** Keep this
distinction sharp wherever this pipeline's outputs get compared against
VIIRS cloud products downstream, since conflating "clear-sky synthetic"
with "real measured" would invalidate the comparison.

## Open question, not yet answered (non-blocking)

Does L1Y-at-camera-scale make sense only when running against L1X (a
tight apples-to-apples check against the substituted "truth" VIIRS
radiance at the same pixel), or should it also be available when running
against real L1B? Doesn't block anything below, but affects how
permissive the yml toggle design ends up being. Worth raising with
Sebastian before finalizing that part of the config schema.

## Current status

**Working today** (separate effort, being pushed to Docker/AWS in
parallel — don't touch, don't block on it):
- Barebones L1B->L2 pipeline: `l2/run_dev_step1.py` (single tile) and
  `l2/run_orbit.py` (whole-orbit driver: builds the near-nadir day-side
  track, subprocesses `run_dev_step1.py` per tile, merges). Confirmed
  working today against the real 90.7GB camera L1B file
  (`LIBERA_L1B_CAM_V0-3-2_20260712T001717_20260712T040151_R26281034503.nc`)
  after fixing a SIGKILL/OOM bug (eager `.load()` of the whole camera
  granule in `elevation_sweep_timing.py`/`run_tile_rt.py`, replaced with
  lazy per-frame reads — see git log on those two files, 2026-12-08).
  `run_orbit.py` also just grew a `--skip-tiles N` option (2026-12-08) to
  skip past a real data-coverage gap: the radiometer L1B in this test set
  starts recording ~4.5 min before the camera L1B does, so the very first
  tiles of a track can legitimately have zero camera coverage.
- Input manifest tooling: `l2/build_input_manifest.py` (checksummed,
  cached).

**Exists but is single-tile-only, not full-orbit** (this is the starting
point for task 1 below):
- `l2/inspect_proxy_scene.py` / `l2/fetch_proxy_scene.py` — find and
  download a proxy MODIS/VIIRS scene for one tile_pick site/time.
  **Check which satellite's product this actually fetches today** — the
  code and its CLI flags (`--modis-geo`, `--modis-l1b`) are named for
  MODIS specifically, even though the surrounding docstrings call it
  "MODIS/VIIRS" generically. Confirm before assuming it already pulls
  VIIRS, since VIIRS and MODIS cloud/radiance products differ in band
  sets and file format.
- `l2/proxy_radiance.py` (dev-step-2, stage 2) — projects the cropped
  proxy scene onto real per-pixel camera geolocation via an
  ellipsoidal-Gaussian PSF, one frame at a time, looped over every
  geolocated frame overlapping the tile box.
- `l2/build_l1x.py` (dev-step-2, stage 3) — splices the projected proxy
  radiance into a cropped copy of the real camera L1B, only at pixels
  belonging to the camera's real "nadir" stripe component (configurable
  via `--components`) and covered by the downloaded proxy scene; every
  other pixel keeps its original L1B value untouched. Writes an explicit
  per-pixel provenance variable, `L1X_Proxy_Mask` (1 = real substituted
  proxy data this run, 0 = original L1B/placeholder), specifically so
  downstream code doesn't have to re-run mask retrieval to know which
  pixels are trustworthy. Also handles a units conversion
  (MODIS/VIIRS radiance in W/(m^2*sr*um) -> camera L1B's native
  W/(m^2*sr*nm)) — re-verify this conversion still applies/is correct if
  the proxy source changes from MODIS to VIIRS.
  - The one existing output of this path is a tiny single-site,
    5-frame/~20s fixture:
    `l2/data/l1x/LIBERA_L1X_CAM_V0-3-2_..._PROXY20240712T0000.nc`. Do not
    mistake this for a working full-orbit generator — it only ever ran
    for one `tile_pick`.
- `l2/fetch_brdf.py` — fetches BRDF climatology; today pointed at one
  fixed file (`VJ143C1.A2024194.002.2024221021144.h5`) regardless of
  which proxy date is actually in play. Needs to generalize to whatever
  proxy date is chosen (task 1 below) if that date varies tile-to-tile
  or run-to-run.

**Not built at all yet**:
- Full-orbit L1X generation (today: only ever built/run for one
  tile/site).
- VIIRS cloud-product download, matched to the same proxy-date granules
  used for VIIRS radiance substitution — brand new requirement, no code
  exists for this at all.
- Proxy-date-aware BRDF-climatology *selection* logic (today: one
  hardcoded file; see `fetch_brdf.py` note above).
- L1Y-at-camera/L1X-pixel-scale output option (today: SHDOM's clear-sky
  calc is only exposed at radiometer-footprint scale, inside
  `run_tile_rt.py`'s `rt_shdom()` path).
- The L2-cloud-fraction-vs-VIIRS-cloud-product comparison/validation
  script.
- The yml master-config loader. Design only (sections agreed:
  tile_pick / paths / retrieval / diagnostics / output / selection; CLI
  flag > yml value > hardcoded default precedence; pattern borrowed from
  `arcsix_lagrange_tracking/lagrange_config.yml`). Zero code written.
  Don't block task 1 below on this existing — plain CLI args are fine
  for now, same as the rest of this codebase.

## Task 1 (start here): efficient full-orbit L1X generation + matching VIIRS cloud-product pull

Build this so it generates L1X across every day-side tile of a full
orbit, and — in the same pass, not as an afterthought — downloads the
matching **VIIRS cloud product** (cloud mask / cloud fraction, same
granule/date as whatever VIIRS radiance is used for the L1X radiance
substitution) for later comparison against our own L2 cloud-fraction
retrieval. Concretely:

1. Generalize `l2/fetch_proxy_scene.py` / `l2/proxy_radiance.py` /
   `l2/build_l1x.py`'s single-tile logic (same time-shift-to-proxy-date
   mapping already established) to run across every day-side tile of a
   full orbit. `l2/run_orbit.py` is the pattern to model this after:
   build the near-nadir day-side track, then dispatch per-tile (it
   subprocesses `run_dev_step1.py` per tile today; your full-orbit L1X
   driver should look similar, dispatching whatever
   fetch+project+splice step per tile).
2. For each tile, alongside the existing VIIRS-radiance fetch, also
   download the matching **VIIRS cloud product** for the same
   granule/date — this is the new part. Confirm with Sebastian which
   specific VIIRS cloud product (e.g. a cloud-mask or cloud-fraction
   product) is the right comparison target before committing to one.
3. Also fetch BRDF climatology and ERA5 for the **proxy date** (not the
   real/future L1B date) per tile — generalizing `fetch_brdf.py`'s
   currently-hardcoded file selection to whatever proxy date each tile
   actually resolves to.
4. Be mindful of data volume/bandwidth: Sebastian flagged this as
   potentially an overnight job even before considering compute time,
   given it spans a whole day-side orbit (hundreds of tiles) of VIIRS
   downloads.
5. Keep this fully independent of the barebones L1B->L2 Docker/AWS
   effort running in parallel — don't share state, don't block on it,
   don't assume its manifest/output conventions unless they happen to be
   convenient to reuse.

## Task 2 (after task 1): run L2 against L1X with L1Y-at-camera-scale output

Once full-orbit L1X exists, point the L2 retrieval at L1X instead of
real L1B (today: no yml toggle for this, so it may need a plain CLI flag
for now — e.g. mirroring `run_dev_step1.py`'s existing
`--input-manifest` pattern but accepting an L1X-flavored manifest), run
it across the full orbit, and add the new L1Y output at camera/L1X pixel
scale (not yet built — see "Not built at all yet" above) alongside the
normal radiometer-footprint-scale L2 product.

## Task 3 (after task 2): L2 cloud fraction vs. VIIRS cloud product comparison

A separate comparison/validation script (not yet built) that reads the
VIIRS cloud product downloaded in task 1 and compares our L2 cloud
fraction against it at matching locations/times. This is a QA/validation
deliverable, not part of the core retrieval pipeline — keep it separate
from `run_orbit.py`/`run_dev_step1.py` rather than bolting it on.

## Things to NOT do

- Don't touch `l2/run_orbit.py`, `l2/run_dev_step1.py`,
  `l2/elevation_sweep_timing.py`, or `l2/run_tile_rt.py` unless
  something in them is directly blocking this work — they're the
  barebones-pipeline files being pushed to Docker/AWS in parallel today.
- Don't assume the yml master-config exists; it doesn't yet.
- Don't assume `cam_radiance_footprint` in existing dev-step-1 output is
  real measured radiance — see the nuance section above.

## Status update, 2026-12-08 (task 1 in progress, Claude + Sebastian)

**Built (untested -- no EARTHDATA_TOKEN/network/dep stack in the sandbox
that wrote these):**
- `l2/run_orbit_l1x.py` -- full-orbit L1X driver. Reuses `run_orbit.py`'s
  track-building/tile-walking (`--stride`/`--skip-tiles`/`--max-tiles`,
  same meanings) and `run_full_pipeline.py`'s own per-tile step
  functions (radiance candidate search+download, L1X build, BRDF
  auto-fetch, manifest build) in-process, per tile, stopping short of
  `run_full_pipeline.py`'s own step 4 (RT) -- that's task 2. Writes an
  `orbit_l1x_log.jsonl` ledger, one line per tile (candidate picked,
  L1X/cloud-product/manifest paths or the error that skipped it) --
  modeled on `run_full_pipeline.py`'s own `proxy_run_log.jsonl`.
- `l2/fetch_cloud_product.py` -- new: downloads the matching heritage
  cloud product (mask or properties family) for a radiance candidate's
  exact granule. **UNVERIFIED**: the VIIRS short names/collection
  (`CLDMSK_L2_VIIRS_<SAT>`/`CLDPROP_L2_VIIRS_<SAT>`, collection
  `5110`) could not be checked against LAADS DAAC/Earthdata Search from
  the sandbox that wrote this (web search was unavailable there) --
  confirm before a real VIIRS run. The MODIS side (`MOD35_L2`/`MOD06_L2`,
  collection 61) reuses `fetch_proxy_scene.py`'s already-working
  collection, lower risk.

**Open questions raised 2026-12-08, not yet resolved:**
1. **MODIS-vs-VIIRS mismatch.** `fetch_proxy_scene.py`'s `--download` is
   "only wired up for --instrument modis so far" -- VIIRS radiance
   download was never implemented. So today, L1X's substituted radiance
   is actually MODIS-sourced, not VIIRS-sourced as this doc's own
   architecture section describes L1X in general terms.
   `run_orbit_l1x.py` defaults the matching cloud-product download to
   the SAME instrument as the radiance (so task 3's comparison stays
   same-swath/self-consistent), but that means it's a MODIS cloud
   product by default too, not VIIRS. Need to decide: wire up real
   VIIRS radiance download before running this at scale, or accept
   MODIS as the standing proxy source and update this doc's wording
   accordingly.
2. **Which heritage cloud product.** Sebastian: is there a heritage
   CLDPROP-equivalent? Yes -- `CLDPROP_L2_VIIRS_<SAT>` (heritage MOD06,
   built ON TOP of the CLDMSK/MOD35 mask, not an alternative to it).
   `fetch_cloud_product.py` defaults to the lighter mask product
   (`--family mask`); `--family prop` gets the heavier properties
   product. VNP02 is NOT a cloud product (it's VIIRS calibrated
   radiance, same tier as MOD02HKM) -- flagging so it doesn't get
   conflated with CLDMSK/CLDPROP.
3. **Pixel-level archival gap (Sebastian's finding).** We want to
   validate both (a) our own per-camera-pixel cloud/clear detection and
   (b) the footprint-aggregated CF it feeds -- but the archived L2
   product only ever carries (b); the per-pixel detections that fed each
   footprint never get archived. Not fixed here -- raised as a design
   question for when task 2's L1Y-at-camera-scale diagnostic output gets
   built (candidate options: piggyback a per-pixel cloud-detection flag
   onto that same camera/L1X-pixel-scale diagnostic file since both are
   QA-only outputs at the same pixel grid, or a separately-toggled
   diagnostic archive of just the per-pixel flags). Needs Sebastian's
   decision before task 2's output schema is finalized.

Next: a real `--max-tiles` smoke test of `run_orbit_l1x.py` against an
actual orbit manifest (EARTHDATA_TOKEN + the conda env with
libera_utils/er3t/netCDF4), then task 1 step 4 (bandwidth-aware full
run) once that looks right.

## Status update 2, 2026-12-08 (VIIRS wiring + pixel-detection design decided)

**VIIRS download now wired up**, ported from the working
`~/projects/arcsix_lagrange_tracking/lagrange_tracking/satellite.py`
(confirmed real download machinery -- its own docstring: "Both MODIS
... and VIIRS ... are wired up"). This replaces this doc's earlier
UNVERIFIED guesses with real, in-use tags:
- `fetch_proxy_scene.py`: added `VIIRS_DATASET` (geo/L1B tags, per-
  satellite collections -- `5200`/`5201` vary by satellite, unlike
  MODIS's single collection 61), `download_viirs_geo()`/
  `download_viirs_candidate()`, and `--download`/`find_and_download_
  candidate()` in `run_full_pipeline.py` now dispatch on `--instrument`
  instead of hard-failing for `viirs`. Also fixed `_download_or_find_
  cached()`'s cache-glob fallback, which hardcoded a MODIS-only `.hdf`
  extension -- VIIRS/CLDPROP products are netCDF4 (`.nc`); it takes an
  `ext=` now.
- `fetch_cloud_product.py`: replaced the guessed CLDMSK/collection-5110
  path with the VERIFIED `CLDPROP_L2_VIIRS_<SAT>` / collection `5111`
  (MODIS: `MOD06_L2`/`MYD06_L2`, collection 61) -- same tags arcsix uses
  today. Default `--family` flipped from the unverified `mask` to the
  now-verified `prop`. NOAA-21's VIIRS tag is still flagged
  "unconfirmed" there (inherited from arcsix's own note -- er3t's
  registry had it commented out as "not available yet").

**Important limitation, NOT fixed by the above:** VIIRS *radiance*
download now works, but `run_full_pipeline.py`'s `build_l1x_file()` (via
`inspect_proxy_scene.inspect_crop` -> `libcam.modis.ModisGeo`/
`ModisL1B`) can only read MODIS's HDF-EOS5 swath layout. A downloaded
VIIRS VNP02MOD/VNP03MOD file has a different internal schema
(`geolocation_data`/`observation_data` groups) and fails there with a
`KeyError` -- a loud, clear failure, not silent corruption, but a
failure. So `--radiance-instrument viirs` on `run_orbit_l1x.py` is NOT
yet a working end-to-end L1X path. A VIIRS-capable L1X build needs
either a new `libcam.viirs` reader (mirroring `libcam.modis`'s
approach) or reusing er3t's own `viirs_03`/`viirs_l1b` the same careful
way arcsix does (`f03=None, auto_mask=False`, to dodge two known
upstream er3t bugs documented in that repo's `LAGRANGE_ER3T_PATCH.md`).
Not attempted -- real follow-up work, flagged rather than rushed.
Geometry-at-tile candidate ranking is also still MODIS-only for the
same underlying reason (no VIIRS geolocation reader) -- VIIRS
candidates are picked by time-offset only for now.

**Sandbox limitation, not this codebase's:** the sandbox that built all
of this has no network egress and no access to Sebastian's conda env
(`libera_utils`/`er3t`/`netCDF4` not installed there) -- only
`python -m py_compile` was possible, no real run. Sebastian has
`EARTHDATA_TOKEN` set locally, so the actual smoke test needs to run on
his own machine, in his conda env:

```
python l2/run_orbit_l1x.py \
    --input-manifest l2/data/LIBERA_INPUT_MANIFEST_01M9CE93TDVHSMJ6P6S7QYHKN6.json \
    --out-dir l2/data/l1x_orbit_test --max-tiles 2
```

(That manifest is the most recent one on disk, pointing at the real
90.7 GB camera L1B / RAD-4CH / ERA5 / BRDF files already confirmed
working today.)

**Pixel-detection archival gap -- DECIDED (Sebastian, 2026-12-08):**
carry per-camera-pixel cloud detections in the new L1Y-at-camera-scale
diagnostic output (task 2), alongside the existing clear-sky SHDOM
radiance. Concretely, that camera-pixel-scale diagnostic file will carry
three things per pixel: (1) SHDOM clear-sky radiance (already planned),
(2) our own retrieval's per-pixel cloud/clear detection, and (3) the
external VIIRS/MODIS cloud-product value from `fetch_cloud_product.py`,
projected onto the same camera pixel grid. Sebastian's own caveat: (2)
only makes sense once the retrieval actually runs on L1X rather than
real/dark L1B -- so this ties task 2's scope to also project the
external cloud-product field onto camera pixels, the same
ellipsoidal-Gaussian-PSF machinery `proxy_radiance.py` already uses for
radiance, just applied to the cloud-mask-bearing field from the CLDPROP/
MOD06 file instead. Not built yet -- recorded here so task 2's design
doesn't drop it.
