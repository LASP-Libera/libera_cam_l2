# Roadmap / future work

Where this stands as of 2026-11-03: the pipeline runs end to end for one
hand-picked 100x100km tile (`tile_pick.yml`) on one DITL2 orbit -- SHDOM RT,
cloud-fraction retrieval, QA plots, CF-compliant output.

**This is not yet a working orbit-level pipeline, and dockerizing it does
not change that.** `--pad-to-orbit` only *reshapes* that one tile's result
into a full-orbit-length output array (fill values everywhere else) -- it
does **not** loop the RT/retrieval over every tile in an orbit. Looping
over tiles has not been implemented at all yet. Once this repo is
dockerized (item 4), the SDC team can run/test whatever is in it at that
point -- but "dockerized" and "done" are different milestones: this
pipeline isn't done, in the sense of being a real operational orbit-level
product, until item 1 (whole-orbit looping) actually exists.

Roughly in order of how soon each is likely to matter:

1. **Whole-orbit processing -- DONE as of 2026-12-08/09.** `l2/run_orbit.py`
   now loops the existing per-tile pipeline across every day-side tile in
   an orbit and merges the results into one radiometer-footprint-shaped
   L2 file with one output manifest (added 2026-12-09). First full-orbit
   test run (2026-12-08 night): 282/282 tiles attempted, 211 succeeded.
   Remaining work on this item, not full reprocessing: (a) most of the 71
   failures showed zero output before failing -- likely lost to stdout
   buffering (`nohup ... >&`), not yet re-run with `python3 -u` to see the
   real errors; (b) a land-BRDF-type fallback bug and an index-underflow
   bug (both found and the latter fixed 2026-12-09) accounted for only 5
   of the 71; (c) see items 8-9 below for two related, lower-priority
   data-quality items surfaced by this run.

2. **VIIRS cross-check.** Compare this pipeline's cloud detection and cloud
   fraction against VIIRS' own operational cloud mask / CF retrieval for
   the same scene, eventually across a whole orbit. Needs real VIIRS
   imagery wired into the pipeline as an input, not just used as a proxy
   radiance source the way `fetch_proxy_scene.py` uses it today.

3. **Operational-mode coverage -- only CT exercised so far.** Everything
   run/verified through this pipeline to date has been in the camera's CT
   (cross-track, `Operational_Mode` 128) mode. The camera also has other
   operational modes -- at least RAPS and ET, and possibly others -- that
   this pipeline has not been run against or adapted for at all yet;
   extending (and testing) the pipeline for those modes is unstarted.

4. **Dockerize for operations.** The `Dockerfile` here is a start; getting
   it into an actual operational pipeline is a separate integration task.
   This is what lets the SDC team run/test the pipeline themselves -- but
   it's orthogonal to item 1: dockerizing the current single-tile pipeline
   doesn't make it orbit-capable, it just makes whatever exists at the
   time easier to run elsewhere.

5. **ATBD documentation.** Write up the algorithm (current approach, and
   eventually the angular-index and camera-time-CF approaches below) in
   ATBD form.

6. **Readability / cleanup pass.** A fair amount of this code was ported
   and patched under time pressure (see `docs/PATCHES.md` and the
   `apps/l2` -> `l2` path cleanup) -- worth a pass to make the structure
   and naming more self-explanatory for someone encountering it fresh.

7. **New algorithm development:**
   - Incremental: improve the existing cloud-detection / cloud-fraction
     approach (current standard algorithm).
   - New direction: an angular-index-based approach, of particular
     interest in the Arctic (where SZA/VZA geometry and surface
     conditions make the current approach weakest).
   - Another new direction: the so-called "camera time CF" algorithm --
     yet to be developed; no design specifics recorded here yet.

8. **BRDF rolling history fallback -- not blocking, scheduled post-Docker.**
   The land-BRDF "no valid VJ143C1 retrieval in this tile's domain" case
   used to hard-crash: cells were left at a -999 fill value (Sebastian,
   2026-10, to avoid crashing `find_nearest` on an empty source), but
   that -999 then reached SHDOM's surface-property file as a literal
   albedo and SHDOM itself aborted with "STOP Error [_brdfSurface]:
   Unknown BRDF type," killing the whole tile -- caught 2026-12-09 via
   tile_1069 of the gappy local run (lat=72.27 lon=161.39, 1472
   land-flagged cells, none with a valid retrieval).

   **INTERIM FIX (2026-12-09, in place now):** those cells fall back to
   the same ice/snow BRDF defaults used for unclassifiable surface
   (fiso=0.986 etc, type code 4.0) instead of -999, so the tile no
   longer crashes. This is explicitly a stopgap, not the real fix --
   it's silently using the wrong BRDF for land cells that are plausibly
   NOT ice/snow, just flagged loudly in the log (`gen_brdf_shdom`
   warning) so it isn't mistaken for a real retrieval.

   **REAL FIX (not yet built):** keep a rolling ~14-day local cache of
   VJ143C1 granules and fall back day-by-day through it before widening
   the search radius (to ~100km) and, as a last resort, the ice/snow
   fallback above (or a fixed Lambertian land albedo) as the final
   stage. Needs real engineering (extending `l2/fetch_brdf.py` to walk
   the history on a miss), not a quick patch.

9. **Real sea-ice product (NSIDC-0051) -- not blocking, scheduled
   post-Docker.** Confirmed via the pipeline delivery spec (CF-CAM tab,
   row 68) and Hong's original design slides (`Libera STM L2 CF.pptx`,
   slide 6): the intended design identifies ice/snow extent from a real
   daily product (originally NSIDC NISE/sea-ice-concentration, spec now
   calls out NSIDC-0051 specifically) and applies a named BRDF kernel
   ("Vikas Nataraja's" RTLSR-Jiao snow/ice kernel) to those cells. The
   current code is a documented placeholder (spec's own words): it
   infers ice residually (not land, not ocean, per the static EASE2
   mask) and reuses Vikas' kernel's typical fixed output values
   (fiso=0.986, fvol=0.033, fgeo=0.000) rather than the real per-pixel
   calculation. The spec says those fixed constants are fine to keep;
   only the ice-extent detection needs to move to the real NSIDC-0051
   daily product (currently not even in this repo's data tree). Not a
   quick fix -- needs sourcing/staging NSIDC-0051 and wiring it in
   alongside (not instead of) the existing land/ocean mask logic.
   Staging pattern: same shape as the VIIRS BRDF files -- a per-date
   fetch script (parallel to `l2/fetch_brdf.py`) that pulls the day's
   NSIDC-0051 granule, a manifest entry/role for it (parallel to
   `brdf_land`), and `run_tile_rt.py`/`cld.py` reading it per-orbit
   instead of a static yml default. Not written yet.

10. **"Zero pooled camera pixels in tile box" -- 5/29 tiles in the
    2026-12-09 gappy local run, not blocking, tabled for after the AWS
    checks (Sebastian has a preliminary idea on the cause).**

    How this data was generated: `run_gappy_local.sh` ->
    `python3 -u l2/run_orbit.py --input-manifest
    l2/data/LIBERA_INPUT_MANIFEST_01M9CE93TDVHSMJ6P6S7QYHKN6.json
    --out-dir l2/data/orbit_run_gappy --stride 40` -- a "gappy" run
    meaning only every 40th candidate day-side tile along the orbit is
    processed (29 tiles total for this orbit), not every tile; each
    tile is one subprocess call to `l2/run_dev_step1.py` dispatched by
    `run_orbit.py`.

    What "zero pooled" means: for each tile, `chop()` first finds a
    radiometer (RAD-4CH) sample near the requested site, then
    `pool_stripe_pixels()` (in `elevation_sweep_timing.py`) collects
    ("pools") every geolocated camera pixel from however many camera
    frames fall in the matched time window around that sample --
    typically several million pixels across ~95-98 frames. "Zero
    pooled camera pixels in tile box" means that pool of millions of
    real camera pixels was non-empty, but after checking which of
    them fall inside this one tile's 100x100 km box around the
    requested site, none did -- i.e. the camera had plenty of data in
    this time window, just not pointed at this specific small patch of
    ground. (This is a distinct failure mode from the "granule-edge
    gap" case elsewhere in this run, where the radiometer sample's
    time had literally no overlapping camera frames at all.)

    Symptoms / why this looks like a bug, not real geometry: all 5
    failures (tile_0709/0789/0869/1859/1939) sit on the same two
    Pacific-crossing orbit passes near the dateline; every other tile
    on this orbit (Arctic, land, mid-ocean) succeeded. The closest
    real pooled pixel in 4 of the 5 cases was 179-303 km from the
    requested site, at a bearing of 350-352 deg -- the along-track
    direction the spacecraft is moving through this stretch -- and the
    5th (387 km) was at 168 deg, almost the exact reverse. That tight
    directional clustering (not random bearings, which is what "the
    ground track just never came close" would predict) points at a
    systematic along-track offset somewhere in the matched camera-frame
    window, rather than the satellite genuinely never passing near
    these sites. Diagnostic map (ground track + miss vectors) generated
    2026-12-09 and sent to Sebastian in chat; not yet saved into the
    repo.

    Likely starting point whenever this is picked back up:
    `narrow_frame_range()` in `elevation_sweep_timing.py` and whatever
    sets the `[win_t0, win_t1]` window / `t_ref` it's handed from
    `chop()` -- `narrow_frame_range` itself looked correctly bracketed
    on a first read (2026-12-09), so the offset, if real, is more
    likely upstream of it, not inside it.

11. **Per-tile camera-frame geolocation is likely redone redundantly
    across adjacent tiles in an orbit run -- earmarked 2026-12-10,
    Sebastian, not yet implemented.**

    Diagnosis (from reading `chop()`/`tile()` in `run_tile_rt.py`, not
    yet confirmed with real timing numbers): `chop()` picks a
    camera-frame window of +/-`--window-s` (default 300 s, so ~600 s
    wide) around each tile's matched radiometer sample time, and
    `tile()` geolocates every camera frame in that window from
    scratch. But `run_orbit.py`'s default `--stride 4` only advances
    ~22 s between consecutive tiles (4 scan cycles at ~5.5 s each). A
    600 s window moving in ~22 s steps overlaps itself by ~96%, and
    each tile is its own independent `subprocess.run()` call (see
    `run_one_tile()`) with no memory of any other tile -- so adjacent
    tiles are very likely re-geolocating almost the same ~15 camera
    exposures over and over, once per tile, for the entire orbit.
    Suspected (not yet measured) to cost more wall-clock time than the
    SHDOM solve itself.

    **Real fix (not yet built):** restructure so nearby tiles share/
    cache the geolocated-frame work instead of redoing it -- e.g. one
    process walking the orbit and caching already-geolocated frames
    across tiles whose `+/-window_s` windows overlap, with only the
    cheap per-tile crop/pool step repeated. This is a real architecture
    change (from "N independent, crash-isolated subprocesses" to a
    shared in-process loop) and needs its own fault-handling story so
    one bad tile doesn't take the whole run down -- not a quick patch.

    **Tempting but riskier alternative, NOT recommended without more
    care:** just shrink `--window-s`. The 300 s default is plausibly
    sized with margin for near-limb tiles, where a radiometer
    footprint's modeled ellipse can stretch enormously (see the
    VZA-capped-at-25,760-km case in `footprints_feeding_tile()`'s
    docstring) -- a window sized only for the tile's own nadir
    ground-track crossing time could silently drop a stretched-but-
    real footprint that still overlaps the tile box. Any change here
    needs the window sized to the worst-case stretched footprint, not
    eyeballed down from the default.

    Real numbers on how much of the per-tile wall time is `chop`/
    `tile`/`footprints_feeding_tile` vs. `rt_shdom` are now available
    per tile in `orbit_stats.jsonl` and aggregated in each run's
    `RUN_SUMMARY.md` (see `l2/run_dev_step1.py`'s `--result-json` /
    `l2/run_orbit.py`'s `write_run_summary()`, added 2026-12-10) --
    check those before investing in either fix above.

Not yet captured as GitHub issues -- this is a starting list for
discussion, not a committed schedule.
