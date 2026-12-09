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
   The land-BRDF "no valid VJ143C1 retrieval in this tile's domain"
   fallback (currently a hard crash via an unset SHDOM surface type --
   see item 1c) needs a real fix: keep a rolling ~14-day local cache of
   VJ143C1 granules and fall back day-by-day through it before widening
   the search radius (to ~100km) and, as a last resort, a fixed
   Lambertian land albedo. Needs real engineering (extending
   `l2/fetch_brdf.py` to walk the history on a miss), not a quick patch.
   Today's code just fails on this rather than silently using the wrong
   value, which is an acceptable interim state.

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

Not yet captured as GitHub issues -- this is a starting list for
discussion, not a committed schedule.
