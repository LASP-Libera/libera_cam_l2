# Dockerizing libera_cam_l2

Status as of 2026-12-09: **in progress -- first real `docker build`
attempt underway locally.** The IAM/scratch-disk/static-data-convention
questions raised in the 2026-11-09 email to SDC (below) are still open
and unanswered, but that's no longer blocking local Docker work: with
MERRA2 dropped (ERA5-only ocean BRDF) and `cam_l1b`/`brdf_parms` sample
data confirmed unused and pulled from the build context (see "Still
open" below), there's a lot less riding on those answers than there
was in November. `Dockerfile`, `.dockerignore`, and
`run_docker_smoketest.sh` are committed to git as of commit `d93c7d7`
(2026-12-09) and have been reviewed, though `docker build` itself
hadn't actually been run yet as of that commit.

## The reference this was adapted from

Hong Chen's internal `cam_l2` processing code has its own working
`Dockerfile` (his comment credits it as "adapted from Libera SDC
Team"), plus `run_dock.sh` / `run_local.sh` / `run_aws.sh` showing a
full build-to-AWS path, and it genuinely has run as a container on
AWS. That project isn't public, so this doc doesn't point anyone
there -- ask a team member if you need to compare them directly -- but
the *shape* of that Dockerfile carries over directly: same base-image
style, same apt package list for the SHDOM/MPI build chain, same
`uv`-based Python install, same `OMPI_ALLOW_RUN_AS_ROOT` gotcha.

**One important thing that reference project's AWS run did NOT prove,
on purpose (Sebastian confirms this was a deliberate placeholder, not
a bug):** its `calculate_science_data()` opens every manifest file
(including the real, S3-sourced ones `run_aws.sh` uploads) just to
validate they're openable, then runs the actual retrieval against a
hardcoded local sample config instead of the real uploaded data. So
what was proven is the *container + manifest + S3-read infrastructure*
-- build, push to ECR, trigger a Step Function, read a manifest file
straight off S3 via `libera_utils.smart_open`, produce and register an
output product. What this project is now doing is wiring the *real*
retrieval through that same, already-proven infrastructure, rather
than inventing a new one.

## What's the same as the reference Dockerfile

- Base image family: a slim official Python image.
- Apt packages for the build toolchain: `gcc`, `build-essential`,
  `gfortran`, `cmake`, `openmpi-bin`, `libopenmpi-dev`, plus `curl`/
  `git`/`ca-certificates`. SHDOM here is always MPI-linked (see
  `docs/GETTING_STARTED.md` section 2), so the MPI dev package has to
  be present at build time, and the MPI runtime package stays in the
  final image too (one stage, no trimming yet).
- `CC=mpicc` / `CXX=mpicxx` / `FC=mpifort` before `make mpi`.
- `OMPI_ALLOW_RUN_AS_ROOT=1` / `OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1` --
  OpenMPI refuses to run as root otherwise, and Docker containers are
  root by default.
- `uv`-based install: `pip install uv`, then `uv sync
  --no-install-project` followed by explicit `uv pip install -e
  <path>` for each local, editable dependency, then the project
  itself.

## What's different, and why

**Base image: `python:3.12-slim`, not `3.11-slim`** -- matches this
repo's `pyproject.toml` (`>=3.12`), not a copy-paste oversight.

**Two local editable installs, not one** -- `uv pip install -e
software/er3t` AND `uv pip install -e libcam` (the reference project
only has `er3t`; this repo also depends on `libcam`, the camera
geometry / pixel-mask library forked in from `libera-cam-proxy`).

**No HDF4 system library -- verified, not assumed.** `libcam` pulls in
`pyhdf`, which the reference project doesn't depend on at all. On
macOS this is real, documented pain (`docs/GETTING_STARTED.md` section
3a). I checked whether it shows up on Linux before writing an
`apt-get install libhdf4-dev` line, and it doesn't: `pyhdf`'s published
`manylinux_2_27_x86_64` wheel (confirmed present for `pyhdf==0.11.7`,
what this repo's `uv.lock` resolves to) vendors its own
HDF4/JPEG/libtirpc/libkrb5 copies -- installed it, `ldd`'d the compiled
extension, confirmed it links those bundled copies, not a system
library. Same story for `cartopy`/`shapely`/`pyproj` (GEOS/PROJ are
vendored in their Linux wheels too). So: zero HDF4/GEOS/PROJ apt
packages needed here -- Linux is strictly easier than the macOS setup
this project's own docs already describe.

**Submodules, not vendored copies -- one extra precondition.** This
repo uses real git submodules for `software/er3t`/`software/shdom`
(pinned to Hong's `libera-l2-fixes` branches); the reference project
vendors plain copies instead. Functionally equivalent for `COPY . .`,
but `git submodule update --init --recursive` has to have already run
on the **host** before `docker build` starts -- `COPY` only sees what's
already on disk in the build context.

**cam_l2 reference data: only the ocean/land surface mask is BAKED INTO
the image now, not mounted at runtime.** Sebastian's call, 2026-11-03:
unlike L1B/ERA5, this data is completely static -- same for every run,
no per-orbit variation -- so a self-contained image is simpler to hand
to SDC/AWS than one that needs a volume wired up at every invocation.

**Revised 2026-12-09** (Sebastian: "get rid of that MERRA2 piece...
no unnecessary static placeholders"): BRDF climatology (`brdf_parms/`,
both the static MERRA2 ocean-wind sample and the static VJ143C1
land-BRDF sample) and the camera-L1B test fixtures (`cam_l1b/`) are
now EXCLUDED from the build context entirely (see `.dockerignore`),
not baked in:
  - MERRA2 ocean wind is fully bypassed now -- `run_tile_rt.py` builds
    the ocean grid directly from the real per-orbit ERA5 file
    (`cld.py`'s `read_brdf_parms(..., skip_ocean=True)`), never opens
    the static sample at all.
  - The static land BRDF sample was already effectively dead weight --
    `--brdf-land` (manifest-driven) overrides it on every real run;
    the static default is only ever read by `cld.py`'s own standalone
    `__main__` test block, not the live tile path.
  - `cam_l1b/`'s "is it needed at all" question (see "Still open"
    below, formerly open) is now settled: confirmed NOT needed --
    `read_cam_l1b()` is only reachable from that same standalone
    `__main__` block, never from `run_tile_rt.py`'s real per-tile path
    (which reads real camera L1B through `elevation_sweep_timing.py`
    instead, a completely different code path).

Only `data/sample/surface_mask/` is still baked in via `COPY`.

**The one real catch with baking it in:** `docker build`'s context tar
preserves symlinks as symlinks, and `docs/GETTING_STARTED.md` section
5b has local-dev users `ln -s` this (and, for local non-Docker runs,
the other two) into `data/sample/` from wherever they actually keep
them. A symlink pointing outside the build context becomes a dangling
link once it's inside the image -- it will NOT resolve. So building
this image specifically requires a **real copy** (`cp -rL`, not
`ln -s`) under `data/sample/surface_mask` -- `run_docker_smoketest.sh`
checks for this and refuses to build if it finds a symlink there
instead, rather than silently shipping a broken image.

## Where the data lives, for an eventual AWS run

Sebastian's current plan (2026-11-03), worked through with the above
findings in mind:

- **Camera L1B, radiometer L1B, ERA5** -- via the input manifest, from
  the start. `libera_utils.smart_open`/`cloudpathlib.AnyPath` already
  provide the actual mechanism to read a manifest-listed file whether
  it's local or on S3 (confirmed working in the reference project's
  `main_cam_l2.py`) -- the real gap is in *this* repo, not in
  `libera_utils`: `l2/run_dev_step1.py`'s `classify_manifest_files()`
  resolves each role straight to a plain path string, and
  `l2/run_tile_rt.py` opens those with plain `xr.open_dataset(path)` /
  `os.path.exists(path)`. Point that at an `s3://...` URI today and
  `os.path.exists` fails immediately, before anything tries to read
  it. Wiring `smart_open`/`AnyPath` into that file-resolution path is
  real, concrete engineering work -- not a Docker/config change -- and
  is the next code task, separate from everything else in this doc.
- **VIIRS land BRDF** (`--brdf-land`) -- manifest-driven eventually,
  local for now. No architecture change needed for this to happen
  later: it's already an opt-in override (`run_tile_rt.tile()`'s
  `brdf_land_path=` parameter), not baked into the core read path the
  way the three files above are.
- **VIIRS radiance for the proxy scene** (today's `fetch_proxy_scene.py`,
  used to build a synthetic L1X when no real camera L1B exists yet) --
  genuinely open, worth raising with SDC directly. One distinction
  worth bringing into that conversation: there are two separate VIIRS
  roles in play, not one. (1) VIIRS-as-camera-stand-in is what
  `fetch_proxy_scene.py` does today, purely to let the pipeline run
  before real camera L1B existed -- once production manifests supply
  real camera L1B from the start, this role may turn out to be a
  local-dev-only convenience with no place in the AWS path at all,
  not something that needs an L1X-staging solution for production.
  (2) VIIRS-as-ground-truth-for-cross-check (`docs/ROADMAP.md` item 2)
  is a completely different, still-future need -- comparing this
  pipeline's retrieval against VIIRS' own official cloud product, not
  raw VIIRS L1B radiance. Pre-converting L1B to L1X externally and
  staging L1X instead might solve (1) but has no bearing on (2). Worth
  separating these explicitly when this comes up with SDC, so a
  decision made for the proxy-scene question doesn't get assumed to
  also answer the cross-check question.
- **Ocean/land surface mask** -- baked into the Docker image (see
  above), not manifest-driven, not mounted. (BRDF climatology and
  camera-L1B test fixtures are excluded from the image entirely now,
  per the 2026-12-09 revision above -- nothing to place for them.)

## What's left that's an SDC question, not a code question

- What IAM role / permissions a Step-Function-triggered container
  actually gets at runtime (i.e., can it read the specific S3
  bucket/prefix the manifest points at, with no extra credential
  wiring needed on this project's side) -- "IAM" is AWS's permissions
  system (Identity and Access Management): it's about which AWS
  resources a running task is *allowed* to touch, nothing to do with
  local disk limits.
- How much local scratch disk a running task gets -- a separate,
  unrelated question from IAM, but one this project does care about
  (SHDOM writes its own per-process temp output files, and
  `l2/data/.checksum_cache.json` is local-disk-based today).
- Whether there's an existing S3 bucket/EFS convention at SDC for
  shared *static* reference data (this project's own `surface_mask`/
  `cam_l1b`/`brdf_parms`), as an alternative to baking ~700 MB into
  every image rebuild -- or whether baking it in, as decided above, is
  fine by their standards too.
- The VIIRS L1X staging question above.

## Email sent to SDC (2026-11-09)

Sent to Caitlin, covering the data-handling plan above plus the
operational questions (IAM, scratch disk):

> Hi Caitlin,
>
> we are making progress, even if it doesn't look like it from the outside 🙂. Nathan is getting up to speed as well. I have a few questions for you for dockerizing the code.
>
> Logistics: You probably saw that we now have libera_cam_l2 on the LASP Libera github. It would make sense to rename libera_cam to libera_cam_l1 for symmetry. Would you agree?
>
> My AWS questions are mainly about data handling. Current thinking:
>
> * Camera L1B, radiometer L1B, ERA5: via the input manifest, from the start. We've seen that Hong's cam_l2 demo already reads manifest files through libera_utils.smart_open (so local or S3 transparently) - we plan to use that same mechanism in libera_cam_l2's own manifest handling. We haven't started that yet - I wanted to run it by you first.
> * VIIRS land BRDF: manifest-driven eventually, local for now. Is that ok? We can always "manifestize" that later.
> * And the big one: I actually do NOT use the cam L1B file itself, but there's a preprocessor, which populates the cam radiances with VIIRS radiances that we inherit from a similar orbit (code is all written...). That then results in what I call L1X (X like proxy). It's identical to L1B except that the vacuum-tank dark radiances are replaced with actual realistic values. How can we handle this? Should we run that piece of code as part of the L2 code, or should we hand it to you, so that you can pre-process L1B->L1X on your end, then stage in S3? Note that L1B->L1X would NOT be needed once we're on orbit, although we could consider it. What that would do is grab M4 radiances and store them alongside the camera radiances - useful from a development standpoint. After all, the camera is an exploratory system, and we want to track its performance over time. Tagging it to VIIRS would be very good, but that's not currently the mechanism that we had planned originally, just something I am coming up with now.
> * Static reference data (ocean/land mask, BRDF climatology, ~700 MB, not manifest-driven, same for every run): our current plan is to bake this into the Docker image rather than mount it at runtime, since it's a fixed input and that avoids wiring up a volume for every run. Flagging in case there's already an existing S3/EFS convention at SDC for this kind of shared static reference data that we should use instead.
>
> A few operational questions:
>
> * What IAM role/permissions does a Step-Function-triggered container actually get -- specifically, can it read the S3 bucket/prefix our manifest would point at without extra credential setup on our end?
> * How much local scratch disk does a running task get? Our SHDOM solver writes its own per-process temp files, and we have a local checksum cache -- want to know if that's safe to assume.
>
> Happy to hop on a call if easier than back-and-forth over email. Let me know what doesn't match how things actually work on your end.
>
> Thanks,
> Sebastian

Nothing back yet as of 2026-11-09. See "What's left that's an SDC
question" above for exactly what's blocked on the reply.

## Prerequisite: Docker Desktop must be running

The `docker` CLI talks to a daemon over a local socket
(`unix:///Users/schmidt/.docker/run/docker.sock`); if that daemon
isn't up, every `docker` command (including this repo's
`run_docker_smoketest.sh`) fails immediately with:

```
ERROR: Cannot connect to the Docker daemon at unix:///Users/schmidt/.docker/run/docker.sock. Is the docker daemon running?
```

On this Mac the daemon is provided by **Docker Desktop** (the GUI
app, "docker.app" -- Personal edition here), not a background service
that starts on its own. Fix: launch Docker Desktop from Applications
and wait for its status to read "Engine running," then confirm from a
terminal with:

```bash
docker info
```

A working `docker info` prints both a `Client:` and a `Server:`
block (server version, containers/images counts, etc.); if it instead
prints the same connection error, the daemon still isn't up.
Confirmed working 2026-12-09 (Docker Desktop 28.3.0, Server reachable,
12 old `l2-hello` containers from a prior, unrelated Docker experiment
still sitting there stopped -- harmless, not cleaned up yet). The one
warning line `DOCKER_INSECURE_NO_IPTABLES_RAW is set` is a Docker
Desktop for Mac environment notice, not an error -- safe to ignore.

Once `docker info` succeeds, Docker Desktop can just be left running
in the background for the rest of a work session; there's no need to
re-check it before every build.

## Using it

```bash
git submodule update --init --recursive   # if not already done
cp -rL /path/to/your/copy/surface_mask data/sample/surface_mask
./run_docker_smoketest.sh /path/to/LIBERA_INPUT_MANIFEST_....json
```

Builds the image (reference data baked in) and runs
`l2/run_dev_step1.py` against the given manifest, writing CF-CAM
output to `./output_l2` on the host. This only works with a *local*
manifest today (see the S3/`smart_open` gap above) -- an S3-pathed
manifest will fail at the `os.path.exists` check until that's wired
up.

## Still open

- RESOLVED 2026-12-09: `run_docker_smoketest.sh` hardcoded
  `--platform=linux/amd64`, forcing every local build/run through
  Rosetta emulation on an Apple Silicon Mac. Caught by timing a real
  smoketest: ~19 min under Rosetta vs. ~2 min natively for the exact
  same single-tile work (confirmed via `docker exec ... ps aux`
  showing the pipeline's own Python process running under
  `/run/rosetta/rosetta`, pegged at 100% CPU with accumulated TIME
  matching wall clock almost exactly -- i.e. genuinely working the
  whole time, just paying a ~9-10x emulation tax on the numpy/xarray-
  heavy matching and BRDF-grid-building stage, not stuck). Fixed by
  having the script detect the host architecture (`uname -m`) and
  build/run natively by default; `DOCKER_PLATFORM=linux/amd64` (or
  `linux/arm64`) still forces a specific target when that's actually
  needed -- e.g. once there's a real AWS-targeted build to test.
- RESOLVED 2026-12-09: `run_docker_smoketest.sh` only mounted the
  manifest's own directory into the container (as `/app/manifest_in`),
  not the directories the manifest's listed file PATHS point at. A
  real local-DITL2 manifest failed at runtime with `FileNotFoundError`
  because its camera/rad L1B + ERA5 entries live in a sibling repo's
  data tree (`/Users/schmidt/projects/Libera/camera/libera-cam/data/...`)
  and its land-BRDF entry lives in this repo's own `l2/data/` (excluded
  from the build context by `.dockerignore` since it's local/generated
  output, not a build input) -- neither was visible inside the
  container. Fixed by having the script parse the manifest itself,
  collect the host directory of every local (non-`s3://`) file path it
  lists, and bind-mount each one read-only at the SAME absolute path
  inside the container, so the paths in the manifest JSON resolve
  unmodified. An S3-pathed manifest entry needs no mount at all (see
  the `smart_open`/`AnyPath` bullet below).
- RESOLVED 2026-12-09: `data/sample/cam_l1b/` is confirmed NOT needed
  by the real-tile path (see above) -- excluded from the image now,
  not baked in "to be safe" as this used to say.
- RESOLVED 2026-12-09: `smart_open`/`AnyPath` is now wired into all
  four manifest-resolved file roles -- cam_l1b/rad_l1b/era5 already
  went through `_open_netcdf4_any()` (done before this session, as
  part of the whole-orbit work), and `brdf_land` (the one remaining
  gap, a raw `h5py.File()` open with zero S3 awareness) was fixed this
  session via `cld.py`'s new `_open_h5_any()`. Not yet actually TESTED
  against a real `s3://...` manifest, though (no AWS run attempted
  yet) -- treat this as "should work," confirmed by code inspection,
  not as "confirmed working on AWS" until the first real AWS run.
  `os.path.exists()` on a manifest-listed path, the specific failure
  mode this bullet originally warned about, no longer appears anywhere
  in `run_dev_step1.py`/`run_tile_rt.py`'s file-resolution code at all.
- No multi-stage build / image-size trimming attempted.
- The SDC-side questions listed above.
