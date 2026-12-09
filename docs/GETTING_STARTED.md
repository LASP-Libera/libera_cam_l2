# Getting started

## 1. Clone with submodules

```bash
git clone --recurse-submodules git@github.com:LASP-Libera/libera_cam_l2.git
cd libera_cam_l2
```

If you already cloned without `--recurse-submodules`:

```bash
git submodule update --init --recursive
```

This pulls `software/er3t` and `software/shdom` at the exact commits this repo is pinned to -- Hong Chen's own public GitHub repos, on his `libera-l2-fixes` branches (see `.gitmodules`). Don't expect (or make) any local changes inside `software/`; the fixes this project needs beyond Hong's `release/v0.2.0-alpha.1` are real commits on those branches, not a local patch layer -- see `docs/PATCHES.md` for what they are and why.

## 2. Build SHDOM

Requires a Fortran compiler (`gfortran`), CMake, and an MPI
implementation -- `shdom` here is always MPI-linked, no separate
serial build. Three separate things have to be present, and each
missing one fails differently, two steps apart from where the actual
cause is, which makes this easy to mis-diagnose one piece at a time
(ask first, don't guess -- `which gfortran cmake mpifort` and check
each is non-empty before building):

- **CMake.** `make mpi` shells out to `cmake` itself (see
  `software/shdom/Makefile`); if it isn't installed, `cmake: not
  found` leaves `build/` empty and the follow-on `make` fails with
  "No targets specified" two steps downstream of the real cause.
  Install with `sudo apt-get install cmake` / `conda install -c
  conda-forge cmake` / `pip install cmake` (the last two need no
  root).
- **gfortran.** The actual Fortran compiler.
- **The MPI *development* package, not just its runtime/CLI tools.**
  On Debian/Ubuntu this is `libopenmpi-dev` specifically -- a
  *different* package from `openmpi-bin`/`libopenmpi3`, which alone
  are not enough: CMake's `find_package(MPI REQUIRED COMPONENTS
  Fortran)` needs the Fortran `.mod` files `libopenmpi-dev` installs
  (at `/usr/lib/<arch>/fortran/gfortran-mod-<N>/openmpi/` on
  Debian/Ubuntu -- the exact `<N>` is hard-coded per Debian's own
  packaging, unrelated to your actual installed gfortran version, so
  don't be alarmed if the number in a CMake error doesn't match `gcc
  --version`). Missing just this one package produces a confusing,
  two-levels-deep error: CMake gets far enough to identify your
  Fortran compiler, then fails with `Imported target
  "MPI::MPI_Fortran" includes non-existent path ".../gfortran-mod-N/
  openmpi"` -- which looks like a broken/corrupted MPI install, but
  usually just means `apt-get install libopenmpi-dev` was never run.
  `sudo apt-get install openmpi-bin libopenmpi-dev` installs both
  (conda: `conda install -c conda-forge openmpi`, which includes the
  Fortran bindings by default).

```bash
cd software/shdom
mkdir -p build && make mpi
cd ../..
```

Then set `SHDOM_EXE` and put the new binaries on `PATH`. **Use the real,
full path to wherever you cloned this repo -- not `$(pwd)`/`` `pwd` `` --
if you're adding these lines to your shell rc file** (`~/.bashrc`,
`~/.cshrc`, ...) so they survive new shells, which you should: `$(pwd)`/
`` `pwd` `` gets re-evaluated every time a new shell starts, at whatever
directory *that shell* happens to start in (usually your home directory),
not this repo's location. Typed by hand at a terminal already sitting in
this repo, `$(pwd)` looks right and even works once -- then silently
breaks on the next new shell, pointing `SHDOM_EXE` one directory level too
high at a file that doesn't exist (`<home>/software/shdom/...` instead of
`<home>/<wherever-you-cloned-this>/software/shdom/...`), which surfaces
downstream as `mpirun was unable to launch ... could not access or execute
an executable`. Run `pwd` once, by hand, right now, from this repo's root,
and substitute its actual output for `<repo-path>` below:

```bash
# bash/zsh:
export SHDOM_EXE="<repo-path>/software/shdom/build/bin/shdom"
export PATH="<repo-path>/software/shdom/build/bin:$PATH"

# csh/tcsh:
setenv SHDOM_EXE "<repo-path>/software/shdom/build/bin/shdom"
setenv PATH "<repo-path>/software/shdom/build/bin:$PATH"
```

## 3. Python environment

This project uses [`uv`](https://docs.astral.sh/uv/) -- the same tool
the Dockerfile uses, so your local environment and the containerized
one are built the same way.

### 3a. `pyhdf` needs the HDF4 C library first

`pyhdf` (an `er3t`/`cam_l2` dependency) compiles a C extension against
the old NASA HDF4 library -- a system library, not something `uv`/pip
installs for you. If this step is skipped, `uv sync` fails while
building `pyhdf` with `fatal error: 'hdf.h' file not found`.

If you already have a conda environment with a working `pyhdf` in it
(common on LASP machines -- check with `conda env list`, then
`ls <env-path>/include/hdf.h`), just point at it:

```tcsh
setenv INCLUDE_DIRS "<env-path>/include"
setenv LIBRARY_DIRS "<env-path>/lib"
```
```bash
export INCLUDE_DIRS="<env-path>/include"
export LIBRARY_DIRS="<env-path>/lib"
```

Otherwise, get HDF4 from conda-forge into a small, dedicated
environment -- `-p` with a path under your home directory avoids
touching (or needing write access to) any existing/shared conda
install, and avoids the large, unrelated update cascade that
installing into an existing env can trigger:

```bash
conda create -p ~/.conda-envs/hdf4-libs -c conda-forge hdf4 -y
```

then point `INCLUDE_DIRS`/`LIBRARY_DIRS` at `~/.conda-envs/hdf4-libs/{include,lib}`
the same way as above. (Homebrew no longer packages `hdf4` as of
2026, so `brew install hdf4` will not work.)

**This also needs a runtime fix, every time, not just at build time.**
`pyhdf`'s compiled extension looks up `libmfhdf.0.dylib` via `@rpath`
on macOS, and the default fallback search does not include wherever
HDF4 actually lives -- so `import pyhdf` (or anything importing it,
like `er3t`) fails with `Library not loaded: @rpath/libmfhdf.0.dylib`
unless the linker is told where to look, in every shell, not only
during `uv sync`. Put this in your shell rc file (`~/.cshrc` for
csh/tcsh), using the same `<env-path>` as above:

```tcsh
setenv DYLD_FALLBACK_LIBRARY_PATH "<env-path>/lib"
```
```bash
export DYLD_FALLBACK_LIBRARY_PATH="<env-path>/lib"
```

(On Linux, the equivalent is `LD_LIBRARY_PATH` rather than
`DYLD_FALLBACK_LIBRARY_PATH` -- not yet verified against this repo's
own environment, since development so far has been on macOS.)

### 3b. Build the environment

```bash
pip install uv   # if you don't already have it
uv sync
```
```tcsh
source .venv/bin/activate.csh
```
```bash
source .venv/bin/activate
```

`uv sync` installs `cam_l2` and the pinned, editable `er3t` submodule
on its own (via `[tool.uv.sources]` in `pyproject.toml`) -- no
separate `uv pip install -e ...` step needed.

Sanity-check:

```bash
python -c "import er3t; import cam_l2; import pyhdf; print('er3t + cam_l2 + pyhdf OK')"
which shdom || echo "put software/shdom/build/bin on PATH, or set SHDOM_EXE"
```

### 3c. Fetch `er3t`'s reference data

`er3t` ships its own data installer for a public reference-data bundle
it needs at runtime (solar spectra, absorption coefficients, phase
functions, standard atmosphere profiles) -- none of this is Libera- or
LASP-specific, and none of it is in this repo. Without it, any real RT
step (e.g. `rt_shdom()` in `run_tile_rt.py`) fails looking for a file
like `software/er3t/er3t/data/atmmod/afglus.dat`.

```bash
cd software/er3t
./install.sh        # needs gdown, already installed into .venv by step 3b
cd ../..
```

Downloads a tarball from a public Google Drive link and extracts it
into `software/er3t/er3t/data/` -- expect this to take a while (no
published size; budget for it being large, same spirit as the DITL2
camera L1B above).

`./install.sh` works the same from any shell as of
`libera-l2-fixes` -- earlier versions had no `#!` line, which tcsh in
particular mis-handled (treated it as a csh script instead of running
it with bash, since tcsh's shebang-less-script heuristic keys off the
first character being `#`). If you ever see a stray `usage: conda ...`
/ `Invalid null command` error instead of the expected gdown/tar
output, run `bash install.sh` explicitly instead of `./install.sh`.

## 4. Earthdata token

Only needed if you'll use `--proxy-date` or let BRDF auto-fetch
actually download something; not needed for a plain run against
already-cached files.

**Every user sets their own token in their own shell rc file --
nothing is ever hardcoded in this repository.**

Get the token from <https://urs.earthdata.nasa.gov/> -- NOT the
ladsweb.modaps.eosdis.nasa.gov "LAADS DAAC tokens" page some older
docs (including a warning message printed by this project's own
vendored `er3t` dependency) point you at; that page is broken as of
2026-11 (confirmed 2026-11-09 -- dead link). If you already have an
Earthdata account:

1. Log in at <https://urs.earthdata.nasa.gov/> and click the "Generate
   Token" tab -- or go directly to
   `https://urs.earthdata.nasa.gov/users/<your-username>/user_tokens`
   (replace `<your-username>` with your own Earthdata username) and
   click Generate Token there.
2. Add it to your shell rc file and reload it:

```bash
# bash/zsh (~/.bashrc or ~/.zshrc):
export EARTHDATA_TOKEN="your-token-here"
source ~/.bashrc

# csh/tcsh (~/.cshrc):
setenv EARTHDATA_TOKEN "your-token-here"
source ~/.cshrc
```

3. Verify it's set, and optionally that it actually works end to end
   (downloads a small test image via the same `er3t.util.daac` call
   this project's own BRDF/proxy-scene fetching uses internally --
   needs internet, ~30 s):

```bash
python l2/tests/verify_earthdata_token.py             # just checks it's set
python l2/tests/verify_earthdata_token.py --worldview  # actually exercises it
```

## 5. External data (not in this repository)

### 5a. Real mission data (DITL2)

Not in this repository, by design -- the real camera/radiometer L1B and
ERA5 reanalysis files for this orbit run into the tens of GB (the camera
L1B alone is ~90 GB), so they're never pushed to git. `data/DITL2/` is
gitignored for exactly this reason (the small synthetic fixtures under
`data/l2_cam_sample/` are unaffected and stay tracked).

`build_input_manifest.py` (and therefore `run_full_pipeline.py`, which
calls it when no `--input-manifest` is given) looks for three files at
fixed default paths:

```
data/DITL2/L1B/LIBERA_L1B_CAM_V0-3-2_20260712T001717_20260712T040151_R26281034503.nc
data/DITL2/L1B/LIBERA_L1B_RAD-4CH_V0-7-0_20260712T001238_20260712T040726_R26281034503.nc
data/DITL2/ERA5/39cfa975852f21f218547a3706f8c128.nc
```

Get the team's copy of these (ask Sebastian or whoever ran this DITL2
orbit -- not distributed via this repo), then either:

- **symlink them in** (recommended -- avoids a second ~90 GB copy on
  disk):
  ```bash
  ln -s /path/to/your/DITL2 data/DITL2
  ```
- place real copies at those same paths instead, or
- pass `--cam-l1b`/`--rad-l1b`/`--era5` explicitly to
  `build_input_manifest.py` (or to `run_full_pipeline.py`, which
  forwards any flag it doesn't itself define) to point at wherever you
  actually keep them.

The first run that needs a manifest computes an MD5 of each file to
validate it -- expect the ~90 GB camera L1B to take a while the first
time (chunked/streamed, so it won't blow up your RAM, but it still has
to read all 90 GB off disk). Reruns reuse a cached checksum (keyed on
each file's path/size/mtime) from `l2/data/.checksum_cache.json`
and are near-instant; delete that file, or pass `--no-checksum-cache`,
to force a fresh hash.

The resulting `LIBERA_INPUT_MANIFEST_*.json` (written under
`l2/data/` by default) records each file's **absolute path on your
machine**, so it's inherently per-machine, non-shareable output -- that,
plus the checksum cache, is why `l2/data/` is also gitignored.

### 5b. cam_l2 reference data (surface mask, BRDF climatology)

`run_tile_rt.tile()` reads a few things through `cam_l2`'s own
`data/sample/input.yml` -- the EASE2 land/coast surface mask, a sample
VJ143C1 land BRDF file, and a sample MERRA2 ocean-wind reanalysis file.
**Updated 2026-12-09** (Sebastian: "get rid of that MERRA2 piece...
no unnecessary static placeholders") -- of these three, only the
surface mask is still actually read on a real-tile run:
- Land BRDF is overridden whenever `run_full_pipeline.py` auto-fetches
  a real BRDF file or is given `--brdf-land` (the common case, and the
  only case any real/AWS run uses): the config's file path is swapped
  *before* anything is read, so the sample VJ143C1 file is never
  opened at all -- this part was already true before today.
- MERRA2 **used to be** overridden unconditionally but only in VALUE,
  after `read_brdf_parms()` had already opened the sample file to
  establish the ocean lon/lat grid (so it "had to physically exist"
  even though its contents never mattered) -- that's now fixed.
  `read_brdf_parms(skip_ocean=True)` (new 2026-12-09) skips opening
  MERRA2 entirely whenever a real `era5_path` is given (every real/AWS
  run); `run_tile_rt.py` builds the ocean grid directly from ERA5's
  own native lon/lat axes instead. The sample MERRA2 file is no longer
  needed on disk at all for a real-tile run.

So for any real/AWS run, `data/sample/surface_mask/` is the only one
of these three still required. `cam_l1b/` and `brdf_parms/` remain
relevant only if you're running `cld.py`'s own standalone `__main__`
test block directly (a VIIRS-shaped-sample-data code path, unrelated
to the real per-tile pipeline -- see `docs/DOCKER.md`), not for
anything `run_full_pipeline.py`/`run_orbit.py` do.

`input.yml` itself is tiny and **is** tracked in this repo
(`data/sample/input.yml`); the files it points at are not, and are
gitignored. These come from Hong Chen's own internal `l2_cam` project,
which isn't published anywhere external -- **for now, request them
from a team member (e.g. Sebastian)**, don't go looking for a public
source. That's expected to change for `surface_mask/` at least: it's
standard public reference data (see the TODO below), and the plan is
for it to become directly downloadable on its own -- no team member
needed -- once that fetch step exists. Until then, ask.

The exact files, by subdirectory (~700 MB combined):

- `data/sample/surface_mask/` (~61 MB) -- **confirmed needed**
  (`sfc.f_land` in `input.yml`, read directly, never overridden):
  - `EASE2_M03km.LOCImask_land50_coast0km.11568x4872.bin`
  - `NSIDC0772_LatLon_EASE2_M03km_v1.1.nc`
- `data/sample/cam_l1b/` (~109 MB) -- **confirmed NOT needed** for the
  real-tile pipeline, as of 2026-12-09 (the real camera L1B is handled
  entirely through `elevation_sweep_timing.py`, not this config's
  `cam.f_geo`/`cam.f_rad` -- `read_cam_l1b()`, the only function that
  reads those, is only reachable from `cld.py`'s own standalone
  `__main__` test block):
  - `cam_geo.h5`
  - `cam_rad.h5`
- `data/sample/brdf_parms/` (~537 MB) -- **confirmed NOT needed** for
  a real-tile run, as of 2026-12-09 (previously "needed on disk, even
  though neither file's values end up mattering" -- see the MERRA2 fix
  above):
  - `MERRA2_400.inst1_2d_asm_Nx.20210518.nc4` -- no longer opened at
    all when a real `era5_path` is given (every real/AWS run).
  - `VJ143C1.A2021138.002.2024158071341.h5` -- never actually opened
    once `--brdf-land`/auto-fetch provides a real file (unchanged from
    before).

For a real-tile run, only `surface_mask/` needs placing:

```bash
ln -s /path/to/your/copy/surface_mask data/sample/surface_mask
```

`cam_l1b/` and `brdf_parms/` are only needed if you're specifically
exercising `cld.py`'s own standalone `__main__` test block (see
above) -- symlink those two as well only if that's what you're doing:

```bash
ln -s /path/to/your/copy/cam_l1b    data/sample/cam_l1b
ln -s /path/to/your/copy/brdf_parms data/sample/brdf_parms
```

**TODO (Sebastian, 2026-11-03):** of these three, only `surface_mask/`
is actually fixed, standard, orbit-independent reference data -- unlike
DITL2, it never changes between runs, so it's a good candidate for its
own small fetch-on-install step later (same spirit as
`software/er3t/install.sh`'s public-data download), rather than
something every new user has to be handed by hand. Status of the two
files in it, checked 2026-11-03:

- `NSIDC0772_LatLon_EASE2_M03km_v1.1.nc` (the lat/lon georeference
  grid) is confirmed: this is NSIDC-0772, "EASE Grids Ancillary Grid
  Information," NetCDF format --
  <https://nsidc.org/data/nsidc-0772>.
- `EASE2_M03km.LOCImask_land50_coast0km.11568x4872.bin` (the actual
  land/coast mask) is **not** confirmed -- it is not part of NSIDC-0772
  itself (that dataset is lat/lon only, checked directly), and no
  public dataset ID or direct download URL for this specific mask file
  has been verified. Leads not yet run down: NSIDC's EASE-Grid
  geolocation-tools page and its linked "Ancillary Data for EASE/EASE
  2.0 Grids" PDF may document it even though the tools page itself
  doesn't surface it; <https://github.com/nsidc/mapxmaps> has the grid
  geometry definition (`EASE2_M03km.gpd` -- confirms the 11568x4872,
  ~3002.685 m cylindrical-equal-area cell geometry baked into this
  file's name) but no mask data itself. Don't trust a found-looking
  download recipe for this file without actually confirming it -- a
  generic one checked during this same investigation (routing through
  SMAP/NSIDC-0738 or `earthaccess`) didn't hold up under a direct check
  of the pages it cited.

### 5c. The `grain` leap-second library

`libcam.util.util.jpss_tai_to_utc()` (TAI->UTC conversion for obs-ID
logs and FITS housekeeping -- not yet exercised by this repo's own
pipeline, but needed once obs-ID checking is ported in) uses the
`grain` library for a precise, leap-second-aware conversion, falling
back to a flat 37-second offset (correct from 2017 onward, i.e. today)
if `grain` isn't importable. Unlike DITL2/cam_l2 data, `grain.py` and
`leap-seconds.list` are tiny (under 15 KB combined) and **are** vendored
as real committed copies at `py/grain.py` and `py/leap-seconds.list` --
so, unlike everything else in this section, there's nothing a new user
needs to do here; it's already self-contained. (If `grain`'s canonical
source in the `camera` project is ever updated -- e.g. a new leap
second -- that copy needs a manual re-sync; it won't happen
automatically.)

## 6. Run the pipeline

```bash
python l2/run_full_pipeline.py --proxy-date 2024-07-12
```

See `l2/run_full_pipeline.py --help` for the full set of flags
(`--pad-to-orbit`, `--allow-ancillary-date-mismatch`,
`--no-brdf-auto-fetch`, etc.) -- the interface is unchanged from
`libera-cam-proxy`'s version. `--l2-cam-root` still exists (several
scripts use it to locate `software/er3t`, `software/shdom`, and
`src/`), but its default now points at this repo's own root, so you
normally never need to pass it -- only override it if you've moved
things around.

## 7. (Optional) Pick a different tile

`tile_pick.yml` (tracked in this repo) already has a hand-picked
100x100km tile for the 2024-07-12 DITL2 orbit -- the one
`run_full_pipeline.py --proxy-date 2024-07-12` uses by default. You
only need this section if you want to pick a *different* tile.

`l2/pick_tile_overview.py` is an interactive orbit quicklook: it loads
the RAD-4CH radiometer track and ERA5 windspeed for one orbit, reduces
it to one near-nadir point per ~5.5 s scan cycle, and shows three
Orthographic map views plus SZA/Latitude/windspeed panels, color-coded
by land/ocean. Click any panel (a map, or one of the three bottom
time-series plots) to pick a tile -- the figure closes itself right
after the click, and the pick is written out as yml.

**Needs a real display and an interactive matplotlib backend -- run it
on your own machine (not a plain SSH session), and do not set
`matplotlib.use('Agg')`.**

```bash
python l2/pick_tile_overview.py
```

With no arguments it defaults to this repo's own DITL2 files and
surface mask (same convention `build_input_manifest.py` uses), so once
section 5's external data is symlinked in, it should just work. To try
it without overwriting the real `tile_pick.yml`:

```bash
python l2/pick_tile_overview.py --out-yml /tmp/tile_pick_test.yml
```

See `python l2/pick_tile_overview.py --help` for the rest of the flags
(`--bin-seconds`, `--no-land-ocean` if you don't have the surface mask
symlinked in, `--rad-l1b`/`--era5` to point at a different orbit).

## 8. Docker

See `docs/DOCKER.md` -- this is still a draft, not yet tested end to
end, and the two lines that used to be here were already stale (they
predate the actual `Dockerfile`/`.dockerignore`/`run_docker_smoketest.sh`
that now exist: the real entrypoint is `l2/run_dev_step1.py`, which
doesn't need `EARTHDATA_TOKEN` at all, and the cam_l2 reference data
is baked into the image at build time rather than mounted with `-v`).
`docs/DOCKER.md` is the maintained source of truth for this; trust it
over this section if they ever disagree again.
