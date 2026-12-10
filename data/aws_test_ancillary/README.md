# AWS one-day test ancillary data (date-specific, temporary)

Per Matt Watwood's reply to Sebastian's 2026-12-09 "preparation for the AWS
run" email: for the first AWS Step-Function test (date 2026-07-12), SDC
wants ERA5 and VIIRS BRDF baked directly into the Docker image rather than
staged/manifest-driven, since those products aren't manifestable on SDC's
side yet. L1B is NOT handled this way -- SDC auto-stages the camera/
radiometer L1B files for whatever date the Step Function is triggered
with, so cam_l1b/rad_l1b stay manifest-driven as before (host/staged path,
not baked in). EASE+NSIDC land/ocean mask are already baked in separately
under data/sample/surface_mask (unrelated, static, not date-specific).

This directory holds exactly two files, gitignored (same pattern as
data/sample/cam_l1b, data/sample/brdf_parms -- see .gitignore), git only
tracks this README:

- `era5.nc`       -- copy of the 2026-07-12 ERA5 reanalysis file (SDC's
                     own file, originally from Caitlin); currently
                     `.../DITL2/ERA5/39cfa975852f21f218547a3706f8c128.nc`
- `brdf_land.h5`  -- copy of the matching VJ143C1 VIIRS BRDF/Albedo file;
                     currently `l2/data/brdf_test/
                     VJ143C1.A2026193.002.2026201223040.h5`

Before building the AWS-test image, populate both (cp -L, not a symlink --
same reason as data/sample/surface_mask in docs/DOCKER.md: Docker's build
context tars symlinks as symlinks, and one pointing outside the context is
dangling inside the image):

    cp -L /path/to/ERA5/<hash>.nc data/aws_test_ancillary/era5.nc
    cp -L l2/data/brdf_test/VJ143C1.A2026193.002.2026201223040.h5 data/aws_test_ancillary/brdf_land.h5

The Dockerfile COPYs this whole directory to /app/data/aws_test_ancillary/
in the image. The AWS-test manifest (l2/data/
LIBERA_INPUT_MANIFEST_AWS_TEST_20260712.json) points era5/brdf_land at
those in-container paths; it still points cam_l1b/rad_l1b at Sebastian's
local dev paths as a placeholder -- SDC's reply didn't say what path
convention the Step Function actually hands the container for staged L1B
files, so that part of the manifest will need to change once that's known
(see docs/DOCKER.md "Still open").

THIS IS A ONE-DAY HACK, not the real design: per SDC's own email, this
only works because the delivered algorithm is being tested against a
single fixed date (2026-07-12); it goes away once ERA5/BRDF are
manifestable on SDC's side ("that should change soon").
