# AWS Access — libera_cam_l2

Non-secret reference only. **Never put access keys, secret keys, or session
tokens in this file.** SSO-based profiles don't store long-lived secrets in
`~/.aws/config` anyway (cached SSO tokens live in `~/.aws/sso/cache/`,
outside git and outside this doc).

## Status as of 2026-12-09

- Caitlin (SDC) replied; the three items that were blocking Docker/AWS work
  are resolved:
  1. IAM/permissions: Sebastian has AWS Workspaces and working SSO
     credentials now.
  2. Scratch disk: not a concern.
  3. Static data convention: upload the ~700MB of `data/sample/{surface_mask,
     cam_l1b,brdf_parms}` separately to S3 -- do **not** bake it into the
     Docker image via `COPY . .` as the current `Dockerfile` does. This
     needs to change before the next real build.
  4. VIIRS L1X staging: out of scope for now. The initial AWS run is pure
     L1B->L2->L1Y; no VIIRS pull on AWS. SDC-blessed.
- Exact profile name and account ID are now confirmed below (Sebastian shared
  the non-secret parts of his `~/.aws/config`). `aws sso login` +
  `aws sts get-caller-identity` confirmed working from this machine as of
  2026-12-09 (see "To do") -- `default` profile, account `598400998362`.

## Actual configured profiles on Sebastian's machine (`~/.aws/config`)

Non-secret profile/SSO metadata only -- no keys, no cached tokens. Three
profiles exist, across two AWS accounts:

| Profile | Account ID | Role | Region | SSO start URL |
|---|---|---|---|---|
| `default` | `598400998362` | `Proj-libera-sdc-stage-L2-devs` | `us-west-2` | `https://d-9067c5bbc5.awsapps.com/start#` |
| `libera_seb_dev` | `891377106532` | `LiberaSdcL2CloudDev` | `us-west-2` | `https://lasp.awsapps.com/start` |
| `libera-cam-l2-dev` | `891377106532` | `AWSAdministratorAccess` | `us-east-1` | `https://lasp.awsapps.com/start/` |

**`default` is the one that matches the SDC training deck exactly** (same
role name `Proj-libera-sdc-stage-L2-devs`, and `598400998362` matches the
partially-redacted account ID shown in the slides). It's also named
`default`, so it's the one `aws`/`libera-utils` commands use automatically
with no `--profile` flag needed. Recommend treating this as the primary
profile for the SDC cloud workflow below.

**2026-12-11: `ecr-upload` fails under `default`** -- exact text now
captured, see the "To do" entry below: a clean
`AccessDenied`-style ECR error (`ecr:InitiateLayerUpload` denied on
`l2-cf-rad-docker-repo`), same shape as the `s3:PutObject` denial already
on record. Tried switching to the other two profiles to see if ECR push
lives in the other account instead:
- `libera_seb_dev` (`LiberaSdcL2CloudDev`): **not actually entitled** --
  `aws sts get-caller-identity` itself fails with
  `ForbiddenException: ... GetRoleCredentials operation: No access`. This
  is an IAM Identity Center entitlement problem (SSO never granted this
  permission set to Sebastian's user), not a downstream policy/resource
  issue -- confirmed this profile is unusable until someone grants the
  assignment in Identity Center, if it's ever actually needed.
- `libera-cam-l2-dev` (`AWSAdministratorAccess`, same account
  `891377106532`): **confirmed live and granted** --
  `aws sts get-caller-identity` succeeds
  (`arn:aws:sts::891377106532:assumed-role/AWSReservedSSO_AWSAdministratorAccess_.../sebastian.schmidt@LASP.colorado.edu`).
  Retried `ecr-upload` under this profile -- got past auth entirely this
  time, but failed with `"The repository with name
  'l2-cf-rad-docker-repo' does not exist in the registry with id
  '891377106532'"`.

**Conclusion (2026-12-11): stick with `default`, don't chase
`libera-cam-l2-dev` further.** `891377106532` is a personal/admin
sandbox account (same account `libera_seb_dev` was never entitled in) --
not the account the SDC training deck documents, and almost certainly not
where SDC's own ECR registry / Step Function for this pipeline actually
live. Creating `l2-cf-rad-docker-repo` there by hand would let the push
"succeed" but produce an image `step-function-trigger` could never find
(wrong account, account `598400998362` is the one matching the deck).
Re-ran `ecr-upload` under `default` once more to get the verbatim error
(see "To do" below) -- it's a clean IAM policy gap on
`Proj-libera-sdc-stage-L2-devs`, not an account mix-up, so the fix is
asking Matt/SDC to add the missing `ecr:*` push actions to that role,
same as the outstanding `s3:PutObject` ask.

**Resolved 2026-12-12 -- turned out NOT to be an IAM policy gap at all.**
Sent Matt/Caitlin the verbatim error above; Gavin Medley + Matt replied with
three real fixes, all on our side:
1. `libera-utils` was way out of date (`5.5.2`; wanted >5.9.2, used
   `5.34.0`). Upgrading surfaced its own gotcha -- this repo has TWO
   separate Python environments (`uv sync` only ever touches the
   project's own `.venv/` -- Homebrew Python 3.13 -- while every actual
   command all session has run from the hand-maintained conda env
   `libera-cam`, Python 3.11.14, which `uv` never touches). Fixed by
   `pip install libera-utils==5.34.0` directly into the `libera-cam`
   conda env rather than switching workflows. Also bumped the pin in
   `pyproject.toml` (`libera-utils==5.5.2` -> `==5.34.0`) so a future
   `uv sync` into `.venv` stays current too.
2. **The registered algorithm_name was wrong all along: `l2-cf-cam`, not
   `l2-cf-rad`.** This answers the long-open "confirm the algorithm_name"
   to-do below -- `l2-cf-rad` was never actually confirmed by SDC, just
   an unconfirmed guess carried since the Nov 9 email, and the repo's own
   code/description already called its output "CF-CAM". Pushing to
   `l2-cf-rad-docker-repo` under an identity that was never granted
   anything on that repo name looks identical to a bare IAM denial, which
   is exactly what derailed the 2026-12-11 diagnosis above.
3. `ecr-upload`'s CLI changed since last summer: now
   `libera-utils ecr-upload l2-cf-cam <image>:latest --ecr-tags 0.1.1 latest`
   (explicit local image tag, plus `--ecr-tags` for the remote tag(s)).

With all three fixed, `ecr-upload` succeeded cleanly under `default` (no
profile-switching needed) -- see the "To do" entry below for the full
push log. Notably, `libera-utils` 5.34.0 also auto-resolves the IAM role
per algorithm now (`"l2-cf-cam is an L2 algorithm; assuming the
L2Developer/L2-CloudFraction role"`, landing on
`arn:aws:iam::598400998362:role/L2Developer/L2-CloudFraction`) rather
than just using whatever role the active profile happened to carry --
a real improvement over 5.5.2's behavior, and probably why the
`libera-cam-l2-dev`/`libera_seb_dev` profile detour was never going to
work regardless of the algorithm-name bug.

There's also an orphaned `[sso-session libera-seb-dev]` block (start URL
`https://identitycenter.amazonaws.com/ssoins-722330ad32e42966`, matching the
SDC slide's generic example URL) with no `[profile ...]` pointing at it --
looks like a leftover from following the slide's setup steps literally
before realizing `default`/`sc` was already configured. Harmless either way.

## SSO setup (from SDC's own training deck, `docs/SDC_slides/08-SSO-Setup_NEW.pptx`)

One-time setup, per machine:

```
aws configure sso
```

Answer the prompts:

| Prompt | Value |
|---|---|
| SSO session name | any descriptive name (SDC's example: `libera-stage-dev`) |
| SSO start URL | `https://identitycenter.amazonaws.com/ssoins-722330ad32e42966` |
| SSO region | `us-east-1` |
| SSO registration scopes | leave blank (`sso:account:access`) |
| Account | `smdc-aws-libera-sdc-stage` |
| Role | `Proj-libera-sdc-stage-L2-devs` |
| CLI default region | `us-west-2` |
| CLI default output format | blank |
| Profile name | `default` recommended, so it's used automatically |

This writes the profile into `~/.aws/config` (not `~/.aws/credentials` --
SSO profiles don't need that file).

Per-terminal-session (after the one-time setup above), each new shell needs:

```
export AWS_PROFILE=<your profile name>
```

Login/refresh:

```
aws sso login
```

This opens a browser to `https://lasp.awsapps.com/start` for NASA Science
Cloud sign-in, then an "Authorize request" page with a code to confirm.

**Password used at that sign-in prompt:** this is Sebastian's standard
LASP/CU SSO password, not a separate AWS-specific secret. Save the actual
credential in a password manager (e.g. Chrome's, tied to the
`lasp.awsapps.com`/identity-provider login page) -- never write the password
itself into this file or any repo doc. This repo is slated to go public on
GitHub per NASA policy, so no secret of any kind belongs here (see the
warning at the top of this file).

Verify:

```
aws sts get-caller-identity
```

Expected shape:
```json
{
  "UserId": "...",
  "Account": "<12-digit account id>",
  "Arn": "arn:aws:sts::<account id>:assumed-role/LiberaSdcL2CloudDevAccess/sebastian.schmidt@lasp.colorado.edu"
}
```

## The 3-step cloud workflow (`libera_utils` CLI, from `09-To-the-Cloud.pptx`)

1. **Put test data on S3**
   ```
   libera-utils s3-utils put FILE_PATH
   ```
   **Verified 2026-12-09 against the real CLI** (`--help` output and a
   live `put` attempt), not inferred from the slides -- a previous version
   of this note guessed `put` takes a product-type slug plus the file
   (two positional args). That's wrong: it takes **one** positional arg,
   the local file path. Routing (which S3 prefix a file lands under) is
   derived by parsing the file's own name against Libera's official
   product-filename convention
   (`libera_utils.io.filenaming.LiberaDataProductFilename`) -- there is no
   flag to set the product type explicitly. Confirmed working for files
   that match that convention (e.g. `LIBERA_L1B_CAM_V0-3-2_...nc`).
   **Fails** for a file that doesn't, e.g. (hit this 2026-12-09 pushing the
   ERA5 file):
   ```
   ValueError: Unable to create a valid filename from (PosixPath('.../39cfa975852f21f218547a3706f8c128.nc'),). Are you sure this is a valid Libera file name?
   ```
   The ERA5 file (hash-named,  `39cfa975852f21f218547a3706f8c128.nc`) and
   the VJ143C1 BRDF file (NASA VIIRS product name) are both non-Libera
   auxiliary inputs this project needs but didn't produce itself -- neither
   matches the Libera filename convention, so `put` refuses both. **This
   failure is purely local/client-side** -- `LiberaDataProductFilename.
   from_file_path()` raises before any AWS API call is made, so this says
   nothing about whether the account is authorized to write these files
   anywhere; that's simply untested for these two.
   **Open SDC question, not yet resolved:** how to stage these (plain
   `aws s3 cp` to an agreed prefix, or something else SDC expects)? Worth
   folding into the existing "static data convention" thread with Caitlin
   (see Status above) rather than opening a new one. See "To do".

   **Camera/radiometer L1B are a separate, confirmed problem: an actual
   AccessDenied, not a naming issue.** Both filenames parse fine (they're
   proper Libera L1B product names), so `put` resolves a real destination
   and gets all the way to the S3 API call -- and for the camera L1B,
   that call fails:
   ```
   botocore.errorfactory.AccessDenied: An error occurred (AccessDenied) when calling the CreateMultipartUpload operation: User: arn:aws:sts::598400998362:assumed-role/AWSReservedSSO_Proj-libera-sdc-stage-L2-devs_d05e304e835bfc26/sebastian.schmidt@lasp.colorado.edu is not authorized to perform: s3:PutObject on resource: "arn:aws:s3:::libera-l1b-data-sc-stage/CAM/2026/07/12/LIBERA_L1B_CAM_V0-3-2_20260712T001717_20260712T040151_R26281034503.nc" because no identity-based policy allows the s3:PutObject action
   ```
   Confirmed 2026-12-09: this is the production L1B archive bucket
   (`libera-l1b-data-sc-stage`, see the section below), and the
   `Proj-libera-sdc-stage-L2-devs` role can **read** it fine (the
   recursive `aws s3 ls` above used this same role) but is denied
   **write** (`s3:PutObject`) into it. Very plausibly deliberate -- only
   the real L1B pipeline should write into the production archive -- but
   it blocks staging a personal DITL2 test copy there, which is what
   `put`'s filename-based routing tries to do regardless of whether the
   file is a real pipeline output or a local test copy. Didn't bother
   re-testing the RAD-4CH file -- same bucket, same role, expect the same
   denial. **Open SDC question:** what's the intended way to stage your
   own dev/test L1B data for an AWS-side L2 run, if the production
   archive is (rightly) not writable by this role? Worth asking Matt
   directly -- he already has a thread open re: this same bucket from an
   earlier read-side AccessDenied. See "To do".

   Full `s3-utils --help` (2026-12-09, from the real CLI, not the slides):
   ```
   usage: libera-utils s3-utils [-h] [--profile PROFILE] {put,ls,cp} ...

   options:
     -h, --help         show this help message and exit
     --profile PROFILE  AWS profile name to use when accessing S3. If not set, the default profile is used.

   subcommands:
     sub-commands for s3-utils sub-command

     {put,ls,cp}
       put              Upload tool for putting files into S3 archives for use by a single processing step
       ls               List files in an S3 archive for a designated processing step
       cp               Copy an object from one location to another.
   ```
   So there IS a native `ls` (and `cp`) -- the claim below (now corrected)
   that `libera-utils` has no list/get command was wrong.
2. **Upload the Docker image to ECR**
   ```
   libera-utils ecr-upload [algorithm_name] [your_local_image_name]
   ```
3. **Trigger the SDC step function**
   ```
   libera-utils step-function-trigger [algorithm_name] [applicable_date]
   ```
   Useful flag: `--wait-time` (seconds to poll before the command exits).

Verify each step in the AWS Console (reached via `https://lasp.awsapps.com/start`
-> the `libera-sdc-stage` account -> your role):
- S3: bucket `libera-l2-data-stage`, under e.g. `RAD-4CH/2025/07/11/`.
- ECR: repository matching the algorithm name (SDC's example: `l2-unfiltered`).
- Step Functions: state machine named `<algorithm_name>-processing-step-function`
  (confirmed 2026-12-12 -- `l2-cf-cam-processing-step-function`, found under
  the Oregon/`us-west-2` region in the Console, account `598400998362`
  (`smdc-aws-libera-sdc-stage`) -- NOT the console's default region, which
  can land on something else entirely like Ohio/`us-east-2`), "Executions" tab.
  Sibling algorithms' state machines are listed alongside it (17 total as of
  2026-12-12), e.g. `cal-rad-combine-processing-step-function`,
  `l2-toa-flux-cam-processing-step-function`,
  `l2-unf-rad-cam-processing-step-function` -- not ours, don't trigger those.

## AWS WorkSpaces (secondary access path)

Sebastian now has the AWS WorkSpaces app provisioned. WorkSpaces is a
**persistent virtual desktop (VDI)** running in AWS -- a full remote
Windows/Linux desktop you log into, not a replacement for the ECR +
Step Functions pipeline above.

What it's useful for:
- A second way into the AWS Console / CLI if SSO login from Sebastian's own
  laptop is ever broken, blocked by local network/VPN issues, or the laptop
  itself is unavailable -- the WorkSpace is a separate machine, already
  inside AWS, so it reaches the Console and (once `aws configure sso` is run
  there too) the CLI directly.
- Useful for quick checks (S3 bucket contents, Step Functions executions,
  ECR repos) without needing local AWS CLI/SSO working.

What it's **not**:
- Not where the Docker build, `libera-utils` CLI steps, or the actual L2
  pipeline run -- those still go through the 3-step cloud workflow below,
  triggered from Sebastian's own machine (or could be, from inside the
  WorkSpace too, if the CLI tools are installed there).
- Not a replacement for the SSO profile setup above -- the WorkSpace likely
  needs its own `aws configure sso` the first time it's used for CLI work.

Treat it as a secondary/fallback access channel, not the primary workflow.
Specifics on which WorkSpace, its region, and whether the CLI is set up
inside it are not yet captured -- add once used.

## Do we need to upload cam/rad L1B too, or are they already there?

**Resolved 2026-12-09 -- checked, not assumed.** The real production L1B
bucket is `s3://libera-l1b-data-sc-stage` (a different bucket from
`libera-l2-data-stage`, which is this project's own L2 test-data/output
bucket). Top-level layout, via plain `aws s3 ls`:
```
$ aws s3 ls s3://libera-l1b-data-sc-stage/
                           PRE CAM/
                           PRE RAD-4CH/
```
Searching recursively for this orbit's date:
```
$ aws s3 ls s3://libera-l1b-data-sc-stage/ --recursive | grep -i "20260712"
2026-07-20 23:02:43 1034570910 RAD-4CH/2026/07/12/LIBERA_L1B_RAD-4CH_V0-6-1_20260712T000000_20260712T235959_R26202041400.nc
2026-09-27 16:04:37   85855226 RAD-4CH/2026/07/12/LIBERA_L1B_RAD-4CH_V0-7-0_20260712T160045_20260712T180040_R26270215948.nc
2026-09-27 17:53:51   85855226 RAD-4CH/2026/07/12/LIBERA_L1B_RAD-4CH_V0-7-0_20260712T160045_20260712T180040_R26270234817.nc
2026-09-27 21:18:49   85855692 RAD-4CH/2026/07/12/LIBERA_L1B_RAD-4CH_V0-7-1_20260712T160045_20260712T180040_R26271031421.nc
```
Three RAD-4CH granules exist for that date, but **none match our local
DITL2 granule** -- different time windows and versions (the listed ones
cover `20260712T160045_20260712T180040` or the full day
`20260712T000000_20260712T235959`; ours is
`V0-7-0_20260712T001238_20260712T040726`). **Zero CAM granules** showed
up for that date at all. So: our specific local cam/rad L1B test
granules are confirmed NOT already in the production bucket -- this
matches the SDC-deck reasoning already in this doc's history (live
production auto-populates L1B via an upstream trigger; a dev/test run
pulling your own sample data does not get auto-staged), now backed by an
actual bucket listing rather than inference alone. **Both files need the
manual `s3-utils put` push**, same as ERA5/BRDF -- not redundant.

(This check used the plain AWS CLI, since `libera-utils s3-utils`'s own
`ls` subcommand -- see the `--help` output above -- hadn't been found
yet at the time. Either should work for a check like this going
forward; `libera-utils s3-utils ls --help` is worth a look if you'd
rather use the native tool next time.)

**Re-checked 2026-12-10 -- situation changed, but still not a match.**
```
$ aws s3 ls s3://libera-l1b-data-sc-stage/CAM/2026/07/12/
2026-12-10 07:21:50 85776540626 LIBERA_L1B_CAM_V0-4-1_20260711T235000_20260713T000959_R20261210T053711530958.nc

$ aws s3 ls s3://libera-l1b-data-sc-stage/RAD-4CH/2026/07/12/
2026-07-20 23:02:43 1034570910 LIBERA_L1B_RAD-4CH_V0-6-1_20260712T000000_20260712T235959_R26202041400.nc
2026-09-27 16:04:37   85855226 LIBERA_L1B_RAD-4CH_V0-7-0_20260712T160045_20260712T180040_R26270215948.nc
2026-09-27 17:53:51   85855226 LIBERA_L1B_RAD-4CH_V0-7-0_20260712T160045_20260712T180040_R26270234817.nc
2026-09-27 21:18:49   85855692 LIBERA_L1B_RAD-4CH_V0-7-1_20260712T160045_20260712T180040_R26271031421.nc
```
A CAM file for this date appeared for the first time today
(`R20261210T053711530958` -- today's date is baked into the revision
tag), produced same-day. But it's **not the same product** our manifest
references:
- Version `V0-4-1`, not our manifest's `V0-3-2`.
- Time window `20260711T235000`-`20260713T000959` -- a ~25-hour span
  covering almost two full days -- not our manifest's narrow
  `20260712T001717`-`20260712T040151` window. (Our window falls inside
  this one, but it's a different, broader-granularity product, not the
  same granule.)

RAD-4CH is unchanged from 2026-12-09 -- no new file appeared. Of the
three that exist: the `V0-6-1` one is full-day (`000000`-`235959`, so it
would cover our target window time-wise) but is an older version than
our manifest's `V0-7-0`; the two `V0-7-0`/one `V0-7-1` files that do
match version only cover `160045`-`180040` (afternoon), nowhere near our
`001238`-`040726` window.

**Decided 2026-12-10: go with (b) for CAM, still open for RAD-4CH.**
Sebastian's call: switch the pipeline to the newer production CAM file
rather than keep fighting the AccessDenied to push the old local DITL2
copy. But the two products aren't symmetric:

- **CAM:** the new `V0-4-1` file is strictly newer than our manifest's
  `V0-3-2` -- clean "use the newer one" story. Size: `85776540626` bytes
  (~85.8 GB decimal / ~79.9 GiB) -- comparable to the old test file, not
  small.
- **RAD-4CH:** NOT symmetric. The only file covering our target window
  time-wise is `V0-6-1` (full-day), which is *older* than our manifest's
  `V0-7-0` -- there is no newer-version RAD-4CH file in our window, only
  two `V0-7-0`/one `V0-7-1` files covering an unrelated afternoon window
  (`160045`-`180040`). So "switch to newer" doesn't have a clean answer
  on the RAD side yet: options are (i) use the older `V0-6-1` file since
  it's the only one with the right time coverage, (ii) keep trying to
  push the exact local `V0-7-0` test copy (still blocked on AccessDenied
  above), or (iii) ask SDC whether a windowed `V0-7-0`-or-newer RAD-4CH
  product for this date is coming, matching what just appeared for CAM.

  **Decided 2026-12-10 (option i), without waiting for Matt's reply** --
  pulled the `V0-6-1` full-day file
  (`s3://libera-l1b-data-sc-stage/RAD-4CH/2026/07/12/LIBERA_L1B_RAD-4CH_V0-6-1_20260712T000000_20260712T235959_R26202041400.nc`,
  1.03 GB) to local disk and compared its header against the old local
  `V0-7-0` copy with `scan_l1b_fields.py --mb 20 --compare`. Unlike the
  camera jump, **this one came back clean**: identical YES/no pattern
  across all 15 probed fields, and the matched text itself reads nearly
  verbatim the same in both (VZA/VAA/lat/lon evidence strings match) --
  no naming-convention shift like `V0-3-2`->`V0-4-1`. `radiance`/`quality`
  show "no" in both even at a 20 MB scan depth, but since that's
  symmetric across both files it just means the probe isn't reaching
  that part of the metadata, not a real absence -- not worth chasing
  further for this comparison; `apps/l1b/check_l1b_values.py` would give
  a definitive answer if ever needed.
  **Still worth confirming with Matt whenever he replies** that `V0-6-1`
  is in fact the intended/current product and not due to be superseded,
  but proceeded without waiting since the header check gave confidence
  it is safe to test against. Note the time-coverage jump is large, not
  just the version: 3h55m (old) -> ~24h (new).

**Ran 2026-12-10, via a 10 MB byte-range sample
(`bytes=0-10485759`) of the new file -- not the full 85.8 GB --
compared against the old local `V0-3-2` file's own first 10 MB with
`scan_l1b_fields.py --mb 10 --compare`:**

All 13 probed fields (obs_id, SZA, SAA, VZA, VAA, rel_azimuth,
detector_azimuth, latitude, longitude, terrain_corrected, radiance,
pixel_mask, quality, exposure) show present in BOTH files -- nothing
dropped between versions.

**But the naming convention looks different, not just the version
string.** The old `V0-3-2` file's matched strings read like descriptive
`long_name`-attribute text ("Solar azimuth angle at the surface with
respect to...", "Terrain corrected longitude"). The new `V0-4-1`
file's matches look like compact variable/dataset-name tokens instead
("Solar_Azimuth_Surface_WRT_North", "Camera_Observation_ID",
"Longitude") -- CamelCase_With_Underscores vs. descriptive sentences.
This is a real signal the actual variable names changed between
versions, not proof by itself (the scan tool reports substring matches
against probe regexes, not a structured variable list) -- a value-level
read would confirm it definitively, but isn't needed yet (see below).

**Does this break anything today? No -- checked, and there is nothing
to break yet.** `l2/run_tile_rt.py` doesn't actually have its own CAM
L1B variable reader implemented -- the only reference to one
(`cam_l2.cld.read_cam_l1b`, line 43) is a comment pointing at Hong's
external reference blueprint, not code in this repo. This is the same
gap `docs/DOCKER.md` already flags ("the real gap is in this repo...
`classify_manifest_files()` resolves each role straight to a plain path
string"). So: good timing to have caught this *before* that reader gets
written, not after. **When it does get written, write it against the
`V0-4-1` naming convention** (`Camera_Observation_ID`,
`Solar_Azimuth_Surface_WRT_North`-style), since that's the file now
slated for the pipeline -- not the old `V0-3-2` style. Worth a
cross-reference note in `docs/DOCKER.md` near that gap once the reader
work actually starts.

**Manifest rebuilt 2026-12-10 against the new CAM file.** Full file
downloaded locally (`aws s3 cp`, 85776540626 bytes, confirmed byte-exact
on disk) and `l2/build_input_manifest.py --cam-l1b <path>` run (RAD-4CH
and ERA5 left at their defaults, unchanged) -> new manifest
`l2/data/LIBERA_INPUT_MANIFEST_01M9GXHH7FSHBHF171AM07X5X3.json`:
- camera L1B: new checksum `c358e8832705d37fcb1d90c35f7fce3c` (expected --
  different file).
- radiometer L1B and ERA5: checksums unchanged from the previous manifest
  (`fac33aaa143d6d20ce346fa323ae2d70` / `fa6b74150be6e569266cef13a2c12d17`)
  -- confirms these two are genuinely untouched, still the old local
  `V0-7-0` test copy pending Matt's reply on the RAD-4CH question above,
  not silently swapped.
- Not yet run: an actual tile/pipeline test against this manifest, to
  confirm `run_tile_rt.py` processes the new CAM file end-to-end (schema
  presence was checked via header sample only, not a full run).

**Manifest rebuilt again 2026-12-10, now with both CAM and RAD-4CH
switched.** `l2/build_input_manifest.py` run with both `--cam-l1b` and
`--rad-l1b` passed together (passing only one would have silently reset
the other to its old hardcoded default) -> new manifest
`l2/data/LIBERA_INPUT_MANIFEST_01M9GYNXEEZ9G559VDED763QC3.json`:
- camera L1B: same checksum as the previous manifest
  (`c358e8832705d37fcb1d90c35f7fce3c`) -- cached, confirms unchanged.
- radiometer L1B: new checksum `c352c694d6f945af57d1f37b46b34a52` for
  the `V0-6-1` file (expected -- different file, computed fresh in ~2s).
- ERA5: unchanged (`fa6b74150be6e569266cef13a2c12d17`), cached.
This manifest (CAM `V0-4-1` + RAD-4CH `V0-6-1`, both production files
for 2026-07-12, pulled independently of Matt's reply) is now the current
target for an actual pipeline test run -- still not yet done.

**First local (no-Docker) pipeline test, 2026-12-10, against the manifest
above** (`python l2/run_dev_step1.py --input-manifest
LIBERA_INPUT_MANIFEST_01M9GYNXEEZ9G559VDED763QC3.json
--write-l2-output`): ran clean through `chop()`/`footprints_feeding_tile()`/
`tile()` with no traceback, but `tile()` pooled zero camera pixels inside
the 100x100 km tile box (`tile_pick.yml`'s site, lat=59.757 lon=150.2335)
and aborted before any RT round -- **not a format-compatibility issue
with the new `V0-4-1`/`V0-6-1` files**, and not a new bug. Diagnosis:

- `chop()`'s nearest-ground-distance match against the new, much larger
  RAD-4CH `V0-6-1` granule (a full day, vs. the old single-orbit file)
  landed on a sample at `Viewing_Zenith_Surface=72.03` deg -- a highly
  oblique radiometer look angle, not the near-nadir overpass
  `tile_pick.yml` was presumably picked against originally.
- This is the exact failure mode `run_tile_rt.chop()`'s own docstring/
  comments already document from the earlier "kyushu zero-pixel
  investigation": past a ~63-64 deg VZA threshold, the camera's pixel
  mask retrieval collapses to zero on one side of the swept image (an
  FSW-side bug, not a chop()/tile() bug). All 9,655,068 pixels pooled
  across the 121-frame scan window matched the frame-by-frame "nadir
  component" pixel count almost exactly (79786 px/frame x 121 ~=
  9,654,106) -- i.e. every pooled pixel came from the camera's own
  near-nadir track, none from the oblique angle the match actually
  needed, and the closest pooled pixel was 413.7 km from the site.
- Root cause of why this surfaced now: `chop()` already has a
  `max_match_vza_deg` parameter built for exactly this (restricts the
  match to samples within a given VZA of nadir -- comments suggest ~55
  deg), but **`l2/run_dev_step1.py` never passed it through** -- no CLI
  flag existed for it, so every call used the unconstrained default.
  With the old, smaller single-orbit RAD-4CH file this likely never hit
  the oblique side; the new full-day `V0-6-1` granule has many more
  candidate samples to match against, including ones well past the
  threshold.
- **Fix applied 2026-12-10:** added `--max-match-vza-deg` to
  `l2/run_dev_step1.py` (default `55.0`, matching Sebastian's suggestion
  in `chop()`'s own comments), wired through to the `chop()` call.
  Rerun with the same command once this is in place -- no flag needed
  unless a different cap is wanted.
- Still to confirm after rerun: that the (now VZA-capped) matched sample
  still corresponds to a sensible overpass time/geometry for this site,
  since the underlying RAD-4CH granule is a different (full-day) file
  than whatever `tile_pick.yml` was originally built against.

## First successful dev-step-1 RT run, 2026-12-11

After two false starts (zero pooled pixels against the old `tile_pick.yml`
site on the 10th; zero pixels passing the tile-level `--max-vza-deg 10`
filter against a freshly-picked-but-still-oblique site earlier today), a
tile freshly picked via `pick_tile_overview.py` (lat=46.5629, lon=6.0924,
France/Switzerland border area) matched the radiometer at VZA=0.30 deg,
0.00 km from the requested site -- genuinely near-nadir this time. Ran
against the dedicated manifest `LIBERA_INPUT_MANIFEST_01M9KXFK4FQGS3MHTV03ERPQ08.json`
(CAM `R20261211T153123149761`, RAD-4CH `V0-11-0`, ERA5 unchanged) and
`tile_pick_new.yml`:

```
cam_radiance_footprint = 0.0504467 W m^-2 sr^-1 nm^-1
n_camera_pixels: 18097 total / 18097 valid (100% passed the near-nadir filter)
tile-mean geometry: sza=26.44 deg, vza=2.15 deg, saa=205.24 deg, vaa=166.35 deg
measured-vs-RT: bias=-0.05029, RMSE=0.05078, corr=0.092588 [W m^-2 sr^-1 nm^-1] (467/513 grid cells)
```

Full RT round (`rt_shdom()`) actually ran and converged (7 SHDOM
iterations). Wrote a real CF-CAM output NetCDF
(`output_l2/LIBERA_L2_CF-CAM_V0-1-0_20260712T122828_20260712T122838_R26346012927.nc`)
and output manifest. Total wall time 183 s.

Two things worth not glossing over despite the success:
- **measured-vs-RT correlation is very low (0.093)** -- the script's own
  warning right before the comparison explains why this is expected, not
  necessarily wrong: the camera L1B here has no `L1X_Proxy_Mask` field, so
  ALL in-tile pixels were used as-is, "may include dark/placeholder L1B
  values" rather than real scene radiance. Treat this correlation as
  uninformative until an L1X-masked comparison is available, not as
  evidence the RT chain is wrong.
- **Land BRDF date mismatch (WARNING, non-fatal, already known):** this
  manifest has no `brdf_land` override, so the baked-in 2021-05-18 sample
  stood in for the real 2026-07-12 surface -- 1881 days off. The other
  chat's `VJ143C1.A2026193...` file (see "Duplicate CAM L1B" section
  below) is the actual date-matched product and would resolve this if
  pulled into our own manifest.

**Re-run 2026-12-11 with the real date-matched BRDF pulled in.** Per
`data/aws_test_ancillary/README.md`: per Matt Watwood's reply to
Sebastian's 2026-12-09 "preparation for the AWS run" email, SDC wants ERA5
and VIIRS BRDF baked into the Docker image rather than manifest-driven
for the first AWS Step-Function test specifically (those two aren't
manifestable on SDC's side yet) -- CAM/RAD L1B stay manifest-driven as
before. The `VJ143C1.A2026193.002.2026201223040.h5` file under
`data/aws_test_ancillary/` (date code = day 193 of 2026 = 2026-07-12, the
correct target date) is a real local copy of that same file, so there is
no reason our OWN local (non-Docker) manifest can't also reference it via
the existing `--brdf-land`/`brdf_land_path` override mechanism --
confirmed working:

```
python l2/build_input_manifest.py --cam-l1b ... --rad-l1b ... --brdf-land data/aws_test_ancillary/VJ143C1.A2026193.002.2026201223040.h5
```

-> `LIBERA_INPUT_MANIFEST_01M9KYTXA9SN63F038JAY5JBEH.json`. Re-ran
`run_dev_step1.py` against it (same tile pick, `tile_pick_new.yml`):
the "ANCILLARY-DATA DATE MISMATCH" warning is gone (confirmed via a new
`brdf_land_path override: using .../VJ143C1.A2026193...` line), and
`cam_radiance_footprint` moved to `0.0439573` (was `0.0504467` with the
generic 2021 sample) -- ~13% lower, a real, expected effect of using the
correct surface instead of a stand-in from a different place/season, not
a regression. measured-vs-RT correlation flipped sign (`-0.055` vs
`+0.093`) but stayed small either way -- read as further evidence this
particular comparison is noise-dominated (unmasked dark/placeholder
pixels, see above), not a real change in RT-vs-measured agreement.

## Duplicate CAM L1B under the SAME version tag, 2026-12-11 -- unresolved

Re-checking `s3://libera-l1b-data-sc-stage/CAM/2026/07/12/` (to re-pull the
CAM file after freeing local disk space) turned up a SECOND file with the
identical version string and identical time window as the one the current
manifest points to, but a different size:

- `LIBERA_L1B_CAM_V0-4-1_20260711T235000_20260713T000959_R20261210T053711530958.nc`
  -- 85,776,540,626 bytes, S3 `LastModified` 2026-12-10 07:21:50 (this is
  the one in the current manifest).
- `LIBERA_L1B_CAM_V0-4-1_20260711T235000_20260713T000959_R20261211T153123149761.nc`
  -- 86,975,445,139 bytes (**+1,198,904,513 bytes, ~1.1 GiB larger**), S3
  `LastModified` 2026-12-11 16:01:24.

Same product version (`V0-4-1`) and same stated time window, but genuinely
different byte count and a different `R<timestamp>` revision tag --
i.e. NOT a duplicate upload of the same bytes. This is a different
situation from the earlier CAM `V0-3-2` -> `V0-4-1` jump (that was a real
version bump, expected to differ); here the version string itself isn't
distinguishing two different files, which is unusual enough to flag to
Matt/SDC on its own, separate from the open questions already below.

Compared at both `--mb 10` and `--mb 50`. All 15 probed fields present
in both at every depth (field-level YES/YES match throughout). Two kinds
of difference observed in the `evidence` text, read with different
confidence:
- SZA/SAA/VZA/VAA evidence text changed shape entirely between the 10 MB
  and 50 MB scans, and turned into short junk-looking fragments ("sza.",
  "Saa$", "'vZA", "@vaa" in R20261210 at 50 MB; similar junk in R20261211)
  -- this looks like the scanner picking up incidental lowercase
  substring matches in compressed binary payload rather than real header
  text at this depth, in both files. Not treated as meaningful.
- `latitude` evidence was reproducibly different at BOTH depths: R20261210
  only ever matched "Terrain corrected latitude" (no bare `Latitude`
  string found); R20261211 matched a distinct "Latitude" string at both
  10 MB and 50 MB. Consistent across two different scan depths, so more
  likely a real difference than scan noise -- but still inconclusive from
  header text alone (would need an actual value-level read to confirm
  whether this is a genuinely new/separate variable).

**Matt's reply (2026-12-11): nothing to worry about.** Given that, and
that R20261211 is strictly newer (the almost-certain intended successor
under SDC's usual reprocessing pattern), **decided: use
R20261211T153123149761 (86,975,445,139 bytes) going forward**, not the
R20261210 file the manifest currently points to.

**Downloaded 2026-12-11** (`aws s3 cp`, ~28.4 MiB/s observed): both the
new CAM file (`LIBERA_L1B_CAM_V0-4-1_..._R20261211T153123149761.nc`) and
the new RAD-4CH file (`LIBERA_L1B_RAD-4CH_V0-11-0_..._R20261211T164556313214.nc`)
are now local under `data/DITL2/L1B/`. Manifest rebuild against both,
and a rerun of `run_dev_step1.py`, still pending as of this writing.

## To do

- [x] Confirm the actual profile name/account in use on this machine --
      done above (2026-12-09), via a temporary copy of `~/.aws` Sebastian
      placed in the project folder and deleted right after.
- [x] Run `aws sso login` + `aws sts get-caller-identity` and confirm they
      work from this machine -- **done 2026-12-09.** Root cause of the
      trouble along the way: a stale `AWS_PROFILE=libera-cam-l2-dev`
      `setenv` left over in one old terminal, which shadowed the implicit
      `default` profile and caused two different failures (an SSO token
      for the wrong session, then "Token for libera-stage-dev does not
      exist"). A fresh shell (no `AWS_PROFILE` set) resolved `default`
      correctly after `aws sso login --profile default` +
      `rm -rf ~/.aws/sso/cache/*`. Confirmed identity:
      `arn:aws:sts::598400998362:assumed-role/AWSReservedSSO_Proj-libera-sdc-stage-L2-devs_.../sebastian.schmidt@lasp.colorado.edu`.
      Takeaway: always check `echo $AWS_PROFILE` first if `default` doesn't
      behave as expected in a given terminal.
- [ ] Push the cam L1B (~85 GB -- expect this one to take a while) and
      rad L1B granules via `s3-utils put` -- confirmed 2026-12-09 they are
      NOT already in `libera-l1b-data-sc-stage` (see section above), so
      pushing isn't optional/redundant. **Blocked as of 2026-12-09:**
      `s3:PutObject` into that bucket is denied for the
      `Proj-libera-sdc-stage-L2-devs` role (read works, write doesn't) --
      ask Matt what the intended staging path is before retrying either
      file.
- [ ] Resolve with SDC (fold into the existing static-data-convention
      thread with Caitlin) how to stage non-Libera-named auxiliary inputs
      -- ERA5 reanalysis and the VJ143C1 BRDF file -- that `s3-utils put`
      rejects outright on a client-side filename check, before any S3 call
      (so authorization for these two is simply untested, separate from
      the L1B AccessDenied above).
- [x] Confirm the `algorithm_name` this repo will register as with SDC, and
      whether it needs a rename from `libera_cam` per the Nov 9 email to
      Caitlin (see `docs/DOCKER.md`) -- **confirmed 2026-12-12 via
      Matt/Gavin: `l2-cf-cam`, not the `l2-cf-rad` used throughout
      2026-12-11.**
- [x] Record the actual ECR repo name / step-function name once created
      -- superseded 2026-12-12: the real repo is
      `598400998362.dkr.ecr.us-west-2.amazonaws.com/l2-cf-cam-docker-repo`
      (`l2-cf-rad-docker-repo`, recorded here 2026-12-11, was the wrong
      algorithm_name -- see the IAM finding below and the resolution
      note above).
- [x] **Blocking ECR push IAM error, logged 2026-12-11 -- resolved
      2026-12-12, root cause was NOT IAM.** The original error:
      ```
      error from registry: User:
      arn:aws:sts::598400998362:assumed-role/AWSReservedSSO_Proj-libera-sdc-stage-L2-devs_d05e304e835bfc26/sebastian.schmidt@lasp.colorado.edu
      is not authorized to perform: ecr:InitiateLayerUpload on resource:
      arn:aws:ecr:us-west-2:598400998362:repository/l2-cf-rad-docker-repo
      because no identity-based policy allows the ecr:InitiateLayerUpload
      action
      ```
      Looked exactly like the `s3:PutObject` AccessDenied above, but
      wasn't the same kind of problem: per Matt/Gavin's 2026-12-12 reply,
      the real causes were an outdated `libera-utils` CLI (5.5.2, needed
      5.34.0+) and the wrong `algorithm_name` (`l2-cf-rad` instead of
      `l2-cf-cam`) -- see the resolution note above for the full
      explanation and the dual-Python-environment gotcha that upgrading
      surfaced. **Fixed as of 2026-12-12**: `ecr-upload` succeeds under
      `default`, no IAM policy change was ever actually needed. Full
      successful push log:
      ```
      l2-cf-cam is an L2 algorithm; assuming the L2Developer/L2-CloudFraction role.
      Assumed role arn:aws:iam::598400998362:role/L2Developer/L2-CloudFraction for Libera Utils CLI session.
      Target ECR registry: 598400998362.dkr.ecr.us-west-2.amazonaws.com/l2-cf-cam-docker-repo
      Pushed .../l2-cf-cam-docker-repo:0.1.1: 16 layer(s) pushed, 0 already existed
      Pushed .../l2-cf-cam-docker-repo:latest: 0 layer(s) pushed, 15 already existed
      All 2 tags pushed successfully to ECR. Remote tags pushed: ['0.1.1', 'latest']
      Put NewAlgorithmImage event for l2-cf-cam version 0.1.1 (...) to event bus SDCOrchestrationLiberaSDCEventBusB9440689
      ```
      Worth noting for later: the push itself fires a `NewAlgorithmImage`
      event onto an SDC EventBridge bus (`SDCOrchestrationLiberaSDCEventBusB9440689`)
      -- SDC's orchestration is event-driven, not just "ECR holds whatever
      `step-function-trigger` later reads"; a successful `ecr-upload`
      apparently registers/updates the algorithm image on SDC's side as
      a side effect. Unblocks the remaining AWS test sequence -- next is
      `step-function-trigger l2-cf-cam 2026-07-12`.

- [x] **Investigated two pre-existing FAILED executions found in the
      Console, 2026-12-12 (`l2-cf-cam-2026-11-25-...`, dated Dec 10 and
      Dec 12 -- NOT triggered by this session or "the other chat";
      `applicable_date` inside both was `2026-11-25`, so a colleague's
      or SDC's own earlier test).** Both failed at the `StartBatchJob`
      state with the same AWS Batch/ECS error:
      ```
      CannotStartContainerError: ResourceInitializationError: failed to
      create new container runtime task: failed to create shim task:
      OCI runtime create failed: runc create failed: unable to start
      container process: error during container init: exec:
      "s3://algo-l2-l2cloudfractionradtimeprocessingdropboxbuc-cmzmuc31pryi/LIBERA_INPUT_MANIFEST_....json":
      stat ...: no such file or directory
      ```
      i.e. the container runtime tried to `exec()` the bare input-manifest
      S3 path directly as the process to run, instead of running it as an
      argument to our image's `python l2/run_aws_entrypoint.py` entrypoint.
      Traced through three layers before finding the real explanation:
        1. AWS Batch Job Definition `l2-cf-cam-latest:22` (Console ->
           Batch -> Job definitions -> JSON view): `containerProperties.command`
           is `[]`, no `entryPoint` key at all -- clean, defers entirely
           to the image.
        2. Step Function `l2-cf-cam-processing-step-function`'s ASL
           (Console -> that execution -> Definition tab): `StartBatchJob`'s
           `ContainerOverrides` sets only `Command` (from
           `$.ManifestCreatorOutput.COMMAND`) -- no `EntryPoint` override
           either. So neither AWS-managed layer is clearing the
           entrypoint; ruled out the "SDC's automation is misconfigured"
           theory.
        3. Real explanation: **these failed executions ran against an
           image from before this repo's own entrypoint fix existed.**
           `Dockerfile`'s `ENTRYPOINT ["python", "l2/run_aws_entrypoint.py"]`
           line was only added 2026-12-11 (see its own in-file comment,
           "Changed 2026-12-11 ... away from this image's previous
           default of run_dev_step1.py's own --input-manifest flag-based
           CLI, which was never actually the AWS entrypoint in the first
           place"). Without a baked-in `ENTRYPOINT`, an ECS/Fargate
           `Command` override with nothing else becomes the *entire*
           process to exec -- exactly this symptom. Confirmed today's
           image does NOT have this problem:
           `./run_docker_aws_entrypoint_test.sh` (bare manifest path,
           no `--entrypoint` override -- the same invocation convention
           Batch uses) ran cleanly against a fresh local build from the
           current `Dockerfile`, correctly launching `run_orbit.py` via
           the real entrypoint. Combined with today's `ecr-upload`
           having just pushed that same current image to `:latest`,
           there's no live version of this bug left to hit.
      **Not yet logged elsewhere:** the local entrypoint test's own run
      failed downstream, but on something unrelated and worth tracking
      separately -- `libera_utils.io.manifest.Manifest.from_file()` in
      `5.34.0` now requires every manifest file entry to be a bare path
      string (`"s3://bucket/file.nc"`), rejecting this repo's
      `build_input_manifest.py`-produced dict entries
      (`{"filename": ..., "checksum": ...}`) with a pydantic
      `ValidationError`. A breaking schema change between whatever
      libera-utils version `build_input_manifest.py` currently targets
      and 5.34.0 -- affects local manifest-driven testing
      (`run_dev_step1.py`, `run_docker_aws_entrypoint_test.sh`) going
      forward, not (as far as we can tell) the real AWS path, since
      SDC's own `CreateManifest` Lambda (tagged `LiberaUtilsRepoVersion:
      5.33.0` on the job definition) almost certainly already emits the
      new flat-string format. `build_input_manifest.py` needs a look
      before the next local test cycle.

- [x] **First real `step-function-trigger l2-cf-cam 2026-07-12` run,
      2026-12-13 -- progress, found and fixed a real bug in our own
      entrypoint.** `libera-utils step-function-trigger` in 5.34.0 no
      longer calls `states:StartExecution` directly -- it instead puts
      a "manual processing request" event onto the SDC orchestration
      event bus (prompts `y`/`yes` to confirm; `--yes` skips that), and
      something on SDC's side reacts to it and starts the real
      execution a few seconds later. That execution (`JOB_ID
      96f05899-...`) got further than both prior failures: the
      container actually STARTED this time (confirms the stale-image
      theory above was right) and ran for ~24s before exiting with
      `ExitCode: 1` ("Essential container in task exited") -- a real
      Python failure inside our own code, not an infra problem.
      CloudWatch Logs (`/aws/batch/l2-cf-cam` ->
      `l2-cf-cam/default/d6335d49924e45458c73e5074a585eb3`) had the
      actual traceback:
      ```
      File "/app/l2/run_aws_entrypoint.py", line 109, in ensure_baked_ancillary_roles
          with open(manifest_path) as f:
      FileNotFoundError: [Errno 2] No such file or directory: 's3://algo-l2-l2cloudfractionradtimeprocessingdropboxbuc-cmzmuc31pryi/LIBERA_INPUT_MANIFEST_....json'
      ```
      Root cause: `ensure_baked_ancillary_roles()` (added 2026-12-12)
      read the manifest with plain `open()`, which only ever got
      exercised locally against a real bind-mounted path -- the real
      Step-Function trigger hands the container a genuine `s3://` URI
      as the manifest path, which `open()` can't read at all. **Fixed
      2026-12-13**: swapped to `cloudpathlib.AnyPath(manifest_path).open()`,
      which handles both local paths and `s3://` URIs transparently
      and is already an indirect dependency (via `libera-utils`), no
      new install needed. Also incidentally confirms `Manifest.from_file()`
      itself (the SDC-provided library call, used elsewhere in
      `run_orbit.py`) already handles `s3://` manifest paths fine --
      this bug was isolated to our own small helper function.
      **Still needed**: rebuild the image, `ecr-upload` again (new
      push to `:latest`, no job-definition change needed since it
      already references `:latest` not a pinned digest), then retry
      `step-function-trigger l2-cf-cam 2026-07-12 --yes`.

- [x] **Second real-trigger attempt, 2026-12-13 (after the `AnyPath`
      fix above) -- confirms the fix worked, hit a second, related
      bug.** Pushed `0.1.2`, retriggered (`libera-utils ecr-upload`
      takes no `--yes`; `step-function-trigger` does). The container
      now reads the manifest fine (no more `FileNotFoundError`), but
      crashed ~25s in with:
      ```
      File "/app/l2/run_aws_entrypoint.py", line 124, in ensure_baked_ancillary_roles
          have_era5 = any(_is_era5(e.get("filename", "")) for e in files)
      AttributeError: 'str' object has no attribute 'get'
      ```
      This directly confirms the manifest-schema finding from the
      local-test entry above: the real SDC-generated manifest's
      `files` list is bare path strings (`"s3://bucket/....nc"`), not
      `{"filename": ..., "checksum": ...}` dicts --
      `ensure_baked_ancillary_roles()`'s own hand-rolled JSON parsing
      (it bypasses `Manifest.from_file()`/`classify_manifest_files()`
      entirely, reading the raw JSON directly) was the one place still
      assuming the old dict style. **Fixed 2026-12-13**: added an
      `_entry_path()` helper that accepts either a bare string or a
      dict and normalizes to the path string, used in both the
      role-detection checks and when appending the baked-in fallback
      paths (matching whichever style the manifest already uses).
      Confirms `classify_manifest_files()`/`Manifest.from_file()`
      elsewhere in this repo were never actually affected by this --
      they already operate on the parsed `Manifest` object, not raw
      JSON, so they already matched the new schema; only this one
      hand-rolled helper was stale.

- [x] **Third real-trigger attempt, 2026-12-13 (after the
      `_entry_path()` fix above) -- confirms that fix worked too, got
      furthest yet, hit a third bug that's a repeat of a mistake
      already documented once before.** Pushed `0.1.3`, retriggered
      (this landed on one of two duplicate-triggered executions --
      see note below). `ensure_baked_ancillary_roles()` now correctly
      read the real manifest AND correctly detected it was missing
      `era5`/`brdf_land` roles (confirms Matt's prediction: a live
      Step-Function trigger's auto-generated manifest really does
      only carry `cam_l1b`/`rad_l1b` -- the exact unknown this whole
      AWS test exists to answer). It then tried to write an augmented
      copy of the manifest with the missing roles' baked-in fallback
      paths added, naming it
      `augmented_LIBERA_INPUT_MANIFEST_....json`, which crashed in
      `run_orbit.py`'s own `Manifest.from_file(manifest_path)` call:
      ```
      ValueError: Proposed path /tmp/run_aws_entrypoint_scratch/augmented_LIBERA_INPUT_MANIFEST_01M9Q16TNQ3GHKZG7HKHGW29KA.json
      failed validation against regex pattern
      ^LIBERA_(INPUT|OUTPUT)_MANIFEST_<26-char ULID>\.json$
      libera_utils.io.manifest.ManifestError: ... does not have a
      valid manifest filename
      ```
      `libera_utils.io.filenaming.ManifestFilename` validates the
      FILENAME itself against that regex, rejecting any prefix or
      suffix -- the exact same trap already documented in this file's
      `docs/DOCKER.md` sibling entry from 2026-12-10 (that time it was
      a descriptive `..._AWS_TEST_20260712.json` suffix on a different
      script; the lesson wasn't carried over to this new helper when
      it was written on 2026-12-12). **Fixed 2026-12-13**:
      `ensure_baked_ancillary_roles()` now writes the augmented copy
      under its original, unprefixed basename -- the scratch directory
      (`/tmp/run_aws_entrypoint_scratch/`) alone already keeps it from
      colliding with or mutating the original manifest, so the prefix
      was never actually needed. **Still needed**: rebuild, push
      (bump to `0.1.4`), retrigger `step-function-trigger l2-cf-cam
      2026-07-12 --yes`. Note: two executions were already running
      against the pre-this-fix (`0.1.3`) image when this was found
      (an accidental double-trigger) -- harmless, they'll just fail
      the same already-diagnosed way; no need to cancel them.

- [x] **`0.1.4` build/push gotcha, 2026-12-13 -- plain `docker build`
      on Sebastian's Apple Silicon Mac produces an arm64-only image,
      which AWS Batch/Fargate cannot pull.** Pushed `0.1.4` built via
      `docker build -t l2-cf-cam-docker-repo:latest .` (no `--platform`
      flag). Execution failed immediately in the `StartBatchJob` state
      itself, before our code ever ran:
      ```
      CannotPullContainerError: pull image manifest has been retried
      7 time(s): image Manifest does not contain descriptor matching
      platform 'linux/amd64'
      ```
      `docker_common.sh`'s `detect_docker_platform()` defaults to the
      HOST's native arch (arm64 on this Mac) for the local
      `run_docker_*.sh` test scripts -- intentional, for fast local
      iteration (see the pyhdf/Rosetta history earlier in this file
      and in `docs/DOCKER.md`) -- but that default was never meant to
      apply to an image actually pushed to ECR for AWS Batch, which
      runs Fargate on `X86_64` (confirmed via the Job Definition's
      `RuntimePlatform`). **Always build the ECR-bound image with an
      explicit platform override**:
      ```
      docker build --platform linux/amd64 -t l2-cf-cam-docker-repo:latest .
      ```
      Confirmed earlier `0.1.1`-`0.1.3` pushes must have been built
      this way (they pulled and ran fine); the plain command above was
      given in error for the `0.1.4` rebuild. **Still needed**: rebuild
      with `--platform linux/amd64`, push as `0.1.5`, retrigger.

- [x] **Fourth real-trigger attempt, 2026-12-13 (after the amd64 fix
      above) -- confirms that fix worked, AND the manifest-filename
      regex fix from the third attempt, got furthest yet, hit a FOURTH
      bug: the same string-vs-object manifest-schema issue in yet
      another spot.** Pushed `0.1.5` (amd64). Image pulled and ran
      fine this time. `ensure_baked_ancillary_roles()` again correctly
      read the manifest and augmented it with the missing `era5`/
      `brdf_land` roles (no regression there), and `run_orbit.py`
      launched -- but then crashed almost immediately:
      ```
      File "/app/l2/run_orbit.py", line 690, in main
          roles = run_dev_step1.classify_manifest_files(manifest)
      File "/app/l2/run_dev_step1.py", line 148, in classify_manifest_files
          name = os.path.basename(record.filename)
      AttributeError: 'str' object has no attribute 'filename'
      ```
      This is the SAME dict/object-vs-bare-string manifest schema
      change (from `libera-utils==5.34.0`) that already bit
      `ensure_baked_ancillary_roles()` twice -- just a third spot that
      wasn't updated. Note this directly contradicts what we'd
      concluded earlier in this file (that `classify_manifest_files()`/
      `Manifest.from_file()` were NOT affected because they operate on
      the parsed pydantic `Manifest` object rather than raw JSON) --
      that conclusion was wrong, or at least incomplete: the parsed
      `Manifest.files` field itself is now a `list[str]`, not a list of
      objects with a `.filename` attribute, so pydantic parsing doesn't
      paper over the schema change here the way we'd assumed. **Fixed
      2026-12-13**: added a `_manifest_entry_path(record)` helper in
      `run_dev_step1.py` (same pattern as `_entry_path()` in
      run_aws_entrypoint.py: `record.filename if hasattr(record,
      "filename") else record`), used in place of all three
      `record.filename` references inside `classify_manifest_files()`.
      **Still needed**: rebuild (amd64!), push (bump to `0.1.6`),
      retrigger. Grepped the rest of `l2/` for any other
      `record.filename`/`entry.get("filename")` style access on
      manifest file entries -- found none; this was the last spot.

- [x] **Fifth real-trigger attempt, 2026-12-13 (after the
      `_manifest_entry_path()` fix above) -- confirms that fix worked,
      got past `classify_manifest_files()` cleanly this time, hit a
      fifth bug: a different, unrelated s3-path problem, this time in
      `pick_tile_overview.py`.** Pushed `0.1.6` (amd64). Roles resolved
      fine; `summarize_obs_id_durations()` (the very first thing
      `run_orbit.py` calls, per its own docstring -- "analyze how long
      of what obsid you have", printed before anything else) crashed on
      its very first real exercise against a genuine `s3://` path:
      ```
      OSError: [Errno -68] NetCDF: I/O failure:
      's3://libera-l1b-data-sc-stage/CAM/2026/07/12/LIBERA_L1B_CAM_....nc'
      ```
      `xr.open_dataset(path)` with the default netCDF4 backend can only
      open a real local path, not an `s3://` URI -- it passes the
      string straight to the C library, which just fails to find it on
      local disk. This repo already has TWO existing, working solutions
      to this exact problem elsewhere (added earlier, 2026-10/11, for
      other files that needed to read L1B/ERA5/BRDF granules from S3):
      `_open_netcdf4_any()` in `run_tile_rt.py` (raw `netCDF4.Dataset`,
      reads fully into memory via `libera_utils.smart_open` then opens
      via `memory=`) and `open_dataset_any()` in
      `elevation_sweep_timing.py` (xarray version of the same idea).
      `pick_tile_overview.py` is the one file with its own
      `xr.open_dataset(...)` call sites that was never updated to use
      either -- almost certainly because none of its own functions had
      ever actually been run against a real S3 path before this AWS
      test (they're only exercised locally, against bind-mounted/local
      paths, in every prior local/dockerized test). **Fixed
      2026-12-13**: added a local `open_dataset_any()` helper to
      `pick_tile_overview.py` (duplicated from
      `elevation_sweep_timing.py`'s, matching this repo's established
      per-file-duplication convention for small helpers like this), and
      used it at ALL FOUR of this file's `xr.open_dataset(...)` call
      sites -- `load_radiometer_track()`, `load_era5_windspeed()`,
      `load_camera_coverage()`, and `summarize_obs_id_durations()` --
      not just the one the traceback actually hit, since the other
      three would almost certainly have failed the exact same way the
      moment each was reached later in this same run (this mirrors the
      manifest-schema bug's pattern of recurring one call site at a
      time -- fixing proactively this time instead of spending three
      more AWS cycles rediscovering it). **Still needed**: rebuild
      (amd64), push (bump to `0.1.7`), retrigger.

- [ ] **Sixth real-trigger attempt, 2026-12-13 -- confirms the
      `open_dataset_any()` fix above works mechanically, but surfaces a
      genuine capacity/architecture problem, not a code bug.** Pushed
      `0.1.7` (amd64). Got past `classify_manifest_files()` AND into
      `summarize_obs_id_durations()`'s `open_dataset_any(path)` without
      the earlier `OSError: I/O failure` -- but after ~2 minutes it hit:
      ```
      File ".../cloudpathlib/s3/s3client.py", line 167, in _download_file
      ...
      OSError: [Errno 28] No space left on device
      ```
      Root cause: `libera_utils.smart_open()` -> `AnyPath(path).open()`
      -> cloudpathlib's `_refresh_cache()` downloads the ENTIRE S3
      object to local disk before xarray ever touches it -- there is no
      partial/streaming read in this path. The real camera L1B granule
      for a day can apparently be very large (this file's own
      `load_camera_coverage()` docstring already called out "even
      against a 90+ GB real granule" as a design constraint) -- too
      large for whatever local disk the Fargate task actually has
      available (default Fargate ephemeral storage is 20 GiB total,
      shared with the image itself and this container's considerable
      baked-in static/ancillary data -- not yet confirmed exactly how
      much of that 20 GiB is already consumed before any download, or
      whether this Job Definition overrides the default). This is NOT
      the same class of bug as the five before it -- it's a genuine
      capacity/architecture question, not a one-line logic fix, so
      deliberately NOT marking this `[x]` or picking a fix without
      Sebastian's sign-off. Checked: `s3fs` is NOT currently a
      dependency (only `fsspec`/`h5netcdf`/`h5py`/`boto3` are), so a
      true lazy/chunked HTTP-range read via `fsspec`+`h5netcdf`
      (bypassing full-file download entirely, matching the "cheap even
      for 90GB" design goal `load_camera_coverage()` was already built
      around) would be a new dependency, not a quick change. **Still
      needed**: find out (a) the actual size of this real CAM L1B
      granule and (b) this Job Definition's ephemeral storage setting,
      then decide between bumping ephemeral storage (quick, AWS-config
      only, but memory (8192 MB) could still choke on `.load()` for a
      truly huge file once download succeeds) vs. a real lazy-read
      fix (bigger lift, adds `s3fs`, but doesn't depend on container
      disk/memory size at all).
- [x] Rerun `l2/run_dev_step1.py` (now with `--max-match-vza-deg`
      defaulting to 55 deg) -- **succeeded 2026-12-11, see finding below.**
- [x] Ask Matt/SDC why two differently-sized CAM L1B files exist under the
      identical version tag `V0-4-1`/`20260711T235000_20260713T000959`
      -- **answered 2026-12-11, nothing to worry about.** Decided to use
      the newer `R20261211T153123149761` file going forward (see finding
      above).
- [ ] A new RAD-4CH file `V0-11-0` appeared 2026-12-11
      (`20260711T234959_20260713T001000_R20261211T164556313214.nc`,
      ~1.1 GB) with a time window matching the CAM `V0-4-1` window far
      better than the current manifest's `V0-6-1` (single-calendar-day)
      file -- compare headers and consider switching the manifest to it.
