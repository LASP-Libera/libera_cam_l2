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
profile for the SDC cloud workflow below, and the other two as a separate,
Sebastian-specific dev-account setup (not yet confirmed with him which
they're for).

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
- Step Functions: state machine named e.g. `<algorithm_name>-step-function`,
  "Executions" tab.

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
- [ ] Confirm the `algorithm_name` this repo will register as with SDC, and
      whether it needs a rename from `libera_cam` per the Nov 9 email to
      Caitlin (see `docs/DOCKER.md`).
- [ ] Record the actual ECR repo name / step-function name once created
      (not yet done -- nobody has run `docker build` on this repo yet).
