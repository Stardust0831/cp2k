# SAI four-GPU cuSOLVERMp tester

This fork's Action uses a small relay VPS to test the complete CP2K image
produced by the existing daily SAI build. The workflow checks hourly for a
build-verified `development/16V100` image independently of deployment and
other partitions. A successful image/controller pair is reused for the rest
of the Beijing calendar day. A manual dispatch with `force=true` requests a retest.
Scheduled workflows must be present on the fork's default branch.

The relay runs on `DO2-cp2k` and connects as the SAI service account `cp2k-ci`.
Jobs use the `org-open-sai` Slurm account. A dedicated SSH key can invoke only `inspect`,
`latest`, `start`, `status`, and `fetch` on SAI. The server selects the image,
inputs, resources, and job script. The client cannot upload a script or request
a shell. An Ubuntu Apptainer submission container exposes the Slurm clients and
the tester's private state directory. Slurm then runs the regressions inside the
full CP2K SIF on four V100 GPUs, with four MPI ranks and four OpenMP
threads per rank. There is no explicit Slurm memory request.

The controller snapshot for this branch is
[`AI4SAI/sai-hpc-software@a5e6fc1`](https://github.com/AI4SAI/sai-hpc-software/tree/a5e6fc19b74c840abcbbd6625ef35c8f8fc01676/controller).
It selects nine upstream cases from `regtest-cusolver`, `regtest-elpa`,
`regtest-elpa-2`, and `regtest-elpa-qr` at the exact image source revision.
ELPA-specific settings are adapted for cuSOLVERMp; numerical references and
tolerances are retained. Acceptance requires numerical checks, six positive
cuSOLVERMp timer paths, four distinct rank/GPU assignments, the full image's
feature flags, and successful final Slurm accounting.

The packager follows local Python imports and sibling data from the image's
frozen Git revision. This supports both legacy `matchers.py` and current
`matchers.toml`, including `matcher_classes.py` and transitive helpers. Missing
dependencies fail before Slurm submission. The tester requires Python 3.11+
with standard-library `tomllib`; its actual container interpreter is recorded in
`results/harness-runtime.json`. Offline tests start real packaged old/new
harnesses with site packages disabled and check unchanged numerical references.

Deploy the reviewed controller snapshot and update `code/version.json` using
the existing owner maintenance access before requesting the next test. The
restricted relay key still accepts only its five fixed operations and cannot
install code. Preserve earlier failure directories and archives. A changed
trusted controller version makes the same image eligible again. Offline packaging tests
do not establish GPU acceptance or a successful natural schedule trigger.

## Results and recovery

The Action uploads the original and adapted inputs, their diff, raw output,
rank/GPU records, image/source identity, and Slurm accounting. Successful uploads
are kept for 90 days on GitHub. Raw runs also remain under the SAI state directory.
A separate GitHub-hosted job updates `sai-cusolvermp-reports`, including failed
tests and infrastructure errors. The VPS runner has only a read-only GitHub
token. The tested CP2K commit, not the workflow commit, appears in the report.

The relay passes the three public files as a compressed job output so that a
raw upload timeout does not block publication. Oversized reports use the full
artifact. Each poll compares the cached result with the published `latest.json`
and retries a missing publication using the original run ID. The publisher
checks the branch again and skips equal or older results.

To recover a finalized run even after the image or Beijing day has changed,
dispatch the workflow with `report_run_id=github-<run>-<attempt>` and leave
`force` off. This path only reads the completed run and cannot submit a job.

* [Public dashboard report](https://raw.githubusercontent.com/Stardust0831/cp2k/sai-cusolvermp-reports/report.txt)
* [Actions](https://github.com/Stardust0831/cp2k/actions/workflows/sai-cusolvermp.yml)

An interrupted Action resumes the recorded allocation instead of submitting a
second job. Submission uses a held job so a lost response can be recovered by
its unique name and comment before releasing it. Ambiguous submissions stop for
inspection. A manual hold after release is preserved. The Action waits at most
45 minutes and does not cancel an allocation when its own connection expires.

If the VPS is offline before an Action starts, no fresh report can be published;
the dashboard's report-age indication remains necessary. The tester observes
build-verified daily images, so build/publication failures remain the responsibility
of the existing build workflow.

## Ordinary-user deployment

No root privileges are used. SAI requires an existing Apptainer installation,
Slurm project access, and a writable `~/.ssh/authorized_keys`. The relay requires
Linux Landlock ABI 4 or newer, user systemd with seccomp support, and permission
to enable user lingering. These are checked on the actual hosts.

SAI root: `/org/org-open-sai/cp2k-ci/cp2k-cusolvermp-tester`.
Relay root: `/home/cp2k/ci`.
The tester image catalog and source cache live in `delivery/` under the SAI
root. The service account needs no access to the build project's directory.
Historical runs remain in the previous tester directory under that project.

On the existing daily producer, install `deployment/deliver-image.py` in the
old tester's `delivery-service/` directory. Install the supplied
`sai-cp2k-image-delivery.service` and `.timer` in `~/.config/systemd/user/`,
enable user lingering, then enable the timer with `systemctl --user enable
--now sai-cp2k-image-delivery.timer`. It runs once at activation and then every
30 minutes, using the pinned producer-side controller snapshot.
Grant that producer traversal of the service home and tester root, and write
access only to `delivery/`; inherited ACLs must let `cp2k-ci` read its contents.
The producer receives no access to the service account's SSH keys, code, or
test state. The helper needs no SSH credential and allocates no GPUs.

The helper selects the latest build-verified image, verifies its checksum, and
delivers its exact Git revision before atomically publishing the local sidecar.
The sidecar retains the original producer record and its hash. SIF bytes are
copied into the service home with its inherited permissions. Only tested-image Git
revisions are fetched; no symlinks or Git alternates enter the producer tree.
The mirror keeps earlier delivered revisions for interrupted tests. A failed
delivery or a heartbeat older than two hours makes the tester report an
infrastructure error. The existing multi-software build workflow is unchanged.

1. On SAI, create private `code`, `state/runtime-tests`, `scratch`, and `cache`
   directories. Export the pinned repository's `controller/` to
   `code/controller/`. Install `server.py` and `deployment/entry.py` in `code/`.
2. Download Ubuntu Base 24.04.5 from
   `https://cdimage.ubuntu.com/ubuntu-base/releases/24.04/release/ubuntu-base-24.04.5-base-amd64.tar.gz`.
   `deployment/build-image.py` verifies its SHA-256 and builds `ubuntu-submit.sif`
   using the matching Ubuntu 24.04 host Python/git runtime. Build scratch lives
   in the tester directory. Keep `ubuntu-submit.sif.sha256`.
3. Create `code/version.json` with the controller commit, SHA-256 of `entry.py`
   and `server.py`, and submission-image SHA-256. Update it when deploying trusted
   controller changes. The workflow never installs or changes this code.
4. Generate a dedicated relay SSH key under `ci/ssh/`. On SAI append its public
   key with `from="RELAY_IP",restrict,command="/usr/bin/python3
   /org/org-open-sai/cp2k-ci/cp2k-cusolvermp-tester/code/entry.py"`
   as one line. Preserve existing keys and a backup. Pin the already-verified
   SAI host key in `ci/ssh/known_hosts`; configure alias `sai-cp2k-tester` in
   `ci/ssh/config` with `User cp2k-ci`, that identity, strict host checking, and
   no forwarding. Update the relay's expected UID to the verified service UID.
5. Install the GitHub runner under `ci/runner/`, register it to this fork with
   label `sai-cp2k-vps`, and set its work directory to `ci/work/`. Registration
   uses a short-lived token; no credential belongs in the repository.
6. Install `deployment/sandbox.py` under `ci/deployment/`. Install
   `deployment/sai-cp2k-runner.service` in `~/.config/systemd/user/`. Create
   `ci/work/home` and `ci/tmp`, run `loginctl enable-linger`, then
   `systemctl --user enable --now sai-cp2k-runner.service`.

The service applies Landlock to the runner and its children: writable runner,
work, and temporary directories; read-only dedicated SSH credentials and
deployment code; no access to personal home files. TCP connections are limited
to ports 443 and 12022, and TCP listeners are denied. Directory names remain
visible because the runner checks its parent directories. The systemd seccomp policy
blocks new Unix sockets, including the user-service control socket, and prevents
mount/ptrace operations. .NET diagnostics are disabled. The runner fails closed
if Landlock is unavailable.

The allowed TCP ports are not an IP allowlist. This is an ordinary-user sandbox,
not a separate kernel or UID. On SAI, the fixed command protocol is the entry
boundary; the container alone would not make an arbitrary shell safe. Only the
fixed, trusted controller may submit jobs, and the dedicated key cannot access
the user's normal SSH shell or SFTP service.

Before enabling scheduling, verify allowed operations and rejection of shell,
SCP/SFTP, path traversal, forwarding, personal-file access, deployment writes,
Unix sockets, and disallowed TCP operations. Then run a real Action and confirm
its artifact and public report agree with Slurm accounting. Run the local
recovery checks with:

```sh
python3 -m unittest discover -s tools/regtesting/sai/tests -v
```
