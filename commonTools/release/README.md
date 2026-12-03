# Trilinos Release

Jump to:
- [Trilinos Release Script Usage](#trilinos-release-script-usage)
- [Trilinos Major/Minor Release Process](#trilinos-majorminor-release-process)
- [Trilinos Patch Release Process](#trilinos-patch-release-process)

## Trilinos Release Script Usage

Requirements:
- Python 3.9+
- Local copy of Trilinos repository
  - Remotes with the name exists:
    - `origin` pointing to upstream repo
    - `fork` pointing to your own Trilinos fork
- Valid SSH key that is registered with your GitHub account.
  - Required for pushing to GitHub
- `GITHUB_TOKEN` environment variable set to a token for the upstream / origin repository.
  - GitHub fine-grain token with:
    - Admin (read/write), needed for modifying branch protection rules.
    - Pull Request (read/write)

Install dependencies
```
python3 -m pip install -r requirements.txt
```

## Usage

The release process is split into subcommands so each phase can be run independently.

```
release.py pre-release <rel_version> <dev_version> [--base-branch BRANCH] [--dir DIR] [--debug]
release.py release     <rel_branch>                [--dir DIR] [--debug]
release.py patch       <rel_branch>                [--dir DIR] [--debug]
```

- `rel_version` will be desired release version in semver form (i.e "17.1.0")
- `dev_version` will be the version associated with the next upcoming release (i.e "17.2.0-dev")
- `rel_branch` refers to the name of an existing release branch that exists in the project's repository

NOTE: The standard Trilinos development versioning adds a "-dev" which is semver compliant.

### `pre-release` Mode

Pre-release mode will prepare everything for a Trilinos release up until the point
where a release is tagged and announced (see `release` mode below).

The set of pre-release operations are:
- creates and pushes the release branch to GitHub
- applies branch protection rules to the pushed release branch on GitHub
- opens a GitHub pull request updating the release branch's `Version.cmake`
- opens a GitHub pull request updating the  `develop` branch's `Version.cmake`
- creates the GitHub issue label for the next release's release notes

```
release.py pre-release 17.1.0 17.2.0-dev
```

### `release` Mode

Given the name of a release branch, fetch that branch and create a release tag at the
tip of the release branch. Release mode will validate that the `pre-release` mode's `Version.cmake`
has merged by checking if dev-mode is turned off in branch's `Version.cmake`.

```
release.py release trilinos-release-17-1-branch
```

### `patch` Mode

Given the name of a release branch, fetch that branch and create a new branch from it that
bumps the patch number in `Version.cmake`. Once the version number has been bumped, push version
update branch and create a pull request into the target release branch.

The patch mode is intended to behave similarly to the `pre-release` mode in that it does not perform
any of the operations that formalizes the release, such as creating a new tag or announcing the release.
The user should use the `release` mode after using the `patch` mode when the patch is ready for release.

```
release.py patch trilinos-release-17-1-branch
# Version.cmake PR gets merged...
release.py release trilinos-release-17-1-branch
```

## Trilinos Major/Minor Release Process

In broad strokes, the Trilinos release process consists of two stages, pre-release and release. The pre-release stage is indicated by the existance of a release branch that has been cut, but is not finalized nor announced. The release stage are the steps that revolve around final tagging, announcements, and updates to external Trilinos sources (spack-packages).

Below is a step-by-step checklist of the release process:

### 1. Ensure release readiness

This is a general and broad step that involves communicating with Trilinos leadership, Trilinos package developers, and sometimes Trilinos customers about the readiness of the next release. This may mean cordinating with a Kokko release, setting a deadline between a pre-release and release stages for testing, or ensuring the release notes are ready.

### 2. Perform a pre-release

Ideally, the `RELEASE_NOTES` is up-to-date before the pre-release stage. However, if release notes require updates after the release branch has been establish, then those changes should be contributed to the current `develop` and then cherry-picked back into the release branch to ensure they are synced.

Use the adjacent `release.py` script and run the `pre-release` mode.

See [`pre-release` Mode](#`pre-release`-Mode) for the operations performed.

This will establish the release branch that may be iterated upon until its ready for the release stage. The gap in time between the pre-release and release stage will vary between minor and major releases with the goal to provide downstream users a window of time for acceptance testing.

### 3. Perform a release

Once the Pull Requests opened during the `pre-release` stage have been merged updating the version number, the release can be performed.

Use the adjacent `release.py` script and run the `release` mode.

See [`release` Mode](#`release`-Mode) for the operations performed.

This will update the tag of the release version to the latest commit in the release branch.

### 4. Publish the release on GitHub

- Visit https://github.com/trilinos/Trilinos/releases and click "Draft a new release".
- Select the tag of the target release version
- Copy the contents related to the release in the `RELEASE_NOTES` file in the **release branch** and paste them in the box describing the release.
- Tick the box "Create a discussion for this release" to announce the release on GitHub.

### 5. Update the external Trilinos `spack-packages` `package.py`

Trilinos maintains the `Trilinos` package in [`spack-packages`](https://packages.spack.io/package.html?name=trilinos). 

This step involves adding an additional entry to the list of available Trilinos versions in `spack-packages`. Depending on the version of Kokkos and Kokkos-Kernels during the release, this may also require adding a new Kokkos and Kokkos-Kernels package dependency entry in the `package.py` (see the example PR updating Trilinos below). To ensure if this is required, double check the version of Kokkos that is in the current release branch by reading its `CMakeList.txt` for the version and comparing that to the current Kokkos and Kokkos-Kernels versions that is being depended upon in `packages.py` entry.

- See the Trilinos [`package.py`](https://github.com/spack/spack-packages/blob/develop/repos/spack_repo/builtin/packages/trilinos/package.py).
- [Example PR updating Trilinos in spack-packages](https://github.com/spack/spack-packages/pull/7436)

## Trilinos Patch Release Process

The patch release process requires the existance of a release of the major minor version that is being patched. 

### 1. Ensure the patch is ready

Like a normal pre-release, coordinate with the Trilinos leadership, package developers, and customers about the upcoming patch and its release notes. A patch release is made against an existing major-minor release branch.

### 2. Perform the patch

Use the adjacent `release.py` script and run the `patch` mode.

See [`patch` Mode](#`patch`-Mode) for the operations performed.

This should open the PRs in Trilinos to automatically bump the patch number of the given release branch.

### 3. Perform a release

Once the Pull Requests that bumped the patch number in the target release branch has been merged, run the `release` mode of the `release.py` script. Because a release branch already exists, this will be performed similarly when running this on a previously cut pre-release branch.

See [`release` Mode](#`release`-Mode) for the operations performed.

### 4. Follow step 5 and step 6 of the [Trilinos Major/Minor Release Process](#trilinos-majorminor-release-process) to complete the patch release.
