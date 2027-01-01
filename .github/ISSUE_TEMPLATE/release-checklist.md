---
name: Release checklist
about: Track the steps for a new solids4foam release
title: "Release vX.Y checklist"
labels: release
assignees: ""
---

## Pre-release

- [ ] All target PRs merged into `development`; CI green (`buildAndTest`, `buildAndRegressionTest`)
- [ ] `buildAndRegressionTest.yml` run by hand on `development` with
      `versions` set to `all supported versions`, which adds the older
      OpenFOAM.com versions and a later foam-extend source; pull requests do
      not run these
- [ ] `./Alltest` (regression and smoke tests) and `./Alltest --smoke-tests` pass locally on each tested OpenFOAM/foam-extend version (`tested_ver` in `Allwmake`)
- [ ] The latest OpenFOAM.com release, and any other version that the CI
      tests, is in `tested_ver` in `Allwmake`; older June (v**06) releases
      that the CI does not test are in `untested_ver`
- [ ] Update and validate `CITATION.cff` for CFF 1.2.0 (`version`,
      `date-released`, `repository-code`, and author affiliations as strings);
      retain any paper DOI under `preferred-citation` unless a software DOI is minted
- [ ] Keep `.zenodo.json` in step with `CITATION.cff` (title, creators,
      licence): Zenodo uses `.zenodo.json` in preference to `CITATION.cff`
- [ ] Update `CONTRIBUTORS.md` if new contributors since last release
- [ ] Update `solids4foamVersion` in
      `applications/scripts/solids4FoamUpdateCaseFileHeader.sh`, then run
      `applications/scripts/solids4FoamCheckCaseFileHeaders.sh -f` to set
      the version in every case file header (the `checkCaseFileHeaders.yml`
      workflow fails until they agree)
- [ ] Tutorial/README docs reflect any new features or breaking changes

## Tag and publish

- [ ] Merge `development` into `master`
- [ ] Tag release on `master` (`vX.Y`) and push tag
- [ ] Create GitHub Release from tag with release notes (**not a draft** — publish directly to avoid the Zenodo draft-release breakage from a past release)
- [ ] [Optional] Create/update `CHANGELOG.md` in `master` branch with a summary of the main changes since the last release, where this file should ideally provide the full history, one section per version, newest first, back to v1.0
- [ ] Confirm Zenodo archive was created correctly from the GitHub Release (check the Zenodo record renders, metadata/DOI match `CITATION.cff`)
- [ ] Confirm the Zenodo record lists ERC grant 101088740 (XenoSim) and is in
      the `xenosim` community (Horizon Europe grant agreement, Annex 5)

## Docker images

- [ ] Run `docker-release.yml` (workflow_dispatch) with the new version tag
- [ ] Pull each pushed image (`openfoam-v2612`, `openfoam-v2606`,
      `openfoam-v2512`, `openfoam-v2412`, `openfoam-v2312`, `openfoam-9`,
      `foam-extend-4.1`) and sanity-check it runs a tutorial
- [ ] Run `docker-promote-latest.yml` (workflow_dispatch) for the validated
      primary image

## Website

- [ ] Confirm `update-submodule.yml` ran on push to `development` and
      solids4foam.github.io picked up the new commit
- [ ] Spot-check solids4foam.github.io renders correctly (no broken links/build)

## Announce

- [ ] Post release announcement (OpenFOAM/CFD forum, mailing list, etc., as applicable)
