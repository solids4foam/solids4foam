# Fourier check of the pressure-stabilisation operators

`Test-stabilisationFourierCheck` verifies the pressure-stabilisation
operators of the mixed displacement-pressure solid models against their
analytical Fourier symbols.

## Case overview

The application constructs each runtime-selected
`stabilisationModel` from `system/stabilisationFourierCheckDict` and applies it,
through the same calls a solid model makes (`updateScalar(p, &gradP)` and
`cellScalar(&rAUf, true)`), to discrete Fourier modes of the pressure on a
uniform periodic mesh: a unit square with cyclic x and y boundaries and one
empty z cell. `rAUf` is 1. The measured eigenvalue of each mode is compared
with the analytical symbol, written independently in
`fourierSymbols.H`, beside the application source.

The models are `laplacian`, `JamesonSchmidtTurkel`,
`generalisedEvenOrderLaplacian` with m = `laplacianPower` = 0, 1 and 2,
`diffStencilLaplacian` and `RhieChow`, all with `scaleFactor 0.37`. The order
m is counted from zero: m = 0 is the Laplacian, m = 1 the bi-Laplacian and
m = 2 the sixth-order operator. The pairs that must coincide (`laplacian`
and m = 0, `JamesonSchmidtTurkel` and m = 1, `diffStencilLaplacian` and
`RhieChow`) are also compared. The pressure
gradient is `Gauss linear`, face interpolation `linear` and normal gradients
`uncorrected`; these choices are part of the `diffStencilLaplacian`/`RhieChow`
symbol.

A 3-D level repeats the checks on an 8^3 mesh of the unit cube, cyclic in x, y
and z (`system/blockMeshDict.3D`), with modes in all three directions
(`system/stabilisationFourierCheckDict.3D`). It
runs in a separate case, `level3D/`, so that the 2-D mesh stays with the
fields written to `0/`.
Its pairs are given in the reverse order: the pairs that share an
implementation (two plain Laplacians, or `diffStencilLaplacian` and
`RhieChow`) must agree bitwise whatever their names and order.

`system/stabilisationFourierCheckDict.fields` is an example of the field
output (`-writeFields` with a `fieldOutput` entry): it writes the pressure
modes `fourierP_lowX` and `fourierP_nyquist`, and the response S(p) of
`laplacian` and of the bi-Laplacian `gen1` to each,
`fourierS_<model>_<mode>`, to `0/`. These fields show the spatial action of
the operators on a single mode; each mode must be an eigenmode of each model.

`system/rejectNegativePower` is an invalid configuration, a negative
`laplacianPower`, which must be refused with its message. The output of the
refused run is kept in `expectedError.rejectNegativePower`.
`system/stabilisationFourierCheckDict.bitwisePair` must fail: a renamed,
reversed `laplacian` and m = 0 pair whose `scaleFactor` values are 0.37 and
the next double above it, 0.37000000000000006. The two results then differ by
about 1e-16, within `pairTolerance` but not bitwise, so only the bitwise
requirement can refuse the pair.

## Running the case

```bash
./Allrun           # 16 cells per axis, then the 3-D level
./Allrun refine    # 16, 32 and 64 cells per axis, then the 3-D level
```

`Allrun` stops if any eigenvalue or pair check fails (the application exits
nonzero) or if an invalid dictionary is accepted. The results are written to
`postProcessing/stabilisationFourierCheck`:

- `results_NxNx1.csv` (`results_8x8x8.csv` for the 3-D level): measured and
  analytical eigenvalues per model and mode. The
  `paperOrder` column is the number of repeated Laplacian factors, m + 1, and
  the `spectralRelation` labels (`legacyM1`, `coupledRepeatedLaplacian`,
  `splitM2Shape`) also count the order from one;
- `crossChecks_NxNx1.csv` and `gammaChecks_NxNx1.csv`: pair and constant-gamma
  checks;
- `symbols_NxNx1.csv` and `symbolMaps_NxNx1.csv`: analytical cuts and maps
  (`-symbolSweep`).

With gnuplot, `plotSymbols.gnuplot` writes `symbols_N16.png`: the analytical
symbols along theta_y = 0 (lines) and the measured eigenvalues (points), each
scaled by its value at the Nyquist mode.

## Application options

`-dict <name>` (default `stabilisationFourierCheckDict`), `-symbolSweep`
(write analytical cuts and 2-D maps), `-writeFields` (also write the pressure
mode and the stabilisation response of every checked mode and model),
`-constructOnly` (construct the models and exit, for the rejection checks)
and `-gammaLinearityCheck <scalar>`.

With `-writeFields` and a `fieldOutput` entry, the application writes only the
named modes instead of running the checks: each pressure mode,
`fourierP_<mode>`, and the response S(p) of each model to it,
`fourierS_<model>_<mode>`. It exits nonzero if a mode is not an eigenmode of a
model to `tolerance`:

```text
fieldOutput
{
    modes
    {
        nyquist         (1 1 0);    // theta/pi
    }
    pressurePrefix      fourierP;   // optional
    stabilisationPrefix fourierS;   // optional
}
```

## Expected results

All eigenvalue and pair checks pass to the tolerances in
`system/stabilisationFourierCheckDict` (relative eigenvalue error 1e-9), on
the 2-D levels and on the 3-D level: 80 checks on the 16 x 16 mesh (7 models
and 3 pairs on 8 modes) and 90 on the 3-D level (9 modes). The field output
writes all six fields on the 2-D mesh, and every mode is an eigenmode of both
models. The invalid configuration is refused and the bitwise pair check fails
as it must. `regressionTest.sh` checks all of these, and is run by `Alltest`.

## Notes

The application needs a uniform, axis-aligned mesh with cyclic and empty
patches only. foam-extend has one cyclic patch for both halves, so on
foam-extend `Allrun` builds the meshes from `system/blockMeshDict.foamextend`
and `system/blockMeshDict.3D.foamextend`.
