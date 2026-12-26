# Hardening table checks

`Test-misesPlasticHardeningTable` drives `linearElasticMisesPlastic` and
`neoHookeanElasticMisesPlastic` directly, at one point, in isochoric uniaxial
extension, with a hardening table of two points. It checks, for each law, that
the returned equivalent stress is the yield stress of the table, as
`outOfBounds` sets it, at the returned equivalent plastic strain; that the
plastic strain is the one the return needs; and that the yield stress kept by
the law is that of the table:

1. With `clamp`, for steps within the table, across its lower and upper ends
   and from past its upper end, and for single steps from the virgin state.
2. With `warn`, for the same steps.
3. With `repeat`, for steps past the end of the table.
4. With `error`, a step within the table is accepted, even if it ends just
   short of the end of the table, and one past the end is refused.
5. The scalar tangent past the end of the table is that of the returned
   stress. For `linearElasticMisesPlastic`, the fourth-order tangent, which
   the law takes by finite differences, is the analytical consistent tangent,
   with the slope of the table within it and none past its end.
6. For `neoHookeanElasticMisesPlastic`, with a volume change, past the end of
   the table.
7. For `neoHookeanElasticMisesPlastic`, at volume ratios below and above one,
   within the table, where the return is in closed form. The result is also
   compared with that of the Newton loop, for the same line written as three
   points.
8. Single steps with three tables steeper than the elastic response, clamped,
   and with a repeated table. A plain Newton iteration can cycle for the
   first three.
9. With a repeated softening table, whose yield stress jumps upwards at its
   end, a step with no solution stops at the jump. The law warns there,
   and in no other check; `regressionTest.sh` counts the warnings.

`constant/boundedHardening` starts past zero and ends early;
`constant/shortHardening` starts at zero, as `error` needs, and
`constant/shortHardeningThreePoints` is the same line written as three points.
`constant/steepHardening`, `constant/narrowHardening` and
`constant/mediumHardening` are the steep tables, and
`constant/softeningTable` the softening one.

Run it with:

```bash
./regressionTest.sh
```

`tutorials/Alltest-regression` runs it with the tutorial regression tests.
