# Verification and reproduction

The [cell report](../README.md) uses the solver checkout at
`6f92326d` and the test drivers in this verification checkout. Julia
1.12.6 used the [archived manifest](../../abn02-manifest.toml).
Use the [molecular setup](../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/ions/kinetic/README.md#reproduction)
with `IV` pointing to the solver checkout, and a fresh `OUT`.
The [input instructions](../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/ions/README.md#reproduction)
give the external tables in `data` and assembled native series in
`a`. The illumination check reads the original Run 66 checkpoint and
the synthetic pulse directly from this repository. No modified inputs
are needed. All computations used one thread per Julia process.

## Local experiments

Run from the verification checkout. The equilibrium test supplies the
independent second initial guess from its archived CSV. The spectrum
builder checks the digests of both external tables before use.

```bash
export PYTHONPATH=test:scripts
export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
ij=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$IV")
f="docs/verification/primordial-cell"
root="$p/early292"
python3 -B test/ion_levels.py "$data" "$OUT/levels.csv"
"${ij[@]}" "$IV/test/test_molecular_inventory.jl"
"${ij[@]}" "$IV/test/test_hydrogen_inventory.jl"
"${ij[@]}" "$IV/test/test_primordial_cell.jl"
"${ij[@]}" test/compare_ion_equilibrium.jl "$root/ions/equilibrium/targets.csv" "$OUT/levels.csv" "$OUT/independent.csv"
cmp "$OUT/independent.csv" "$root/ions/equilibrium/equilibrium.csv"
"${ij[@]}" test/finite_ion_stage.jl "$a" "$OUT/levels.csv" "$OUT/hot"
"${ij[@]}" test/finite_ion_pulse.jl "$OUT/light"
"${ij[@]}" test/common_ion_potential.jl "$a" "$OUT/levels.csv" "$OUT/hot/results.csv" "$OUT/shared"
"${ij[@]}" test/test_common_potential.jl "$a" "$OUT/levels.csv" "$OUT/shared/results.csv"
python3 -B test/check_finite_ions.py "$root" "$data" "$OUT/hot" "$OUT/light" "$OUT/shared" "$OUT/audit"
python3 -B test/plot_ion_forces.py "$OUT/audit"
for name in hot light shared
do
    gzip -dc "$f/$name.csv.gz" | cmp - "$OUT/$name/results.csv"
done
gzip -dc "$f/repeat.csv.gz" | cmp - "$OUT/shared/repeat.csv"
cmp "$f/initial.csv" "$OUT/light/initial.csv"
for name in common.csv forces.csv comparison.csv pulse.csv acceleration.svg
do
    cmp "$f/$name" "$OUT/audit/$name"
done
```

The [inventory tests](inventory.txt) include two consecutive finite
steps and the [derivative tests](derivatives.txt) reconstruct the
thirteen-variable Newton input at three steps, three radii and four
spectra. Save both the Newton inputs and the conditional ion outputs.
Replacing the former by the latter gave four replay errors just above
the stopping tolerance. Restoring the actual inputs reproduced every
tested residual exactly and left the force tables unchanged.

Both tests use two fourth-order centered directional differences with
logarithmic perturbations ε^(1/5) and half that. This balances stencil
truncation with floating-point cancellation. In the ten-variable
test two earlier second-order differences missed the comparison
tolerance. Both fourth-order widths passed at the same tolerance,
128 ε^(2/3) for absolute and relative errors in scaled derivatives.

## Independent reaction sums

The local Newton stopping tolerance is 64 Float64 epsilons in the
scaled balances. For each kinetic equation the scale includes the
old reservoir per time and gross loss. For the reaction sum checks,
rebuild the reverse molecular products in 256-bit arithmetic from
the original Float64 coefficients. Check H⁻, H₂⁺, H₂, free protons
and electrons independently including the storage term. Compare
absolute defects with the sum of forward and reverse rates and both
endpoint densities divided by the duration. The independent allowance
of 128 epsilons covers the second evaluation. These checks do not
bound relative errors in a net rate near zero.

The first calculation combined net atomic rates with gross molecular
rates in the error scale. The `hp_mixed` and `electron_mixed` columns
retain that measurement. Fourteen rotor cases exceeded 128 epsilons,
with a peak of 6.20 × 10⁻¹⁴. Tightening the local Newton tolerance
to 16 epsilons stalled near 4.66 × 10⁻¹⁵. The separate `hp` and
`electron` checks now reconstruct the atomic source from ionization
and recombination and include both in the scale. With identical
solutions, the five species checks are below 8 × 10⁻¹⁵. This changes
the independent audit only. No solver tolerance was loosened.

## Solver regression

The solver source tree is identical at `0735ca26`, `38810d7a` and
`6f92326d`. The later commits are local experiment drivers and tests.
The [54 cases](deuterium.csv) spanning three material states, radiation
levels, deuterium abundances and two lithium options agree byte for
byte with `7dafa1ed` including directional derivatives. Use the same
Julia environment in both projects. From the verification checkout
with `BASE` pointing to that earlier project, run

```bash
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$BASE" test/compare_deuterium.jl > "$OUT/before.csv"
"${ij[@]}" test/compare_deuterium.jl > "$OUT/after.csv"
cmp "$OUT/before.csv" "$OUT/after.csv"
cmp "$f/gates/deuterium.csv" "$OUT/after.csv"
```

Run the [same managed and solver commands](../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/ions/kinetic/gates/README.md#reproduction)
at the new revision. The smoke tier, [12,613 solver tests](solver.txt)
and 63 [workflow tests](production.txt) passed. The managed
[12-zone run](current/solver.csv) at `38810d7a` matched the previous
[energy history](current/conservation.csv) byte for byte. The
[production tier](production.txt) passed 395 of 399. The same four
D1 checks failed and all six timing-stripped derivative reports
match the [earlier baseline](../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/ions/kinetic/gates/baseline.txt).
Both 50-step restart checks, complementarity and time order passed.
The [262 atomic, rate and coupling checks](rates.txt) also passed
with `"${ij[@]}" "$IV/test/test_rates.jl"`.
