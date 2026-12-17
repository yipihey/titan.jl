# Run 84, thermal closure and LW sensitivity

Restoring the [angular response](angles/README.md) in the linear
solver reduces work while improving the measured LW equations in
three independent fixed-duration replays of Run 88.

The [Run 88 retry study](retry/README.md) compares two expensive steps
with an ordinary one. The [LW update experiment](weak/README.md) tests
two changes to the Newton stopping condition on the ordinary step.

The [first-face study](work/README.md) separates the radius spacing
and density effects on central heating and tests v1 shell gravity.

[History](history.csv) · [Data](density.tar.xz) · [Energy checks](thermal.csv) · [LW response](hot.csv)

## When can a relative LW correction be ignored?

Retain the native coupled residual, energy, positivity, transport and
time error tests. During dark collapse avoid imposing an extra relative
accuracy test on a nearly empty group. To evaluate a candidate correction,
estimate its effects in each shell and at both time stages. Compare the
change in molecular fraction against the chemistry error budget, the
specific heating change times stage duration against the local sound
speed squared, and the acceleration change times duration against the
smaller adjacent sound speed. Include the total energy ledger and the
propagated fluxes at other locations. Use the actual remaining error
budgets and return to full accuracy if a bound is unavailable. This is
a proposed screening rule. These experiments leave the solver tolerances
unchanged. There is no measured production speedup here.

At the saved endpoints of steps 178–200, multiply both energy and flux
of group 3 by the same factor to preserve reduced flux. Re-evaluate local
sources at unchanged material state. Sum the absolute changes in net
absorption minus emission and line losses across groups, multiply by
the preceding step duration and divide by the original sound speed
squared. The table reports the maximum across all 86 shells.

| Step | Central T (K) | Shielded forward rate × dt | Heating response to doubling | Heating response to +1 ppm |
| --- | ---: | ---: | ---: | ---: |
| 194 | 5,583 | 1.85e-14 | 1.58e-6 | 1.55e-12 |
| 195 | 6,099 | 1.11e-13 | 5.01e-5 | 4.96e-11 |
| 198 | 8,393 | 2.03e-11 | 1.48 | 1.48e-6 |
| 200 | 9,932 | 2.65e-10 | 139 | 1.39e-4 |

The small perturbation uses the numerical size of the Newton tolerance.
A residual tolerance does not bound a field error. These are frozen
endpoint exposures. They omit evolution, intermediate stages, advection,
changes in the separate H₂ transfer and transport to other shells.
Large exposures can reflect very stiff radiative equilibrium. At 200,
group 3 absorption alone contributes 138.98 under doubling. The peak
direct impulse divided by sound speed is 2.64e-11. The maximum local
relative pressure change is 1.48e-14.

The independent HDF5 audit reconstructs the H₂ column through the full
shell and every exterior shell. Titan applies the same shielding factor
to forward and reverse LW reactions. At step 200 the central unshielded
forward exposure is 7.12e6 and the shielding factor is 3.71e-17.
The neutral pair relaxation time is 4.30e-11 s versus 20,941 s for the
step. Removing shielding in a local implicit two-pair calculation with
frozen coefficients shifts the molecular fraction by at most 3.94e-10
over the 1,978 samples. This checks stiffness only. An exterior column
may be inappropriate for photons produced locally. The center leaves
the shielding function's documented 10–10,000 K range at 201.

## Comparing two central volumes

[Density crossings](density.csv) · [Central power](rates.csv) · [Shell terms](energy.csv) · [Gravity](gravity.csv)

Run 84 continues the [86-shell history](../spatial/README.md) to its
5,400 s wall budget. The four segments reach step 234 and 4,351,443.331 yr
with 92,836 GMRES iterations, 1,859 H₂ transfers and 5,805 s of recorded
step time. Peak process RSS in the last segment was 3.29 GB. This is an
underresolved diagnostic. No stellar endpoint has been established.

The first 16 shells of Run 84 cover the first sphere of Run 80, from
zero to 53.8559 solar radii. At the first crossing of a mean density
of 1e-8 g cm⁻³ in this common sphere, mass weighted temperatures are
2,146.32 and 2,149.33 K in Runs 80 and 84 respectively. Molecular
fractions are 0.92308 and 0.92184. Run 84 crosses about 22.35 yr
later. The diagnostic interpolates in log density and interpolates
the other scalars linearly. Delay bounds are sampling brackets.

At the last central density of Run 80, 3.728e-7 g cm⁻³, its first
shell is at 133 K versus 2,698 K in Run 84. These local samples
average different volumes. At the two Run 84 snapshots bracketing
the match, the gravity correction removes under 0.04% of compression
heating. Later the [same discrete imbalance](../centre/README.md)
returns. At 234 the first shell is 65.5 times denser than the second,
the central Jeans length spans 0.613 first-shell widths and the
gravity correction removes 9.61 times the compression heating.
The drop from 12,341 K at 207 to 2,694 K at 234 and the renewed
molecular fraction of 0.998 are unreliable.

[Runs 85–87](mesh-history.csv) divide that first sphere again into
16 shells. They start independently at z = 19. The [common faces](mesh-comparison.csv)
agree within 8.25e-15 relative. At 3 Myr both meshes have taken
65 steps and 203 H₂ transfers. Run 88 continues this comparison.
Both sequences use the original gas convergence policy.
The [independent checked run](checked/README.md) repeats the 101-shell
calculation with the gas check from its initial condition.

## What changed under thermal refinement?

Use the [gas check](../../forces/retry/block/collocation/matched/thermal/README.md)
on the same initial state at step 106. The original and checked full
steps reproduce their respective reference checkpoints with zero
HDF5 differences. Both obey the same LW, time and line tolerances.
For every accepted substep use the saved gas equation with the held
line field. Divide its absolute power times stage duration by shell
mass times sound speed squared. The peak spans every shell and stage.
The imbalance column divides the absolute summed energy imbalance by
the absolute summed flux work. These tests measure different errors.

| Step 107 | Targets | Accepted | Retries | GMRES | Peak gas ratio | Imbalance | Central T (K) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Original | 1 | 1 | 0 | 681 | 1.64e-4 | 9.52e-6 | 645.5442 |
| Original | 2 | 2 | 0 | 1,645 | 9.61e-14 | 7.11e-9 | 645.6270 |
| Original | 4 | 4 | 0 | 2,426 | 9.18e-6 | 5.47e-7 | 645.6236 |
| Checked | 1 | 1 | 0 | 959 | 7.80e-14 | 2.60e-8 | 645.6304 |
| Checked | 2 | 2 | 0 | 1,644 | 9.61e-14 | 7.10e-9 | 645.6270 |
| Checked | 4 | 7 | 1 | 5,738 | 9.70e-14 | 6.05e-10 | 645.6261 |

Halving alone misses the recurring gas error. In the original calculation
the maximum shifts from shell 2 at one target to shell 8 at four targets.
The checked four-target trial retries in the second interval and reaches
each target with both clock components intact. It uses unequal substeps
so no uniform fourths convergence order is inferred. Compare all 107
solutions with that endpoint. At 155 use the original four-target
endpoint. All original 155 gas checks pass. Its full step differs from
four quarters by 0.502 K, 0.304% in central density and 1.07e-4 in
molecular fraction. Each experiment starts from the original trajectory.
No trial checkpoints were used to repair the trajectory.

## Verify the saved results

Follow the [parent setup](../README.md) and extract the centre and
spatial archives as well. Use the same Julia and HDF5 environment.
The source for the original runs is identical to the Run 77 copy.
The archive includes checkpoints, tiny replay input sets with their
own SHA-256 manifests, stage records and the perturbed response tables.

```sh
set -eo pipefail
export PYTHONPATH=scripts
md="$p/matched"
d="$md/density"
(cd "$d" && shasum -a 256 -c archive.sha256)
tar -xf "$d/density.tar.xz" -C "$root"
dn="$root/density"
python3 -B test/check_native_lw_competition.py "$dn" | cmp - "$d/hot.csv"
python3 -B test/check_native_thermal.py "$dn" | cmp - "$d/thermal.csv"
python3 -B scripts/native_collapse.py --central --lw --mass-closure \
    "$dn"/{z101,z101-1M,z101-3M} | cmp - "$d/mesh-history.csv"
python3 -B test/check_native_cloud_mesh.py "$root/matched/z86" "$dn/z101" \
    "$md/spatial/history.csv" "$d/mesh-history.csv" | cmp - "$d/mesh-comparison.csv"
python3 -B scripts/native_collapse.py --central --lw --mass-closure \
    "$root"/matched/{z86,z86-1M,z86-3M} "$dn/z86-collapse" | cmp - "$d/history.csv"
python3 -B test/check_native_density.py "$root/matched/z71-collapse" "$dn/z86-collapse" \
    "$md/centre/history.csv" "$d/history.csv" | cmp - "$d/density.csv"
python3 -B test/check_native_gravity_work.py --refined "$dn/z86-collapse" \
    "$d/history.csv" "$d" | cmp - "$d/rates.csv"
```

## Repeat the calculations

Use the [86-shell commands](../spatial/README.md) for Run 84.
For Runs 85–88 change z86 to z101 in output names and paths, set
`--nz 101 --inner-rsun 0.02316917068133499` and use `--wall 10800`
on the three branches. The archive covers the first three segments.
Use a new output directory for each replay. Set G to a clean solver
checkout at 204d15a431fc3f8ffcfcfba7ed44514495c27b09 and M to the
original solver at f3655f905a305c94740e5b13b1698f3f278908e5.

```sh
work=$(mktemp -d)
j=(julia --startup-file=no --compiled-modules=existing -t1)
"${j[@]}" --project="$M" test/native_gravity_work.jl \
    "$LIT" "$dn/z86-collapse" "$work/centre" 155 234
cmp "$work/centre/gravity.csv" "$d/gravity.csv"
cmp "$work/centre/energy.csv" "$d/energy.csv"
"${j[@]}" --project="$M" test/native_lw_competition.jl \
    "$LIT" "$dn/hot200" "$dn/hot200.sha256" "$work/sensitivity" 178 200
diff -qr "$work/sensitivity" "$dn/sensitivity"
for step in 155 107; do
    input="$dn/step$step"
    args=("$LIT" "$input/seed" "$input/inputs.sha256")
    "${j[@]}" --project="$M" test/native_thermal_refinement.jl \
        "${args[@]}" "$work/original-$step" "$step"
done
"${j[@]}" --project="$G" test/native_thermal_trial.jl "${args[@]}" "$work/direct" 107
"${j[@]}" --project="$G" test/native_thermal_refinement.jl \
    "${args[@]}" "$work/checked" 107 "$work/direct/end.h5"
h5diff -q "$work/checked/bins-4.h5" "$dn/step107/checked-subdivide/bins-4.h5"
```
