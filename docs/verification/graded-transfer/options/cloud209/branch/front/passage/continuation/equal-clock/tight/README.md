# Time refinement through the inner velocity feature

Retain Run 110's timestep setting for continued study. The faster
Run 111 deviates locally in the core, and a tighter calculation
supports the Run 110 velocity. The IR flux still needs validation.

## Three trajectories

All three use the original Run 110 step 954, including the same
controller and angular history. The tight branch uses the archived
Run 110 parent saved by Run 111 and changes only dterr_rtol to
0.000078125. All end at the [same clock](../README.md), with
the same 209 shells and the same solver f441d875. The trial is
an independent refinement and contributes no states to Run 110.

| Quantity | Run 111 | Run 110 | Tight |
|---|---:|---:|---:|
| Accepted steps | 72 | 138 | 270 |
| Solver seconds | 5408 | 9911 | 18891 |
| H₂ transfers | 299 | 568 | 1085 |
| Central T (K) | 54642.64 | 54661.10 | 54665.96 |
| Velocity at face 56 (km/s) | −0.98407 | −1.06985 | −1.08053 |
| Shock radius (solar radii) | 1.35591 | 1.35591 | 1.35591 |

Compare [adjacent state differences](state.csv) with the
[coarser pair](../state.csv). Maximum absolute velocity differences
shrink from 8578 to 2284 cm/s, with the maximum shifting one face
outward. Maximum temperature differences shrink from 41.23 to
9.37 K, maximum fractional density differences from 0.455% to 0.121%,
and maximum absolute molecular abundance differences from 7.38e−5
to 1.62e−5. The adaptive step sequences differ. These ratios do
not establish a formal order of convergence.

[Work and energy](work.csv) use the same definitions as the parent
study. The signed integrated energy imbalance grows from 1.84e36 to
3.79e36 to 6.46e36 erg with more steps. The escaping H₂ energy is
1.495e41 erg throughout. These quantities measure different budgets.
An accurate H₂ ledger alone cannot establish total energy convergence.
[Profiles](profiles.csv) and [diagnostics](diagnostics.csv) preserve
the full reference and tight comparisons.

## Why investigate IR separately?

The maximum absolute group 1 flux difference grows from 4837 to
8851 erg cm⁻² s⁻¹ at face 119. Repeat just Run 110 step 1092 from
its own checkpoint 1091. The original step took 744.3333 s to land
on the scheduled clock. Each subdivision test first reproduces the
original endpoint exactly. See [measurements](flux.csv) for the
flux and adjacent IR energy densities (erg cm⁻³), velocity (cm/s),
temperature (K) and density (g cm⁻³). All indices are one-based.

| Substeps | Flux at face 119 (erg cm⁻² s⁻¹) | Velocity at face 56 (cm/s) |
|---:|---:|---:|
| 1 | 116315352 | −106984.743 |
| 2 | 116297121 | −107003.881 |
| 4 | 116265507 | −107008.551 |
| 8 | 116215813 | −107009.698 |
| 16 | 116149732 | −107009.982 |
| 32 | 116081400 | −107010.052 |
| 64 | 116031898 | −107010.070 |

The velocity increments decay by about four at each refinement.
The flux increments grow through 32 substeps and then decrease.
The 64-substep flux differs by 0.244% from the single step. The
last two differ by 0.043%. Neither is an error bound. Tightening
newton_tol alone from 1e−6 to 1e−7 or 1e−8 changes the single-step
flux by less than 4e−14 relative. Investigate transient angular
transport and the coupling to the flux moment before attributing
the discrepancy to any one mechanism.

## Reproduction

Use one Julia and BLAS thread, the original solver project and tables,
and fresh output directories. Run from the audit checkout. Use
the original Run 110 directory for branch verification. The tight
branch was launched from a separate copy of run111/parent containing
Run 110's original provenance.json, changes.patch, source and
Manifest.toml. The checkpoint was copied intact and verified against
Run 110. The first target was 136594465467000 s.

```sh
d=docs/verification/graded-transfer/options/cloud209/branch/front/passage/continuation/equal-clock
python3 -B scripts/cloud_prefix.py "$tight" 1224 "$prefix" --parent "$run110" --trial-rtol 0.000078125 --extend
PYTHONPATH=scripts python3 -B "$d/compare.py" "$run110" "$run111" "$d/observer110.csv" "$d/observer111.csv" "$out" "$tight" "$d/tight/observertight.csv"
run_julia() {
    julia --startup-file=no --project="$solver" --compiled-modules=existing "$@"
}
run_julia scripts/refine_cloud_step.jl "$tables" "$run110" "$coarse" 1092 1 2 4 --target-step
run_julia scripts/refine_cloud_step.jl "$tables" "$run110" "$fine" 1092 1 8 16 --target-step
run_julia scripts/refine_cloud_step.jl "$tables" "$run110" "$deep" 1092 1 32 64 --target-step
run_julia "$d/tight/newton.jl" "$tables" "$run110" "$newton"
PYTHONPATH=scripts python3 -B "$d/tight/flux.py" "$run111" "$run110" "$tight" "$coarse" "$fine" "$deep" "$newton" "$out/flux.csv"
```
