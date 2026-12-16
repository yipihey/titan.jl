# Iterating the isotropic scattering source

The [fixed-pass trials](../README.md) show why an update of the
scattering source needs a stopping rule. Over an interval of length
h = c Δt, let J be the time and volume average returned by the
characteristics, S the mean used in their scattering source, σ
the scattering coefficient in cm⁻¹ and U the positive local angular
energy density at the endpoint, including the bath. A mismatch leaves
h σ (S − J) in the local energy equation. Check

    max over shells of h σ |S − J| / U ≤ newton_tol.

Run 66 uses 10⁻⁶. This test limits the scattering contribution to
one interval's energy discrepancy. It does not bound past errors,
transport discretization, or the mismatch between ray and mixed
powers. The work limit is the configured Newton iteration limit
(25 here). Exhaustion fails the trial. Neither threshold changes
the material or timestep acceptance criteria.

## Faster prediction

At fixed incoming history and material state, denote the mean
response to an isotropic source change by Λ. Ordinary iteration
takes the change J − S as the next increment. Instead estimate
the solution of

    (I − Λ σ) ΔS = J − S.

The predictor uses the same chords as the full sweep but solves a
steady signed perturbation with extinction χ + 2/h and zero incoming
perturbation. For uniform forcing far from boundaries the mean
response per unit source tends to h/2 in a transparent medium
and 1/χ in the steady absorbing limit. These set the two terms.
The approximation ignores the time variation along a chord. The
inner iteration stops when its predicted change is small under the
same energy test. If it fails to contract, exceeds the work budget
or predicts negative total intensity, use the ordinary update.
The next time-dependent characteristic solve tests the candidate.
Only full sweeps provide the physical moments, powers and history.

## Prescribed material comparison

The [measurements](stages.csv) cover both intervals of steps
200–230. All 460 original interval endpoints, means, pressures and
ray powers were reproduced exactly before using each original history.
Each comparison starts with the saved second-pass source. Additional
sweeps solve at fixed coefficients. The tighter comparison uses plain
iteration to 10⁻⁹, three more digits than the test, with the same
fail limit.

| Quantity over 62 intervals | Plain | Accelerated |
|---|---:|---:|
| Full sweeps including the original two | 262 | 184 |
| Largest full sweep count | 6 | 3 |
| Additional approximate sweeps | 0 | 138 |
| Largest final scattering discrepancy | 9.78 × 10⁻⁷ | 8.96 × 10⁻⁷ |
| Peak relative endpoint difference from tighter solve | 1.74 × 10⁻¹⁰ | 1.02 × 10⁻⁹ |
| Time for extra work, seconds | 0.976 | 0.429 |

The [timers](time.csv) exclude the two shared sweeps, compilation
and disk I/O. They measure one replay on a shared host. The
29.8% reduction in full sweeps applies to prescribed material.
There is no end-to-end speed claim. The pressure column divides
the absolute change in the pressure moment by the local total mean
energy. The power column divides the absolute change in luminosity
by c times the face area times that mean in the adjacent interior
shell. These normalizations remain meaningful for small net flux.

## Verification

Use the environment and unpacked `LEG` from the
[parent commands](../README.md#commands). Use a fresh output directory.

```bash
"${j[@]}" test/test_ir_scatter_acceleration.jl
"${j[@]}" scripts/ir_scatter_replay.jl "$LEG" "$Y/config.toml" "$OUT/frozen"
cmp "$d/acceleration/stages.csv" "$OUT/frozen/stages.csv"
```

The signed perturbation tests compare against an independent call
to Titan's full backward Euler operator at half the interval.
They also check automatic derivatives against source linearity and
a centred difference of the opacity response. Timings vary on rerun.
