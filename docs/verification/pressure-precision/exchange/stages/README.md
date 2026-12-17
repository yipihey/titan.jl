# How much does each reaction change H₂ during an accepted step?

[Tracer and first-face budgets](balance.csv) · [Chemical contributions](channels.csv) · [Replay and full stage rates](trial.tar.xz)

The replay starts at [Run 92 step 137](../pool/README.md) and follows
14 accepted steps with the original solver and inputs. All 15 HDF5
checkpoints match under h5diff. The solver decisions including retries
and both parts of the clock agree. Wall times vary. At all 1,414 shell
endpoints the reconstructed binary mantissas and exponents decode to
the same six signed rates and total rate as the explorer profiles.
The first stage uses the material state at the quadrature point of
the trapezoidal residual. The saved intermediate state alone would
give the wrong rates.

## Definition

Let x be the fraction of H nuclei in H₂. A channel producing R molecules
per cm³ per second contributes a tracer source S = m (2 R / n_H,tot)
with shell mass m evaluated at the same stage. The signed contribution
to x is Δt [S₁/√2 + (1 − 1/√2) S₂] / m_final. These weights follow
from eliminating the intermediate state in Titan's TR-BDF2 update.
The independently evaluated chemical contribution uses the solver's
total dx/dt. The central tracer also includes mixing and transport
across the first face. The latter subtracts x_initial times the change
in mass from the advective flux before division by final mass.

For the maximum LW effect over shells, take the absolute value of the
net LW rate separately at each stage. This prevents cancellation
between stages. Each rate still includes reverse production. The
relative column divides by the local final x from the checkpoint.
Shell indices are one-based. All 101 shells have positive final x
throughout. This measures a direct contribution on the computed
trajectory. It cannot predict how much the trajectory would change if
LW were removed. The [separate sensitivity calculation](../lw/README.md)
checks forward dissociation, heating and radiation force.

## Results

Central x falls from 0.98854451 to 0.93987380 after passing a sampled
maximum at 139. The following sums are changes in this fraction.
Each term uses that step's final central mass, so the changes telescope
even though the mass inside the fixed central shell increases.

| Central contribution, steps 138–151 | Signed change |
| --- | ---: |
| Neutral association and dissociation | −0.04000495 |
| Exchange with D and D⁺ | −0.00177445 |
| H⁻ pathway | +9.6993e-5 |
| H₂⁺ pathway | +9.8118e-7 |
| Electron collisions | −8.0381e-13 |
| LW pair | −2.1493e-20 |
| **Total chemistry** | **−0.04168142** |
| Advection including dilution | −0.00698929 |
| Mixing | 0 |
| Tracer closure remainder | +9.2196e-10 |
| **Observed change** | **−0.04867071** |

At 151 the HD channel accounts for 18.22% of the integrated chemical
loss during that step, compared with 24.57% at its final instant.
Neutral dissociation accounts for most of the decline across the
interval. The six central contributions sum to within 1.74e-18 of the
independent chemical change per step. Across both stages of every
shell the largest difference in rates relative to the sum of their
magnitudes is 5.84e-16 or less. These are arithmetic checks. The solver
itself leaves a larger tracer remainder, up to 9.55e-10 per step.
The LW contribution can be evaluated from the rates even where it is
too small to recover by differencing the final abundances.

The maximum direct LW effect per step is 3.275e-18 in x in shell 92,
or 7.617e-15 relative to the local final inventory in shell 98. Both
maxima occur at 138. Summing each step's largest relative contribution
gives 6.322e-14 over this interval. These numbers describe the accepted
sources and do not certify the LW field or its future evolution.

## Reproduce

Use the [step 137–151 archive and environment](../pool/README.md).
Keep `r="$work/run92"` and use a fresh directory for the replay.

```bash
out=docs/verification/pressure-precision/exchange/stages
(cd "$out" && shasum -a 256 -c archive.sha256)
tar -xf "$out/trial.tar.xz" -C "$work"
python3 -B test/check_native_central.py "$r" "$work/trial" | cmp - "$out/balance.csv"
python3 -B scripts/cloud_stage_sources.py "$r" "$work/trial" | cmp - "$out/channels.csv"
python3 -B test/test_cloud_stage_sources.py
```

To repeat the evolution and compare with the archived budgets, run

```bash
julia --startup-file=no -t1 --compiled-modules=existing --project="$C" \
    test/native_central_window.jl "$r" "$LIT" "$work/new" 138 151 --rates
python3 -B test/check_native_central.py "$r" "$work/new" | cmp - "$out/balance.csv"
python3 -B scripts/cloud_stage_sources.py "$r" "$work/new" | cmp - "$out/channels.csv"
```
