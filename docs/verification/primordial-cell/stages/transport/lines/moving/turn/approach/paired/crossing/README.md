# Does heating converge as the compression moves through shell 21?

The [fresh runs with weighted work](refined/README.md) now pass the
same checks through 303. This page preserves the original failure.

[Heating by shell](results/heating.csv) · [Substeps in shells 19–23](results/front.csv) ·
[Matched profiles](results/comparison.csv) · [All substeps](results/steps.csv) ·
[LW checks](results/limits.csv) · [Continuation](continuation.tar.xz)

**Use the three resolutions together only through clock 293.** The
four-part run reached 303. Seven independent roundoff checks failed
after 293. All physical comparison tables stop before the first failure.
The continuation took [591 s](runtime.txt) including compilation and
output, with a peak resident size of 1.57 GB on one Julia thread.

The [initial comparison](../README.md) found a large change in viscous
heating at clock 278. The same two coarse trials receive only 2.19%
and 2.93% of their eventual shell 21 viscous heat by then, using
clock 303 as the endpoint. Counting from the same start at 260, the
intervals containing half of the heat through 293 are disjoint for
the two coarsest calculations.

| Parts | Median heat interval (s) | Viscous heating (erg/g) | Pressure work (erg/g) | Gas energy change (erg/g) |
|---:|---:|---:|---:|---:|
| 1 | 248,812–253,389 | 3.108 × 10¹² | 4.860 × 10¹² | 7.968 × 10¹² |
| 2 | 241,294–243,766 | 3.881 × 10¹² | 4.022 × 10¹² | 7.904 × 10¹² |
| 4 | 240,058–241,294 | 4.051 × 10¹² | 3.615 × 10¹² | 7.666 × 10¹² |

The two finer intervals share one endpoint. The timing shift accounts
for part of the early sensitivity. Viscous heating still grows by
4.4% between the two finer runs through 293. The corresponding gas
pressure at that clock differs by 51.6% of the four-part value in
shell 21. The absolute difference in shell velocity is 429 m/s.
Time and spatial convergence remain open. This result gives no basis
for changing the viscosity coefficient.

Across these 232 verified substeps the solver took 2,209 Newton
corrections. The LW row never prevented otherwise eligible termination
under the ordinary residual and force tests. The limits table screens
the full iteration logs through 303, including the failed tail. It is
an accounting of numerical work only.

## Short steps and radiation work

The [failed checks](results/failures.csv) are all in shell 99, groups
5 and 6, starting on the last quarter from 293 to 294. This shell
is optically thick. Nonetheless, at the short timesteps its flux
inertia I can greatly exceed its drag D. In the third quarter after
295, I/D is about 735,000 at the outer face in group 5. The old and
new inertia terms both greatly exceed the work remaining after
subtraction. The independent divergence test fails the original
16-epsilon criterion on gross face contributions. The 10⁻⁸ radiation
energy criterion alone misses this loss of precision.

The corrected kernel uses the [same elimination](../README.md)
with D = (m+M) χ/2. Substitute the first moment for F **before**
forming the transient difference. With s = D/(I+D), t = I/(I+D)
and K = I₀ F₀/[C(m+M)], the two powers become

    +t W + s v [ A (L+B) + m K ]
    −t W + s v [−A (R+B) + M K ]

Compute both weights independently. This retains the smaller one
when the other rounds to unity. The tied calculation is unchanged.
On the seven recorded states the largest corrected error uses 2.01%
of the original roundoff allowance. This is a frozen-state test.
The linked follow-up repeats all three resolutions from 260.

## Scope and diagnostics

Continue the strict four-part integration from its checkpoint at 278.
Use its stored populations, radiation, gas, motion and previous line
power. The input Run 69 supplies the next interval length. In a temporary
directory concatenate only the observations of this same integration,
checking matching headers. Verify the initial state, clock sequence,
hashes of the checkpoint inputs, all subsequent states and mechanical,
chemical and radiation balances from 260 across the restart. The elapsed
physical time through 303 is 280,078.95 s for each resolution.

All cumulative columns use the [earlier definitions](../README.md).
The heat source is Titan's existing tensor artificial viscosity. The
median brackets `t50_lo` and `t50_hi` give seconds since 260 bounding
the substep in which half the total viscous heat through 293 has been
deposited. They are blank for zero heating. They do not assume a time
profile within a step or identify a discontinuity. Values in `until278`
and `until292` are cumulative specific viscous heating in erg/g. In
the substep tables `seconds` uses the original reference clock 292.
`front.csv` reports individual increments. The four-part records
through 278 repeat the parent study and should be counted only once.

## Reproduce

Use the [paired trial environment](../README.md). The first command
checks the archived histories and compares regenerated tables. Adding
the solver repository and table directory rebuilds the paired trials
and resumes the fresh four-part checkpoint at 278. This also extracts
the corrected solver at `22a621b3` to run the frozen-state tests. The
original runs and continuation used `a7876962`.

```bash
bash test/verify_ion_crossing.sh "$OUT/check"
bash test/verify_ion_crossing.sh "$OUT/rebuild" "$IV" "$TABLES"
# With the corrected solver already checked out
julia --startup-file=no --compiled-modules=existing -O1 -t1 --project="$IV" \
  test/check_ion_face_work.jl "$OUT/check/results/failures.csv"
```
