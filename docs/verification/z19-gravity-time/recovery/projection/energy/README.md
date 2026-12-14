# Does a penalty on fractional radiation changes help?

Four [paired replays](replay.log) recovered all eight archived
checkpoints exactly. At each Cauchy fallback, two separate proposals
used the same Krylov subspace. Both were discarded. The first minimizes
the [weighted residual](../../../retries/stages/projection/README.md).
The second adds a quadratic cost for changing any zone radiation energy
by a large fraction. With the initial weighted residual norm as the
coefficient of the added rows, the selected relative changes have
Euclidean norm at most 1/2 at an exact minimum. This follows from the
normal equations as shown in `projected_fit`. It is a diagnostic choice.
Acceptance uses only the measured nonlinear residual.

At the [50 earlier sites](stages.csv), both directions passed, but
the penalty gave a smaller final residual at only two sites. These
samples are correlated within solves. At the [four later sites](exits.csv)
the two searches never succeeded together.

| Step and solve | Largest raw change in the ordinary fit | Ordinary merit ratio | Penalized merit ratio |
|---|---:|---:|---:|
| 175, 1 | +4.01e16 | 0.981 | failed |
| 175, 2 | +4.32e16 | 0.524 | failed |
| 179, 7 | −9.79e4 | failed | 0.728 |
| 179, 8 | +3.34e6 | 0.114 | failed |

The largest raw entries here are relative changes in group 3
(Lyman–Werner) **before** the positivity map. They are not physical
energy densities. The ordinary proposal in solve 2 of step 175
changed the signed sum of gas residuals times stage duration from
−1.280e39 to +4.172e34 erg. At step 179 solve 8 the change was
−1.941e39 to −2.257e35 erg. These are individual trial evaluations.
They do not establish a timestep conservation error. An indiscriminate
penalty removes useful directions at both [problem steps](../../exits/README.md).

Each anchor directory contains all search trials and corresponding
`.rows.csv` observations for finite evaluations. The discrepancy is
the largest signed difference in magnitude between measured and
linearly predicted weighted residual components. `gas_before` and
`gas_after` are signed sums in erg. The paired tables use a ratio
of one and an empty gas result for a failed search.

## Reproduce

Use the [prefix through 220](../../../thick/README.md) with the same
solver and environment. Use an unused directory for the probe.

```bash
p=docs/verification/z19-gravity-time
e="$p/recovery/projection/energy"
q="$OUT/energy-probe"
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$G" \
  scripts/cloud_energy_probe.jl "$TABLES" "$Z" "$OUT/through220/prefix.sha256" "$q" 2.840184e14 178 175 150 139
for k in 139 150 175 178
do
  diff -r "$q/$k" "$e/$k"
done
python3 -B scripts/cloud_energy_compare.py "$p/recovery/exits" "$q" 175 178 | cmp - "$e/exits.csv"
python3 -B scripts/cloud_energy_compare.py "$p/retries/stages" "$q" 139 150 | cmp - "$e/stages.csv"
python3 -B test/check_energy_probe.py
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$G" test/test_cloud_projection.jl
```

A separate offline variant of the [material check](../repeats/README.md)
uses `--decrease-window 173 193`. It tries a second projection only
after all ordinary trials fail. It selects radiation entries below
−0.9, where the solver leaves the exact inverse branch of its
positivity map. New entries can join after a refit. A repeated violation
in a selected entry discards the proposal. The original Cauchy fallback
is retained. The window comparison checks one restriction decision
per failure and one new search per completed nonempty refit.
