# Why the innermost shell cools

[Power ratios](factor.csv) · [v1 shell derivative trial](shell.csv) · [Checkpoints](../README.md)

## Two contributions to the central drain

Let the first three radii be 0, r and qr. Write x and y for the first
two mean gas densities, f for the density transported across r, and h
for the uniform halo core density. Use the same radial midpoint van Leer
reconstruction as Titan, with shell 2 as the donor during infall.
The first two shells together carry mass 2M. Their shared face has
velocity u < 0 and inward gravitational acceleration g > 0.

K = −Mug is the rate of work by the gravitational force. The rate B of
binding energy release is the inward mass flux times the potential jump.
For zero central mass and outer radius qr inside the halo core,

    M = (2π/3) r³ [x + (q³−1)y]
    g = (4πG/3) r (x+h)
    ΔΦ = GM(1−1/q)/r + (πG/3) h (qr)²
    B = −4πr² u f ΔΦ

The two components of B/K have distinct geometry factors.

    a = 3(1−1/q)
    b = (3/2) q² f / [x + (q³−1)y]
    B/K = (a f + h b) / (x+h)

The gas energy correction is (B−K)/(2M) per gram. Divide its negative
by the specific compression heating −3uP/(xr) using the gas pressure.
Titan's endpoint sound speed for these clouds satisfies c² = 5P/(3x).
The resulting signed ratio is

    D = (10πG r² / 27c²) [x(1−a) + x a(1−f/x) + h(1−b)].

The three terms are reported as geometry, donor and halo. Their sum
reproduces the independently assembled ratio within 1.43e-14 absolute
on 116 snapshots. Halo contributions are below 5.2e-12 in this late
sample. The first two terms grow with the inverse square of the
number of first-shell widths per local Jeans length at fixed ratios.
The derivation assumes the mass constraint holds. The audit retains
the original mass residuals and halo potential subtraction in the
measured column. These comparisons use instantaneous rates at saved endpoints.

| Run | Step | Jeans length / r | f / x | Geometry | Donor | D | D with shell gravity |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 80 | 158 | 3.81 | 0.720 | 0.0799 | 0.0482 | 0.128 | 0.0367 |
| 80 | 164 | 1.74 | 0.210 | 0.384 | 0.654 | 1.039 | 0.926 |
| 84 | 196 | 3.76 | 0.700 | 0.0820 | 0.0531 | 0.135 | 0.0407 |
| 84 | 210 | 1.83 | 0.0659 | 0.345 | 0.695 | 1.040 | 1.142 |
| 84 | 234 | 0.613 | 0.0183 | 3.085 | 6.528 | 9.613 | 11.243 |

One marks equality of these two terms in the central energy equation.
The location of the crossing depends on the flow. A lower D alone
cannot establish convergence. In particular, no universal Jeans cutoff
is inferred here.

## Three numerical choices

* Both original meshes have q = 1.294824. Even at uniform gas
  density the gas contribution to B/K is 0.6831. Setting q = 1.5
  cancels both mismatches for uniform gas. But on a hydrostatic uniform
  sphere the volume-averaged pressure drop divided by the nodal gravity
  force per area would move from 1.0401 to 0.9474. This would reverse
  and increase the magnitude of the initial force error.
* Matching momentum gravity directly to the transported mass would
  scale g by B/K. At Run 84 step 210 the inward limit is 0.0450.
  On reversal the first shell supplies its mean density, giving 0.6831.
  Such a discontinuity at zero speed undermines hydrostatic balance.
* The [GVAR port](../../../../../../../../../../../late/README.md) uses the
  binding energy of piecewise uniform shells for both derivatives.
  Its gravity drain is smaller in 11 of 36 coarse and 52 of 80 finer
  snapshots. At the last two grid endpoints it increases from 48.9
  to 54.7 and from 9.61 to 11.24. The independent audit differentiates
  the two-shell binding energy with 80 decimal digits at fixed masses
  and fixed radii. Both derivatives match within 64 double precision
  epsilons as in the earlier shell audit. These are operator evaluations
  on the same states. No evolved trajectory uses the alternative force.

## Replay and inspect

Use the parent extraction with the original solver checkout M, the
verification checkout containing Git object 943bec28931be9098dab2535eac6293c05e18fdb,
and the parent thread limits. The Julia test loads only the historical
gravity module from that object. It checks the central assembly before
writing the shell table.

```sh
set -eo pipefail
out=$(mktemp -d)
julia -t1 --startup-file=no --compiled-modules=existing --project="$M" \
    test/central_shell_work.jl "$root" "$out/shell.csv"
cmp "$out/shell.csv" "$d/work/shell.csv"
PYTHONPATH=scripts python3 -B test/check_central_work.py "$root" "$md" \
    "$out/shell.csv" | cmp - "$d/work/factor.csv"
```

In the explorer use `?run=run84&view=gravity-work&step=210` or
`?run=run80&view=gravity-release&step=164`. The first view estimates
D and the second estimates B/K. Both histories travel in the CSV
export. The adapter checks configuration and boundary hashes before
exposing the halo core. Gaps cover cases where the estimate does not
apply, including zero or outward speed. The mobile browser check
uses the full solver rates as its reference. The largest relative
error was 2.67e-6 across the 232 comparisons including Float32 storage
and CSV export. The same public explorer root can be checked with

```sh
node test/explorer_central_work.cjs "$URL/" "$d/work/factor.csv"
```
