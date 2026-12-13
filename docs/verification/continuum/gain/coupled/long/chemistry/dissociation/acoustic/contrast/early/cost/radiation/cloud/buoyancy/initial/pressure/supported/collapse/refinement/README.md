# Does one long step hide the onset of central heating?

Reintegrate only Run 39 step 99 from accepted checkpoint 98. Its
2.358206e11 s interval spans 1.123 free-fall times evaluated at
1e−16 g cm⁻³. All replays retain the same 100-shell mesh, gravity,
convection, line transfer, chemistry and error controls. Request
increasing numbers of equally spaced output times. The solver can
take additional steps to reach each target. These are independent
local checks on the [fitted cloud](../), never inputs to its continuation.

| Requested bins | Accepted steps | T centre (K) | ρ centre (10⁻¹⁶ g cm⁻³) | x(H₂) centre | H₂ escaped (10⁴⁵ erg) |
|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 448.2572 | 1.108531 | 0.00219000 | 2.375275 |
| 2 | 3 | 448.4095 | 1.108491 | 0.00218648 | 2.372160 |
| 4 | 4 | 448.4519 | 1.108613 | 0.00218620 | 2.371856 |
| 8 | 12 | 448.4733 | 1.108657 | 0.00218600 | 2.371667 |

The original step reproduced the complete saved checkpoint at zero
tolerance. Relative to the finest [replay](resolution.csv), it gives
−0.0482% in central temperature, −0.0114% in central density, +0.1832%
in central H₂ abundance and +0.1521% in total escaped H₂ energy.
The energy imbalance falls from 3.03e42 to 2.54e40 erg. Between
the last two levels the largest fractional temperature and density
changes over all shells are 4.79e−5 and 4.21e−5 or less. The adaptive
substeps do not establish a formal convergence order.

The [shell integrals](transport.csv) show zero convective heat in
shell 1 across all four levels. On the finest replay 53 other shells
have nonzero integrated convective heat. Each of 2,000 [shell
records](shells.csv) was checked for shared face powers, time
continuity and the two TR-BDF2 quadrature weights. The first level
also reproduced the saved endpoint convective heating in every shell
at profile precision. This check does not bound accumulated error
prior to step 98 or resolve the physical status of the outer flux.

## Cost and verification

The [mass balance](mass.csv) compares prescribed inflow over the
sum of the solver durations with the change in total shell mass
computed by differencing densities before summing. The largest
absolute discrepancy is 3.95e25 g for eight bins, 2.37e−8 of the
inflow. This nonmonotonic mass error warrants separate checking.

The [costs](cost.csv) include the cold compilation in the first
level. Four bins required 341 GMRES iterations and 57.3 s. Eight
bins required 2,593 iterations and 250.4 s, including 1,906 iterations
in a [single advance](substeps.csv) with one Newton rejection. Total
allocated bytes measure allocation traffic, not peak memory. The
two-bin case had a final interval split to avoid an unresolvable
clock remainder. [Momentum](momentum.csv) and [convection](convection.csv)
record first-face stage quantities.

Use Julia 1.12.6 with solver 26e42dd, Python 3.12, h5dump, h5diff
and the original H₂ tables. Set HERE to this directory, RUN to
Run 39, SOLVER to its checkout and OUT to a new location. Run from
the analysis checkout. The [digests](outputs.sha256) identify the
local replay files. Use h5diff for HDF5 content comparisons.

```sh
set -e
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 JULIA_NUM_GC_THREADS=1
python3 -B scripts/cloud_prefix.py --at-least "$RUN" 105 "$HERE/../../reference"
julia --compiled-modules=existing -O2 -t1 --startup-file=no --project="$SOLVER" \
  scripts/refine_cloud_step.jl "$TABLES" "$RUN" "$OUT" 99 1 2 4 8 --shells
h5diff -q "$RUN/ck/ck_000000099.h5" "$OUT/bins-1.h5"
python3 -B scripts/refinement_heat.py "$RUN" "$OUT" > "$OUT/transport.csv"
python3 -B scripts/refinement_cost.py "$RUN" "$OUT" > "$OUT/cost.csv"
python3 -B scripts/refinement_mass.py "$RUN" "$OUT" | cmp - "$HERE/mass.csv"
for f in resolution convection momentum shells transport
do
  cmp "$HERE/$f.csv" "$OUT/$f.csv"
done
```
