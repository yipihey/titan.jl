# The molecular core in Run 57

The [central abundance](central.csv) crosses 50% of H nuclei bound
in H₂ between steps 162 and 163. The corresponding clock bracket
is 4,354,273.4 to 4,354,303.1 yr. This describes a change of chemical
composition. It gives no evidence for a hydrostatic stellar surface.

| Step | Central H₂ fraction | T (K) | Shells | Radius (cm) | Enclosed gas (M☉) |
|---|---:|---:|---:|---:|---:|
| 162 | 0.49360 | 925 | 0 | 0 | 0 |
| 163 | 0.53984 | 948 | 49 | 5.078e14 | 0.03710 |
| 164 | 0.59107 | 974 | 51 | 8.513e14 | 0.18938 |

The [history](molecular.csv) starts at the first accepted step.
Count consecutive shells from the centre with 2 n(H₂)/n(H nuclei)
at least 0.5. Use the outer face of the last qualifying shell.
Mass includes all gas species. The radius is zero when the centre
is below half. Two additional shells increase the reported gas mass
fivefold. This threshold moves through the gas. Differencing the
masses would give a poor estimate of material accretion.

At both nonzero samples the sum of density times spherical volume
agrees with the face mass to the displayed precision. The origin
radius is exactly zero. The inner face mass in the original run
has a maximum absolute departure from zero of 7.13e−8 g at step
145. Keep this value in the audit even when no shell qualifies.
The earlier [wall velocity experiment](../boundary/README.md) did
not constrain the mass coordinate.

## How sampling affects H₂ line transfer

The [depth check](check.csv) recomputes the optical depth through
a diameter at systemic velocity from the checkpoint populations,
the original transition probabilities and the velocities. No
continuum term enters this optical depth. Steps 0–154 have no
line with τ ≥ 1. Step 155 has two. Through step 164, maximum
absolute differences relative to the strongest absolute value
in each spectrum remain below 1.2e−15 for both optical depth
and spontaneous power.

For [three fixed gas profiles](refinement.csv) the production
quadrature recovers the archived level populations exactly.
Compare 400 rays and 243 bins with 100 rays and 63 bins. The
last column sums absolute changes in the [shell powers](profile.csv)
and divides by the sum of absolute original shell powers.

| Step | Largest τ | Lines with τ ≥ 1 | Change in escaping power | Shell change |
|---|---:|---:|---:|---:|
| 156 | 1.784 | 3 | −0.0313% | 0.0313% |
| 163 | 10.897 | 19 | −0.1636% | 0.1680% |
| 164 | 13.544 | 22 | −0.1869% | 0.1924% |

These are sensitivity measurements at fixed temperature, composition
and velocity. They do not bound cumulative errors or errors from
the shell spacing. The [stage energies](lines.csv) and the
[instantaneous binding comparison](binding.csv) use different
time weights. In 900a318f the line field excludes analytic H₂
emission from the IR source. HD remains in that source. The gas
receives the line loss after the continuum credit.

## Phone explorer

Append `?run=run57&view=molecular` to the viewer URL. The history
offers gas mass, radius and shell count. All 164 accepted profiles
select the same shell as the checkpoint doubles. The mobile test
compares all three exported quantities after accounting for the
Float32 logarithms of the coordinates. Cases include exactly half,
an isolated outer layer, incomplete profiles and unphysical fractions.
The [dissociation test](../../../../test/explorer_destruction.cjs)
checks the same geometry against a different chemical definition.
The mobile cooling test caught a truncated horizontal click coordinate
on a 165-frame history. It now tests mouse and touch selection at
a fractional pixel where truncation changes the nearest step.

## Reproduce

Use the [solver and environment of Run 57](../README.md) with a
new OUT and the same input table directory. Run from the verification
checkout. URL is the viewer base with no query string.

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
d=docs/verification/z19-density
f="$d/molecular"
mkdir "$OUT"
p="$OUT/through164"
python3 -B scripts/cloud_prefix.py "$RUN" 164 "$p" --extend
cat "$d"/{startup,continuation,crossing,origin,fallback,thermo,molecular}/prefix.sha256 | cmp - "$p/prefix.sha256"
python3 -B scripts/cloud_molecular_core.py "$RUN" 1 164 | cmp - "$f/molecular.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 161 164 | cmp - "$f/central.csv"
python3 -B scripts/cloud_chemistry.py "$RUN" 161 164 --zone binding | cmp - "$f/binding.csv"
python3 -B scripts/cloud_line_budget.py "$p" > "$p/lines.csv"
for k in solver conservation diagnostics radiation_budget h2_stages lines
do
  awk -F, 'NR==1 || $1+0>160' "$p/$k.csv" | cmp - "$f/$k.csv"
done
j=(julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$SOLVER")
"${j[@]}" scripts/line_depths.jl "$TABLES" "$OUT/depth" "$RUN" 0 164
python3 -B scripts/check_line_depths.py "$TABLES" "$RUN" "$p" "$OUT/depth" | cmp - "$f/check.csv"
"${j[@]}" scripts/line_refinement.jl "$TABLES" "$RUN" "$p/prefix.sha256" "$OUT/lines" 156 163 164
for k in refinement profile
do
  cmp "$OUT/lines/$k.csv" "$f/$k.csv"
done
python3 -B scripts/cloud_prefix.py "$RUN" 164 "$p"
python3 -B test/test_explorer_server.py
node test/explorer_molecular.cjs "${URL}?run=run57" "$f/molecular.csv"
```
