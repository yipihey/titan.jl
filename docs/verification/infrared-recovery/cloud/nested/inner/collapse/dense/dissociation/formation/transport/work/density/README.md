# Does the choice of radial coordinate for density transport matter?

**Yes.** Reconstructing in inverse area reduced the magnitude of
the gravity correction from 14.5% to 4.0% of compression work in one
coupled step. The shift persisted when the timestep was halved. The
global energy imbalance grew and the largest local radiation residual
exceeded the stored radiation energy on the full step. Keep the
alternative experimental pending longer convergence tests.

The [gravity work comparison](../README.md) found that reconstructing
the same refined states on a coarser mesh made the thermal correction
roughly four times larger. Here we change **only** the density used in
the interior mass flux. We keep the gravity and pressure forces, the
discrete binding energy and its compatible thermal correction. This is
an offline experiment. The solver used for the continuous runs is unchanged.

## The test

In spherical symmetry the flux is 4πr²uρ. A steady flow at constant
radial speed has ρ proportional to r⁻². Define x = −1/r², increasing
outwards. The volume mean of x in a shell [a,b] follows by integrating
4πr²x over the shell and dividing by its volume.

    X = −3/(a² + ab + b²)

A line ρ = ρ_mean + s(x − X) therefore integrates to the saved mass.
Take the harmonic mean of the two neighbouring secants in X when
their signs agree. Use zero slope at extrema, on flat intervals and
in both boundary cells. Bound the slope by the two secants from the
donor mean to its adjoining face with the neighbouring mean density
at that face. This prevents a new extremum at either edge of a shell
with unequal spacings. The origin is never evaluated in x. In a cell
next to the origin the finite mean X of the central sphere remains
available for the slope. At zero velocity the mass flux is zero
regardless of which donor is selected.

Matching the gravitational force itself to the upwind density would
give different one-sided force limits at zero speed. Keeping the
force fixed avoids that discontinuity. The derivative of the flux
can still change at reversal. The inverse-area choice is exact for
a constant plus r⁻² in interior cells. Other density laws, velocity
gradients, central regularity and shock structure require separate tests.

## Frozen profiles and fluxes

[Work and flux comparison](work.csv) · [Analytic profiles](analytic.csv.xz)

The analytic test uses exact shell means of r⁻ᵖ, with unit density at
the shared face. The adjacent radius ratio is 1.294824, rounded from
the original logarithmic mesh. Subdivision takes its square root on
each doubling. At the original spacing the inward face density errors
for p = 1.5, 2 and 3 are −4.28%, −6.27% and −10.85% with the original
reconstruction, and +0.36%, zero to roundoff and −1.47% with inverse
area. Both velocity signs and all tested exponents are in the table.

For each of the 137 saved snapshots we evaluate four reconstructions
with the same velocities. The original `face_density` uses radial
midpoints. The `centroid` line uses the volume mean radius and the
same harmonic slope rule with face bounds. The `parabola` integrates
exactly over three consecutive shells. When limited it blends toward
the bounded centroid line, preserving the donor mean and requiring
both endpoint derivatives to have the sign of the secants.

Use the same two density intervals, spherical volumes and time
integration as the parent study. For Run 101, merge pairs of shells
by adding gas masses and retaining velocities at their shared faces.
Integrate the sum of absolute differences in mass flow at those
34 faces over time. Divide by the integral of the summed absolute
original fine fluxes. The denominator in grams counts material at
each face it crosses. The comparison to the native fine method is
`vs_original`. The comparison using each method on both meshes is
`vs_self`. These are consistency tests on a single trajectory.
They cannot identify the exact continuum flux.

| Later interval | Against original fine flux | Against own fine flux | Fine gravity work | Gross fine work |
|---|---:|---:|---:|---:|
| Original | 6.76% | 6.76% | −2.271 | 2.513 |
| Centroid | 5.28% | 5.80% | −1.804 | 2.149 |
| Parabola | 6.40% | 3.67% | +0.459 | 0.460 |
| Inverse area | 1.62% | 1.29% | −0.555 | 1.140 |

Work is the thermal gravity correction in 10⁴¹ erg. Gross work sums
absolute shell contributions before time integration. The parabola
has the smallest gross correction here but reverses the sign of the
total. We selected inverse area for the coupled trial because it has
the smallest flux discrepancies in both intervals and preserves a
simple steady radial flow.

## Coupled step and temporal refinement

[Stage sums](summary.csv) · [Profile differences](differences.csv) ·
[Radiation sensitivity](sensitivity.csv) · [Detailed records](ledger.tar.xz) ·
[Inputs](inputs.tar.xz) · [Gravity tests](hydro.log)

All four solves start at Run 100 step 623 and end after
2,194.7275740988916 s, with both clock components matching step 624.
The control must reproduce the entire saved state exactly. No attempt
was rejected. The extra step in each split calculation is local to its
trial. Its step 625 has the physical age of managed step 624.

| Method | Steps | Newton | GMRES | Gravity / compression | Energy imbalance | Peak radiation ratio |
|---|---:|---:|---:|---:|---:|---:|
| Original (`control`) | 1 | 12 | 51 | −14.49% | 2.97 × 10⁻⁶ | 0.521 |
| Inverse area (`area`) | 1 | 13 | 62 | −3.98% | 8.29 × 10⁻⁶ | 1.157 |
| Original (`reference`) | 2 | 20 | 70 | −14.49% | 2.83 × 10⁻⁶ | 0.871 |
| Inverse area (`half`) | 2 | 20 | 74 | −3.98% | 4.21 × 10⁻⁶ | 0.534 |

The ratio uses the first 34 shells. Evaluate the spatial gravity
correction and gas compression at the two TR-BDF2 stages with their
actual weights. The global imbalance sums absolute step imbalances
and divides by the sum of absolute changes in total energy, boundary
work and sources. Both the signed imbalance in erg and the normalized
value are included. These global columns repeat in both radial windows.
The stored H₂ line escape and held energy differ by at most 1.76 × 10⁻⁹
of escape over these intervals.

The largest difference between methods is +7.94 K in shell 17 for
both step sizes. The peak H₂ fraction change is −0.00329 in shell 18.
Halving the timestep within each method changes temperature by at most
0.107 K and H₂ fraction by at most 1.94 × 10⁻⁶. The change in spatial
transport therefore matters here. No fresh trajectory or comparison
to an independently evolved finer solution establishes which profile
is more accurate. In the difference table, indices are one-based,
velocity includes the zero-radius node and the peak retains its sign.

### Why the radiation ratio can exceed one

For each accepted step the diagnostic sums absolute stage residuals
weighted in erg over all groups in a shell, then divides by that
shell's final radiation energy. The table gives the largest value.
Re-evaluation without held H₂ losses reproduces the original peak
shell, group and gross energy in all six steps. Group 2 spans
0.7551–11.2 eV. Its atomic line power enters the multigroup equation.
The explicit H₂ lines have their own gas loss channel.

In the full inverse-area step, shell 15 has a gross residual of
2.703 × 10³⁵ erg versus 2.336 × 10³⁵ erg stored. The first stage of
group 2 accounts for 93.0% of that residual. Continuum exchange
of 2.579819604 × 10³⁹ erg/s and line power of 2.579819769 × 10³⁹
erg/s almost cancel. Including transport leaves −1.620 × 10³² erg/s.
Holding all other terms fixed, the shift in the stage mean group
energy density needed to eliminate this residual is −R/(c κ_E Δm).
That is 6.83 × 10⁻¹⁶ of the mean, or 5.48 spacings of its high word.
Titan also retains low words. This sensitivity does not prove the
residual comes from rounding alone. The peak uses a combined thermal
row, so internal exchange cancels in the combined equation. Inspect
the radiation equation separately even when total energy closes.

### Decision

The [tolerance comparison](tolerance/README.md) traces the larger
global imbalance to cold exterior gas rows. Tightening convergence
reverses the ordering of the two fluxes on this step. The radiation
residual in the central shells remains a separate local concern.

Keep this as a numerical trial. The original project's 28 gravitational
potential and 188 gravity work checks passed with the alternative flux.
The discrete stationary sphere remained within 7.20 × 10⁻¹⁰ cm/s of
rest. RMS speed after 100 s in the continuum polytrope was 189.98,
48.57 and 12.21 cm/s on 24, 48 and 96 shells. The spherical Noh shock
radius was 0.77% high. The median shocked density was 0.031% low and
the temperature 12.96% high. The shock temperature discrepancy,
the group 2 residuals and the increased global imbalance warrant
further checks before using the method in a continuous calculation.
The next comparisons should include a longer matched interval,
independent spatial refinement and accretion onto a pressure-supported
stellar core.

## Reproduce

Run the [moving-surface compact replay](../../README.md#reproduce-the-measurements)
first, retaining `w` and `d` in the same shell. Use Python 3.12 and XZ.
The [checksums](inputs.sha256) cover both archives and the published
result tables.

```bash
case_dir="$d/transport/work/density"
(cd "$case_dir" && shasum -a 256 -c inputs.sha256)
work=$(mktemp -d)
tar -xJf "$case_dir/ledger.tar.xz" -C "$work"
python3 -B -m unittest test_formation_density test_formation_work test_formation_transport
python3 -B test/check_formation_density.py "$w" "$work/tables"
cmp "$case_dir/work.csv" "$work/tables/work.csv"
xz -dc "$case_dir/analytic.csv.xz" | cmp - "$work/tables/analytic.csv"
python3 -B test/check_density_step.py "$work/evolved" "$work/stage" "$work/checked"
for f in summary sensitivity; do cmp "$case_dir/$f.csv" "$work/checked/$f.csv"; done
```

For a coupled rerun use Julia 1.12.6, the instantiated project H at
`d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb` and the original LIT
tables from the [cloud setup](../../../../../README.md#reproduction).
Use the verification checkout as the working directory. Both
input checkpoints are supplied. The probe checks the solver source
digest and changes one expression only in the separate Julia process.
The ordinary and automatic differentiation paths call the same density
function. Trial checkpoints have the original configuration because
the experiment is process-local. Do not resume them with the stock
solver. The hydro checks run under the same isolated substitution.

```bash
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
u=$(mktemp -d)
mkdir -p "$u/cloud101/pin"
for f in config.toml boundary.toml Manifest.toml provenance.json; do
  cp "$w/cloud101/$f" "$u/cloud101/"
done
cp "$w/flux101/through630.sha256" "$u/cloud101/pin/prefix.sha256"
tar -xJf "$case_dir/inputs.tar.xz" -C "$u"
(cd "$u/cloud101"; grep -E ' (ck/ck_00000062[34].h5|config.toml|boundary.toml|Manifest.toml|provenance.json)$' pin/prefix.sha256 | shasum -a 256 -c -)
cmp "$H/Manifest.toml" "$u/cloud101/Manifest.toml"
record="$work"
work=$(mktemp -d)
julia --project="$H" --startup-file=no --compiled-modules=existing -t1 -O1 \
    test/formation_density.jl "$LIT" "$u/cloud101" "$work/evolved" 624
julia --project="$H" --startup-file=no --compiled-modules=existing -t1 -O0 \
    test/measure_formation_density.jl "$LIT" "$u/cloud101" "$work/evolved" "$work/stage" 624
for name in area control half reference; do
  for table in sequence radiation; do
    f=evolved/$name/$table.csv
    cmp "$work/$f" "$record/$f"
  done
done
cmp "$case_dir/differences.csv" "$work/stage/differences.csv"
for f in peaks stages; do cmp "$record/stage/$f.csv" "$work/stage/$f.csv"; done
julia --project="$H" --startup-file=no --compiled-modules=existing -t1 -O1 -e '
    include("test/formation_density.jl")
    install_density()
    inverse_area_trial[] = true
    include(joinpath(pkgdir(Titan),"test","test_gravity_work.jl"))
'
```
