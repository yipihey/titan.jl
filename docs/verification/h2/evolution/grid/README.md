# Early Eulerian shell refinement

These experiments repeat the [coupled cloud check](../README.md) at
25, 50, 100 and 200 shells. They use the red gas output from nine
Myr after [the required starting time](../../../z19.md). The 12-shell case is the standard run from that
check. The inner face of the logarithmic mesh outside the origin remains
at 0.03 solar radii. Each calculation samples the original digitized
cloud independently. No checkpoint was regridded.

## Reproduce

Use revision `1ab987d` for the solver and the same environment as the
coupling check, including one thread and the same Julia flags. Run the
diagnostic scripts from the revision containing this report. The stored
12-shell reference is the first directory in the command below.

```sh
D=runs/h2-evolution
T=../popiii_lit
for n in 25 50 100; do
  bin/titan run eulerian --nz "$n" --compatible-gravity-work --h2-tables "$T" --every 1 --snap 1 --steps 12 --until 16250000 --out "$D/grid-lines-$n"
done
# Use revision 2aa2b42 with Julia -O2 for the 200-shell run.
bin/titan run eulerian --nz 200 --compatible-gravity-work --h2-tables "$T" --every 1 --snap 1 --steps 12 --until 16250000 --out "$D/grid-lines-200"
# Run the audits from the checkout containing this report.
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. scripts/h2_interval.jl "$D/interval" "$D/strict" "$D/full" "$D/grid-lines-25" "$D/grid-lines-50" "$D/grid-lines-100" "$D/grid-lines-200"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. scripts/h2_timing.jl "$T" "$D/cost" "$D/full" "$D/grid-lines-25" "$D/grid-lines-50" "$D/grid-lines-100"
julia --startup-file=no --compiled-modules=existing -O0 -t1 --project=. test/test_h2_stages.jl "$T"
```

## Definitions

* The energy audit uses a second expression for the endpoint energy,
  grouping each shell with half the mass on each adjacent node. Reuse
  the solver EOS, halo potential and cell volumes. Form extensive
  products and differences with Julia BigFloat arithmetic at default
  precision. Compare each component with the ordinary ledger. This
  separates error in the final reduction from error already present
  in the state, source terms and boundary work. It cannot certify
  time integration to arbitrary precision.
* In intervals.csv, dU, dK, dW, dgas and drad denote the changes in
  gravitational, kinetic, turbulent, gas and radiation energy in erg.
  Column reduced_erg uses the independent endpoint calculation with the
  recorded boundary work and sources. Relative imbalance is signed and
  divided by the interval's escaping line energy. Initial and final
  luminosities are in erg/s and central density is in g/cm³.
* Profiles are piecewise constant on their own shell volumes. Split
  at every interface of both meshes and integrate absolute differences
  over the intersections. Normalize by the absolute integral on the
  finer mesh. Use volume weights for density and volumetric H₂ gas
  loss, and mass weights from the finer mesh for temperature. The line
  profile is read from the stored Float32 frame. Density and temperature
  use the Float64 checkpoints. This measures sensitivity to shell
  discretization, including the initial sampling. It is not a formal
  order of accuracy or a convergence test for the dense phase.

## Transfer timing method

Run `scripts/h2_timing.jl` as above to exercise the transfer operator
on the exact step-zero states. The script warms up on the smallest
mesh and times one cold-population solve per mesh. It checks the
populations, escaping power and closure against the saved run and
records SHA-256 digests of eight Float64 arrays. In addition to
populations these include the effective escape factors and incident
intensities, net emission, continuum return, luminosity, gas loss and
volume. The workspace byte count includes the tables and reusable
line scratch. It excludes compiler overhead and transient ray data.

The timing comparison uses the same script with two source trees
differing only in `src/kinetics/H2Formal.jl`. After the profile has
already been evaluated, a bin with exactly zero local line profile
needs only the continuum coefficients. Those are shared by all lines
in this shell at this projected path length. The shortcut keeps
attenuation of line radiation from other shells and its contribution
to the continuum power. No new opacity threshold or change of the
Gaussian integration domain is involved.

For the optimized comparison use `-O2` and append `--cross-compiler`
after the run directories because the checkpoint producer used
`-O0`. This diagnostic mode records both scalar closure values. It
still requires identical level populations and boundary power. Compare
the entire digests.csv files byte for byte between implementations at
each optimization level. A mismatch within a pair fails the comparison.

## Results on 12 December 2026

All five resolutions reached 1.625e7 s in four accepted TR-BDF2 steps.
No step was rejected. The [intervals](intervals.csv) include the
separate tight-tolerance 12-shell control. The [increments](increments.csv)
give the signed energy audit per step. The [profile comparison](profiles.csv)
includes the maximum difference of enclosed mass and of cumulative
line power on the union of shell boundaries and the radius of each
maximum in cm. Both maxima are normalized by the full absolute integral
on the finer grid.

| Meshes | Final temperature L1 | Density L1 | Gas loss L1 | Maximum cumulative line difference |
|---|---:|---:|---:|---:|
| 12 and 25 | 43.42% | 71.68% | 98.30% | 40.35% |
| 25 and 50 | 9.19% | 46.80% | 60.44% | 21.74% |
| 50 and 100 | 5.65% | 28.80% | 36.48% | 7.45% |
| 100 and 200 | 2.68% | 13.93% | 18.67% | 1.91% |

The 50 and 100 shell cases differ by just 0.79% in escaping line
energy across the full interval. Their largest cumulative line
difference occurs at 5.448e19 cm, already visible at step zero.
The unresolved radial distribution matters for thermal evolution.
This test provides no basis to certify 100 shells for the flagship.

The initial 100-shell solve took 6.29 s with compiler optimization
enabled and 3.59 s with the continuum shortcut. See the [original](cloud-cross.csv)
and [revised](wing-cross.csv) measurements. The analogous development
timings were [15.07 s](cloud-bits.csv) and [11.36 s](wing-bits.csv).
These are single samples, not throughput guarantees. Measured transfer
workspace including tables was 1,612,904 bytes for 100 shells. The
baseline development steps after compilation took 69.9–74.3 s each,
excluding the additional endpoint replay for a frame. Transport remains
expensive even at this resolution.

The first optimized timing check failed in both implementations because
the saved scalar closure for 50 shells changed from 6.715386254603914e−15
to 6.715386254603913e−15. This is one representable increment in the
scalar. The [development](arrays-O0.csv) and [optimized](arrays-O2.csv)
array digests match across optimization levels, isolating the difference
to the final reduction. Within each optimization level every scalar and
digest matched between implementations. Gas response CSVs on the three
historical profiles with continuum were also identical to the
[earlier measurements](../../material/SHA256SUMS). The isolated test
copy initially lacked its configs directory. Restoring that input let
the check run without changing the fixtures or the source model.

The paired timing probes used `5794c9f` and the single H2Formal.jl change
in `8f33a40`, with the digest script from the latter revision in both.
The final H₂ suite passed 221 checks including propagation through a
continuum-only bin at seven local Doppler widths. Smoke passed 111.
The optional backward Euler and retry checks passed 18 before the
shortcut, including rollback after a deliberately failed solve.

## Extension to 200 shells

At 200 shells the integrated escaping energy is 3.38911e40 erg.
Relative to this result the 100-shell estimate is low by 0.512%.
The maximum cumulative difference in line power occurs at 4.829e19 cm.
The profile difference in gas cooling is already 18.674% at step zero
and remains 18.674% after four steps. This points to initial spatial
sampling and the transfer discretization as important factors. This
comparison also spans different compiler settings and the continuum
shortcut validated above. It cannot isolate the order of spatial accuracy.

The [200-shell trial](SHA256SUMS-200) used one thread and the optimized
transfer code, before reuse of identical fields. After compilation,
steps took 64.0–65.7 s excluding frame creation. The last step allocated
295 MB in total and peak process RSS including compilation was 6.56 GB.
The independent reduced imbalance was −5.71e−4 of escaping line energy.
The audit now refuses to compare meshes with different enclosed masses
at the initial outer face even if the code settings match. The first
and second ABN02 epochs have that same configuration but differ in
mass, thermal and velocity profiles.
