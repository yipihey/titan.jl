# Rounding and rate arithmetic in the coupled H₂ and HD rows

The [neutral three-body comparison](reverse/README.md) isolates the
effect of forming the equilibrium constant on these same rows.

Run 108 step 640 was replayed from checkpoint 639. The earlier
[single-species trial](../energy/README.md) reduced neither species'
residual consistently. Here the conditional solve allows H₂ and HD
to change together. Its radiation, temperature, ion fractions,
neighbours, shielding and transport inputs stay fixed at their original
values. Each shell is probed separately. No updated state enters a run.

## What improves and what remains unresolved

At the final stage in shell 62, the original HD residual was −0.00479.
The scalar H₂ trial gave −0.01763. Rounding the high precision paired
solution to Float64 gave +0.00134. Allowing HD to respond reduced
the defect here. The H₂ chemistry contribution over the whole step
remained −0.022987755880203364 in fraction units, identical after
rounding to the scalar high precision result.

For the paired trial, evaluate the chemical terms at the **same**
rounded abundances using two arithmetic precisions. The table uses
the central trials (i = j = 0) at the final stage. Residuals are
signed conservative species rows times stage duration divided by
evaluation mass. They measure equation closure, not abundance changes.

| Shell | H₂ at 256 bits | H₂ at 53 bits | HD at 256 bits | HD at 53 bits |
|---|---:|---:|---:|---:|
| 60 | −1.76e−5 | +0.01008 | +7.50e−6 | −0.00487 |
| 61 | −2.36e−5 | −0.00493 | +9.37e−5 | +0.000466 |
| 62 | +1.03e−6 | +0.00240 | −2.97e−5 | +0.00134 |
| 63 | −1.35e−6 | −0.000218 | −1.96e−5 | −0.00123 |

For all eight entries the larger discrepancy comes from evaluating
the kinetic rates in binary64. In shell 62 the full final H₂ residual
stayed positive near 0.002399 even across the nine nearby pairs of
representable fractions. Selecting a different neighbouring value
cannot remove that defect in this sample. High precision still leaves
a nonzero residual after the fractions are rounded.

The gas check passed for all 80 trials. The largest scaled defect over
the mesh was 1.735e−7, below the unchanged 1e−6 criterion. This test
does not validate the temperature response during evolution, resolve
the [deuterium cycle](../../../../cycle.md), or establish convergence
of the other species. A production change needs a stable kinetic
evaluation compatible with the residual and its derivatives.

## Records

* [Pair solutions](pair.csv) use a 256-bit solve checked against 128
  bits for agreement after rounding, or one Float64 correction (53).
  Flux includes mixing and advection. Flux and chemical increments
  are divided by final mass, so x₁ = M₀ x₀ / M₁ + flux + chem. Masses
  are grams. Cross terms give D₁₂ D₂₁ / (D₁₁ D₂₂) for the two stage
  reaction increment Jacobians.
* [Neighbour tests](neighbours.csv) change each stored trial fraction
  by −1, 0 or +1 representable step about the rounded reference. The
  Float64 correction is tested only at its own value. Theta is 0.5
  for the first stage and 1 for the final stage. Endpoint tests carry
  the rounded, unperturbed intermediate trial in the history.
* Rounded columns evaluate the reaction in high precision after
  rounding stored abundances. Point columns additionally round the
  interpolated reaction inputs. At the endpoint these two agree.
  Binary columns evaluate the kinetics at those same inputs in Float64.
  All three calculations use high precision storage and frozen transport.
  H2 and HD columns instead reassemble Titan's full held-field residual.
  They agree with binary within 1.01e−15 throughout. The regression
  allowance of eight unit-scale spacings covers the observed difference
  from storage arithmetic and reassembled transport on this sample.
  High precision retains the original input data and model constants.

## Reuse the accepted radiation fields

The [capture](substeps.csv) verifies the original endpoint by exact
state comparison before publishing [hashes](archive.toml). The local
cache includes an internal stage and the two sets of material
coefficients used during the final Newton solves. A later radiation
refresh would generally supply different coefficients. The second
process checks file hashes and reproduces both full original residual
vectors exactly before probing any shell. The internal stage is for
diagnostics only. Resume from accepted checkpoints exclusively.

Use the original Run 108 solver 682e39d6, Julia 1.12.6 and the archived
Manifest and line tables. Choose fresh output directories. The two
scripts instrument Julia methods and run in separate processes.
Regenerate the local HDF5 files with the first command and use their
own manifest, since HDF5 byte hashes may differ across captures.
Exclude step 1038 of Run 107 from throughput studies because it
yielded its CPU slot. Capture took 280 s and two independent analyses
took 32 and 33 s including startup.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
julia --project="$solver" --startup-file=no --compiled-modules=existing -t1 scripts/graded_field_archive.jl "$tables" "$run108" "$cache" 640
julia --project="$solver" --startup-file=no --compiled-modules=existing -t1 scripts/graded_pair_replay.jl "$tables" "$run108" "$cache" "$out" 62 61 60 63
python3 -B -m unittest test.test_graded_pair_replay test.test_graded_shell_energy test.test_graded_increment test.test_graded_endpoint test.test_graded_feedback
```
