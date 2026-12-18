# Can the incident microwave background explain the negative midpoint reconstruction?

At the [Run 99 mass crossing](../../../README.md), the transported
continuum and the chemistry experiment answer different questions.

* Replaying the managed step from 1327 reproduces the [step 1328 radiation
  audit](../../../edge/README.md) byte for byte. The net continuum flux is
  outward in every group. The gas temperature in shell 20 sets the
  timestep error. The IR calculation transports signed departures from
  the incident field. A floor would erase physical deficits and would
  have no effect on the angle-averaged energy at the saved endpoints.
* In the **offline experiment** starting from 1328, even large changes
  in incident intensity leave the first failed reconstruction unchanged.
  The midpoint solve converges. Extrapolating that solution to the
  intermediate time makes several densities and band energies negative.

## Boundary perturbation

[Probe results](probe.csv) · [Shell histories](interval.tar.xz) ·
[Step checks](steps_checked.csv) · [Refinement](refinement.csv) ·
[Field differences](fields.csv) · [Direct LW sensitivity](lw.csv)

Keep initial matter, radiation and fluxes fixed. Multiply only the
incident intensity in the angular closure and outer flux equation by
0, 1 or 2. The two discontinuous changes are sensitivity tests. All
three use the saved duration of 7429.4782018880705 s. The static
closure gives the following backward Euler results.

| Incident multiplier | Outer IR flux (erg cm⁻² s⁻¹) | Electrons in shell 21 (cm⁻³) | Central T (K) |
|---:|---:|---:|---:|
| 0 | +1675.05 | 4.044470796035 × 10¹⁰ | 72,300.085 |
| 1 | +3.358 × 10⁻⁷ | 4.044470796035 × 10¹⁰ | 72,300.085 |
| 2 | −1000.52 | 4.044470796035 × 10¹⁰ | 72,300.085 |

The shell starts with 2.96231 × 10¹¹ electrons per cm³. In all three
trials the first midpoint has 4.04475 × 10¹⁰. The reconstructed value
is twice the midpoint minus the initial density, or −2.15335 × 10¹¹.
The same failure persists at 1 s. At 10⁻¹⁰ and 10⁻¹⁴ s both stages
complete. These two short probes test the implementation. They cannot
set an appropriate timestep for a continuous history because the
initial state changes chemical and angular models abruptly.

## Matched elapsed time

Each series starts afresh from the same 101 shells. Try an implicit
midpoint and BDF stage in conserved variables. If a reconstructed
density or group energy is nonpositive, discard the trial and solve
backward Euler from the unchanged initial state of that substep.
Compare with backward Euler alone on the same partition. Each
subdivision starts from the last accepted endpoint. No population
or band is clipped.

All 15 midpoint trials fail reconstruction. In the first substep the
first violation is electron density. In later substeps it is He⁺ in
the same shell. For the undivided interval six species entries and
four band entries fail. Both paths give identical endpoint profiles
for each subdivision. This demonstrates rollback, and gives **no**
second-order convergence result on this interval. The attempted
path took 217 Newton iterations against 119 for direct backward Euler.
Eight subdivisions took 11.07 and 5.99 seconds respectively in the
warm Julia process, including CSV output. The corresponding cumulative
allocations were 3.39 and 1.89 GiB. These are not peak memory figures.

The largest independently summed shell energy defect is 2.57 × 10⁻¹³
or less in units of the initial n_H kT of that substep. The check
sums changes in gas and all six radiation energies including the IR
remainder, plus shared face power differences integrated over the
substep and divided by volume. The accepted path uses only the
backward Euler flux. H, D, He and charge discrepancies stay below
3.1 × 10⁻¹⁵ relative. The tests use twice the stage tolerance for
energy and the existing 64 machine epsilon input limit for inventories.
The three-shell solver test separately checks both stages and their
face-power weights on an admissible example.

| Backward Euler subdivisions | Largest relative T difference | Pressure | Electron density | IR energy | LW energy |
|---:|---:|---:|---:|---:|---:|
| 1 | 4.86 × 10⁻⁶ | 4.40 × 10⁻⁶ | 10.1% | 5.31% | 18.2% |
| 2 | 2.43 × 10⁻⁶ | 2.20 × 10⁻⁶ | 4.79% | 3.10% | 8.87% |
| 4 | 8.86 × 10⁻⁷ | 8.02 × 10⁻⁷ | 1.66% | 1.32% | 3.13% |

The reference is eight subdivisions, with no claim of convergence.
The scaled field differences divide by the reference hydrogen nuclei
density for populations and by n_H kT for radiation. Shell 26 gives
the largest relative LW and electron differences. For one versus
eight subdivisions, even the largest electron difference per H nucleus
is below 1.49 × 10⁻¹². The central H₂⁺ content is 11.91% of H nuclei.
Replacing only the pressure gradient on the original 18 core faces
again gives a net moment of −0.001129 relative to the magnitude of
gravity, consistent with the [local test](../README.md).

For the direct forward H₂ destruction term, hold the eight-part
endpoint gas and full inclusive exterior column fixed. Multiply the
absolute LW energy difference by the existing rate coefficient and
the whole interval. For one versus eight parts the largest change in
this dimensionless exposure is 3.30 × 10⁻¹⁹ with the implemented
shielding and 0.00362 without it. The two maxima occur in different
shells. The shielded differences are nonmonotonic across subdivisions.
This calculation omits the reverse term, evolution of the column and
feedback from other shells. It cannot establish a global error bound
or justify discarding a group. No tolerance was changed in the cloud.

## Scope

Use the lower bound-state sum and reaction parameters of the local
test. Start untracked H⁻ and H₂⁺ at zero in storage, using a positive
kinetic prediction only for the initial solver guess. Recompute the
gas energy with the neutral reference. Hold density and geometry
fixed, preserving the original face fluxes as initial values without
a moving-frame transformation. Evolve the six group energies with
stationary angular factors and time storage in the thick flux equations.
Use the IR low word. Other energies use single Float64 values. T and
pressure are only computed at rate points. The internal rows in the
archive have NaN for these two unevaluated quantities.

This experiment excludes motion, transient IR ray histories, H₂ line
exchange, nuclear evolution and Compton terms. The static outer flux
even at unit multiplier differs from the managed transient result.
The H₂⁺ association fit and missing radiative terms have the same
limitations as the local analysis. Neither this perturbation nor a
successful implicit solve establishes the actual trajectory.

## Reproduction

Use Python 3.12 with the HDF5 tools from the verification checkout.
The [boundary replay](../../../edge/README.md) uses the production
solver. The following checks use only archived results.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
g=docs/verification/infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/through1308/mass
f="$g/ions/finite/transport"
w=$(mktemp -d)
for d in "$g" "$f"; do (cd "$d" && shasum -a 256 -c inputs.sha256); done
tar -xJf "$g/states.tar.xz" -C "$w"
tar -xJf "$f/interval.tar.xz" -C "$w"
cp "$f/probe.csv" "$w/window/"
mkdir "$w/checks"
python3 -B test/check_precision_stages.py "$w/window" "$w/mass" "$g/ions" "$w/checks"
for x in "$w/checks/"*.csv; do cmp "$x" "$f/${x##*/}"; done
```

For regeneration in the same shell set N to the experimental solver
at `0db9254212b418d7c7093a24365c0016fb078801` with Julia 1.12.6.
Set LIT and data as in the [ion analysis](../../README.md#reproduction).

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 OMP_NUM_THREADS=1
python3 -B test/ion_levels.py "$data" "$w/levels.csv"
jl=(julia --project="$N" --startup-file=no --compiled-modules=existing -t1)
"${jl[@]}" "$N/test/test_ion_stages.jl"
"${jl[@]}" "$N/test/test_ion_transport.jl"
"${jl[@]}" test/precision_stage_window.jl "$LIT" "$w/mass" "$w/levels.csv" "$w/new"
for x in "$w/window/"*.csv; do cmp "$x" "$w/new/${x##*/}"; done
```
