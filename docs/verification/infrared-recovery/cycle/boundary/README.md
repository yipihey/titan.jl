# Where does the infrared flux difference develop?

[Stage data](stages.tar.xz) · [Fluxes](profiles.csv) · [Peak differences](differences.csv) ·
[Swapped inputs](split.csv) · [Independent short flight](check.csv)

The [two replays](../README.md) begin at Run 96 step 1042. They use
the same solver revision, physical fields and proposed timestep. At
291.978577 s their saved group 1 fluxes differ by 3.03% of the constant
replay peak. Both use the same angular grid. One stores a constant
intensity per half chord for the next sweep. The other uses the same
means to reconstruct a profile.

**Reconstruction brings the emerging flux closer to independent
time-dependent transport at this epoch.** The source and boundary
values supplied by the two replays account for only a small part of
their difference near the flux peak. This result supports continuing
the [Run 98 test from the original cloud](../../cloud/README.md).
It leaves the convergence of the coupled calculation open.

## A controlled comparison

Take the outgoing beams from face 32, the first partially matched
face. Follow each characteristic backwards from faces 33–41 at a
solver endpoint. Integrate across every shell and time boundary
without storing new ray averages. Account for turning rays, changes
of opacity and emission, the CMB, and the outgoing gain at each
crossed interface. Impose the incident beams from each solver run
separately. Repeat from face 35, the first face where the transport
constraint has unit weight. From there outwards all gains equal one.

The table gives the maximum absolute difference between the endpoint
sweep and the independent flux, divided by the largest absolute
endpoint sweep flux in that row's face range. Each **column** specifies
the subsegment intensity at step 1042 for both replays. Both profiles
integrate to the saved means. No checkpoint distinguishes them.

| Elapsed (s) | Replay | Faces | Flat initial profile | Reconstructed initial profile |
|---:|---|---|---:|---:|
| 291.979 | Constant | 33–41 | 4.915% | 3.352% |
| 291.979 | Reconstructed | 33–41 | 2.598% | 1.060% |
| 291.979 | Constant | 36–41 | 3.815% | 1.794% |
| 291.979 | Reconstructed | 36–41 | 3.228% | 1.246% |
| 583.969 | Reconstructed | 33–41 | 0.551% | 0.679% |
| 583.969 | Reconstructed | 36–41 | 1.186% | 0.814% |

At the first target the largest discrepancy in rows one and two
occurs at face 36 for either initial profile. At the second target
only the reconstructed trajectory is available on this solver version.
The comparison at an early individual step can favor constant history.
The results depend on when and where the outgoing signal is sampled.

## Exchange the two radiation inputs

At the first target, use the same initial profile and change just
the beams entering at face 32, then just the exterior coefficients
including the interface gains. Repeat in the opposite order, averaging
each contribution over the two orders. The four reference fluxes
in split.csv are identified by medium first and beams second, with
a for the constant replay and b for reconstruction. The interaction
column gives the change in the beam contribution between media.
The remainder is the solver difference less the reference difference.
It includes transport discretization, matching and sampling effects.

| Face | Solver difference | Boundary contribution | Exterior contribution | Remainder |
|---:|---:|---:|---:|---:|
| 34 | 18.696 | 2.170 | 0.217 | 16.310 |
| 35 | 18.661 | 1.082 | 0.071 | 17.507 |
| 36 | 14.875 | 0.572 | 0.265 | 14.038 |
| 37 | 9.499 | 0.000 | −0.010 | 9.509 |

Units are 10⁶ erg cm⁻² s⁻¹, positive outward, reconstructed minus
constant. The table uses reconstructed initial profiles. Flat profiles
give the same conclusions. At face 34 the remainder accounts for 87%
of the difference. Including an approximate projection source below
reduces that fraction to 82%. Moving the imposed boundary out to face
35 makes its contribution to the face 36 difference **13.397** in
these units. Much of the difference has already developed by face 35.

A radial ray from face 32 needs at least 329.893 s to reach face 37.
At the 291.979 s target changing the incident beams cannot affect
face 37 in the prescribed transfer problem. All swaps outside the
radial light cone pass a roundoff check. The two coupled replays use
different representations of transport throughout the grid from
their first step. A difference outside
this cone alone does not demonstrate superluminal propagation.

## What was measured

The extractor loads both TR-BDF2 stages from all 22 accepted steps.
It reproduces all 44 angular histories exactly. It recovers the raw
outgoing intensities and propagates the archived states' recomputed
gains from the center outward. The recovered power agrees with the
stage sweep to 8.88 × 10⁻¹⁶ of the outgoing hemispheric power or
better. Face 1 is at the center. The stage file labels the accepting
step at both stages. Row k contains the shell extinction in cm⁻¹,
emission in excess of the CMB in erg cm⁻⁴, the gain at its inner
face and the lab-frame ray flux at its outer face, before matching
at that outer face. Beams are total intensities in 4πI/c units
(erg cm⁻³). The comoving moment flux in a checkpoint can differ from
this ray flux, particularly at a partially matched interface.

The independent calculation uses the solver's impact annuli and
recomputes mean lengths from cylinder intersections. It integrates
dI/ds = q + χB − χI for total intensities, with B the isotropic bath.
The initial reconstructed profile uses the step 1042 medium. An
18.423 s comparison against whole-sphere integration with 80-digit
decimal arithmetic in excess intensities agrees within 2 × 10⁻¹⁶
of peak flux. The short flight stays in one spatial segment per ray.
Unit tests cover longer flights, turning, absorption, beam changes,
gain timing and mismatched time partitions.

Three choices in profiles.csv test how stage values between samples
affect the comparison.

- **stages** holds the trapezoidal stage for (1 − C₂)Δt, then the
  endpoint for C₂Δt, where C₂ = (1 − γ)/(2 − γ) and γ = 2 − √2.
  These weights reproduce the step integral for a prescribed source
  in TR-BDF2. The actual coupled field can vary within either interval.
- **endpoint** holds only the final values over each step. At the
  first target the largest change in reference flux for the face 32
  input is below 0.022% of each replay peak over faces 33–41.
- **projected** includes a sensitivity estimate for the small local
  adjustment to restore the moment energy after matching. If the
  relative adjustment is r and the stage path length is h = cθΔt_stage,
  the additional angular source in the discrete mean equation is
  (χ + 1/h) r I/(1 + r) using the adjusted intensity I. Apply it
  continuously over that interval as a change of extinction. This
  assumes the adjustment follows the intensity everywhere on a chord.
  At the first target it changes the reference by up to 0.205% of
  peak for face 32 and less than 2 × 10⁻¹⁶ of peak for face 35.

These are sensitivity tests. The characteristic integration shares
prescribed inputs and angular resolution with the solver. It gives
no absolute error bound on the gas, the emerging spectrum or the
coupled flux under spatial refinement.

Run 97 temporarily yielded one CPU to this analysis. Omit steps
634, 637–639, 641, 643 and 644 from wall-time comparisons. The stage
comparisons use the archived Run 96 replays only.

## Reproduce

Use Bash, Python 3.11 or newer, XZ and the HDF5 command line tools.
The parent archive supplies the exact initial and stage checkpoints.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/infrared-recovery/cycle/boundary
w=$(mktemp -d)
(cd "$p/.." && shasum -a 256 -c inputs.sha256)
(cd "$p" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/../cases.tar.xz" -C "$w"
tar -xJf "$p/stages.tar.xz" -C "$w"
python3 -B test/check_ir_cycle_boundary.py "$w" "$w/stages" "$w/result"
for f in check profiles differences split; do
    cmp "$p/$f.csv" "$w/result/$f.csv"
done
python3 -B -m unittest test_ir_cycle_boundary test_ir_retarded test_ir_schedule test_ir_cycle
```

To regenerate the prescribed medium and incoming beams, use the
[Julia project and tables](../README.md#reproduce-the-comparison)
at solver revision `c65077b53d199de2a43b4af495bbd7a31755e6ea`.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
julia --project="$J" --startup-file=no --compiled-modules=existing -t1 -O1 \
    test/ir_cycle_boundary.jl "$LIT" "$w" "$w/fresh"
diff -r "$w/stages" "$w/fresh"
```
