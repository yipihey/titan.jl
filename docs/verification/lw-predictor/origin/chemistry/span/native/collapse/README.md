# The onset of three-body formation in the z = 19 cloud

Runs 73 and 74 continue [Run 72](../README.md) on its 71-shell
Eulerian mesh. Each join preserves the parent checkpoint including both
parts of the clock, the angular history and the timestep controller.
The fixed halo and inflow, pressure fit, compatible gravity work, transient
IR, coupled H₂ lines, CIA, deuterium, convection and turbulent transport
settings are unchanged. These are still cloud calculations. No star or
stellar endpoint has been identified.

[Original history](history108.csv) · [Tighter history](history146.csv) ·
[Central chemistry](chemistry.csv) · [Binding and line loss](binding.csv) ·
[LW work](steps.csv) · [Checkpoint archive](collapse.tar.xz)

The [later collapse audit](thermal/README.md) follows central H₂ formation
past 99% and compares provisional LW solves with H₂ line acceleration.

## Evidence and limits

The [history audit](../../../../../../../../scripts/native_collapse.py) uses
the accepted solver and stage ledgers, HDF5 state, binary explorer frames,
and independent integration of the halo and gas mass in each shell. It
checks the parent checkpoint against the pinned file and compares all
HDF5 datasets and attributes across each join. Every interior gravity
sample agreed at the precision of its Float32 export. The gas mass
residual relative to initial mass plus prescribed inflow was below
2.36 × 10⁻¹⁵. All 254 profiles have their density maximum in zone one.

- At step 108 the original run reached 4,350,822 Julian years, rounded.
  Central density was 3.2044 × 10⁻¹⁴ g cm⁻³ and temperature 782.8 K.
  The hydrogen nuclei density was 1.436 × 10¹⁰ cm⁻³. This uses the
  checkpoint composition. The explorer's ρ/m_H is a different quantity.
  The fraction of H nuclei bound in H₂ reached 0.21367.
- Neutral three-body reactions supplied 0.103619 of the net 0.103671
  H₂ molecules cm⁻³ s⁻¹ at the center. The neutral rate was within
  2 × 10⁻⁸ relative of the independent forward expression in
  [cloud_chemistry.py](../../../../../../../../scripts/cloud_chemistry.py)
  at this step. The alternative ABN rate formula in that table gives
  0.00803 at the same state. The run uses Titan's existing rates.
  This substantial model dependence is separate from discretization error.
- The implied binding release at the center was 23.20 erg g⁻¹ s⁻¹,
  90.3% of the 25.70 erg g⁻¹ s⁻¹ H₂ line loss. This is a scale
  comparison. The equation of state already accounts for binding.
  The verifier recovers the accepted held and escaped energies separately
  from the TR-BDF2 stage weights. Escaping line energy integrated from
  time zero was 3.7295 × 10⁴⁷ erg. Signed total energy imbalance summed
  to −3.62 × 10⁴⁰ erg. The solver's relative error uses a much larger
  energy scale including the radiation bath.
- The center radius stayed exactly zero. The largest residual wall
  velocity was 9.17 × 10⁻²⁷ cm s⁻¹, with zero area for transport.
  The first face outside the origin is at 53.86 solar radii.
  The core momentum diagnostic weights each acceleration by radius and
  dual gas mass inside the fixed pressure-fit radius of 3.318 × 10¹⁸ cm.
  Its pressure moment reached 79.2% of inward gravity at step 108.
  This is an instantaneous Eulerian diagnostic. The gas inside grew from
  126.8 to 793.2 solar masses. The convective velocity stayed zero with
  convection enabled. The adequacy of that closure remains open.

## Time resolution

The second run starts independently at time zero. Its only configuration
change is a reduction of the embedded error tolerance from 0.005 to
0.00125. It also skips the original 100,000-year output stop. Both
lineages hit the one and three million year checkpoints exactly.

| At 3 Myr | Original | Tighter |
| --- | ---: | ---: |
| Steps | 65 | 89 |
| Central temperature (K) | 124.231 | 125.479 |
| Central density (g cm⁻³) | 9.66353 × 10⁻²⁰ | 9.57962 × 10⁻²⁰ |
| H nuclei in H₂ | 0.00141177 | 0.00141149 |
| D nuclei in HD | 0.0293804 | 0.0287696 |
| Escaped H₂ energy (erg) | 1.746826 × 10⁴⁷ | 1.746815 × 10⁴⁷ |

**The heating phase is sensitive to timestep choice.** At the first
crossing of 5 × 10⁻¹⁶ g cm⁻³, original steps 91–92 bracket the age
between 4,339,029 and 4,340,888 years and temperatures between 437 and
459 K. Tighter steps 141–142 give 4,342,329 to 4,343,582 years and
476 to 491 K. These are sampled brackets. No interpolation or swapping
of states enters either calculation. The last saved tighter step, 146,
is earlier than original step 108. The histories need additional temporal
and spatial convergence checks before interpreting the collapse time.

The largest duration divided by the uniform gas free-fall time at
the end-of-step peak density was 4.09 and 1.95 respectively. Pressure
and the dark halo complicate this comparison. The minimum local Jeans
length divided by shell width exceeded 16 on both runs using the
exported gas Mach number to infer sound speed. Cells with zero mean
velocity have no estimate. Neither diagnostic guarantees resolution.
Original steps took 921 s in aggregate and tighter steps 711 s to
their different stopping points. Peak process memory was about 3 GiB.
Both used one Julia thread. The reported times include varying amounts
of compilation and retry work.

## Where a weak band becomes expensive

At original step 83 the [observer](../../../../../../../../test/native_cloud_lw.jl)
reproduced the checkpoint exactly. Shell 30 density error 1.351 caused
the first rejection. LW alone exceeded the ordinary Newton update
threshold on 19 of the 48 adopted corrections including that retry.
This differs from the earlier dilute interval. The ordinary full residual
and line search remain distinct tests.

The [offline experiment](../../../../../../../../test/weak_cloud_step.jl)
retains the existing quasi-static merit test, final scaled residual cap
of one quarter of the Newton tolerance, and convection and rescue checks.
It tests an extra path after at least two iterations, when every other
update is within tolerance. It limits the weighted LW update to the
square root of the ordinary tolerance as a provisional test of quadratic
convergence. That assumption is unverified. It vetoes thermalized rows
and temperatures outside the shielding range. Over a full step it checks
the unshielded forward exposure, magnitudes of heat exchange and the
energy defect in acoustic energy units, and impulse relative to the
sound speed. Each must be below the smaller of the Newton and line
tolerances, here 10⁻⁶. These are local estimates. They cannot bound the
effect of accumulated errors transported to other shells.

| Step and duration | Ordinary Newton / GMRES | Trial Newton / GMRES | Maximum absolute H₂ fraction difference | LW energy difference / original peak |
| --- | ---: | ---: | ---: | ---: |
| 83, original proposals | 48 / 634 | 32 / 240 | clocks differ | clocks differ |
| 83, same accepted duration | 29 / 401 | 17 / 146 | 4.65 × 10⁻¹⁶ | 0.866 |
| 97, same accepted duration | 32 / 555 | 15 / 167 | 3.06 × 10⁻¹⁶ | 1.147 |

The first pair retried once in both cases. The final times differ by
0.8275 s. Using the accepted duration directly with the ordinary solver
preserved the step 83 physical state exactly. At that duration the
guarded solve took 10.96 s versus 17.05 s, single samples with identical
counts of H₂ transfers. The first weak candidate was vetoed by exposure.
The two equal-duration tests changed temperatures by less than
6.5 × 10⁻¹¹ K and escaped line energies by less than 3.3 × 10⁻¹⁴
relative. The unshielded endpoint LW rate difference times the step
was below 8.76 × 10⁻⁹. The local LW energy distribution itself is
unreliable under this shortcut. Keep it offline pending longer comparisons
and tests of rapidly rising illumination. Neither cloud run used it.

## Reproduction

Use the [parent inputs and environment](../README.md) with Python
3.11+, h5dump and h5diff. The archive contains the two saved prefixes
of ongoing calculations and their earlier segments, the isolated trials,
and their configuration, boundary, provenance, ledgers, checkpoints and
binary profiles. The original solver source is already in the parent
archive. The stored live status is historical. No writer lock is copied.
From this verification checkout the following shell commands reproduce
the five CSV files.

```sh
set -eo pipefail
export PYTHONPATH=scripts
d=docs/verification/lw-predictor/origin/chemistry/span/native
out="$d/collapse"
root=$(mktemp -d)
(cd "$d" && shasum -a 256 -c archive.sha256 continuation.sha256)
(cd "$out" && shasum -a 256 -c archive.sha256)
for arc in "$d/cloud" "$d/continuation" "$out/collapse"; do
    tar -xf "$arc.tar.xz" -C "$root"
done
python3 -B scripts/native_collapse.py "$root/z71" "$root/z71-1M" "$root/z71-3M" \
    "$root/z71-collapse" | cmp - "$out/history108.csv"
python3 -B scripts/native_collapse.py "$root/z71-fine" "$root/z71-fine-3M" \
    "$root/z71-fine-collapse" | cmp - "$out/history146.csv"
python3 -B scripts/cloud_chemistry.py "$root/z71-collapse" 66 108 --zone 1 | cmp - "$out/chemistry.csv"
python3 -B scripts/cloud_chemistry.py "$root/z71-collapse" 66 108 --zone binding | cmp - "$out/binding.csv"
python3 -B test/check_weak_cloud_step.py "$root" | cmp - "$out/steps.csv"
```

For a fresh integration, set IR and LIT and create z71 and z71-1M in
a fresh root as in the parent guide. Keep both paths absolute. The
long branch has a time and step budget. To regenerate only the recorded
prefix, stop after the indicated number of additional steps without
changing the target time. Original runs used 512 steps as their budget
in both branches after 1 Myr. The smaller budgets here stop at the
archived steps and do not constrain the physical timestep.

```sh
"$IR/bin/titan" run z19 --existing-cache --cloud-msun 20000 --nz 71 \
    --inner-rsun 53.855921754125774 --rtol 0.00125 --compatible-gravity-work \
    --h2-tables "$LIT" --cia --transient-ir --support-msun 72.48364088190752 \
    --h2-iteration secant --every 1 --snap 1 --steps 256 --wall 5400 \
    --until 3.15576e13 --out "$root/z71-fine"
continue_cloud() {
    "$IR/bin/titan" branch "$root/$1" --out "$root/$2" --existing-cache \
        --h2-tables "$LIT" --every 1 --snap 1 --wall 5400 --until "$3" --steps "$4"
}
continue_cloud z71-1M z71-3M 9.46728e13 512
continue_cloud z71-3M z71-collapse 3.15576e14 43
continue_cloud z71-fine z71-fine-3M 9.46728e13 512
continue_cloud z71-fine-3M z71-fine-collapse 3.15576e14 57
replay_step() {
    julia --startup-file=no --project="$IR" --compiled-modules=existing \
        "test/$1.jl" "$root/z71-collapse" "$LIT" "$root/$2" step "$3" "${4:-Inf}"
}
replay_step native_cloud_lw replay83 83
replay_step weak_cloud_step weak83 83
replay_step native_cloud_lw strict83 83 4.134842042108603e11
replay_step weak_cloud_step fixed83 83 4.134842042108603e11
replay_step weak_cloud_step fixed97 97 2.8832158527932083e10
python3 -B test/check_weak_cloud_step.py "$root"
```

The checks require exact matches when rereading archived files.
Fresh runs have different timings. Only use the selected step numbers
and durations after confirming the reference trajectory.
