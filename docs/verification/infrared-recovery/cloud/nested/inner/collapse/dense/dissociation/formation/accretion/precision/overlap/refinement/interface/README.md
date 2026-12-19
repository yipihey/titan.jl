# How the IR interface affects the accretion calculation

The [original replay](../README.md) showed that reducing the timestep
increased the change in infrared flux outside the shock. **Two-sided
matching reverses this trend** in a coupled replay of Run 103 step 1822.
It also changes the transported energy by 0.47% and increases allocation
cost. Keep it experimental pending independent accuracy checks.

## Same initial rays and physical times

Both methods start at step 1821 with identical gas, radiation, angular
history and controller state. They use the same 101 shells, six groups,
chemistry, H₂ tables, tolerances and accepted durations. All eight
sequences span 38,290.714 s. No steps were rejected. The trial changes
how the moment equations and ray transport exchange face power. It
also uses a joint IR and LW preconditioner. Neither change enters
the advancing run.

The table gives the largest absolute difference over all faces as the
timestep halves, in erg cm⁻² s⁻¹. The mean integrates comoving IR flux
using the TR-BDF2 stage weights. The endpoint is an instantaneous flux.

| Steps | Original mean | Trial mean | Original endpoint | Trial endpoint |
|---|---:|---:|---:|---:|
| 1 → 2 | 5,589 | 5,930 | 7,023 | 6,477 |
| 2 → 4 | 12,097 | 1,470 | 12,882 | 321 |
| 4 → 8 | 24,523 | 367 | 24,875 | 102 |

The final halving reduced the maximum mean difference by a factor
of 66.9 relative to the original method. For the endpoint the factor
was 244. These are sensitivities to time resolution on this particular
grid and interval. The peak can move to a different face.

[Original flux](control.csv) · [Trial flux](joint.csv) ·
[Differences between methods](between.csv) · [Profiles](fields.csv)

## Why the original flux drifts

At face 30, the outer edge of shell 29 at 2.235 × 10¹² cm, the
original method adjusts the outgoing intensity and then rescales
the stored directional means to match the energy balance in each
shell. The next sweep uses the adjusted history. Holding that sweep's
coefficients fixed, we remove only the latest adjustments to its input
and measure the change in the weighted face equation. Both methods
retain the initial radiation field.

On going from four to eight steps the [mean flux change](face.csv)
is +24,523. The latest adjustments contribute +26,200. The stationary
sweep contributes −1,388, finite travel and earlier history +468,
the pressure gradient −753, and the remaining terms about −4.
The assembled equation residual contributes less than 10⁻⁶ in
magnitude. Removing incident CMB light in a single sweep changes the
weighted term by at most 6 × 10⁻⁸ across the 30 stages. This
[sensitivity](sensitivity.csv) retains previously stored CMB radiation.

The trial adjusts rays entering the two adjacent shells in opposite
directions, using the same transmitted power on both sides. It
recomputes the angular moments without the separate energy adjustment.
We independently integrated each ray using total intensities, recorded
emission, extinction, jumps and the saved prior radiation. For all
[30 stages](rays.csv) the incident and emerging intensities and stored
means were positive. The maximum relative directional mean discrepancy
was 1.23 × 10⁻¹⁵ or less. The maximum discrepancy in the reconstructed
angular energy equation was 1.49 × 10⁻¹⁶ of the sum of its absolute
terms. This checks consistency of the discrete equations. It cannot
establish the accuracy of the angular grid or the timing of a light front.

## Gas response, cost and limitations

* Over eight steps the actual [lab-frame IR energy](energy.csv)
  through face 30, including advection and work, increased from
  1.036670 × 10³⁹ to 1.041567 × 10³⁹ erg. A change of this size between
  methods exceeds either method's final timestep sensitivity.
* The largest temperature and H₂ fraction differences were 0.00578 K
  and 1.93 × 10⁻⁶, both in shell 29. Escaping H₂ energy changed by
  2.16 × 10⁻¹¹ in relative terms. These are differences over one interval.
* The [controller](peaks.csv) responded to IR energy in shells 29, 44,
  47 and 49 on the first four eighth steps of the trial. All other
  controller maxima in both sequences and their coarser replays were
  H⁺ in shell 26. The inherited angular history came from the original
  method. Its readjustment may contribute to the early changes.
* On eight steps both methods used 64 Newton iterations and 41 H₂
  transfers. GMRES iterations rose from 414 to 445. Cumulative Julia
  allocations in the advances rose from 2.43 to 5.05 GB. Peak process
  RSS including compilation was 3.33 and 3.48 GB respectively. The
  first advance of each process included compilation. Pauses in the
  comparison and in Run 101 make elapsed times unsuitable for speed claims.
* The [solver ledgers](costs.csv) show no consistent improvement in
  total energy balance. The trial's largest local radiation residual
  was 3.78 × 10⁻⁴ in the optical band in shell 26 on four steps.
  The sum of absolute global energy imbalances on eight steps was
  1.26 × 10³⁵ erg originally and 1.27 × 10³⁵ erg in the trial.

## Reproduction

Use the verification checkout and prepare `w/input` and `w/window`
with the [original replay](../README.md#reproduction). Keep its environment
variables, Julia version, solver projects and molecular data. Use a fresh
Julia process for each invocation. The trial installs its interface and
preconditioner only in that process. The last Julia call uses the Run 104
diagnostic to identify the curvature maximum on the archived states.
The checker requires agreement with each error estimate from Run 103's
solver to the last stored bit.

```sh
julia --startup-file=no --compiled-modules=existing --project="$P" -O2 -t1 \
    test/ir_shock_window.jl "$LIT" "$w/input" "$w/joint" 1822 1 2 4 8
julia --startup-file=no --compiled-modules=existing --project="$P" -O2 -t1 - \
    "$LIT" "$w/input" "$w/window" "$w/face.csv" <<'JL'
include("test/ir_refined_faces.jl")
refined_faces(ARGS...,1822;counts=(1,2,4,8),native_window=true)
JL
julia --startup-file=no --compiled-modules=existing --project="$P" -O2 -t1 - \
    "$LIT" "$w/input" "$w/joint" "$w/rays" <<'JL'
include("test/ir_matched_stages.jl")
install_interface()
Base.invokelatest(accepted_beams,ARGS...,1822;counts=(1,2,4,8),native_window=true)
JL
julia --startup-file=no --compiled-modules=existing --project="$D" -O2 -t1 - "$LIT" "$w/input" "$w" <<'JL'
include("test/hot_background.jl")
lit,root,work=ARGS
file=joinpath(work,"peaks.csv")
@assert !ispath(file)
for name in ("window","joint")
    replay_ir_stages(lit,root,joinpath(work,name),1822,(1,2,4,8);
                     native_window=true,control=name=="window") do cfg,bc,L,prev,tr,last,parts,seq
        peak=Titan.Trbdf2.error_peak(prev,tr,last,cfg;dt=last.dt)
        Experiment.append_row(file,(;name,parts,step=last.step,rtol=cfg.solver.dterr_rtol,peak...))
    end
end
JL
python3 -B test/test_ir_refined_faces.py
python3 -B test/test_matched_stages.py
python3 -B test/test_native_surface_window.py
python3 -B test/check_ir_shock_window.py "$w" "$w/out"
d=docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/precision/overlap/refinement/interface
for name in between costs energy fields joint rays; do cmp "$w/out/$name.csv" "$d/$name.csv"; done
cmp "$w/peaks.csv" "$d/peaks.csv"
cmp "$w/out/control/flux_refinement.csv" "$d/control.csv"
cmp "$w/out/control/sensitivity.csv" "$d/sensitivity.csv"
awk -F, 'NR==1 || $3==30' "$w/out/control/differences.csv" | cmp - "$d/face.csv"
(cd "$d" && shasum -a 256 -c inputs.sha256)
```

Allocation totals sum the `allocated` column in each `bins-8/steps.csv`.
Peak RSS is the maximum of `peak_rss`. Both use decimal GB and depend
on the runtime. In the tables, `window` is the production discretization
and `joint` is the two-sided trial. Face numbering includes the origin.
