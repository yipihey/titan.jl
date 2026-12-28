# Why the upstream restart stalls at the dissociation front

The new code changes the equations evaluated on an archived state.
The checkpoint loads successfully, but its next step is sensitive to
mixing, radiation transport and momentum reconstruction. A timestep
comparison alone cannot establish which discretization is accurate.

## Failed fifth attempt

At step 4463 the full step requested was 24955.882 s. After four
halvings, the fifth attempt used a 913.676 s trapezoidal substage.
Its first Newton solve finished in 11 iterations. The next 24 solves
each took one iteration. All 25 failed the independent [held-field
gas check](held.csv). This exhausted the outer iteration budget before
a fresh H₂ field could be tested on that substage.

The combined temperature row includes radiation. Recover the gas
residual by subtracting the energy residuals of all six groups.
After the first local correction, the absolute normalized gas error
in shell 117 remained 1.57690e-4 against a tolerance of 1e-6. The
[group trace](groups.csv) shows that the masked H-ionizing group
alone contributed 1.576897e-4 in units of dm c_s² over the substage.
The energy was only 2.05e-19 erg/cm³, but the absorption opacity was
2.59e6 cm²/g. The correction skips masked rows. Even the frozen local
update −R/(V/dt + θ dm c κ) would decrease the energy by roughly
1.73e-12 erg/cm³, crossing zero. Simply clearing the mask or relaxing
the gas test is unsafe. This diagnoses the fifth attempt only.

## Controlled replay sequence

The [initial probes](initial.csv) evaluate the same state as both
ends of a trapezoidal stage, without advancing it. Indices are
one-based. D_if and F_conv refer to faces. Residual components 3, 5,
8, 9, 12, 19, 22 and 43 are momentum, combined thermal energy where
active, optical energy and flux, ionizing energy, H₂, D⁺ and turbulent
velocity. These are raw equations with different units. Compare
each row across revisions.

The following changes are cumulative, with unchanged checkpoint,
controller, tolerances and line transfer. The sequence measures each
change conditional on the preceding ones.

| Case | Change from previous case | Accepted seconds | Newton / error rejections |
|---|---|---:|---:|
| [upstream](../first-40.csv) | 7a3b90d2 | 1559.74 (Euler) | 4 / 0 |
| [mixing](mixing.csv) | Restore unsuppressed buoyancy and diffusivity | 0.9803 | 0 / 7 |
| [drag](drag-error.csv) | Restore the original turbulent dissipation | 0.9803 | 0 / 7 |
| [front](vef827-error.csv) | Use the common interface opacity without the absorbing-front modifier | 0.9803 | 0 / 7 |
| [slab](slab828-error.csv) | Restore archived logarithmic opacity mean and blending | 3492.75 | 0 / 2 |
| [momentum](moment829-error.csv) | Restore the archived velocity reconstruction | 24955.88 | 0 / 0 |

* The Eulerian flow factor 1/(1 + M⁶) uses speed relative to the grid.
  At face 117 the upstream diffusivity fell from 4.236e15 to 2.218e13
  cm²/s. Restoring the original mixing and buoyancy allowed both
  implicit stages to converge at full size.
* Optical energy then controlled every accuracy rejection in the drag
  and front trials. Restoring the slab prescription brought the initial
  optical energy residual at 117 from +1.214e33 back to −9.293e30 erg/s.
* The remaining two rejections came from H₂ at 117. The archived
  reconstruction restored the initial momentum residual at face 117
  from −9.252e28 to +2.708e27 dyn. The full step passed with curvature
  score 0.2804 versus 0.2820 on f441d875.

These are offline probes. The momentum change removes an upstream
dissipation limiter. Recheck shock heating and conservation before
adopting it. The mixing change requires tests across mesh velocities,
and the opacity change needs a resolved thick-to-thin interface test.
Keep fresh trajectories separate from old checkpoint replays.

## Matched physical interval

From step 4463 through 4476 both the [archived run](../../../../graded-transfer/options/cloud209/branch/front/chemistry-clock/shell117/factor1/steps.csv)
and [momentum trial](steps.csv) advanced 413000 s, or 1.148e-8 of
the initial free-fall time. Both took 13 steps, 129 Newton iterations
and 53 transfers. GMRES iterations fell from 1045 to 1017. Excluding
first use and duplicate restart, one-worker wall time fell from
947.6 to 678.9 seconds (28.4%). [Cumulative allocations](detail.csv)
rose from 9.47 to 24.47 GB. GC took 0.90 versus 2.04 s. This is a
single comparison on a shared laptop. Allocations are cumulative
and do not measure resident memory.

[Endpoint maxima](end.csv) differed by 0.02173 K, 0.2515 cm/s in
radial velocity and 4.06e-7 in H₂ fraction. Integrated escaped H₂
energy differed by 2.03e-8 fractionally. Both reproduced the last
step exactly within their respective builds. Cross-build equivalence
over a long trajectory remains untested.

## Reproduction

Use the [parent environment](../../README.md) with one worker.
Set D to this directory, FRONT to the shell117 directory, and OUT
to an empty output directory. Start each case in a clean export of
7a3b90d2. Apply each listed file with
`git apply --unidiff-zero "$D/name.patch"` in the order shown.

| Case | Patches |
|---|---|
| archive | Clean f441d875 instead |
| upstream | None |
| trace | log.patch only |
| mixing | nosub824.patch only |
| drag | tdc825.patch (includes mixing) |
| front | drag list then vef827.patch |
| slab | front list then slab828.patch |
| momentum | slab list then moment829.patch |

Run from each export using the matching Julia environment. The
archive needs only the snapshot command here. For the trace, redirect
first.jl stdout and extract SOLVE and ROW lines without their tags
into held.csv and groups.csv respectively. ROW records each local
IR-inclusive pass in shell 117 before the mask check.

```sh
julia --startup-file=no --project=. "$FRONT/first.jl" "$LIT" "$B" "$OUT/$case" 40
julia --startup-file=no --project=. "$D/snapshot.jl" "$LIT" "$B" "$OUT/$case-probe.csv"
# From the momentum export only
julia --startup-file=no --project=. "$D/interval.jl" "$LIT" "$B" "$OUT/interval"
python3 -B "$D/compare.py" "$OUT"/{archive,upstream,mixing,drag,front,slab,momentum}-probe.csv > "$OUT/initial.csv"
```

Use the archived factor 1 replay for the reference and run the
integration checkout's scripts/compare_cloud_states.py with the two
step-4476.h5 paths, archived first. The mixing run preceded logging
of individual error peaks. Its stage and summary records are preserved.

[Shock tests and matched replays](shocks/README.md) examine local kinetic heating, the next upstream H₂ update and EOS allocations.
