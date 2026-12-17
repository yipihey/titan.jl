# Thermal group correction in the coupled solver

[Solver costs](checks.csv) · [Eight integrated checkpoints](real.tar.xz) · [First 33 steps](start.csv) · [Opening states](initial/opening.tar.xz)

The opt-in solver is `5cca66b4375fc5eb9ce5d0da346754240602c9fc`
on `science-thermal-closure`. The option is off by default. In a
combined gas and radiation energy equation, subtracting individually
small group residuals can leave a large gas error. The earlier
[experiment](../README.md) estimated the cost of resolving that error
by repeating the full gas solve.

After an ordinary Newton step passes but the separate gas energy check
fails, try one correction to eligible group energies on a copy. The
diagonal slope is V/h + θ Δm c κ with transport, opacity, emissivity
and work held fixed. Exclude floor rows and the IR group with its
separate angular history. Only consider positive, finite roots within
the remaining Newton update budget. Require the original thermal row
selection, a smaller sum of absolute radiation residuals, gas closure,
admissible convection and the original full residual test using the
scales from this solve. Recompute those residuals with the held H₂
field before accepting. The separate H₂ iteration and time error
checks still apply. There is no change to LW accuracy or shielding.

## Replay from Run 92 step 201

All six physical and controller states match their respective
experimental counterparts at steps 202–204. Both schedules advance
7,645.16 s. With the same caps, accepted Newton counts fall from
63 to 32 and GMRES from 272 to 133. The integrated correction passed
all nine proposals in this sample. The first capped step includes
compilation. Warm steps 203 and 204 cost 51.24 versus 37.04 solver
seconds with cumulative allocations of 1.42 versus 0.60 GB.
Restarting from corrected step 202 gives identical checkpoint contents
through step 204, including configuration and angular history. The
[longer adaptive trial](../later/README.md) tested the experimental
implementation on a different interval.

## Continuous test from z = 19

Run 93 starts fresh from the same cloud as Run 89. Initial state,
controller and clock metadata compare equal with h5diff. The boundary
file is identical. Only the solver option changes in the checkpoint
configuration. The new run omits the intermediate stop times of
Runs 89–91. After step 33 the clocks diverge by design.

At all first 33 common steps the two runs take 259 Newton iterations,
99 H₂ transfers and zero retries in total per run. The new option
attempts zero corrections here. The two builds differ at roundoff
level in some fields already on step 1 and use 435 versus 426 GMRES
iterations in total. This difference cannot be credited to the
correction. Across 33 steps maximum absolute temperature and xH₂
differences are 5.02e-10 K and 7.40e-17. The largest LW energy
difference relative to that step's control peak is 7.50e-8.
Relative turbulent velocity differences reach 1.33 when velocities
are tiny. The largest absolute difference is 2.57e-14 cm/s.
The CSV uses absolute differences and normalization by each control
profile peak. IR energy differences include the low part.

The browser test at step 24 verified solver counts, timing and exports
on touch and desktop views. The catalog reports proposed and accepted
corrections per process. Counters reset on restart. This is an
experimental cloud with fitted support. Stellar evolution remains unverified.

## Reproduction

The integrated revision passed the smoke and supervisor suites,
12,683 solver checks (including the 16 local correction checks),
63 workflow checks and 518 production checks. The D4 radiative
relaxation benchmark measured orders 2.022 and 2.073 against a
refined solution and 2.005 and 2.002 against its independent
reference. These tests check the base integrator. The coupled
replay above exercises the new path.

Use Julia 1.12.6, Python 3.12.7 and HDF5 command line tools. Restore
the [experimental inputs](../README.md) including `late` and `closure`.
Keep the solver checkout J separate from this verification checkout.
Use the same tables LIT and a fresh work directory. Run from this
checkout unless a subshell changes directory.

```bash
export PYTHONPATH="$PWD/test:$PWD/scripts"
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export JULIA_IMAGE_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
(
  cd "$J"
  export PYTHONPATH="$PWD/test:$PWD/scripts"
  for tier in smoke solver workflow production; do bin/titan test "$tier"; done
  python3 -B -m unittest discover -s test -p test_supervisor.py
)
python3 -B -m unittest discover -s test -p test_explorer_server.py
t=docs/verification/pressure-precision/exchange/surface/heat/closure/integrated
(cd "$t" && shasum -a 256 -c archive.sha256)
(cd "$t/initial" && shasum -a 256 -c archive.sha256)
tar -xf "$t/real.tar.xz" -C "$work"
tar -xf "$t/initial/opening.tar.xz" -C "$work"
python3 -B test/check_integrated_thermal.py "$work/closure" "$work/real"
python3 -B test/check_thermal_start.py "$work/opening/control" "$work/opening/trial" | cmp - "$t/start.csv"
(
  cd "$J"
  test "$(git rev-parse HEAD)" = 5cca66b4375fc5eb9ce5d0da346754240602c9fc
  test -z "$(git status --porcelain)"
  julia --startup-file=no -t1 --compiled-modules=existing --project=. \
      test/replay_thermal_closure.jl "$LIT" "$work/late" "$work/closure" "$work/integrated"
)
python3 -B test/check_integrated_thermal.py "$work/closure" "$work/integrated"
```

The opening archive contains checkpoint samples, provenance, inputs
and a solver log prefix for comparison only. Use a fresh managed run
for continuation. The wall and step budgets below are operational
limits. They do not define a physical endpoint.

```bash
(
  cd "$J"
  bin/titan run z19 --cloud-msun 20000 --nz 101 --inner-rsun 0.02316917068133499 \
    --rtol 0.005 --compatible-gravity-work --cia --matched-ir \
    --support-msun 72.48364088190752 --h2-iteration secant --precond-lw \
    --correct-thermal-groups --existing-cache --h2-tables "$LIT" \
    --out "$work/continuous" --every 1 --snap 1 --steps 1200 --wall 28800 --until 3.15576e14
)
```
