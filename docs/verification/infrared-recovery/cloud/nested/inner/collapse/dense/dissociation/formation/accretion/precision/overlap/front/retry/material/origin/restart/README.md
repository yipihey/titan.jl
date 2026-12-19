# First 12 steps with graded material fluxes

The [initial pressure audit](../README.md) uses the early z = 19
cloud in Run 100. Here we start again from the same cloud with
material transport revision 471c4992 and the atomic line precision
option used in Run 104. The computation covers **514,985,351.5625 s**
(16.32 years) of a dilute cloud. It is a startup and restart trial.

## Initial state

The comparison checks all state, controller and metadata objects
against the published Run 100 step zero, including both radiation
and density words, H₂ level populations and infrared histories.
They match. The Julia manifest, outer inflow and static dark matter
halo match the reference. The sole configuration difference is
`solver.compensated_atomic_lines = true`. All 97 archived source
and input digests were checked against the new provenance record.
The force file checks the same Figure 2 interpolants and initial
gravity as the original start, with the newly evaluated forces.

## Matched times and numerical work

The original and revised solvers reached identical two-part clocks
at all 13 checkpoints. Both used 89 Newton iterations on the accepted
attempts with no retries or backward Euler steps. GMRES took 116
iterations originally and 114 in the candidate. Total H₂ energy
escaping over the window changed by 2.05 × 10⁻⁸ relative. The
[energy budget](budget.csv) compares the signed sum of imbalances
in erg and the sum of absolute imbalances divided by the sum of
absolute flux work.

At the last time, the largest absolute changes across shells were
2.38 × 10⁻⁵ K in temperature, 0.00368 cm s⁻¹ in radial velocity
and 1.77 × 10⁻¹¹ in the fraction of hydrogen nuclei in H₂. The
largest relative density change was 8.87 × 10⁻⁸. The turbulent
velocity differs by 97% of the original maximum, which was only
3.32 × 10⁻¹⁸ cm s⁻¹. These are differences across revisions and
include the atomic line precision and other intervening numerical
changes. They cannot isolate the effect of the new advection formula.

## Resource observations

One Julia thread and one BLAS thread were used. The package image
build ran separately. In the [direct trial](solver.csv) the first
step took 75.13 s including compilation and short verification pauses.
Steps 2–12 took 53.62 s total, with median 4.95 s. The process peaked
at 3.26 GB resident memory. This includes the Julia runtime and compiler.
The last step allocated 211 MB cumulatively. Peak storage and cumulative
allocation measure different things. The 13 HDF5 checkpoints used
2,094,059 logical bytes, explorer files 724,679 and the archived source
5,535,868. The test directory used 8,408,486 logical bytes overall.
These early warm step times cannot predict the cost after collapse.

## Restart after step six

The [work ledger](work.csv) covers all twelve steps. One Julia process
took twelve steps. A second took six, exited normally and handed its
checkpoint to a fresh third process. All thirteen HDF5 states matched
the direct path in schema and values, including the complete radiation
and controller histories. The solver's cold H₂ cache required one extra
transfer in place of a reuse at step seven. The other numerical work
matched. The check allows elapsed time to differ. All six nonsolver
ledgers, including step error locations and radiation midpoint checks,
matched byte for byte. The Explorer metadata, profile stream and scalar
history were identical. Its performance table matched apart from wall
time. This establishes the restart in this early window only.

The compressed [field differences](fields.csv.xz) and [initial forces](forces.csv.xz)
are lossless CSV tables. Columns ending in index use one-based numbering.
For matrices this is the flat HDF5 index. The initial force audit includes
the edge mass and imposed velocity. The prescribed boundary has no
independent pressure or momentum equation.

## Reproduction

Use a clean checkout F of 471c4992f6764ec7adf0d98cc9ce6da837f76fbd,
the matching manifest, Julia 1.12.6, Python 3.12 and HDF5 tools.
Use absolute paths for F and LIT (the verified v1 data directory).
Run in the verification checkout with d set to this report directory.

```sh
set -eo pipefail
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONPATH=test:scripts
w=$(mktemp -d)
g=docs/verification/infrared-recovery/cloud/nested
(cd "$g" && shasum -a 256 -c inputs.sha256)
tar -xJf "$g/start.tar.xz" -C "$w" start/cloud101
julia --startup-file=no --project="$F" -O2 -t1 -e 'using Titan'
bash test/z19_startup.sh "$F" "$LIT" "$w/managed"
python3 -B test/check_z19_startup.py "$w/start/cloud101" "$w/managed/direct" "$w/pair"
python3 -B -m unittest test_cloud_resume
```

The shell script launches three Julia processes in sequence and
uses `scripts/check_cloud_resume.py --fresh` to check the restart.
The Python comparison validates the source hashes and the physical
initial state separately. The original and revised builds can differ
after step zero. Each comparison requires matching high and low clock
words and fixed radii. The absolute differences for density and
radiation account for the stored low parts. Timing and allocations
depend on machine load and compilation.

Check the numerical outputs independently of the recorded step durations.

```sh
(cd "$d" && shasum -a 256 -c SHA256SUMS)
cmp "$w/managed/work.csv" "$d/work.csv"
cmp "$w/pair/budget.csv" "$d/budget.csv"
for f in fields forces; do xz -dc "$d/$f.csv.xz" |cmp - "$w/pair/$f.csv"; done
```

## Live calculation from the same cloud

Run 106 starts independently at step zero with revision 471c4992.
Its initial state and all twelve subsequent checkpoints match the
direct trial. The check includes every HDF5 object, both time words,
the adaptive work history, conservation and radiation ledgers and
the Explorer frames and track. Wall time is excluded from the work
comparison. The three-way check can run while later steps are written.
This validates the start only. In particular the [inner mass-flow
test](../../replay/mass.md) identifies a spatial uncertainty near the
later accretion shock.

With the same thread settings, project and tables as above, run

```bash
"$F/bin/titan" run z19 --cloud-msun 20000 --nz 101 --core-cells 1 \
  --inner-rsun 0.02316917068133499 --rtol 0.0003125 --compatible-gravity-work \
  --cia --matched-ir --support-msun 72.48364088190752 --h2-iteration secant \
  --precond-lw --correct-thermal-groups --existing-cache --h2-tables "$LIT" \
  --out "$w/cloud101" --every 1 --snap 1 --steps 2500 --wall 21600 --until 3.15576e14 \
  --h2-spectrum racppk --reconstruct-ir --compensated-density \
  --compensated-exchange --compensated-atomic-lines
```

Once step 12 is committed, use the verification checkout with
`PYTHONPATH=test:scripts` to check all three runs.

```bash
python3 -B scripts/check_cloud_resume.py "$w/managed/direct" "$w/managed/split" \
  --fresh --reference "$w/cloud101" > "$w/first12.csv"
cmp "$d/work.csv" "$w/first12.csv"
```
