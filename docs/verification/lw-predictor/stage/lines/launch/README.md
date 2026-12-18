# Starting a fresh solver checkout

Use `--no-precompile` for a one-off managed trial when rebuilding
the Julia package image would be expensive. Solver commit `3f9595cc`
passes `--compiled-modules=existing` before the simulation script
and records the CLI arguments in the event log. Julia can still
compile missing code in the process. Leave the flag off for an
image you want to reuse across processes.

## A two-step check

The input is the 12-shell Eulerian test cloud with the v1 H₂ tables
and `--h2-iteration secant2`. Each accepted stage needed one gas solve,
so these runs test the option and continuation. The [dense
comparison](../native/README.md) actually exercises the predictor.
The table gives elapsed wall time for entire commands, including
startup, advancing 5,000,000 s and writing the outputs. These were
single measurements on a shared machine with Julia 1.12.6 and one
thread per process, using the [pinned solver inputs](../../../reproduce.md).

| Archive directory | Package loading | Wall time (s) |
|---|---|---:|
| typed | Default, built a new package image | 934.18 |
| existing | Reused the image with the Julia flag | 77.16 |
| split | Reused the image, new process at step 1 | 68.87 + 71.69 |
| option | Reused the image with the new CLI flag | 72.74 |
| cold | Existing dependencies, no Titan image, Julia flag | 440.15 |

The first three cases and the cold run used `a34492a1`. The CLI
change kept the Julia source identical. Both the default and existing
runs loaded the same newly built file. For the cold case we used
an isolated depot containing the same packages, artifacts and
compiled dependencies with Titan's image excluded. We did not clear
or alter the shared cache. The new package library occupied 505 MB.
During the default build the Julia compiler process reached at least
20 GB of resident memory. This sample gives a lower bound on compiler
memory. It is separate from the memory required to evolve 12 shells.

## Exact continuation

All four cases that used the package image matched every checkpoint
dataset. Loading from source changed [15 LW values](differences.csv)
by one to three adjacent Float64 spacings. At step 1 this affected
one energy and two flux entries. At step 2 it affected five energy
and seven flux entries. All other checkpoint data matched exactly.

After these trials, solver commit `0ef656fe` added the actual Titan
loading mode to the numerical runtime signature. Two fresh processes
with identical Julia flags loaded different modes in the two depots.
The runtime check rejected exact continuation between them. Use
the original revision and environment for older runs that lack this
record. A branch starts a separate experiment.

## Check the outputs

The [archive](runs.tar.xz) contains the three native checkpoints,
input configuration, boundary data, histories and binary explorer
frames from each of the five paths. Its SHA-256 is
`541416d23e922fb015be7755206ced607c2c19dcd86e9041cb0d0980699e099b`. From the verification checkout run

```bash
d=docs/verification/lw-predictor/stage/lines/launch
mkdir "$OUT/launch"
tar -xJf "$d/runs.tar.xz" -C "$OUT/launch"
PYTHONPATH=test:scripts python3 -B test/check_line_launch.py "$OUT/launch" "$OUT/differences.csv"
cmp "$d/differences.csv" "$OUT/differences.csv"
```

The [checker](../../../../../../test/check_line_launch.py) compares
the HDF5 contents at steps 0, 1 and 2 and verifies the final checksum.
The line, energy, radiation and diagnostic histories agree. The
fresh process at step 1 replaces one exact H₂ cache hit with one
transfer. Frame indices, binary payloads and tracks agree byte for
byte. The checker independently rounds log₁₀ T, log₁₀ ρ and the fraction of H
nuclei in H₂ to Float32 from each checkpoint. It checks every shell
and frame against the corresponding bytes in the explorer file.
All 540 samples matched. This verifies those exported quantities only.

Run a new managed trial in the solver checkout with the same
manifest and H₂ input tables.

```bash
JULIA_NUM_THREADS=1 bin/titan run eulerian --no-precompile --nz 12 --steps 2 \
  --out "$OUT/cloud" --every 1 --snap 1 --h2-tables "$TABLES" --h2-iteration secant2
bin/titan status "$OUT/cloud"
```
