# H₂ transfer through the remaining line profiles

At step 1250, a complete transfer fell from 3.058 to 2.695 seconds
on one CPU. The new shell ranges alone account for about a 5.7%
reduction relative to the [population moment optimization](../README.md#reusing-work-in-h₂-population-iteration).
The improvement on the two cooler cloud states comes mainly from
the earlier optimization. No time or population accuracy setting changed.

[Summary](summary.csv) · [Original pairs](direct.csv) ·
[Incremental pairs](relative.csv) · [Velocity bin counts](support.csv) ·
[Array digests](fields.csv) · [Coupled replay](coupled.csv) · [Checksums](inputs.sha256)

## Why it works

For each ray, walk inward once and retain the velocity interval
covering both signs of the Doppler shift from the current shell to
the surface. Use exactly the same profile support comparisons as
the quadrature. The intervals include any gaps between profiles.
An entering bin has only encountered continuum. At a given transition
the continuum is flat over these bins, so the scalar continuum solution
supplies its incident intensity. Its line excess starts at zero.

On the way out the statistical equilibrium moments need only bins
that can still enter a line. In the final energy sweep a bin with
no more line interactions can still carry power to the boundary
or heat the gas through continuum absorption. Keep the full ray
range on this last outward leg. The method assumes the existing
spectral representation. Frequency redistribution or a resolved
continuum slope within a line would require revisiting it.

At step 1250 the quadrature has 485 velocity bins. Per transition
the original ray envelopes cover 1,830,270 bin crossings across
both legs. The population pass now visits 772,542 and the final
pass 1,301,406. At step 355 on either grid, the 63-bin quadrature
saves less than 0.4% of population crossings. The added allocation
for a complete transfer is 7360 bytes on 101 shells and 10496 on 137.

| Shells and step | Original (s) | Trial (s) | Saved | Saved vs population change alone |
|---|---:|---:|---:|---:|
| 101 at 355 | 1.643 | 1.492 | 9.2% | 1.0% |
| 137 at 355 | 3.269 | 2.931 | 10.3% | 0.3% |
| 101 at 1250 | 3.058 | 2.695 | 11.9% | 5.7% |

Each comparison warms both implementations and alternates the order
for four pairs. Values are medians. In the incremental comparison
the candidate was faster in 2, 3 and 4 pairs respectively. Small
cloud differences are comparable to timing scatter. Other simulations
were running concurrently. The timings cover individual line transfers
and cannot predict the speed of the coupled calculation.

## Numerical checks

Both comparisons reproduced all nine arrays bit for bit on each case,
including all 63 level populations, the moments for 231 transitions,
the net, collisional and continuum energy terms and all face luminosities.
The archived populations and all iteration statistics also agreed.
Independent enumeration checked every nonzero profile bin on both
legs against its saved range. In the solver checkout, `bin/titan test h2`
covers disjoint profiles, signed gain, delayed entry, empty rays and
propagation of line power into an absorbing exterior.

Starting at step 1021 of Run 100, replacing only the formal solution
reproduced the complete states at 1022, 1023 and 1024. Both the Julia
state comparison and h5diff passed. This exercises a fresh workspace
and two warm steps with the original gas solve. The [atomic correction](../ionization/correction/interval/README.md)
has its own comparison because it can change the adaptive schedule.

## Reproduction

Use Python 3.12, Julia 1.12.6 and the HDF5 command line tools. The
three input archives are already part of the verification data.
The first command validates the saved results and regenerates the
timing summary.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/accretion-cost
d="$p/wings"
w=$(mktemp -d)
(cd "$d" && shasum -a 256 -c inputs.sha256)
python3 -B test/check_h2_envelopes.py "$d" "$w/summary.csv"
cmp "$d/summary.csv" "$w/summary.csv"
```

Set H to the Run 100 solver at `d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb`,
B to `5d86c220a5cf2bfecfc7ff855af5ec936ca869be` and LIT to the v1
molecular tables directory. The incremental control uses B's parent
`3ce34f4e828eb2dd3e209ade56412d1aa1b5537c`. Reproduce the direct
comparison in the original environment and the incremental comparison
in B. The coupled replay uses H with only the H₂ formal solution from B.
Run these blocks from the verification checkout in the same shell.

```bash
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
cloud=docs/verification/infrared-recovery/cloud/nested/inner/collapse
for dir in "$p" "$p/ionization/correction" "$cloud"; do
    (cd "$dir" && shasum -a 256 -c inputs.sha256)
done
mkdir "$w/moments" "$w/cost"
tar -xJf "$cloud/samples.tar.xz" -C "$w"
tar -xJf "$p/ionization/correction/trial.tar.xz" -C "$w"
tar -xJf "$p/inputs.tar.xz" -C "$w/cost"
git -C "$B" archive 3ce34f4e src/kinetics/H2{Lines,Formal,Material}.jl |
    tar -xf - -C "$w/moments"
cases=("$w/data/cloud101" 355 "$w/data/cloud137" 355 "$w/span" 1250)
j=(julia --startup-file=no --compiled-modules=existing -t1)
"${j[@]}" --project="$H" scripts/compare_h2_sweeps.jl --candidate "$B" "$LIT" \
    "$w/direct" 4 "${cases[@]}"
"${j[@]}" --project="$B" scripts/compare_h2_sweeps.jl "$w/moments" "$LIT" \
    "$w/relative" 4 "${cases[@]}"
for f in support fields; do
    for run in direct relative; do cmp "$d/$f.csv" "$w/$run/$f.csv"; done
done
r="$w/cost/data/start"
"${j[@]}" --project="$H" test/profile_population_sweep.jl "$B" "$LIT" "$r" "$w/trial"
for k in 1022 1023 1024; do
    h5diff -q "$w/trial/trial-$k.h5" "$r/ck/ck_00000$k.h5"
done
```
