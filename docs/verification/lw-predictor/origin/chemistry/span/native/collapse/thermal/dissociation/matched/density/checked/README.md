# Three million years with the gas check

[Costs and endpoint differences](costs.csv) · [Step records](checked.csv) · [First Myr](checked.tar.xz) · [Continuation](checked-3M.tar.xz)

The checked calculation starts again at z = 19. Its grid, boundary
conditions, solver settings, manifest and initial HDF5 state match the
parent 101-shell calculation. Each continuation starts from the
preceding segment's final checkpoint, including angular
histories. No states pass between the two solver revisions.

| Solver | Newton iterations on accepted attempts | GMRES including retries | H₂ transfers | Step time excluding first call in each process (s) |
| --- | ---: | ---: | ---: | ---: |
| Original f3655f90 | 504 | 1,243 | 203 | 309.38 |
| Gas check 204d15a4 | 505 | 1,246 | 203 | 315.57 |

Both calculations took 65 steps with two error retries. At one million
years, the largest differences across all 101 shells were 1.64e-9 K,
8.53e-32 g cm⁻³, 3.35e-16 in molecular fraction and 6.05e-28 erg cm⁻³
in LW energy density. At three million years the corresponding differences
were 1.22e-8 K or less, 2.67e-30 g cm⁻³, 1.14e-14 and 3.48e-27 erg cm⁻³.
The comparisons use equal two-part endpoint times. Intermediate step
durations differ. This agreement does not establish accuracy during
rapid dissociation.

Both launchers used the existing-cache option. The first measured
steps in the three processes took 60.4, 58.7 and 56.4 s on the original and
314.5, 315.4 and 315.7 s with the gas check. Peak RSS in the second process
was 3.23 and 6.70 GB respectively. These figures include compilation
and cannot isolate the cost of the correction. Recorded step times
omit initialization outside the steps. Package images were not pinned.

## Live transfer

The [phone-sized browser test](live-1M.jsonl) ran on a private loopback
viewer with only the second segment loaded. Local ID run1 denotes that
segment. At steps 35, 39 and 44, the profile buffer grew from 107,464
to 322,392 to 591,052 bytes. Each digest matched the published binary
prefix. The last two updates transferred 67,270 and 84,240 compressed
profile bytes. Independently fetched full metadata and performance
histories matched the incrementally reconstructed text. Earlier checks
on the short first segment encountered a stale-version response to an
independent request, then ran out of new frames after its target.

## Reproduce

Use the [parent environment](../README.md). For a fresh calculation use
the same 101-shell recipe and new output paths with the G checkout in
place of M. The archives retain the first three completed segments. Obtain
the checked source from Git at 204d15a431fc3f8ffcfcfba7ed44514495c27b09.

```sh
set -eo pipefail
export PYTHONPATH=scripts
here="$d/checked"
(cd "$here" && shasum -a 256 -c archive.sha256)
tar -xf "$here/checked.tar.xz" -C "$root"
tar -xf "$here/checked-3M.tar.xz" -C "$root"
python3 -B test/check_thermal_mesh.py "$root/density" "$root/checked" | cmp - "$here/costs.csv"
python3 -B scripts/native_collapse.py --lw --central --mass-closure \
    "$root/checked"/{z101,z101-1M,z101-3M} | cmp - "$here/checked.csv"
```

To test live appends again, serve the newly running second segment
privately and start the test early enough to see two automatic refreshes.

```sh
node test/explorer_cloud_live.cjs "$URL/?run=run1" "$checked/z101-1M"
```
