# Where does the association fit run out?

[All-shell trace inventories](trace.csv) · [Checkpoint pairs and temperature histories](inputs.tar.xz)

The upper fitted temperature of the H + H⁺ radiative association rate
is 32,000 K. Titan evaluates the rate at that temperature for hotter
gas. The first stored state above it is Run 98 step 645. The central
H₂⁺ inferred by the chemistry already requires **10.64% extra hydrogen
at step 644**. Extending the rate fit alone would leave that problem.

| Step | Central K | Maximum K | Hot shells | H₂⁺ demand / H nuclei at center | Missing net positive charge / tracked electrons at center |
|---|---:|---:|---:|---:|---:|
| 644 | 31,833 | 31,833 | 0 | 0.1064 | 0.2125 |
| 645 | 32,259 | 32,259 | 7 | 0.1122 | 0.2179 |
| 1372 | 72,252 | 72,773 | 17 | 0.5834 | 0.4689 |
| 1373 | 72,305 | 72,829 | 17 | 0.5839 | 0.4692 |

The last two profiles are on [Run 99](../../../../../../README.md).
The maximum temperature has moved to shell 7. At step 1373, the
17 hot shells contain 0.008807 solar masses. The inventory columns
measure what the omitted ions would demand on top of the conserved
populations. In the CSV, ion is twice the number density of H₂⁺ divided
by the H nuclei density. Trace includes H⁻ as well. Charge is
(n_H₂⁺ − n_H⁻)/n_e. The [finite-rate comparison](../README.md) instead
solves for the populations subject to the available nuclei and charge.

## Sampling and scope

The scan reads all 101 temperatures in each Run 98 checkpoint through
1059, Run 99 checkpoints from 1059 through 1373, and the independent
101-shell cloud through step 486. The first crossing is bracketed by
1,398.36 s. Step 645 is 2.844 days after the first candidate surface
flag at step 576. The independent run has a peak of only 2,439 K so far
in that sample. These times refer to saved endpoints. The first
instant within an integration stage to cross 32,000 K is unknown.

The archive contains every scanned file digest, time, temperature
extrema, hot shell count and hot gas mass. The four selected profiles
include their actual solver states and reconstructed chemistry. The
checker independently reads these four profiles, verifies the species
inventory and source sums, and checks the temperature histories. The
solver change at step 1059 is a [precision experiment](../../../../../README.md).
The two checkpoints share the same temperature and mass diagnostics
but have different file hashes.

## Reproduction

From the verification checkout with Python 3.12 and HDF5 tools, run

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
f=docs/verification/infrared-recovery/cloud/transfer/precision/ledger/storage/run99/boundary/through1308/mass/ions/finite/range
w=$(mktemp -d)
(cd "$f" && shasum -a 256 -c inputs.sha256)
tar -xJf "$f/inputs.tar.xz" -C "$w"
python3 -B test/check_association_range.py "$w" "$w/trace.csv"
cmp "$w/trace.csv" "$f/trace.csv"
```

Use Julia 1.12.6, J at `c65077b5`, T at `d8a19c71`, and the
[original tables](../../../../../README.md#reproduction) for LIT.
In the same shell run

```bash
set -eo pipefail
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 OMP_NUM_THREADS=1
for name in origin branch; do
    if [ "$name" = origin ]; then solver="$J"; first=644; else solver="$T"; first=1372; fi
    julia --project="$solver" --startup-file=no --compiled-modules=existing -t1 \
        test/precision_chemistry.jl "$LIT" "$w/$name" --native "$w/replay-$name" "$first" "$((first+1))"
    cmp "$w/replay-$name/species.csv" "$w/$name-species.csv"
done
```

With the complete original run directories set R98, R99 and CLOUD
to the parent, branch and independent cloud respectively. Rebuild the
scans in the same shell with

```bash
set -eo pipefail
scan() {
    julia --project="$T" --startup-file=no --compiled-modules=existing -t1 \
        test/association_range.jl "$1" "$2" "$3" >"$w/new-$4.csv"
    cmp "$w/new-$4.csv" "$w/$4.csv"
}
scan "$R98" 0 1059 origin
scan "$R99" 1059 1373 branch
scan "$CLOUD" 0 486 start
```
