# A fresh z = 19 cloud with group-specific H₂ continuum

The calculation in 601792e starts from the original z = 19 input,
independent of the [342-step control](../../../freefall/heating/slowdown/budget/README.md).
It uses the multigroup H₂ continuum, compatible gravity work and
relative time error scale 0.005. It does not use the experimental
radiation projection or weighting changes. The time, wall and step
limits are budgets. None define the stellar endpoint.

Use Julia 1.12.6 on arm64 macOS with -O2 and --compiled-modules=existing
via the Julia executable on PATH. Use a fresh directory for RUN,
and the [pinned tables](../../../../h2/tables.toml).

```sh
export JULIA_NUM_THREADS=1 JULIA_CPU_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export JULIA_IMAGE_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
bin/titan run z19 --nz 100 --rtol 0.005 --compatible-gravity-work \
  --h2-tables "$TABLES" --every 1 --snap 1 --steps 512 \
  --until 284018400000000 --wall 10800 --out "$RUN"
```

## Before the first Newton retry

[Step 34](diagnostics.csv) reached 69,480.715 years and 164.006 K
at the centre. For comparison the [early spectral run](../quarter/README.md)
in f47f5a3 uses the same configuration and boundaries with an earlier
target. The [initial fields](initial.csv) differed in 99 group 2
flux values with a maximum difference of 4.22e−81 erg cm⁻² s⁻¹,
1.41e−16 of the group peak. The two revisions evaluate the exponential
in the Rosseland derivative differently. These weights enter the
initial background dipole. No state was edited to remove this difference.

All 34 accepted HDF5 state trees compared equal. Every [solver field](solver.csv)
except wall time, the [energy histories](conservation.csv), and all 68
[implicit line stages](h2_stages.csv) agreed exactly. The comparison
covers this interval only. It establishes early reproducibility, without
establishing convergence or accuracy later in the collapse.

```sh
cmp "$REFERENCE/config.toml" "$RUN/config.toml"
cmp "$REFERENCE/boundary.toml" "$RUN/boundary.toml"
for i in {1..34}; do
  f=$(printf 'ck/ck_%09d.h5' "$i")
  h5diff -q "$REFERENCE/$f" "$RUN/$f" /state || exit 1
done
```

[SHA-256 digests](prefix.sha256) identify this run's inputs and saved
files. The 601792e checkout passed 245 smoke checks, the two-step
Eulerian check, 31 workflow checks, 12,309 solver checks and 184
production checks at -O0. In the production refinement fixture the
estimated orders were 2.07 and 2.10. The cloud has separate
[refinement limitations](../../../freefall/contraction/trace/rosseland/replay/refinement/README.md).
