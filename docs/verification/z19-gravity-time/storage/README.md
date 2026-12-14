# Run 60 workspace storage

At [step 250](../trapping/README.md) a [saved simulation state](state.csv)
uses 248,088 bytes in memory. The [selected solver workspaces](workspace.csv)
use 31.24 MB with 100 zones. Holding the equation layout, line tables
and GMRES dimension fixed while allocating 200 or 400 zones gives 61.40
and 121.72 MB. The measured slope is 301,627 bytes per added zone.
The larger grids are allocation tests only.

| Component at 100 zones | MB |
|---|---:|
| Newton workspace, including the next three rows | 20.76 |
| Five block matrix diagonals | 7.47 |
| Block solver and factors | 7.92 |
| Arnoldi and preconditioned bases | 2.81 |
| Residual buffers for scalar, directional and band evaluations | 8.86 |
| H₂ coupling with tables, before first transfer | 1.61 |

These are decimal MB. The script sizes initialized workspace objects
with Julia's `Base.summarysize`, including the 25-lane dual buffers
used by the Schur preconditioner. The total visits shared references
once. Startup dimensions and the large dense array sizes are checked
against the solver layout. Two fresh processes gave identical results.

This measures a subset of the footprint. It excludes the driver, solver
temporaries, stage copies, populated radiation histories, other task
and global caches, compiler and allocator overhead. The [earlier warm
profile](../../z19-density/fallback/profile/cost.csv) measured 20.76 MB
for a populated Newton workspace and 2.07 MB for H₂ on a related
100-zone cloud. The [Run 60 startup](../README.md) reached 6.51 GB
peak process RSS including compilation. Even removing the whole
measured set could not explain a gigabyte-scale improvement at this
resolution. The measurements do not attribute the remaining memory.

## Reproduce

Use the [through-250 pin](../trapping/README.md#reproduce) and the
same single-thread solver environment. Object layouts depend on the
Julia version and architecture. The script reads the saved state and
allocates buffers without calling the time integrator.

```bash
p=docs/verification/z19-gravity-time/storage
julia --startup-file=no --compiled-modules=existing -O2 -t1 --project="$G" \
  scripts/cloud_storage.jl "$TABLES" "$Z" "$OUT/through250/prefix.sha256" "$OUT/ram250" 250
cmp "$OUT/ram250/state.csv" "$p/state.csv"
cmp "$OUT/ram250/workspace.csv" "$p/workspace.csv"
```
