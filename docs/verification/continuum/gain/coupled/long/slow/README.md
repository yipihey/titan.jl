# Resolving the pressure-supported contraction

In the [spectral run](../README.md) the central density rose by
44.7% in step 201. This step spans 2.10 central free-fall times
when evaluated at its endpoint. A stable implicit step can exceed the
free-fall time of a pressureless sphere in a supported flow. That
fact cannot establish time resolution of the chemistry or dynamics.

The [moments](moments.csv) below use the shells before the first density
crossing of half the central value. Forces are radius and dual-mass
weighted and divided by the magnitude of the gravity moment, as in the
earlier analysis. Pressure includes turbulent pressure. Positive values
are outward. Mach is the largest zone-centred speed divided by the local
EOS sound speed within this region. The last column uses the two
successive accepted central densities.

| Step | Shells | Δt / t_ff | Pressure | Net | Max Mach | Density increase |
|---|---:|---:|---:|---:|---:|---:|
| 189 | 81 | 0.677 | 0.9921 | −0.0540 | 0.0776 | 35.8% |
| 197 | 75 | 1.031 | 1.0026 | −0.0293 | 0.0554 | 38.0% |
| 201 | 73 | 2.098 | 1.0004 | −0.0107 | 0.0360 | 44.7% |

The net includes advection, viscosity and radiation. Near cancellation
of the pressure and gravity moments can coexist with an inward net
force. At 201 advection contributed −0.0111. The [density maximum](centre.csv)
is in shell 60, but the centre is 99.1% as dense. Its offset in shell
index alone overstates the density contrast.

Through step 201, 3.920 Myr, the solver spent 2,699 seconds in step
calls including compilation and retries. There were 10,861 GMRES
iterations, 12 Newton rejections and 12 error rejections. The signed
sum of recorded energy discrepancies was +8.744e42 erg. The sum of
their absolute values was 1.358e43 erg, compared with 2.223e47 erg
escaping in H₂ lines. These are reductions of the ledger, and do not
test the physical closure or establish a protostar.

Use the input and runtime in the parent report. Run the analysis from
185d86f or later. To test the time integration at 189, use the driver
in 9d68f35 and point SOLVER at 601792e. The one-bin check must reproduce
the full accepted state and controller before any subdivision. Each
subdivision starts from checkpoint 188 and retains the same physical
model. Rejected steps can increase the number of calls. Inspect the
actual durations in substeps.csv.

```sh
python3 -B scripts/force_window.py "$RUN" 178 201 > moments.csv
python3 -B scripts/cloud_centre.py "$RUN" 178 201 > centre.csv
julia -O2 --compiled-modules=existing --project="$SOLVER" --startup-file=no \
  scripts/refine_cloud_step.jl "$TABLES" "$RUN" "$OUT" 189 1 2 4 8
```
