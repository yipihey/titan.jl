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

## Subdividing step 189

The one-step repeat starting at 188 reproduced the accepted state
including the next timestep and controller. In the independent
[refinements](189.csv), all 15 [steps](189-substeps.csv) landed on
their assigned endpoints without extra accepted steps. The final time
was exactly 87846516440250.547 s in Float64 for all four cases.

| Intervals | Central T (K) | Central density (g cm⁻³) | Escaped H₂ (erg) | Imbalance / escaped |
|---:|---:|---:|---:|---:|
| 1 | 133.0287 | 6.48778e−20 | 1.387975e46 | 3.805e−5 |
| 2 | 133.2149 | 6.48352e−20 | 1.388143e46 | 9.180e−6 |
| 4 | 133.2724 | 6.48349e−20 | 1.388176e46 | 2.254e−6 |
| 8 | 133.2924 | 6.48355e−20 | 1.388185e46 | 5.631e−7 |

Relative to eight intervals the original central temperature was
0.198% lower, density 0.0652% higher and H₂ abundance 0.00996% higher.
The original escaped energy was 0.0151% lower. The signed energy
imbalance fell by about fourfold with each halving. Central density
changed direction between the last two refinements. Eight intervals
are a comparison point, with no assumption of an exact solution or
a single convergence order for all fields. This local test inherits
all prior errors and cannot validate the full trajectory.

The first call took 365 seconds including compilation. The following
14 calls took 107.2 seconds combined and cumulatively allocated 1.79 GB.
This allocation count measures memory traffic, not peak resident memory.
The [endpoint hashes](189.sha256) identify the four replay outputs.
They must never be substituted for the continuous checkpoints.

The [all-shell comparison](189-fields.csv) uses eight intervals as
reference. The largest temperature difference was 0.277 K. The
largest fractional differences were 0.208% for temperature and
0.0820% for density. The maximum change in turbulent speed was
0.268 cm s⁻¹, 3.47% of the reference peak, which was only 7.73 cm s⁻¹.
These quantities have different relative sensitivities.

```sh
python3 -B scripts/compare_cloud_states.py "$OUT/bins-8.h5" "$OUT/bins-1.h5" > 189-fields.csv
```

## Subdividing step 201

Repeat the commands above with step 201, starting from 200 and
using a fresh directory. The one-step replay reproduced the original
state and controller exactly. All [15 accepted steps](201-substeps.csv)
hit their requested endpoints. The final clock was 123704660073468.86 s.

| Intervals | Central T (K) | Central density (g cm⁻³) | Escaped H₂ (erg) | Imbalance / escaped |
|---:|---:|---:|---:|---:|
| 1 | 128.1071 | 3.71534e−18 | 7.087046e45 | 2.757e−4 |
| 2 | 128.2962 | 3.72506e−18 | 7.085761e45 | 6.820e−5 |
| 4 | 128.3571 | 3.72810e−18 | 7.085443e45 | 1.690e−5 |
| 8 | 128.3777 | 3.72897e−18 | 7.085364e45 | 4.192e−6 |

Despite a 44.7% density increase over 2.10 final free-fall times, the
[original central density](201.csv) was 0.366% below the eight-part
value. The original central temperature was 0.211% lower and the H₂
fraction was 0.0177% higher. The [largest fractional differences](201-fields.csv)
across all shells were 0.438% in density and 0.211% in temperature.
Between four and eight intervals these fell to 0.0282% and 0.0167%
using the four-part solution as denominator. The original escaped line
energy was 0.0237% higher than with eight steps. The last digit of its
eight-step sum differs by one Float64 unit between an ordered sum and a
compensated sum.

The first call including compilation took 356 s. The 14 subsequent
calls took 173.6 s and allocated a cumulative 4.00 GB. The [hashes](201.sha256)
identify the four final states. The local agreement and the [larger
accumulated sensitivity earlier](../nested/time/README.md) are
compatible. This replay starts from one common state and cannot bound
the accumulated error of the collapse. No time limit was changed.
