# Reusing the angular response in the full Newton check

The LW [partition trial](../response/README.md) spends 291 of 340
GMRES iterations checking the joint equations after correcting
the band. The correction has already computed the derivative
of angular transport with respect to LW energy in each shell.
The original band preconditioner omits that nonlocal response.

## Method

In the isolated experiment, let B denote the band approximation,
D the angular contribution to the group 3 Jacobian, U injection
into the energy and flux rows, and V extraction of the fractional
energy unknowns. Compute Y = B⁻¹UD and factor I + VY once per
check. Given the original preconditioned vector z, return

    z − Y (I + VY)⁻¹ Vz.

This is the Woodbury inverse for B + UDV. D comes from the
last restricted solve and can be approximate. GMRES still uses
the full derivative of the original equations for each product.
The joint check still tests the candidate before applying a
correction. The new preconditioner never changes a tolerance,
discards a row or decides whether to accept a step.

In this test the reduced matrix is 100 × 100. Constructing Y
costs 100 solves with the existing band factors per check and
stores 100 full vectors. Its cost grows with grid size. This
experiment is limited to the Eulerian grid, reflecting origin,
specified radiation bath and fresh unscaled preconditioner used
here. A general implementation needs to handle active bounds,
factorization failures and other boundary conditions.

## Step 171

| Work | Original partition | Angular preconditioner |
|---|---:|---:|
| Material predictor GMRES | 49 | 49 |
| Joint check GMRES | 291 | 27 |
| Extra derivative evaluations for verification | 0 | 9 |
| Total IR calls | 866 | 611 |
| Step timer including compilation (s) | 480.69 | 466.04 |
| Compiler time in step timer (s) | 405.31 | 407.87 |

Each of the [nine directions](trial/directions.csv) took three
iterations. Independently applying the original Jacobian to each
returned direction gave a maximum weighted linear residual of
2.10 × 10⁻⁶ relative to the incoming residual, below the requested
10⁻⁵. This linear tolerance is distinct from the nonlinear 10⁻⁶
acceptance test. The extra product in each check explains the
difference between the [264 saved iterations](audit/work.csv)
and 255 saved IR calls.

The [decoded checkpoints and stage data](audit/matched.csv) agree
exactly, including the controller, angular histories and H₂
escape. The unused direction norms can differ. The measured
timers are dominated by compilation. Subtracting compilation
gives 75.38 and 58.17 s, a preliminary estimate from one step.
This trial is separate from Run 66.

The [nine-step comparison](interval/README.md) isolates the
cost after compilation and checks every accepted state.

## Reproduction

Use the [parent setup](../README.md#reproduction) for the pinned
environment, reference checkpoint 170 and original inputs.
The [independent control](../response/control) has the same
predictor and the original joint preconditioner.

```bash
d="$v/preconditioner"
export PYTHONPATH=test:scripts
python3 -B test/check_lw_endpoint.py - "$d/trial" "$OUT/updates171.csv"
python3 -B test/check_lw_partition.py --work "$d/trial" "$OUT/work171.csv"
cmp "$d/updates.csv" "$OUT/updates171.csv"
cmp "$d/work.csv" "$OUT/work171.csv"
"${j[@]}" test/check_lw_preconditioner.jl "${inputs[@]}" "$prior" \
    "$v/response/control" "$d/trial" "$OUT/angles171"
diff -r "$d/audit" "$OUT/angles171"
```

To generate the trial in a fresh process and compare its step
record, run the following commands. Repeat the verification with
the new trial directory. Timing and memory use may differ.

```bash
"${j[@]}" -L scripts/lw_angular_preconditioner.jl scripts/cloud_lw_partition.jl \
    "${inputs[@]}" "$prior" "$OUT/angular" 171
cmp "$d/trial/steps.csv" "$OUT/angular/steps.csv"
```
