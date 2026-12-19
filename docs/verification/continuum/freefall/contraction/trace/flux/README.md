# Why the Newton step stalls at cloud step 166

Starting with accepted step 165, revision 155957e observed the first
six iterations of the trapezoidal stage at its unmodified timestep.
The [largest weighted error](directions.csv) before iteration five was
the Lyman–Werner flux at interface 67. Its derivative along the proposed
step was 6.905274172e−5. A [centred difference](differences.csv) at
2⁻¹⁶ gave 6.905274178e−5. This one directional check does not test the
whole Jacobian.

The [linear residual](linear.csv) of the proposed correction at iteration
five was 7.02e−10 in the free equations. Including the eleven masked
equations gives 0.07733, compared with the starting norm of 7.61e−5.
The main contribution was the [group energy equation](masks.csv)
in shell 4. Its variable was held at 4.61e−20 erg cm⁻³, far above
the positivity guard. The old energy was positive as well. The active
set can freeze a weak equation with a small weighted residual and a
large predicted negative change even in this case.

The shell 4 weighted residual changed from +2.19e−8 to −0.07731032
in the [full trial](search.csv), close to the linear prediction
−0.07731034. Other variables in this equation still moved. The full
line search correctly rejected this direction. After backtracking the
[Cauchy steps](accepted.csv) barely reduced the original norm. This
explains why a successful Krylov solve did not ensure useful progress.
The next test changes only the radiation mask in a separate replay.
It retains the positivity guard, full merit function and tolerances.

Use revision 155957e, Julia 1.12.6 with a single thread and single
BLAS thread. Point ORIGINAL to the intact managed run and TRIAL to
the [step 148 checkpoint](../rosseland/replay/trial-148.h5). The
first command also runs a separate refinement study. Use only local
serialization files from this invocation with the second script,
which lives alongside this report. Run both from the solver checkout.

```sh
julia -O2 --compiled-modules=existing --startup-file=no --project=. \
  scripts/trace_flux.jl "$TABLES" "$OUT" "$ORIGINAL" "$TRIAL"
julia -O0 --compiled-modules=existing --startup-file=no --project=. \
  "$REPORT/trace_mask.jl" "$OUT/flux" "$OUT/masks.csv"
```

The [radiation mask experiment](mask/README.md) compares five retries and three matched endpoints.
