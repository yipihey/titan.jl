# Cost of the continuous control after step 194

The unmodified a120310 run used 1,558 seconds of wall time to advance
7.513 years across 91 [accepted steps](solver.csv). The first five
advanced 2.598 years. The remaining 86 advanced 4.915 years. This
interval took 10,774 GMRES iterations, 34 Newton rejections and zero
error rejections. All steps used TR-BDF2. The maximum accepted normalized
error estimate was 2.85e−5. That estimate cannot measure the accuracy of
the weak radiation groups.

At [step 285](diagnostics.csv), the elapsed time was 4.33472368 Myr.
The [central shell](centre.csv) had temperature 1,390.5 K and density
1.2150e−15 g cm⁻³. Its instantaneous convective heating and H₂ loss were
36.29 and 35.49 erg g⁻¹ s⁻¹ respectively. The maximum density in the
recorded profile was 2.4704e−15 g cm⁻³ in shell 42. No protostar was
identified.

The [control ledger](conservation.csv) reports −2.2295e40 erg of net
imbalance against 1.2652e43 erg of escaping H₂ energy (−0.1762%).
It retains the initial version of the inflow work accounting.
The [line stages](h2_stages.csv) are those of the continuous control.
The [alternative radiation solver](../../contraction/trace/flux/mask/README.md)
was evaluated separately. All [checkpoint hashes](checkpoints.sha256)
refer to the control directory.

To reproduce, use the continuation from the preceding interval. Select
steps 195 through 285 inclusive from each managed history and run
`python3 scripts/cloud_centre.py "$RUN" 195 285` for the profile summary.

The [remaining control budget](budget/README.md) includes a backward Euler fallback and the final checkpoint.
