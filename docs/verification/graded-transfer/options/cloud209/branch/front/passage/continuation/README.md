# Run 111 through the molecular transition in shell 66

Run 111 branched from Run 110 at step 954 on the same 209 shells and
solver f441d875c83bb8623efc64991b166d2cfa9cf7f8. Only dterr_rtol
changed, from 0.0003125 to 0.00125. The first accepted step had the
same duration and physical state. Start timing at its end (955) to
exclude compilation. This is a short experimental comparison.

The [samples](samples.csv) use x_chem[2,66] from every saved state,
including steps limited by temperature. Radii are in cm, temperatures
in K. For each threshold the [work table](crossings.csv) counts
complete steps through the first output at or below that abundance.
The interpolated crossing time uses both ends of the accepted step.
All times are in seconds since step 955 except wall times, which use
the solver timer. The two runs shared the laptop. Run 110 step 963
includes a 0.33 s pause for tests.

| x(H₂) | Run 110 crossing | Run 111 crossing | Run 110 wall | Run 111 wall |
|---:|---:|---:|---:|---:|
| 0.15 | 3568 | 3568 | 967 | 523 |
| 0.10 | 5102 | 5110 | 1177 | 667 |
| 0.05 | 6932 | 6942 | 1681 | 966 |

At 0.05, the sampling brackets overlap (6777–7003 and 6637–7122).
The estimated 10 s offset is unresolved. The 42.5% reduction in
measured wall time comes mainly from fewer steps (23 to 13) and
H₂ transfers (97 to 57). Both runs rejected one error estimate.
Cumulative allocations fell from 20.96 to 11.40 GB, with process
peak RSS of 3.53 and 3.58 GB. Garbage collection took about 0.13%
of elapsed solver time in both. These counters cannot measure
memory bandwidth costs. An equal-clock comparison is still needed
for the temperature, chemistry, shock and energy errors.

## Reproduction

Use the original run directories and allocation observer histories.
The prefix verifier checks the branch at step 954 and pins through
984. Use fresh output paths. The SHA-256 of the original prefix
manifest was 267b105f37b5bc6c730a1d525d903b77ed987d8d45a182aad14225407d1f6ca9.

```sh
python3 -B scripts/cloud_prefix.py "$run111" 984 "$prefix" --parent "$run110" --trial-rtol 0.00125 --extend
PYTHONPATH=scripts python3 -B docs/verification/graded-transfer/options/cloud209/branch/front/passage/continuation/measure.py "$run110" "$obs110" "$run111" "$obs111" "$out"
```
