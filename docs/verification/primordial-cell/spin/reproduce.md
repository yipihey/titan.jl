# Repeating the molecular-ion checks

Use the [parent setup](../gates/README.md) for the archived Julia
1.12.6 manifest, level lists in `data`, assembled series in `a` and
single-threaded array `ij`. Use solver checkout `1eda8dad` in IV.
Run in the verification checkout from this revision. Use a fresh OUT
and Python 3.12 with assertions enabled. The old tables are deliberate
starting guesses and controls, including the original equilibrium
temperature in the alternate initial guess.

## Check the saved answers

```bash
export PYTHONPATH=test:scripts
f=docs/verification/primordial-cell
g="$f/spin"
root=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292
old="$OUT/prior"
s="$OUT/stage"
mkdir -p "$old"/{light,hot,shared} "$s"/{gradient,analytic,shared-pulse,bench}
for name in light hot shared
do
    gzip -dc "$f/$name.csv.gz" > "$old/$name/results.csv"
done
cp "$f/initial.csv" "$old/light/"
for name in analytic/{results,repeat} gradient/{results,repeat} shared-pulse/results equilibrium hot-terms analytic-terms
do
    gzip -dc "$g/$name.csv.gz" > "$s/$name.csv"
done
cp "$g/gradient/failures.csv" "$s/gradient/"
cp "$g/shared-pulse/initial.csv" "$s/shared-pulse/"
cp "$g/bench/"*.csv "$s/bench/"
python3 -B test/check_ion_equilibrium.py "$root" "$root/ions/equilibrium/targets.csv" "$s/equilibrium.csv" "$data" "$s/equilibrium-forces.csv"
gzip -dc "$g/equilibrium-forces.csv.gz" | cmp - "$s/equilibrium-forces.csv"
python3 -B test/check_ion_spin.py "$root" "$data" "$old" "$s" "$OUT/verified"
gzip -dc "$g/comparison.csv.gz" | cmp - "$OUT/verified/comparison.csv"
for name in forces performance pulse
do
    cmp "$g/$name.csv" "$OUT/verified/$name.csv"
done
```

## Regenerate

Use the same variables and prior data. The independent constrained
calculation uses the corrected thermal free energy. Both thermal
kinetic tests read the same precomputed initial guess. The
illumination experiment reads the actual cloud and pulse checkpoints.

```bash
j="$OUT/regenerated"
mkdir "$j"
python3 -B test/ion_levels.py "$data" "$j/levels.csv"
"${ij[@]}" "$IV/test/test_helmholtz_ions.jl"
"${ij[@]}" test/compare_ion_equilibrium.jl "$root/ions/equilibrium/targets.csv" "$j/levels.csv" "$j/equilibrium.csv"
args=("$a" "$j/levels.csv" "$old/hot/results.csv")
"${ij[@]}" test/common_ion_potential.jl "${args[@]}" "$j/gradient"
"${ij[@]}" test/analytic_ion_potential.jl "${args[@]}" "$j/analytic"
"${ij[@]}" test/test_common_potential.jl "$a" "$j/levels.csv" "$j/gradient/results.csv"
"${ij[@]}" test/test_common_potential.jl "$a" "$j/levels.csv" "$j/analytic/results.csv" analytic
"${ij[@]}" test/ion_shift_terms.jl "$j/levels.csv" "$old/hot/results.csv" "$j/hot-terms.csv"
"${ij[@]}" test/ion_shift_terms.jl "$j/levels.csv" "$j/analytic/results.csv" "$j/analytic-terms.csv"
"${ij[@]}" test/benchmark_ion_response.jl "${args[@]}" "$j/bench"
"${ij[@]}" test/finite_ion_pulse.jl "$j/trace-pulse"
"${ij[@]}" test/finite_ion_pulse.jl "$j/shared-pulse" shared
diff -r "$old/light" "$j/trace-pulse"
python3 -B test/check_ion_equilibrium.py "$root" "$root/ions/equilibrium/targets.csv" "$j/equilibrium.csv" "$data" "$j/equilibrium-forces.csv"
python3 -B test/check_ion_spin.py "$root" "$data" "$old" "$j" "$j/verified"
for name in forces comparison pulse
do
    cmp "$OUT/verified/$name.csv" "$j/verified/$name.csv"
done
```

The [alternative starts](bench/starts.csv) and [failed repeat](gradient/failures.csv)
record the outcomes on this platform. A solve within a few ulps of
the acceptance threshold can differ on other platforms. Check every
failure and missing answer before comparing timings.

## Solver regression

Use the [same commands](../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/ions/kinetic/gates/README.md#reproduction)
from the solver checkout and additionally run
`test/test_rates.jl` and `test/test_eos_unified.jl` with the same
Julia options. The source in `3434a136` and `1eda8dad` is identical
under src. The former was used for the [managed run](gates/current/solver.csv).
Its [energy history](gates/current/conservation.csv) was identical
to that in the parent test. The [54 deuterium cases](../gates/deuterium.csv)
also matched exactly.

The [12,613 solver checks](gates/solver.txt),
[smoke tier](gates/smoke.txt), [262 rate checks](gates/rates.txt),
[148 EOS checks](gates/eos.txt) and 63 workflow checks including exact
managed continuations passed. The [production tier](gates/production.txt)
passed 395 of 399. Four D1 assertions still fail on ABN02 and the
ionization front. All six derivative reports agree with the
[baseline](../../z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292/ions/kinetic/gates/baseline.txt)
after removing timings. This comparison cannot establish the
correctness of the production Jacobian.
