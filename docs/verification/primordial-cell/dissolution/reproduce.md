# Repeating the ion dissolution test

Use the [same prerequisites](../spin/reproduce.md), solver checkout
`1eda8dad`, Julia 1.12.6 and Python 3.12 with assertions enabled.
Run from the verification checkout. Set `a`, `data`, `ij` and a fresh
`OUT` as in the [parent setup](../gates/README.md). Use one thread
per process, including numerical libraries. The inputs include the
archived trace solve as a starting guess and the previous analytic
solution as the control.

## Verify the stored results

```bash
set -eu -o pipefail
export PYTHONPATH=test:scripts
f=docs/verification/primordial-cell
q="$f/dissolution"
root=docs/verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/early292
old="$OUT/spin"
s="$OUT/replay"
mkdir -p "$old/analytic" "$old/shared-pulse" "$s/finite" "$s/dissolution-pulse"
for name in analytic/results analytic-terms shared-pulse/results
do
    gzip -dc "$f/spin/$name.csv.gz" > "$old/$name.csv"
done
cp "$f/spin/shared-pulse/initial.csv" "$old/shared-pulse/"
for name in finite/results finite/repeat equilibrium dissolution-pulse/results
do
    gzip -dc "$q/$name.csv.gz" > "$s/$name.csv"
done
cp "$q/dissolution-pulse/initial.csv" "$s/dissolution-pulse/"
verify_dissolution() {
    python3 -B test/check_ion_dissolution.py "$root" "$data" "$old" "$1" "$1/checked"
    python3 -B test/plot_ion_forces.py "$1/checked" dissolution
    gzip -dc "$q/cells.csv.gz" | cmp - "$1/checked/cells.csv"
    for name in forces.csv pulse.csv acceleration.svg
    do
        cmp "$q/$name" "$1/checked/$name"
    done
}
verify_dissolution "$s"
```

## Recompute from the archived states

Continue in the same shell. The illumination driver reads the same
Run 66 cloud and synthetic pulse as before. The independent equilibrium
driver reads all targets, including the controls with omitted ions.

```bash
j="$OUT/new"
mkdir "$j"
gzip -dc "$f/hot.csv.gz" > "$j/hot.csv"
python3 -B test/ion_levels.py "$data" "$j/levels.csv"
"${ij[@]}" test/dissolution_ion_potential.jl "$a" "$j/levels.csv" "$j/hot.csv" "$j/finite"
"${ij[@]}" test/dissolution_ion_potential.jl "$a" "$j/levels.csv" "$j/finite/results.csv"
"${ij[@]}" test/compare_ion_equilibrium.jl "$root/ions/equilibrium/targets.csv" "$j/levels.csv" "$j/equilibrium.csv" dissolution
"${ij[@]}" test/finite_ion_pulse.jl "$j/dissolution-pulse" dissolution
verify_dissolution "$j"
diff -r "$s/finite" "$j/finite"
diff -r "$s/dissolution-pulse" "$j/dissolution-pulse"
cmp "$s/equilibrium.csv" "$j/equilibrium.csv"
```

For regression checks rerun the [previous analytic, shared pulse,
equilibrium and ion shift drivers](../spin/reproduce.md). The control
tables matched byte for byte here. On other platforms inspect any
difference before drawing physical conclusions.
