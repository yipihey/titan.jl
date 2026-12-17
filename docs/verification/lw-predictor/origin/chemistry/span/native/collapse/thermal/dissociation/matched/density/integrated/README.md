# Checking the integrated Lyman–Werner solver

[Measured differences and costs](results.csv) · [Saved replays](integrated.tar.xz) · [Prototype and controls](../angles/README.md)

The solver at fe3be015bff6e7c7f45a4fc8ef4a31a29c8a448f implements
the angular correction for fresh and reused local matrices. It includes
the [additional gas energy test](../checked/README.md) from 204d15a4.
The only input change is `solver.precond_lw = true`. This changes the
right preconditioner. The nonlinear equations, tolerances and error
estimator stay in force. The option defaults to false. These are
independent one-step replays from Run 88 at the original accepted
durations. No checkpoint in the live trajectory was replaced.

| Step | Original GMRES | Integrated GMRES | Integrated Newton | Warm step (s) |
| --- | ---: | ---: | ---: | ---: |
| 108 | 1,535 | 25 | 10 | 10.03 |
| 109 | 820 | 27 | 10 | 9.65 |
| 114 | 1,051 | 27 | 10 | 9.70 |

The first call took 320.60 s including compilation inside the step.
The process peak was 6.57 GB including compilation. At 109 the original
managed step took 39.03 s. Compilation, machine load and the gas test
differ. The work comparison excludes any earlier rejected proposals.
It cannot predict performance over the full collapse. The dense reduced
solve is particularly worth checking at higher spatial resolution.

## How closely do the two implementations agree?

The prototype used a cold exterior and computed face work explicitly.
The integrated path evaluates the configured incident intensity and
uses the solver's face work and optical depth helpers. The extra gas
test is active. These are distinct implementations. The data do not
isolate the contribution of each arithmetic change.

The initial state, accepted intervals including the low clock part,
solver counts, time error estimates, H₂ stage records, conservation
records, radiation midpoint records and outgoing IR ray histories
match the instrumented prototype exactly. Temperature, density, velocity,
chemical and nuclear abundances, level populations and all positive-radius
masses match exactly. The two native calls at 109 match in every endpoint
HDF5 dataset and attribute, including the integrator history.

An exact cross-implementation comparison did detect the differences
recorded in the table. E and F columns give the maximum absolute gap
divided by the reference peak magnitude in the named group. E₁ includes
the low part of the IR energy. The largest E₃ gap is 1.981e-11 of peak.
The radiation budget columns compare signed and absolute errors relative
to their respective prototype values. At 108 the solved inner mass
differs by 1.332e-256 g. The radius is exactly zero. Subtracting this
boundary mass from the enclosing mass leaves the first shell mass
unchanged in Float64 in both implementations. The audit checks that
identity and records the gap without applying a numerical floor.

These comparisons test implementation fidelity. The independent
fixed-material radiation checks in the prototype study apply to the
prototype stages. A full accuracy assessment still needs convergence
in time and space and verification when LW dissociation affects H₂.

## Reproduce

Follow the [prototype setup](../angles/README.md) through extraction of
the retry and angles archives. Keep the same Bash shell and environment.
Set W to the solver checkout at the revision above. The analysis scripts
run from the verification checkout. Use an existing verified table tree
at LIT and a single thread for Julia and numerical libraries.

```bash
here="$d/integrated"
(cd "$here" && shasum -a 256 -c archive.sha256)
tar -xf "$here/integrated.tar.xz" -C "$root"
audit=(python3 -B test/check_angle_cloud_step.py "$r/suite" "$root/angles/matched")
"${audit[@]}" "$root/integrated/runs" | cmp - "$here/results.csv"

test "$(git -C "$W" rev-parse HEAD)" = fe3be015bff6e7c7f45a4fc8ef4a31a29c8a448f
work=$(mktemp -d)
julia --startup-file=no -t1 --compiled-modules=existing --project="$W" \
    test/angle_cloud_step.jl "$r/suite" "$LIT" "$work/steps" 109 108 114 109
"${audit[@]}" "$work/steps"
```

New runs report their own wall times and peak resident memory in bytes.
