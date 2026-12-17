# Chemical timescales in the first 21,745 years

The [100,000-year continuation](span/README.md) compares two adaptive
schedules and tests a faster LW predictor and first-face force resolution.

[Summary](results/summary.csv) · [History](results/history.csv) ·
[Final shells](results/shells.csv) · [Differences](results/differences.csv) ·
[Electron sources](results/sources.csv)

This [extension of the LW and IR study](../refine/README.md) asks
whether the physical timestep resolves recombination. All schedules
start at the same [Run 63 input](../README.md) and end at exactly
686220068767.8322 s on the two-word clock. They have 100 Lagrangian
shells from the origin, the static halo, finite H⁻ and H₂⁺, six
continuum groups and separate H₂ line transport. All keep the same
weak-LW stopping rule. This is the blue cloud at z = 19. The
calculation uses a prescribed outer speed, stationary angular closure
with moment storage, and no convection or turbulence. It is a component
test. The continuous Population III simulation remains outstanding.

## Experiment

F8, F16 and F32 use 8, 16 and 32 equal subdivisions of each of the
two earlier intervals. The first interval ends at 42888754297.98951 s.
Both intervals halve together. F8 uses 17 steps, including one extra
clock rounding step with no Newton corrections. The filenames use ir8,
n16 and n32. F8 is the archived solver 11f27233 run. All new runs
use 12000331 with the block insertion change checked against ir2.

For the other runs, take the original 2 × 10⁶ s step to estimate the
initial rate. Retain the [moving controller](../../../../../test/ion_clock.jl)
and its stored rate and add three quantities to its maximum across
shells. They are the absolute changes in log electrons per gram, log H₂
molecules per gram, and the fraction of D nuclei in HD. Nuclei per gram
are conserved, so log ratios equal those for abundances per H nucleus.
Using density alone would also measure compression. Using log HD near
its trace initial abundance would force small steps for negligible
transfer of the D reservoir. We check actual HD differences separately.
Logarithmic controls on electrons and H₂ require positive abundances.
This early-cloud test cannot establish a trace-species policy during
photodissociation or ionization.

The same cap applies to these changes and to pressure, temperature,
density and work in units of initial pressure times volume. The next
duration uses the faster of the measured change rate and the mechanical
predictor. The target change is the cap divided by √2, allowing for a
rising rate before the hard acceptance test. With fixed rates, this
lies halfway in log space between a full step and a retry at half the
step. The cap sequence starts with the numerical value of the native
time error target, 0.005, and tests two successive doublings for cost
and sensitivity. A change limit and a time truncation error have
different meanings. These experiments retain backward Euler.

## Why electron fraction matters

In the C10 central shell, the electron fraction fell by 3.37191 × 10⁻⁵.
The effective atomic H ionization and recombination integrals were
+8.60865 × 10⁻⁶ and −4.22770 × 10⁻⁵ per H nucleus. Their net accounts
for 99.85% of that decline. Rebuilding the reaction terms at the actual
accepted states gives the following charge identity.

```text
Δx_e = H + D + He + ions + minus
```

H and D are the net atomic rates integrated using the implicit endpoint.
He sums the two helium ionization stages. Adding the positive-H and D⁺
balances cancels the H–D charge exchanges. The molecular term includes
mutual neutralization and dissociative recombination. H₂⁺ transfer is
internal to the positive-H inventory. The final term subtracts the
change in negative charge stored as H⁻. The source table reports gain
and loss as positive magnitudes, and H as their signed difference.
The Julia replay rebuilds rates using the solver kernels and checks
the reconstructed ions. A separate Python calculation checks the
recorded change against the two nuclear inventories, rate sum and
residual budget. These checks establish implementation consistency. Atomic rate
coefficients still need independent validation.

For a diagnostic, represent a single measured electron change by
x′ = −K x² with K constant over that step. For starting fraction a and
ending fraction b, backward Euler implies K Δt = (a − b)/b². The
analytical increment in 1/x then exceeds the numerical increment by
(a − b)²/(a b²). The proxy column sums these differences in a shell and
multiplies by its final electron fraction. For pure recombination at
fixed K this gives the exact fractional excess of the numerical
endpoint over the analytical one. Here K is fitted separately to each
step, so the proxy is an estimate, unsuitable as an independent bound
or as a state correction.

## Temporal convergence

Backward Euler has first-order global error in the smooth limit.
Extrapolating the central electron fraction as twice F32 minus F16
gives 6.6133832364 × 10⁻⁵. Using F16 and F8 instead shifts this by
0.0248% of the finer estimate. The measurements below are signed
differences from the finer estimate. They isolate neither spatial error
nor uncertainties in the physical model.

| Schedule | Steps | Newton corrections | Central difference | Recombination estimate |
| --- | ---: | ---: | ---: | ---: |
| F8 | 17 | 185 | 1.438% | 1.456% |
| F16 | 32 | 318 | 0.732% | 0.745% |
| F32 | 64 | 559 | 0.366% | 0.377% |
| C20, cap 0.02 | 31 | 326 | 0.455% | 0.467% |
| C10, cap 0.01 | 60 | 603 | 0.226% | 0.236% |
| C5, cap 0.005 | 119 | 1,103 | 0.110% | 0.119% |

Every adaptive step had its largest measured change in electron
fraction. All runs reached the endpoint without retries. F16 and C20
cost nearly the same, but C20 reduces the central bias by 38%. C10 uses
7.9% more Newton corrections than F32 and also reduces that bias by 38%.
Work counts corrections over all line passes. Elapsed time depends on work per correction.
The relative difference column in the summary uses the central
extrapolation. In the radial differences table the denominator is
instead the maximum of the right profile, which can occur elsewhere.

Between C10 and C5 the maximum absolute H₂ fraction difference is
3.12 × 10⁻⁸. The largest temperature difference is 1.83 × 10⁻⁴ K in
shell 84. There the HD fraction differs by 2.20 × 10⁻⁵ of all D
nuclei, or 0.228% of the peak C5 HD fraction. LW energy density differs
by 0.168% of its peak. The largest integrated forward dissociation
loss on C5 is 1.02 × 10⁻¹² of H nuclei or less. In this regime chemical
timestep accuracy warrants more attention than resolving still smaller
LW defects.

Use C10 as the working early-cloud comparison and C5 for refinement.
C20 is already close to a 0.5% central bias in this short interval.
C10 leaves more margin at roughly half the work of C5. The effective
recombination estimate tracks this case but has no guarantee through a
change of dominant species or source. This test does not establish the
required timestep for a luminous protostar. The experimental controller
and its native initial duration are confined to this study. No
production default changes.

## Explorer and reproduction

From this verification checkout, the following command serves only the
checked comparison on loopback. Add the flag to a normal explorer
command to show the link alongside existing runs. The server pins the
rendered page by [SHA-256](replay.sha256) and exposes no raw checkpoint
paths. The standalone verification also writes an offline HTML copy.

```sh
bin/titan explore --cloud-chemistry
bash test/verify_ion_chemical_clock.sh "$OUT"
bash test/verify_ion_chemical_clock.sh "$COLD" "$IR" "$TABLES"
```

Use fresh directories and the parent study's dependencies. The first
verification checks both [cloud](cloud.tar.xz) and [tight](tight.tar.xz)
archives, regenerates the tables, and checks the rendered HTML.
The optional cold test needs the solver Git repository and original
H₂ and CIA tables. It extracts the exact revision and manifest, checks
the controller with synthetic perturbations, rejects a restart under
a changed cap, repeats step 60 of C10 and rebuilds all three electron
source tables from native checkpoints.

For a new experiment use the single-thread environment from the
verification script. Keep each output directory and its adjacent
startup directory free until the run finishes. The first step is moved
into the same history on successful completion. An extra final argument
to the adaptive driver resumes from a completed checkpoint in a fresh
output directory.

```sh
j=(julia --startup-file=no --compiled-modules=existing -O1 -t1 --project="$COLD/solver")
args=("$COLD/parent/base/initial" "$TABLES")
mkdir "$NEW"
for n in 16 32; do
    "${j[@]}" test/ion_origin_refine.jl "${args[@]}" "$NEW/n$n" "$n" 4.288875429798951e10 6.862200687678322e11
done
for cap in 0.02 0.01 0.005; do
    name=$(python3 -c 'import sys;print("c"+str(round(float(sys.argv[1])*1000)))' "$cap")
    "${j[@]}" test/ion_chemical_clock.jl "${args[@]}" "$NEW/$name" "$cap" 6.862200687678322e11
    "${j[@]}" test/ion_electron_sources.jl "${args[@]}" "$NEW/$name" "$NEW/$name-src" "$cap"
done
PYTHONPATH=test:scripts python3 -B test/check_ion_chemical_clock.py "$COLD/parent" "$NEW" "$NEW/results"
```

Numeric column units are cgs. Time and its low word are seconds.
Mass is cumulative gas mass in grams at the outer face of each shell.
The shell and differences tables use fractions per H nucleus for
electrons, H⁻, and nuclei in H₂ and H₂⁺. HD and D⁺ fractions use D
nuclei. The differences table uses the largest absolute discrepancy
and the peak magnitude of the right profile for normalization. The
history's whole column is the signed energy imbalance divided by the
initial thermal scale for that step. L and applied are H₂ line powers
in erg/s. Their time integrals appear as escaped and applied in the
summary. The defect, thermal and forward columns follow the
[parent definitions](../refine/README.md).
