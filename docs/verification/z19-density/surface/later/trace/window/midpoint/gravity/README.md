# Does the discrete gravity work close the energy budget?

The seven-step [comparison](report/window.csv) starts each solver at
Run 57 checkpoint 259 and stops at the exact two-part clock of the
archived step 263, 18,531.08655865237 seconds later. Both use the
[midpoint accuracy check](../README.md), coupled H₂ lines, transient
IR, convection, self-gravity and the same static halo. The runs have
independent adaptive timesteps. Both reject the first proposal and
finish in seven TR-BDF2 steps. No accepted state is adjusted.
These are short diagnostic continuations of the original cloud.

| Measure over the same time | Parent b9157335 | Corrected f9eb08e3 |
|---|---:|---:|
| Signed energy imbalance (erg) | −2.3110e38 | +5.0092e34 |
| Sum of absolute step imbalances (erg) | 3.1450e38 | 6.8086e34 |
| Absolute sum divided by integrated outward work | 7.539e−3 | 1.632e−6 |
| Absolute continuum equation residuals (erg) | 1.1755e40 | 1.2129e40 |
| Central temperature (K) | 46624.125 | 46624.151 |
| Central density (g cm⁻³) | 0.07086641 | 0.07086654 |

The absolute sum falls by a factor of 4,619. The [endpoint differences](report/endpoints.csv)
reach 0.81 K in temperature and 15.85 cm/s in velocity anywhere on
the mesh. The radiation diagnostic worsens by 3.2%. Its separate
energy rows can have large, compensating errors in optically thick
zones. Total conservation alone cannot establish the molecular,
radiation or gas temperature accuracy.

## Locate the imbalance

The [original seven steps](raw/budgets.csv) reproduce the exact
published continuum ledger, clock and global energy terms. The
additional 2- and 4-bin records refine just the original step 265 of
this seven-step experiment. Its index refers to this retry history,
not the original archive. For each accepted step the replay saves
both stage states and both residual vectors with the held line field.
The postprocessor reconstructs the continuum equations without that
field. All 15,600 stage, group and shell rows match individually.

At step 265 the [integrated terms](terms/terms.csv) give +1.97099e38
erg in radiation and −1.97089e38 erg in gas. The solver combines the
thermal and radiation rows in 28 of 100 shells at both stages.
The [stage totals](report/stages.csv) count these combined rows
once. The escaped minus held H₂ term is +1.47e32 erg. The measured
total imbalance is −2.225103e38 erg. The [time integration term](terms/binding.csv)
is −2.225207e38 erg. The largest magnitude contribution comes from
shell 12. The largest fraction of stage mass times sound speed squared
is 0.0370% in shell 15.

## Numerical change

On the fixed sphere, shell mass D contributes half its weight on
each face. For an increment d in shell and enclosed masses the
quadratic part of the discrete self-binding energy is

```text
Q[k](d) = −(G/2) dD[k] (dm[k]/r[k] + dm[k+1]/r[k+1]).
```

The origin contributes no self term. The halo term is linear. Write a
for the initial state, s for the TR endpoint and b for the final state.
The TR midpoint integrates this derivative exactly. In BDF2 the
difference between the binding energy increment and its endpoint
tangent is B Q(b−a) − (1+B) Q(b−s). A 256-bit evaluation of the
binding energies and tangent agrees with the independently evaluated
quadratic expression on all 13 parent steps. The check bounds floating
summation error using the two unreduced quadratic terms.

The new code adds that local amount, divided by stage duration, to
the implicit gas residual. It uses the identity with x = (1+B)s − B a

```text
B Q(b−a) − (1+B) Q(b−s) = B(1+B) Q(s−a) − Q(b−x).
```

The first term is known when building the history. The second term
uses the ongoing Newton trial, so the Jacobian includes both factors.
In a general θ stage the corresponding term is (1−2θ)Q(new−old).
The correction leaves the momentum equation, pressure gradient,
external potential, transport and boundary conditions unchanged.
It applies only to the existing compatible work option on a fixed,
regular Newtonian sphere. Other geometry and grid modes are outside
this experiment.

## A fixed starting state and timestep refinement

Both revisions start independently at the parent window's saved
step 264. Each comparison spans exactly 4,459.241427478907 seconds.
For this test the updated solver takes the same physical intervals
as its parent. This differs from the free seven-step comparison,
where the last two accepted durations change. The [results](report/resolution.csv)
are specific to this interval.

| Substeps | Parent imbalance (erg) | Corrected imbalance (erg) | Parent central T (K) | Corrected central T (K) | Largest shell ΔT between solvers (K) |
|---:|---:|---:|---:|---:|---:|
| 1 | −2.2251e38 | +1.1048e34 | 46289.677 | 46289.705 | 0.5300 |
| 2 | −5.2596e37 | +9.1824e34 | 46295.880 | 46295.885 | 0.1285 |
| 4 | −1.2602e37 | +2.1553e35 | 46297.477 | 46297.478 | 0.0316 |

The largest temperature difference between solvers shrinks by about
four per halving. The [profiles](report/profiles.csv) also compare
each solver against its own four-step solution. For the corrected
solver the one-step differences are 7.77 K in central temperature,
3.15 m/s in maximum absolute velocity difference and 0.106% of
peak IR flux. The corresponding parent differences are 7.80 K,
3.15 m/s and 0.106%. Resolving the discrete gravity error does little
to reduce this timestep dependence. Four steps are a comparator,
with no independent claim to convergence.

### Why the corrected imbalance increases

For the [corrected ledger](corrected/terms.csv) the column
`temporal` reports the binding increment already in the gas rows.
`gravity` excludes it, leaving an accumulated +1.90e33 erg over
four steps. The [thermal residuals](report/corrected-stages.csv)
account for +2.136e35 erg. These sums combine gas and radiation
without double counting. Their largest magnitude per shell and stage
is 1.01e−13 of the local stage mass times sound speed squared or less
at this resolution.

The [outer ten shells](report/envelope.csv) supply +2.117e35 erg
of the signed thermal residual. At 38 of their 40 endpoints, moving
temperature to either adjacent Float64 and reevaluating the EOS
leaves the rounded product of mass and specific internal energy
unchanged. This diagnostic probes resolution. The solver uses
compensated storage and its measured storage gap totals only
1.55e26 erg. Shifting the energy reference by the neutral hydrogen
binding scale changes the inferred imbalance by 2.93e34 erg in
magnitude at the measured mass residual. Neither effect can account
for the full imbalance alone. No accepted state is changed by these
diagnostics.

## Reproduction

Use the [Run 57 environment](../../../../README.md), Julia 1.12.6,
Python, h5dump and h5diff. Export absolute paths to the parent
checkout `PARENT` at b9157335, `SOLVER` at f9eb08e3, `TABLES`,
`RUN` (57) and a fresh `OUT` directory. From the verification checkout

```sh
bash docs/verification/z19-density/surface/later/trace/window/midpoint/gravity/reproduce.sh
```

The script checks the scientific tables byte for byte. The [corrected
step records](split/budgets.csv) cover the isolated refinement.
The solver
[trajectory](native/sequence.csv), [continuum ledger](native/radiation.csv)
and saved trial checkpoints are separate from the managed archive.
Intermediate TR files have no accepted clock and cannot be used as
restart points. Raw residual vectors are machine-native Float64 scratch
files matched to the solver revision and equation layout.

The [corrected timing](native/cost.csv) and [parent timing](../cost.csv)
are single measurements. The corrected process peaked at 6.61 GB with
compilation. Excluding the first solve in each process, six corrected
steps took 119.4 s and allocated 1.60 GB cumulatively. Six parent
steps took 118.3 s and allocated 1.60 GB. These observations do not
establish a speed difference.

Append `gates` to include regression tests. The focused gravity
suite passed 216 checks, the solver suite passed 12,571, and the
workflow suite passed 63. Production passed 395 of 399. The four
prior D1 failures at lines 442, 472, 526 and 532 remain. The cloud
and ionization-front derivative diagnostics match the parent's
reported values. No thresholds were relaxed.

Smoke tests also passed. The two-step Eulerian control gave identical
checkpoint data, explorer profile bytes and conservation rows on both
revisions. Restarting the corrected run in a fresh process after the
initial retry reproduced all six subsequent checkpoints and radiation
records. All 12 restart checks passed.
