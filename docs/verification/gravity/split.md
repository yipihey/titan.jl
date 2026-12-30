# Experimental Eulerian gravity work partition

This opt-in numerical experiment addresses excess specific cooling in fast,
cold inflow when the entire [gravity work discrepancy](README.md) goes
into heat. It applies only with compatible_gravity_work and all of its
existing restrictions. It is off by default and omitted from canonical
input when off. Set both compatible_gravity_work and split_gravity_work
to true in the hydro section for a separate research trajectory.

At each interior face let D be the signed residual power from flux-based
binding transport plus gravitational force work, u the stage velocity and
c² the mass-weighted average of adjacent squared gas sound speeds. The
weights correspond to the two half-cell masses carried by the face.
Choose a momentum residual F and gas energy residual Q that minimize

    F² + (Q/c)²   subject to   u F + Q = D.

The acoustic speed converts thermal power into force units. This choice of
norm is a numerical hypothesis. Its solution F = u D/(u²+c²) and
Q = c² D/(u²+c²) uses no Mach threshold or fitted coefficient. At rest,
both flux and force work vanish. At high Mach number the partition places
most of the correction in momentum, reducing the demand on the small
internal energy reservoir. The thermal part still gives equal specific
power to both adjacent cells. The time-discrete binding corrections are
unchanged. The explorer gravity and net acceleration include −F/M, where
M is the face mass. This operator can change infall speeds and shock
structure even when it improves global energy accounting.

## Reproduction

Use Julia 1.12.6 with docs/verification/abn02-manifest.toml as Manifest.toml.
S is the screened 209-zone experiment at 9dabf9be with checkpoint 7214
and its original boundary. The replay verifies both file hashes. LIT
points to the original H2 and CIA inputs. OUT must be a new path.

    export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
    export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
    julia --project=. --startup-file=no --gcthreads=1 --compiled-modules=existing test/test_gravity_work.jl
    julia --project=. --startup-file=no --gcthreads=1 --compiled-modules=existing scripts/research/split_precursor.jl "$S" "$LIT" "$OUT"

The recorded run included both scripts in that order in one process.
Tests cover hydrostatic equilibrium, compression, expansion, shock,
Jacobian, energy, configuration and explorer diagnostics. The replay
uses one full step and two half steps from identical state. It requires
both H2 stages to meet the configured tolerance and exact endpoint
checkpoint round trips. These are sensitivity tests, not restarts for
the primary trajectory. The input is already cold. Further tests must
begin before the temperature decline, span accretion shock passage and
check resolution dependence before any production recommendation.
