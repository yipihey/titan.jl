# Run 98 surface radiation and envelope energy

The [step 1043 and 1049 replays](retry/README.md) identify the
gas energy checks behind the high iteration counts and test a
change in radiation arithmetic with the same incident CMB.

[Boundary replay](step790.csv) · [Profiles](profiles.csv) · [Uniform bath](uniform.csv) ·
[Stage fluxes](background.csv) · [Outer ten shells](surface.csv) ·
[Full ledger](summary.csv) · [Shells](zones.csv) · [Reference comparison](reference.csv)

The [density storage replay](density/README.md) follows up on the
envelope mass discrepancy and checks the effect on gas energy and work.

## Does the CMB drive the error?

Keep the incoming 54.5 K radiation and allow signed departures everywhere.
The measured surface flux is outward. Almost all the local IR energy density
at the surface comes from the background. Both statements can hold because
an isotropic intensity has zero net flux in the cloud frame.

Run 98 starts with a fixed spherical mesh, a reflecting origin and an
inflow at −2.94748 km/s. At step 790 the radial light crossing time to
the cloud edge at 2.682e20 cm is 283.46 years. The first positive
`has_protostar` flag at step 576 precedes this sample by 299154.82 s
(3.46 days). Emission since the flag cannot physically have reached the
surface from the centre. Earlier emission and local sources are possible.
The flag is a diagnostic and the time comparison is a physical constraint.
It does not establish numerical causality or identify where the photons
originated. The separate H₂ line calculation uses a steady transfer
approximation and records its own signed escape. The continuum timing
argument cannot validate that approximation.

At 790 the gas is at least 262.84 K, with 873.23 K at the outer shell.
The outer IR energy fraction above the bath is 9.241e−12. Shell 32 has
1.316e6 times the bath energy density. No sampled shell at any of the
eight saved times falls below the CMB in temperature or group 1 energy.
The profile calculation includes the low part of each IR energy.
The stage table uses the rounded energies used in the pressure term.

### Frame and boundary

The solver at `c65077b5` reproduced the entire archived step 790
checkpoint from 789 with the original controller. The outer row uses
the following terms at the endpoint, all in erg cm⁻² s⁻¹, positive out.

| Term | Flux |
| --- | ---: |
| Comoving IR flux | +0.0262317267273370 |
| Advection with incoming gas | −0.0196737840949009 |
| Pressure work | −0.00655792803181542 |
| Group edge correction | 0 at this precision |
| Net in the cloud frame | +1.460062072883e−8 |
| Angular transport target | +1.460062072759e−8 |

The incoming hemispheric flux magnitude for an isotropic bath is
cE/4 = 500.2623 erg cm⁻² s⁻¹. The outgoing hemisphere almost balances it.
At initialization the comoving flux is already +0.0262317121265345
from the first order motion of the gas through a uniform bath.
Interpreting that flux directly as escaping luminosity would be misleading.

The check reconstructs the flux as F₀ + u·edge + u E_bath + u f E,
where f is the radial Eddington factor. The group edge term uses
T(dE_bath/dT)/3 − 4E_bath/3. The area-weighted difference from the
angular power, divided by area, reproduces the boundary equation exactly.
This measures agreement within the discretization. The two calculations
share source terms. Neither this check nor step refinement establishes
the absolute accuracy of a signal so much smaller than the background.

In `src/hydro/ResidualAssembly.jl`, the transient IR sweep already
subtracts background absorption from emission. Incoming rays have zero
*excess* and the pressure closure restores the bath. An imposed lower
bound on energy would overwrite deficits in cooler matter. A gas
temperature floor would require an explicit energy source. A change of
variables to better preserve small departures could retain the measured
incoming flux and energy ledger. There is no evidence for a floor here.
At 54.5 K the lower LW edge of 11.2 eV is about 2385 kT. The thermal
CMB has negligible direct LW intensity. The [hot core LW test](../matched.md)
addresses radiation produced by the cloud.

### Can a uniform floor replace the incident field?

A constant background can be removed analytically from the unknown
intensity. For a fixed isotropic bath B write I = B + D. The physical
source for D is emission minus extinction times B, and the incoming
boundary value of D is zero. Both signs of D are required. The transient
IR sweep uses this representation. A floor would instead change the
energy balance wherever the medium absorbs more than it emits.

The [sphere check](../../../../../../../test/check_signed_cmb.jl)
prescribes radius, extinction coefficient and bath intensity all equal
to one. The source function is 1 + d. A ray travelling distance s from
entry has D = d (1 − exp(−s)). Integrate the exact stationary profile
over each half chord, then advance the reconstructed transient solution
by 0.0001, 1 and 10000 light crossing times. A stationary solution must
survive every choice of interval. The [45 cases](signed.csv) check
both angular histories, zero change of stored energy, and balance of
the integrated material source with net luminosity. This is a static
transfer benchmark with prescribed coefficients and no gas update.

The exact net luminosity divided by incident luminosity is the integral
of 2μ d (1 − exp(−2μ)) over μ from 0 to 1, or d (1 + 3 exp(−2))/2.
With d = −0.5 the ratios for 8, 32 and 128 shells are −0.353428,
−0.351718 and −0.351522. The continuum limit is −0.351501.
The positive case reverses the sign. At d = ±1e−11, the finest grid
recovers ±7.03043e−12 against ±7.03003e−12 analytically. The exact
bath yields zero. All 406 checks passed.

The last column integrates the energy that clipping each shell to a
minimum of B would add once, divided by the uniform bath energy in
the entire sphere. It reaches 0.23636 on the 128-shell cool test.
It is a counterexample to clipping, separate from the Run 98 measurements.
No floor was applied in the solver.

To reproduce, set T to the solver checkout at
`d0c47ef65f60129d6f9c8893342c7efa6c802cb4`. The sweep used here is
identical to the one at Run 98 revision `c65077b5`. Use Julia 1.12.6
from the verification root with the solver environment instantiated.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
w=$(mktemp -d)
a=docs/verification/infrared-recovery/cloud/transfer/precision/ledger
julia --project="$T" --startup-file=no --compiled-modules=existing -t1 test/check_signed_cmb.jl "$w/signed.csv"
cmp "$a/signed.csv" "$w/signed.csv"
```

### Later surface check at step 969

The [second replay](step969.csv) reproduced the complete saved state
after advancing 334.52826796 s from 968. The endpoint flux in the
cloud frame is +1.46007158729e−8 erg cm⁻² s⁻¹. The moment and angular
results differ by 1.28e−19 in the same units. Each hemisphere carries
about 500.2623 erg cm⁻² s⁻¹ from the nearly isotropic background.
The signed remainder is only 2.92e−11 of the incident magnitude.
The shared equations make this an internal consistency check.
The absolute physical accuracy of the remainder is unverified.

The [profiles](profiles969.csv) include both stored words for the IR
energy. The outer fractional excess over the bath is 9.241e−12.
Shell 32 has 1.314e6 times the background energy density. Only
4.0154 days have elapsed since the first protostar flag, compared
with 283.46 years for light to travel from the center to this boundary.
The coldest shell is at 262.84 K. A hard 54.5 K gas or radiation
floor would be inactive in this state. Replacing the incoming
hemisphere with a floor would also change the boundary problem.

To check both surface snapshots, run the following in Bash from
the verification root. The [later inputs](surface969.tar.xz) include
the two HDF5 states, boundary, configuration and time history through
969. The Python check uses the previously archived cloud for its
initial and earlier snapshots.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
a=docs/verification/infrared-recovery/cloud/transfer/precision/ledger
(cd "$a" && shasum -a 256 -c inputs.sha256)
w=$(mktemp -d)
tar -xJf "$a/run98.tar.xz" -C "$w" sample
tar -xJf "$a/surface969.tar.xz" -C "$w"
(cd "$w/sample" && shasum -a 256 -c inputs.sha256)
(cd "$w/surface" && shasum -a 256 -c inputs.sha256)
python3 -B - "$w" "$a" <<'PY'
from pathlib import Path
import sys
from shutil import copyfile
from check_hot_background import snapshot, fluxes, rows

w,a = map(Path,sys.argv[1:])
prior,new = w/"sample",w/"surface"
for name in ("config.toml","boundary.toml"):
    assert (prior/name).read_bytes()==(new/name).read_bytes()
assert list(rows(prior/"clocks.csv"))==list(rows(new/"clocks.csv"))[:801]
for i in (0,576,790):
    name = f"ck/ck_{i:09d}.h5"
    copyfile(prior/name,new/name)
p = snapshot(new,w,steps=(0,576,790,968,969))
for r in (p[2],p[-1]):
    stage = fluxes(a/f"step{r['step']}.csv",[1],r)
    assert stage[-1]["comoving"]==r["comoving"]
PY
cmp "$a/profiles969.csv" "$w/profiles.csv"
```

To rerun the solve, use the same J, LIT and single-thread environment
as for step 790 below. Continue with the same w directory.

```bash
julia --project="$J" --startup-file=no --compiled-modules=existing -t1 test/hot_background.jl --run98 "$LIT" "$w/surface" "$w/step969.csv" 969
cmp "$a/step969.csv" "$w/step969.csv"
```

### Surface at step 1038

An [exact replay](step1038.csv) from 1037 to 1038 again yields an
outward net IR flux, +1.4600758251e−8 erg cm⁻² s⁻¹. The angular result
differs by 1.15e−18 in those units. The net is 2.919e−11 of the
incoming hemisphere. The [profiles](profiles1038.csv) give a minimum
IR excess of 9.241e−12 of the bath and minimum gas temperature of
262.84 K. Neither floor would be active at this endpoint. The hottest
inner regions can be bright while the outer energy is nearly isotropic.
Light from the first protostar flag had only 4.262 days to travel
across a radius of 283.46 light years.

Reproduce from the verification root with the same J, LIT, Python
path and single-thread limits used for step 969. The
[archived pair](surface1038.tar.xz) contains both endpoints of the step.

```bash
set -eo pipefail
V=$PWD
export PYTHONPATH=test:scripts
c=$(mktemp -d)
d=docs/verification/infrared-recovery/cloud/transfer/precision/ledger
(cd "$d" && shasum -a 256 -c inputs.sha256)
cp "$d/step1038.csv" "$c/"
cd "$V"
d=docs/verification/infrared-recovery/cloud/transfer/precision/ledger
mkdir "$c/check"
tar -xJf "$d/run98.tar.xz" -C "$c/check" sample
tar -xJf "$d/surface1038.tar.xz" -C "$c/check"
(cd "$c/check/surface" && shasum -a 256 -c inputs.sha256)
(cd "$c/check/sample" && shasum -a 256 -c inputs.sha256)
python3 -B - "$c/check" "$c" <<'PY'
from pathlib import Path
from shutil import copyfile
import sys
from check_hot_background import snapshot,fluxes,rows
w,c=map(Path,sys.argv[1:])
source,new=w/"sample",w/"surface"
for name in ("boundary.toml","config.toml"):
    assert (source/name).read_bytes()==(new/name).read_bytes()
assert list(rows(source/"clocks.csv"))==list(rows(new/"clocks.csv"))[:801]
for i in (0,576):
    name=f"ck/ck_{i:09d}.h5"
    copyfile(source/name,new/name)
p=snapshot(new,w,steps=(0,576,1037,1038))
r=fluxes(c/"step1038.csv",[1],p[-1])[-1]
assert r["comoving"]==p[-1]["comoving"]
print(p[-1],r["net"]/r["incident"],p[-1]["since_flag_s"]/86400)
PY
cmp "$d/profiles1038.csv" "$c/check/profiles.csv"
julia --project="$J" --startup-file=no --compiled-modules=existing -t1 test/hot_background.jl --run98 "$LIT" "$c/check/surface" "$c/again.csv" 1038
cmp "$d/step1038.csv" "$c/again.csv"
```

### Sign and scale controls

The 36 single-state probes use the Run 98 group edges and angular options
in a uniform test sphere with constant opacity, a light crossing timestep
and 8, 32 or 101 shells. The two radial optical depths sample the scale
of the outermost shell (3.7e−10) and a larger thin depth (1e−4).
They are not estimates of the entire cloud depth. The trial flux is
the moving-frame bath dipole. The outer residual therefore measures
minus the target flux to transformation roundoff. Symmetric ±1% changes
in the thermal source test both signs without changing the incident field.

For 101 shells at the smaller depth and the Run 98 inflow velocity,
the unperturbed residual is −9.73e−18. Cooling the source gives an
inward response of 1.302e−9 and warming gives an outward response
of similar magnitude. In the more opaque moving test the unperturbed
residual is −2.83e−12. The solver retains force work even in moving
gas with equal temperatures. The stationary control at that depth
returns zero. These probes test the radiation rows only.

## Numerical origin of the envelope imbalance

The remaining data are isolated replays from step 706 with compensated
exchange at `1796675b`. The [parent experiment](../matched.md) documents
the transfer from the archived solver. Each trajectory spans the same
368.59643787184564 s. All comparisons use both clock components.
The 14 stages have maximum surface flux discrepancy 6.464e−18.
Integrated surface transport changes by 1.1e−8 relative from one to
four steps. In the four-step case the sum of absolute surface defects
is 7.502e26 erg. In shells 92–101 the absolute gas residuals sum to
3.519e35 erg versus 1.705e27 erg for all six continuum groups.
The latter takes absolute values before summing over groups, stages,
shells and substeps. These measures diagnose algebraic closure and
cannot bound every physical error in the radiation field.

For the same four steps the signed global gas (+6.090e36 erg) and
radiation (−5.977e36 erg) residuals partly cancel. The net thermal
term is +1.132e35 erg. Gravity contributes −1.551e33 erg and momentum
+1.577e32 erg. The signed total imbalance is +1.117e35 erg.
The outer ten shells account for 86.6% of the sum of absolute shell
thermal residuals after integration. Shell 101 alone contributes
+6.54e34 erg. Its mass increment for a one-ulp change of density is
1.000e21 g. The entire domain gains 1.169e25 g by inflow and the
four-step mass discrepancy is +2.573e21 g.

### Arithmetic trials

The following table uses the sum of absolute **whole-step** imbalances
in erg, so cancellation inside each accepted step is possible.
The original column means the original arithmetic in the compensated
replay. The additional [radiation correction](../polish.md) is a control.
For the final column the unshifted EOS and ledger were evaluated anew
on the states produced with a shifted reference.

| Steps | Original | Extra correction | Factored isotope rows | Factored and shifted, remeasured |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 3.521e34 | 3.521e34 | 3.723e34 | 1.265e34 |
| 2 | 1.194e35 | 1.194e35 | 4.522e33 | 2.399e34 |
| 4 | 1.362e35 | 1.414e35 | 4.054e34 | 3.191e34 |

For all 19 nuclear species the factored method subtracts the old
abundance from each transported value and adds that abundance times
the mass residual. It applies the equivalent difference form to BDF
history and incoming composition. This preserves uniform tracers through
mass rounding. Mixing and reactions stay intact. In the final shell
the 10 changed isotope entries counted across the original four
endpoints drop to zero. The one-step ledger gets slightly worse.

The second trial also subtracts the constant specific energy
C = −χ_H X_primordial / m_H, retaining the dependence on evolving
composition. The probe checks identical pressure and sound speed.
The shifted four-step gross imbalance of 2.383e33 erg looks encouraging
until the mass discrepancy and rounded specific energies are included.
Adding C times the mass error to each step gives 2.751e34 erg gross
in the original convention. Fresh evaluation gives 3.191e34 erg.
The summed absolute endpoint rounding contributions alone are
2.883e34 erg. See the signed quantities in [reference.csv](reference.csv).
No reference convention resolves the underlying mass precision issue.

The two arithmetic trials change temperature by at most 1.45e−10 K
against the corresponding baseline. The difference in IR flux at face 32
between two and four steps persists at about 8.84e4 erg cm⁻² s⁻¹.
[Work](work.csv) and [profile differences](differences.csv) show why
these tests do not establish convergence or a speedup. The next useful
test is to preserve small mass and internal energy increments together
and check them against both energy conventions. The [inner flux
refinement problem](../grid.md) remains open. All arithmetic changes
are confined to test processes. Never resume the trial outputs or the
TR stage snapshots as production checkpoints.

## Reproduction

Use verification checkout `b30c9b98`, Bash, Python 3.12.7 and HDF5 tools.
The Run 98 sample contains the first 801 rows of the managed diagnostics
restricted to the step, flag and two clock columns, plus eight original
checkpoints. The shared step 706, configuration and boundary are checked
against the [parent archive](../controls.tar.xz). The embedded raw
`reference.csv` holds the Julia probe values. The sibling table in
this directory holds the derived comparison.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
p=docs/verification/infrared-recovery/cloud/transfer/precision
w=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256)
(cd "$p/ledger" && shasum -a 256 -c inputs.sha256)
tar -xJf "$p/controls.tar.xz" -C "$w" cloud
tar -xJf "$p/replays.tar.xz" -C "$w" late
tar -xJf "$p/polish.tar.xz" -C "$w" polish
tar -xJf "$p/ledger/stages.tar.xz" -C "$w"
python3 -B test/check_hot_ledger.py --arithmetic "$w" "$w/check"
for name in summary zones; do cmp "$p/ledger/$name.csv" "$w/check/$name.csv"; done
python3 -B test/check_hot_conditioning.py "$w" "$w/comparison"
for name in work reference differences; do cmp "$p/ledger/$name.csv" "$w/comparison/$name.csv"; done
python3 -B -m unittest test_hot_ledger test_envelope_energy test_refined_balance test_cloud_ledger_balance
tar -xJf "$p/ledger/run98.tar.xz" -C "$w"
(cd "$w/sample"; shasum -a 256 -c inputs.sha256)
for name in config.toml boundary.toml ck/ck_000000706.h5; do cmp "$w/sample/$name" "$w/cloud/$name"; done
python3 -B test/check_hot_background.py "$w" "$p/ledger" "$w/cmb"
for name in profiles surface; do cmp "$p/ledger/$name.csv" "$w/cmb/$name.csv"; done
```

For numerical reproduction use Julia 1.12.6, the [parent one-thread
settings and tables](../README.md#verification-commands), precompiled
J at `c65077b53d199de2a43b4af495bbd7a31755e6ea` and precompiled H at
`1796675b8337e5604bc442cef8bc46da78a5180b`. Continue in the same shell.

```bash
export JULIA_NUM_THREADS=1 JULIA_CPU_THREADS=1 JULIA_NUM_GC_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
flags=(--startup-file=no --compiled-modules=existing -t1)
u=$(mktemp -d)
cp -R "$w/cloud" "$w/late" "$w/polish" "$u/"
julia --project="$J" "${flags[@]}" test/hot_background.jl --run98 "$LIT" "$w/sample" "$u/step790.csv"
julia --project="$J" "${flags[@]}" test/hot_bath.jl "$w/sample/config.toml" >"$u/uniform.csv"
jl=(julia --project="$H" "${flags[@]}")
"${jl[@]}" test/test_factored_isotope.jl
for m in original polish; do
    ref="$u/late"
    st="$u/original"
    if [[ "$m" == polish ]]; then ref="$u/polish"; st="$u/polish-stage"; fi
    "${jl[@]}" test/hot_stage_capture.jl "$m" "$LIT" "$u/cloud" "$u/late/initial.h5" "$ref" "$st"
    "${jl[@]}" test/hot_ledger.jl "$LIT" "$u/cloud" "$u/late/initial.h5" "$ref" "$st" "$u/$m-budget" 1 2 4
done
for m in factored both; do
    "${jl[@]}" test/hot_envelope.jl "$m" "$LIT" "$u/cloud" "$u/late/initial.h5" "$u/$m"
    "${jl[@]}" test/hot_ledger.jl "--$m" "$LIT" "$u/cloud" "$u/late/initial.h5" "$u/$m" "$u/$m" "$u/$m-budget" 1 2 4
done
"${jl[@]}" test/check_hot_reference.jl "$LIT" "$u/cloud" "$u/late/initial.h5" "$u" "$u/reference.csv"
"${jl[@]}" test/hot_background.jl "$LIT" "$u" "$u/background.csv"
python3 -B test/check_hot_ledger.py --arithmetic "$u" "$u/check"
python3 -B test/check_hot_conditioning.py "$u" "$u/comparison"
for name in summary zones; do cmp "$p/ledger/$name.csv" "$u/check/$name.csv"; done
for name in work reference differences; do cmp "$p/ledger/$name.csv" "$u/comparison/$name.csv"; done
for name in step790 uniform background; do cmp "$p/ledger/$name.csv" "$u/$name.csv"; done
```
