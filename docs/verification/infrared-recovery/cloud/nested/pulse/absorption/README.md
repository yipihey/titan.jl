# Can radiation inside a parcel follow the gas temperature?

In the [cold-shell test](../README.md) the equilibrium radiation terms
account for most of the large convective heat capacity. The continuum
exchange actually present in Titan is far too weak to produce that
response in a homogeneous patch of the cloud. This result holds before
the inversion, as well as during the crossing of 54.5 K.

At step 105 take the shared half mixing length, 3.986 × 10¹⁶ cm,
as the radius of a uniform sphere. Consider each side of the face
separately. A photon crosses one radius in 15.39 days. In shell 136
the IR absorption time at fixed coefficients is 2.53 × 10¹⁸ s,
about 80 billion years. The accepted step was 12.68 years.

| Shell | T (K) | IR absorption depth | IR scattering depth | Upper limit on absolute response |
|---|---:|---:|---:|---:|
| 136 | 53.25 | 5.25 × 10⁻¹³ | 4.74 × 10⁻¹⁰ | 1.45 × 10⁻¹² |
| 137 | 188.85 | 6.20 × 10⁻¹⁴ | 5.12 × 10⁻¹⁰ | 2.51 × 10⁻¹⁴ |

The final column sums the magnitudes over all six groups, relative
to d(aT⁴)/dT. It allows unlimited time with fixed incident radiation.
Even using twice this radius, all sampled responses from step 75
through 105 remain below 2.9 × 10⁻¹². Heat capacity in the actual
solver is averaged between the shells. At step 105 the hot side
contributes 6.61 × 10¹⁸ erg g⁻¹ K⁻¹ before averaging, versus
3.85 × 10¹⁵ on the cold side.

[Cloud depths](cold.csv) · [Cloud responses](cold-response.csv) ·
[Zone coefficients](source/cold/zones.csv) · [Groups](source/cold/bands.csv) ·
[Temperature probes](source/cold/sources.csv)

## Dense comparison

Repeat in [Run 99 at step 1308](../../../transfer/precision/ledger/storage/run99/boundary/through1308/README.md).
Each sphere here uses half the mixing length at the shell's outer face.
The thermal comparison forces an LTE emissivity derivative with frozen
absorption coefficients. The signed column uses the actual local exchange
derivative with the saved abundances held fixed.

| Shell | T (K) | Ambient energy / aT⁴ | Thermal response after one crossing | Signed steady response |
|---|---:|---:|---:|---:|
| 1 | 68,997 | 1.000000 | 1.000 | 0.719 |
| 21 | 3,636 | 1.000003 | 1.000 | −1.444 |
| 32 | 2,345 | 0.438 | 0.0496 | 0.0533 to 0.0542 |
| 33 | 2,288 | 0.316 | 0.0253 | 0.0285 to 0.0288 |

The dense centre can trap a thermal perturbation. The signed result in
shell 21 illustrates why neither large optical depth nor ambient energy
near aT⁴ establishes a thermodynamic derivative. A negative derivative
is allowed in this forced system. The calculation does not evolve
abundances, momentum, density or the incident field. H₂ line transfer
has its own energy exchange and is excluded from the continuum response.
This is a test of the local radiation assumption, not a prescription
for weighting the convective flux or changing the equation of state.

[Run 99 depths](hot.csv) · [Run 99 responses](hot-response.csv) ·
[Zone coefficients](source/hot/zones.csv) · [Groups](source/hot/bands.csv) ·
[Temperature probes](source/hot/sources.csv)

## Method

At the archived Eulerian endpoint compute each group's net absorption
α = ρ κ_E plus the molecular IR absorption in group one, and scattering
σ = ρ κ_s. HD is the molecular contribution here because the solver
transports H₂ lines separately. The code checks α + σ against the IR
sweep. In shell 136 continuum κ_E is negative from sample 104 onward.
HD still makes α positive at 105. At 132 and 133 even the total α is
negative, so the passive thermal comparison is left blank. No opacity
was clipped. The [earlier gain test](../../../../../continuum/gain/README.md)
discusses the distinction between gain and negative emissivity.

For each group perturb only the local temperature by ±hT and evaluate
the radiation energy source Q (erg cm⁻³ s⁻¹), including the signed
emission, absorption and group line terms of the residual. The source
per length, normalized to the bolometric LTE derivative, is

    q = [Q(T+hT) − Q(T−hT)] / (8 h c a T⁴).

The transfer test holds these coefficients fixed, makes the source
uniform, and assumes coherent isotropic scattering with no imposed
incoming perturbation. The direct feedback on the perturbed field
is −α times the perturbation. It excludes any further response of
the opacities and level populations to the changed intensity. The
thermal comparison instead uses q = α times the group fraction of
the Planck temperature derivative.

At the centre a photon needs at least R/c to escape. The integrated
path up to that time is D(R) = (1 − exp(−αR))/α, with limit R.
This is exact with no scattering. With scattering, distances to the
boundary averaged over directions are at most R at every point
(pair opposite directions). The attenuated first-flight path is
concave in distance for χ = α + σ ≥ 0. Its average is therefore at
most K = (1 − exp(−χR))/χ. Each further isotropic scattering multiplies
this bound by at most σK. For σK < 1 the total path lies between
D(R) and K/(1 − σK). For finite time t the solution before R/c is
D(ct), and D(ct) also bounds the path from above at later times.
Multiply the bounds by q in sign order, then sum across groups.
These bounds describe the idealized sphere for the estimated source.
They do not include uncertainty in the physical coefficients.

The response tables vary the radius by factors ½, 1 and 2 and h from
2⁻¹¹ through 2⁻¹³. The two finest perturbations change the steady bounds
by at most 2.21 × 10⁻⁷ of the absolute group sum on the cloud samples
and 1.25 × 10⁻⁶ on Run 99. The step columns apply the endpoint
coefficients for the previous accepted duration as a time scale test.
The zero-time initial sample has zero step response.

## Reproduction

In the verification checkout with Python 3.12 and HDF5 tools, recover
the cloud samples and Run 99 snapshots from the archived extensions.

```bash
set -eo pipefail
export PYTHONPATH=test:scripts
g=docs/verification/infrared-recovery/cloud/nested/pulse
p="$g/absorption"
d=docs/verification/infrared-recovery/cloud/transfer/precision/ledger
a="$d/storage/run99"
w=$(mktemp -d)
(cd "$p" && shasum -a 256 -c inputs.sha256)
for f in "$g/states" "$g/extension" "$d/retry/span/branch/branch"; do
    tar -xJf "$f.tar.xz" -C "$w"
done
mv "$w/branch" "$w/live"
for f in "$a/extension" "$a/later/through1185" "$a/boundary/through1227/extension" "$a/boundary/through1308/extension"; do
    tar -xJf "$f.tar.xz" -C "$w"
done
cloud="$w/review/matched202"
hot="$w/live"
python3 -B test/test_parcel_absorption.py
python3 -B test/check_parcel_absorption.py "$p/source" "$cloud" "$hot" "$w/out"
for f in "$w/out/"*.csv; do cmp "$f" "$p/${f##*/}"; done
```

For the independent extraction use Julia 1.12.6 with T pointing to
solver `d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb` and LIT to the
verified v1 tables. The solver checks the input hashes before replay.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1 OMP_NUM_THREADS=1
julia --project="$T" --startup-file=no --compiled-modules=existing -t1 \
  test/parcel_absorption.jl "$LIT" "$cloud" "$hot" "$w/fresh"
for f in "$w/fresh/"*/*.csv; do cmp "$f" "$p/source/${f#"$w/fresh/"}"; done
```

## Explorer comparison

In the convection panels, `parcel_cp` and `parcel_delta` infer the
coefficients actually used by the solver. They do not apply the
sphere estimate. The former divides the signed heat flux by the
product of mean density, mean temperature, face speed and fractional
temperature contrast. The transport coefficient is one. The latter
divides the linear density deficit by the temperature contrast.
Missing inputs and zero denominators leave gaps.

At 375 × 812 the browser test compares these fields against arithmetic
means of independent solver outputs at the archived states. The
comparison allows for rounding the exported logarithms, speed, flux
and contrasts to Float32. It also checks the selected face, CSV export,
zone tracking and absence of horizontal overflow. With Playwright
and Chrome installed, run after the first reproduction block.

```bash
python3 -B - "$cloud/export" "$hot/export" "$p/source" <<'PY'
from pathlib import Path
import runpy,sys,threading,subprocess
viewer=runpy.run_path("scripts/explorer/serve.py")
info=runpy.run_path("bin/titan")["info"]
cloud,hot,samples=map(Path,sys.argv[1:])
with viewer["server"]([cloud,hot],0,info) as server:
    t=threading.Thread(target=server.serve_forever,daemon=True)
    t.start()
    try:
        for run,kind,step,zone in [(1,"cold",105,136),(2,"hot",1308,21)]:
            url=f"http://127.0.0.1:{server.server_port}/?run=run{run}"
            subprocess.run(["node","test/explorer_parcel_response.cjs",url,
                            samples/kind/"zones.csv",str(step),str(zone)],check=True)
    finally:
        server.shutdown()
        t.join()
PY
```
