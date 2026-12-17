# Run 98 from z = 19

The [hot line transfer and gas balance study](transfer/README.md)
measures the cost of H₂ transfer and tests how rounding of individual
radiation energies affects the coupled gas equation at step 666.

The [Run 97 timestep investigation](retry/README.md) compares both
continuous runs near 34,000 K and traces the gas and radiation tests
that forced the older solver to take much shorter steps.

The [comparison through 10¹⁸ cm⁻³](infall/README.md) follows
both runs through step 520. It includes radial force checks and
five individual restarts testing a choice of angular preconditioner.

The [hot replay](../README.md) motivates a fresh comparison. Run 98
starts from the same state as Run 97. Their physical inputs, tolerances
and the experimental RACPPK molecular spectrum match. Run 98 enables
reconstruction of the previous IR intensity. It also uses the revised
thermal correction in solver `c65077b5`. This comparison combines two
numerical changes. It cannot separate their effects on the full history.

The [archive](start.tar.xz) samples the first 101 accepted steps with
ledgers and checkpoints at steps 0, 12 and 101. The parent folder
contains two comparison checkpoints from Run 97. All stored initial
state fields agree. At [step 12](at12.csv), 514,985,351.5625 s, the
largest absolute temperature difference was 3.344e-10 K. The maximum
IR flux difference was 7.22e-9 of the Run 97 peak. These early results
test initialization and replay only. The run continues separately.
The elapsed time limits below are administrative limits.

Verify from the verification checkout with Bash, Python 3.11 and HDF5 tools.

```bash
set -eo pipefail
p=docs/verification/infrared-recovery/cloud
w=$(mktemp -d)
cp "$p"/{*.toml,provenance.json,start.sha256,start.tar.xz} "$w/"
tar -xJf "$w/start.tar.xz" -C "$w"
(cd "$w" && shasum -a 256 -c start.sha256)
h5diff -q "$w/parent/ck_000000000.h5" "$w/ck/ck_000000000.h5" /state /state
python3 -B scripts/compare_cloud_states.py --reconstruct-ir \
    "$w/parent/ck_000000012.h5" "$w/ck/ck_000000012.h5" > "$w/at12.csv"
cmp "$p/at12.csv" "$w/at12.csv"
```

The [recorded launch](provenance.json) identifies the exact source
and table choices. Use Julia 1.12.6, an instantiated and precompiled
clean solver checkout at `c65077b53d199de2a43b4af495bbd7a31755e6ea`
with the [same dependencies](Manifest.toml). Set LIT to the verified
table directory and OUT to a new path. Run from the solver checkout.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export JULIA_NUM_PRECOMPILE_TASKS=1 JULIA_IMAGE_THREADS=1
bin/titan run z19 --cloud-msun 20000 --nz 101 --inner-rsun 0.02316917068133499 \
    --rtol 0.0003125 --compatible-gravity-work --cia --matched-ir \
    --support-msun 72.48364088190752 --h2-iteration secant --precond-lw \
    --correct-thermal-groups --existing-cache --h2-tables "$LIT" --out "$OUT" \
    --every 1 --snap 1 --steps 1200 --wall 28800 --until 3.15576e14 \
    --h2-spectrum racppk --reconstruct-ir
```

The first precompile took 990 s on one core. The build process reached
at least 18 GB resident memory. In early evolution the solver used
approximately 2.7 GB. The other two live runs used 1.5 and 1.9 GB
respectively. Avoid extrapolating these measurements to hotter stages.
See also the [stellar benchmark failures](../../stellar-quadrature/README.md).
