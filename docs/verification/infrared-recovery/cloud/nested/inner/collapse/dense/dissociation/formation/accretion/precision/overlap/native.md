# First native curvature records on the accretion branch

The [optical pulse test](optical/README.md) follows the later switch
to optical energy in shells 57–60 and measures its spatial transport bias.

Run 103 ended at its scheduled step 1862 after **70.137 simulated
days** from the Run 102 branch point. The run crossed one surface
face, reached 0.071276 M☉ inside the surface and 96,981 K at the
centre, and still reported zero nuclear luminosity. The 90 steps
cost 8435 GMRES iterations with five accuracy retries and no stage
failure retries. [Run totals](run103.csv) include signed energy
imbalance and the largest local radiation discrepancy.

Run 104 started from this exact checkpoint with a new solver
revision. The numerical settings, physical configuration, boundary
and dependency manifest were unchanged. All state and controller
datasets and attributes matched with h5diff. The new revision records
the controlling term for each completed time error check, and checks
the Julia load mode on subsequent exact resumes. It is a separate
branch. Agreement at the join alone cannot establish agreement at
later times.

Both [first recorded checks](native.csv) identified H₂ abundance in
shell 27. This is immediately outside the reported shock at 14.797 R☉.
The accepted curvature ratios were 0.8580 and 0.6705. The first
proposal used 68,326 s and the second used 62,873 s. In the earlier
[offline replay](../curvature/README.md), the limiting shell and the
shock were one cell farther in.

## Provenance

* The Run 103 solver was `7c9555731060fcfd8f68859959f830eacdd18114`.
  The final checkpoint SHA-256 was
  `6ba12c7424be4da29e364b9375b4fc925ee8b674b3eab4dfd07c85c617093840`.
* Run 104 used `fd831f992e68da368b9c986de41b22e928c1544f` on
  `science-timestep-source` with Julia 1.12.6, one thread and one
  BLAS thread. The existing Titan package image was loaded.
* The explorer and audit tools are on `science-red-verification`.
  Open Run cost and choose Curvature CSV to export all recorded
  checks for matched saved steps. The phone-width test matched
  the first live record and both steps of a separate Eulerian test.

The one-time Julia package build took about 16 minutes with one
worker. Compiler resident memory reached roughly 20 GB during
sampling. After startup the Run 104 worker used about 2.7 GB
resident, including Julia and loaded libraries. The first reported
process peak was 3.33 GB. Compile time and memory should be
measured separately from steady operation.

## Reproduce the branch and audit

From the Run 104 solver checkout, use a fresh RUN104 path, the
sealed RUN103 directory and the same TABLES. Ensure the package
image has already been built. This command starts a new experiment.

```sh
export JULIA_NUM_THREADS=1 JULIA_NUM_GC_THREADS=1 JULIA_IMAGE_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
bin/titan branch "$RUN103" --out "$RUN104" --steps 144 --wall 7200 \
  --h2-tables "$TABLES" --existing-cache --every 1 --snap 1 --until 3.15576e14
```

For the original data, run this read-only audit from the verification
checkout after Run 104 has published step 1864. It requires Python
3.11 or later and HDF5 command-line tools. It verifies the stage
curvature from the recorded coordinates and checks the two endpoints
against the original shell abundances.

```sh
d="docs/verification/infrared-recovery/cloud/nested/inner/collapse/dense/dissociation/formation/accretion/precision/overlap"
w=$(mktemp -d)
export PYTHONPATH=scripts:test
python3 -B - "$RUN103" "$RUN104" "$w" <<'PY'
from pathlib import Path
import json,subprocess,sys,tomllib
from cloud_prefix import collect,file_digest
from cloud_spectrum import checkpoint
from compare_cloud_states import read
from compare_projection_window import records
old,new,out=map(Path,sys.argv[1:])
files=[]
for p,n,m in ((old,1772,1862),(new,1862,1864)):
    f=collect(p,m,start=n)
    folder=out/str(m)
    folder.mkdir()
    for k,v in f.items():
        (folder/k).write_bytes(v)
    files.append(folder)
meta=json.loads((new/"provenance.json").read_bytes())
assert meta["parent_provenance_sha256"]==file_digest(old/"provenance.json")
digest="6ba12c7424be4da29e364b9375b4fc925ee8b674b3eab4dfd07c85c617093840"
assert meta["parent"]["sha256"]==digest==file_digest(checkpoint(old,1862))
assert file_digest(checkpoint(new/"parent",1862))==digest
for key in ("boundary.toml","config.toml","Manifest.toml","changes.patch"):
    assert (old/key).read_bytes()==(new/key).read_bytes()
subprocess.run(["h5diff","-q",checkpoint(old,1862),checkpoint(new,1862)],check=True)
for r in records(files[1]/"step_errors.csv"):
    assert r["family"]=="x" and r["component"]=="2" and r["accepted"]=="true"
    for offset,label in ((-1,"before"),(0,"after")):
        x=read(checkpoint(new,int(r["step"])+offset),precise=True)[2]
        assert x["x_chem_2"][int(r["k"])-1]==float(r[label])
PY
python3 -B test/check_accreting_branch.py "$w/1862" "$w/summary" --source "$RUN103"
cmp "$w/summary/summary.csv" "$d/run103.csv"
cmp "$w/1864/step_errors.csv" "$d/native.csv"
```
