"""Check a complete Run 66 leg and its packed history without running Titan."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"))

import check_stream_chemistry as chemistry
import check_stream_closure as closure
import check_stream_continuation as continuation
import check_stream_frames as frames
import check_ir_coherence as coherence
from stream_progress import FIELDS, STAGES, stage_values
from stream_series import checksum


def verify_leg(archive, series):
    """Tie the leg and parent stage records to the full history and viewer."""
    leg = archive/"leg"
    steps, restart, costs = (closure.rows(series/name) for name in
                             ("steps.csv","restart.csv","cost.csv"))
    records = closure.rows(leg/"steps.csv")
    count = len(records)
    assert 0 < count < len(steps) and steps[-count:] == records
    assert restart[-count:] == closure.rows(leg/"restart.csv")
    assert costs[-count:] == closure.rows(leg/"cost.csv")
    manifest = closure.rows(archive/"lw/index.csv")
    assert len(manifest) == len(steps)
    for row, write, frame in zip(restart[-count:],closure.rows(leg/"writes.csv"),
                                 manifest[-count:],strict=True):
        assert row["step"] == write["step"] == frame["step"]
        bundle = archive/("checkpoint-"+row["step"])
        assert (bundle/"stream.h5").stat().st_size == int(row["bytes"])
        assert checksum(bundle) == frame["digest"]
    bundles = closure.rows(archive/"bundles.csv")
    assert [r["step"] for r in bundles] == [records[0]["step"],records[-1]["step"]]
    for row in bundles:
        i = int(row["step"])-1
        assert all(row[k]==steps[i][k] for k in ("time","time_lo","dt"))
        assert all(row[k]==restart[i][k] for k in ("dt_next","slabs","pieces","angular"))

    index = json.loads((archive/"view/frames.json").read_bytes())
    parent = closure.rows(leg/"parent-stages.csv")
    assert len(parent) == 2
    stages = parent + closure.rows(leg/"stages.csv")
    assert len(stages) == 2*(count+1)
    assert len(index["frames"]) == len(steps)+1
    start = len(steps)-count
    for n,k in enumerate(range(start,len(steps)+1)):
        s, r = steps[k-1], restart[k-1]
        values = dict(zip(index["scalars"],index["frames"][k]["s"],strict=True))
        pair = stages[2*n:2*n+2]
        expected = stage_values(s,pair,angular=r["angular"])
        assert expected == [values[f"h2_{name}_{field}"] for name in STAGES for field in FIELDS]
        assert (values["newton"],values["gmres"],values["error_estimate"]) == (
            int(s["niters"]),int(s["gmres"]),float(s["err_est"]))
        for key, col in (("rejected_newton","newton_rejections"),("rejected_error","error_rejections"),
                         ("h2_transfers","transfers"),("h2_reuses","reuses")):
            assert values[key] == int(r[col])


def verify(archive, output, project):
    profile = archive/"cloud.h5"
    series = output/"profiles"
    command = ["julia","--startup-file=no","-t1",f"--project={project}",
               str(ROOT/"scripts/pack_ir_coupled.jl")]
    env = dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",
               VECLIB_MAXIMUM_THREADS="1",JULIA_NUM_PRECOMPILE_TASKS="1")
    for task,dest in (("unpack",series),("boundary",output/"boundary.csv")):
        subprocess.run([*command,task,profile,dest],check=True,env=env)
    for name in ("restart.csv","cost.csv"):
        (series/name).symlink_to(archive/"history"/name)
    verify_leg(archive, series)
    for item in closure.rows(archive/"leg/steps.csv"):
        name = f"checkpoint-{int(item['step'])}"
        (series/name).symlink_to(archive/name,target_is_directory=True)
    frames.check(series,archive/"view",archive/"lw",output/"summary.csv")
    coverage = archive/"lw/coverage.csv"
    continuation.audit(series,archive/"checked.csv",archive/"lw/faces.csv.gz",output/"tracking",
                       coverage if coverage.is_file() else None)
    closure.audit(series,archive/"energy",output/"closure.csv",archive=True,
                  export=output/"verified.json")
    # Older archives predate the LW fractional change export.
    lw = (archive/"lw/lw-step.csv").is_file()
    chemistry.check(archive,series,output/"chemistry",include_lw=lw)
    comparisons = {"boundary.csv":"boundary.csv", "lw/summary.csv":"summary.csv",
                   "lw/history.csv":"tracking/history.csv", "recovery.csv":"tracking/recovery.csv",
                   "energy/closure.csv":"closure.csv", "energy/verified.json":"verified.json"}
    for table in ("centre","integrated","power"):
        name = f"chemistry/{table}.csv"
        comparisons[name] = name
    if lw:
        comparisons["lw/lw-step.csv"] = "chemistry/lw-step.csv"
    if "ir_first_gap" in json.loads((archive/"view/frames.json").read_bytes())["scalars"]:
        coherence.save(output/"coherence.csv",coherence.trace(series))
        comparisons["coherence.csv"] = "coherence.csv"
    for original,new in comparisons.items():
        if (archive/original).read_bytes() != (output/new).read_bytes():
            raise ValueError(f"Reconstruction differs from {original}")
    print("Matched",len(comparisons),"tables and exports in",archive)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("archive",type=Path)
    cli.add_argument("--project",type=Path,default=ROOT,help="Julia environment with HDF5.jl")
    args = cli.parse_args()
    with TemporaryDirectory() as tmp:
        verify(args.archive.resolve(strict=True),Path(tmp),args.project.resolve(strict=True))
