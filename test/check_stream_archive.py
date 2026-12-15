"""Check a complete Run 66 leg and its packed history without running Titan."""
import argparse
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
    for item in closure.rows(archive/"leg/steps.csv"):
        name = f"checkpoint-{int(item['step'])}"
        (series/name).symlink_to(archive/name,target_is_directory=True)
    frames.check(series,archive/"view",archive/"lw",output/"summary.csv")
    continuation.audit(series,archive/"checked.csv",archive/"lw/faces.csv.gz",output/"tracking")
    closure.audit(series,archive/"energy",output/"closure.csv",archive=True,
                  export=output/"verified.json")
    chemistry.check(archive,series,output/"chemistry")
    comparisons = {"boundary.csv":"boundary.csv", "lw/summary.csv":"summary.csv",
                   "lw/history.csv":"tracking/history.csv", "recovery.csv":"tracking/recovery.csv",
                   "energy/closure.csv":"closure.csv", "energy/verified.json":"verified.json"}
    for table in ("centre","integrated","power"):
        name = f"chemistry/{table}.csv"
        comparisons[name] = name
    for original,new in comparisons.items():
        if (archive/original).read_bytes() != (output/new).read_bytes():
            raise ValueError(f"Reconstruction differs from {original}")
    print("Matched all nine tables and exports in",archive)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("archive",type=Path)
    cli.add_argument("--project",type=Path,default=ROOT,help="Julia environment with HDF5.jl")
    args = cli.parse_args()
    with TemporaryDirectory() as tmp:
        verify(args.archive.resolve(strict=True),Path(tmp),args.project.resolve(strict=True))
