"""Repeat the 101-shell z19 experiment with the LW angular preconditioner.

python3 -B test/run_lw_cloud.py SOLVER TABLES NEW_DIRECTORY
The three intermediate output targets reproduce the control's clock stops.
"""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import tomllib

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_prefix import continuation_step, file_digest

REVISION = "3895325d735670db142475bf27c3ce3c587420d8"
SEGMENTS = (("z101","3.15576e12"),("z101-1M","3.15576e13"),
            ("z101-3M","9.46728e13"),("z101-collapse","3.15576e14"))


def verify(directory,parent,target):
    meta = json.loads((directory/"provenance.json").read_bytes())
    status = tomllib.loads((directory/"status.toml").read_text())
    cfg = tomllib.loads((directory/"config.toml").read_text())
    last = tomllib.loads((directory/"latest.toml").read_text())
    if meta["git"]!=REVISION or (directory/"changes.patch").stat().st_size:
        raise ValueError("Changed solver")
    if not (cfg["solver"]["precond_lw"] and cfg["radiation"]["matched_ir"]
            and status["h2_ali_coupled"] and status["h2_cia"] and status["convection_enabled"]):
        raise ValueError("Unexpected solver or inactive physics")
    if (last["step"]!=status["step"] or last["file"]!=f'ck_{last["step"]:09d}.h5'
            or file_digest(directory/"ck"/last["file"])!=last["sha256"]):
        raise ValueError("Final checkpoint mismatch")
    if parent is not None:
        previous = tomllib.loads((parent/"status.toml").read_text())
        if continuation_step(parent,directory)!=previous["step"]:
            raise ValueError("Discontinuous checkpoint")
    print(directory.name,status["state"],status["step"],status["time_s"],flush=True)
    if (status["state"],status["time_s"],status["time_lo_s"])!=("target",float(target),0.):
        raise RuntimeError("Target not reached. Retain this segment for analysis.")


def run(solver,tables,out):
    env = dict(os.environ, JULIA_NUM_THREADS="1", JULIA_NUM_GC_THREADS="1",
               JULIA_CPU_THREADS="1", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               VECLIB_MAXIMUM_THREADS="1", MKL_NUM_THREADS="1")
    out.mkdir()
    parent = None
    for name,target in SEGMENTS:
        def git(*args):
            return subprocess.check_output(["git",*args],cwd=solver,text=True).strip()
        if git("rev-parse","HEAD")!=REVISION or git("status","--porcelain"):
            raise ValueError("Expected a clean checkout of "+REVISION)
        directory = out/name
        action = ["run","z19","--cloud-msun","20000","--nz","101",
                  "--inner-rsun","0.02316917068133499","--rtol","0.005",
                  "--compatible-gravity-work","--cia","--matched-ir",
                  "--support-msun","72.48364088190752","--h2-iteration","secant",
                  "--precond-lw"] if parent is None else ["branch",parent]
        command = [solver/"bin/titan",*action,"--existing-cache","--h2-tables",tables,
                   "--out",directory,"--every","1","--snap","1",
                   "--steps","512" if parent else "256","--wall","10800" if parent else "5400",
                   "--until",target]
        print("Starting",name,flush=True)
        with (out/(name+".log")).open("x") as log:
            subprocess.run(command,env=env,cwd=solver,stdout=log,stderr=subprocess.STDOUT,check=True)
        verify(directory,parent,target)
        parent = directory


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("solver","tables","out"):
        parser.add_argument(arg,type=lambda arg:Path(arg).resolve())
    run(**vars(parser.parse_args()))
