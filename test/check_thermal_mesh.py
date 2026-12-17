"""Matched early 101-shell states and work, separating first calls per process."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tomllib

from check_native_cloud_lw import read, require
from cloud_prefix import continuation_step
from compare_cloud_states import check_enabled, compare
from run_lw_cloud import REVISION, SEGMENTS


def initial_states(original,checked,precond_lw):
    initial = "z101/ck/ck_000000000.h5"
    for name in ("Manifest.toml","boundary.toml"):
        require((original/"z101"/name).read_bytes()==(checked/"z101"/name).read_bytes(),
                "Different "+name)
    configs = [(root/"z101/config.toml").read_bytes() for root in (original,checked)]
    if precond_lw:
        check_enabled(*(tomllib.loads(x.decode()) for x in configs),"solver","precond_lw")
        for group in ("/meta","/state"):
            subprocess.run(["h5diff","-q",original/initial,checked/initial,group,group],check=True)
        require(all(not r["changed"] for r in compare(original/initial,checked/initial,precond_lw=True)),
                "Different initial state")
    else:
        require(configs[0]==configs[1],"Different config.toml")
        subprocess.run(["h5diff","-q",original/initial,checked/initial],check=True)


def costs(original,checked,*,precond_lw=False,segments=3):
    gas = "204d15a431fc3f8ffcfcfba7ed44514495c27b09"
    models = [(original,gas if precond_lw else "f3655f905a305c94740e5b13b1698f3f278908e5"),
              (checked,REVISION if precond_lw else gas)]
    initial_states(original,checked,precond_lw)
    previous = {root:0 for root,_ in models}
    for i,((run,target),reference_last) in enumerate(zip(SEGMENTS[:segments],(34,52,65))):
        endpoints,states = {},{}
        for root,revision in models:
            segment = root/run
            if i:
                require(continuation_step(root/SEGMENTS[i-1][0],segment)==previous[root],"Different restart")
            states[root] = status = tomllib.loads((segment/"status.toml").read_text())
            provenance = json.loads((segment/"provenance.json").read_text())
            last = status["step"]
            require(provenance["git"]==revision and status["state"]=="target"
                    and (status["time_s"],status["time_lo_s"])==(float(target),0.),
                    "Unexpected endpoint")
            if root==original or not precond_lw:
                require(last==reference_last,"Different control step count")
            endpoints[root] = segment/f"ck/ck_{last:09d}.h5"
        fields = {r["field"]:r for r in compare(endpoints[original],endpoints[checked],precond_lw=precond_lw)}
        require(fields["T"]["entries"]==101 and fields["r"]["changed"]==0,"Wrong grid")
        for root,revision in models:
            segment = root/run
            status = states[root]
            first,last = previous[root]+1,status["step"]
            previous[root] = last
            rows = read(segment/"solver.csv")
            require([int(r["step"]) for r in rows]==list(range(first,last+1)) and
                    all(r["mode"]=="trbdf2" for r in rows),"Incomplete history")
            total = {k:sum(int(r[k]) for r in rows) for k in
                     ("newton","gmres","h2_transfers","rejected_error","rejected_newton")}
            changes = {"max_abs_"+field:fields[field]["max_abs"] for field in
                       ("rho","T","x_chem_2","u","E_3")} if root==checked else {}
            yield dict(segment=run,solver=revision[:8],last=last,**total,
                       first_step_s=rows[0]["wall_s"],
                       other_steps_s=math.fsum(float(r["wall_s"]) for r in rows[1:]),
                       peak_rss=status["process_peak_rss_bytes"],**changes)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--precond-lw",action="store_true")
    parser.add_argument("--segments",type=int,choices=(1,2,3),default=3)
    parser.add_argument("original",type=Path)
    parser.add_argument("checked",type=Path)
    rows = list(costs(**vars(parser.parse_args())))
    out = csv.DictWriter(sys.stdout,fieldnames=rows[-1],lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
