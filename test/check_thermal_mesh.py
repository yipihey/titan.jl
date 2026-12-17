"""Matched early 101-shell states and work, separating first calls per process."""
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tomllib

from check_native_cloud_lw import read, require
from cloud_prefix import continuation_step
from compare_cloud_states import compare


def costs(original,checked):
    models = [(original,"f3655f905a305c94740e5b13b1698f3f278908e5"),
              (checked,"204d15a431fc3f8ffcfcfba7ed44514495c27b09")]
    segments = [("z101",1,34),("z101-1M",35,52),("z101-3M",53,65)]
    for root,_ in models:
        for (parent,_,last),(child,_,_) in zip(segments,segments[1:]):
            require(continuation_step(root/parent,root/child)==last,"Different restart")
    initial = "z101/ck/ck_000000000.h5"
    subprocess.run(["h5diff","-q",original/initial,checked/initial],check=True)
    for run,first,last in segments:
        for name in ("Manifest.toml","config.toml","boundary.toml"):
            require((original/run/name).read_bytes()==(checked/run/name).read_bytes(),
                    "Different "+name)
        end = run+f"/ck/ck_{last:09d}.h5"
        fields = {r["field"]:r for r in compare(original/end,checked/end)}
        require(fields["T"]["entries"]==101 and fields["r"]["changed"]==0,"Wrong grid")
        for root,revision in models:
            segment = root/run
            status = tomllib.loads((segment/"status.toml").read_text())
            provenance = json.loads((segment/"provenance.json").read_text())
            require(provenance["git"]==revision and status["state"]=="target"
                    and status["step"]==last,"Unexpected endpoint")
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
    rows = list(costs(*map(Path,sys.argv[1:])))
    out = csv.DictWriter(sys.stdout,fieldnames=rows[-1],lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
