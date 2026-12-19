"""Compare the red momentum control and Run 49 only at shared two-part clocks."""
import argparse
import csv
import io
from pathlib import Path
import tomllib

from abn02_density import PC_CM, samples, source_profile
from cloud_prefix import collect, file_digest, pinned_provenance, publish
from compare_cloud_forces import matched
from red_reversal import common_clocks, measure, timeline, wave
from red_profile import cooling_peak

DRIVERS = ("cloud_momentum_control.jl","verified_cloud.jl","replay_tables.jl")


def check_parent(base,trial,stop):
    config = tomllib.loads((trial/"control.toml").read_text())
    parent = pinned_provenance(base,trial/"parent.sha256",range(stop+1))
    if config["parent_provenance_sha256"]!=parent or config["flux_tie_hi"]!=0:
        raise ValueError("Different control or parent provenance")
    for name in DRIVERS:
        if file_digest(trial/name)!=file_digest(Path(__file__).with_name(name)):
            raise ValueError("Control driver differs from archived "+name)


def paired_rows(base,trial,a,b):
    radius = 10**samples(source_profile(base,red=True),"n_r")[1][0]*PC_CM
    for clock in common_clocks(a,b):
        x,y,_ = matched(base,a[clock][0],trial,b[clock][0],momentum=True)
        for label,snap,entry in (("default",x,a[clock]),("momentum",y,b[clock])):
            if (snap.time,snap.time_lo)!=clock:
                raise ValueError("Checkpoint and ledger clocks differ")
            i,escape,error = entry
            state = snap.state
            k = max(j for j,r in enumerate(state["r"]) if r<=radius)
            yield dict(profile=label,**measure(i,snap,radius),time_lo_s=snap.time_lo,
                       **wave(snap,k),**cooling_peak(snap),ir2=state["E_1"][1],
                       escaped_erg=escape,imbalance_erg=error)


def report(base,last,trial,end):
    check_parent(base,trial,last)
    a = timeline(collect(base,last))
    files = collect(trial,end,input_files=("config.toml","boundary.toml",
                    "control.toml","parent.sha256",*DRIVERS))
    b = timeline(files)
    rows = list(paired_rows(base,trial,a,b))
    out = io.StringIO()
    writer = csv.DictWriter(out,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    files["matched.csv"] = out.getvalue().encode()
    return files


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base",type=Path)
    parser.add_argument("last",type=int)
    parser.add_argument("trial",type=Path)
    parser.add_argument("end",type=int)
    parser.add_argument("out",type=Path)
    parser.add_argument("--extend",action="store_true")
    args = parser.parse_args()
    publish(args.out,report(args.base,args.last,args.trial,args.end),args.extend)
