"""Diagnose the final drop using later archived states only as a timing diagnostic."""
from pathlib import Path
from math import pi
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from analyze import ledger,read,write
from report import LABELS
from compare import at,file_digest,remaining


def sample(file,goal):
    _,clock,state=read(file,precise=True)
    def lum(k):
        return 4*pi*state["r"][k]**2*state["F_2"][k]/3.828e33
    return dict(seconds=remaining(goal,clock),L125=lum(125),L162=lum(162),L166=lum(166),
                T123=state["T"][122],H2_124=state["x_chem_2"][123],sha256=file_digest(file))


def phase(root,out):
    goal=(136594571930000.,0.)
    dest=out/"results"
    def last(label):
        end=ledger(out/label/"steps.csv")[-1]
        row=sample(out/label/f"step-{end['step']}.h5",goal)
        assert row["seconds"]==0
        return row
    ref=last("reference")
    rows=[sample(root/"ck"/f"ck_{i:09d}.h5",goal) for i in range(5492,5500)]
    rows.append(ref)
    assert all(a["seconds"]<b["seconds"] for a,b in zip(rows,rows[1:]))
    # Step 5500 in the archive was slightly later than the scheduled endpoint.
    for i in range(5500,5531):
        row=sample(root/"ck"/f"ck_{i:09d}.h5",goal)
        assert row["seconds"]>rows[-1]["seconds"]
        rows.append(row)
    write(dest/"fall.csv",rows)
    write(dest/"phase.csv",[r for label in LABELS[1:] for r in match(rows,label,last(label),ref)])


def match(rows,label,trial,ref):
    measurements=[]
    for key in ("L125","L162","L166","T123","H2_124"):
        pairs=[(a,b) for a,b in zip(rows,rows[1:])
               if min(a[key],b[key])<=trial[key]<=max(a[key],b[key]) and a[key]!=b[key]]
        lag=""
        if pairs:
            a,b=pairs[0]
            lag=a["seconds"]+(trial[key]-a[key])/(b[key]-a[key])*(b["seconds"]-a["seconds"])
        measurements.append(dict(label=label,field=key,reference=ref[key],trial=trial[key],
                                 crossings=len(pairs),first_match_s=lag))
    t=measurements[0]["first_match_s"]
    for r in measurements:
        r["at_L125_match"]=at(rows,t,r["field"]) if t!="" else ""
    return measurements


if __name__=="__main__":
    phase(*map(Path,sys.argv[1:]))
