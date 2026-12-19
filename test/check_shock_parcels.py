"""Compare the reported photosphere with the same faces at consecutive times."""
from itertools import groupby
from math import fsum, isfinite, pi
from pathlib import Path
import sys

from cloud_common_time import history, time
from cloud_ledger_balance import consistent
from cloud_prefix import pinned_provenance
from cloud_spectrum import check
from compare_projection_window import save
from verification_csv import records

SUN = 3.828e33
RADIUS = 6.957e10


def verify(source,faces):
    states,_ = history(source/"pin")
    steps = [int(float(t["step"])) for t in states]
    pinned_provenance(source,source/"pin/prefix.sha256",steps)
    groups = groupby(records(faces),lambda r:int(r["step"]))
    origin = time(states[0])
    for state,(step,group) in zip(states,groups,strict=True):
        data = [{k:float(x) for k,x in row.items()} for row in group]
        check(float(state["step"])==step and [t["k"] for t in data]==list(range(24,31)),
              "Incorrect step or shell")
        selected, = [r for r in data if r["tau"]>2/3>=r["next_tau"]]
        for a,b in zip(data,data[1:]):
            check(a["next_tau"]==b["tau"] and a["rho_out"]==b["rho_in"] and
                  a["T_out"]==b["T_in"] and a["r"]<b["r"],"Inconsistent neighbors")
        for r in data:
            check(all(map(isfinite,r.values())) and r["speed"]>=0 and r["tau"]>=r["next_tau"],
                  "Invalid parcel state")
            # A_c=1, alpha_mlt=1.5. Two half sums, the radius
            # squared, area, unit conversion and scalar products.
            rho = (r["rho_in"]+r["rho_out"])/2
            temperature = (r["T_in"]+r["T_out"])/2
            theta = .75*(r["sup"]-r["loss"])
            check(theta==r["theta"] and r["delta"]*theta==r["deficit"],"Changed contrast")
            conv = 4*pi*r["r"]**2*rho*r["cp"]*temperature*r["speed"]*theta/SUN
            consistent(conv,r["conv"],abs(conv),16)
        table = {int(r["k"]):r for r in data}
        for key,x in (("L_ph",selected["rad"]),("L_conv_ph",selected["conv"]),
                      ("r_ph",selected["r"]/RADIUS)):
            check(float(state[key])==x,"Disagreement with saved "+key)
        shock, = [k for k,r in table.items() if r["r"]/RADIUS==float(state["R_accretion_shock"])]
        row = dict(path="run104",step=step,elapsed_s=float(time(state)-origin),
                   face=int(selected["k"]),shock=shock,L_ph=selected["rad"],L_conv_ph=selected["conv"])
        for k,r in table.items():
            row[f"L_face_{k}"] = r["rad"]
            row[f"L_conv_face_{k}"] = r["conv"]
        yield row


def intervals(rows):
    for a,b in zip(rows,rows[1:]):
        k = max(a["face"],b["face"])
        values = dict(step=b["step"],previous=a["face"],selected=b["face"],fixed=k)
        for name in ("L","L_conv"):
            key = f"{name}_face_{k}"
            total = b[name+"_ph"]-a[name+"_ph"]
            fixed = b[key]-a[key]
            values.update({name+"_change":total,name+"_fixed":fixed,
                           name+"_shift":fsum([total,-fixed])})
        yield values


if __name__=="__main__":
    root,faces,out = map(Path,sys.argv[1:])
    rows = list(verify(root,faces))
    out.mkdir()
    save(out/"photospheres.csv",rows)
    save(out/"changes.csv",intervals(rows))
