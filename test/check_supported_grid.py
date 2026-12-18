"""Compare a z19 support fit and evolution on nested, fixed spherical grids.

Use --history only for a common sequence of accepted clocks from step zero.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from abn02_density import M_SUN, PC_CM
from abn02_initial import audit, support_join
from compare_cloud_forces import shared_faces, snapshot, verify_gravity
from compare_line_profiles import nested_rows
from red_reversal import blue_motion


def nested_faces(a,b,bisect_log):
    faces = shared_faces(a,b)
    # The central sphere can be left intact or split in equal radial widths.
    n = len(a)-2
    count = n if bisect_log is None else bisect_log
    if faces[1] not in (1,2) or not 1<=count<=n:
        raise ValueError("Invalid core or number of split logarithmic shells")
    if faces[1]==2 and b[1]!=a[1]/2:
        raise ValueError("Central sphere was not halved in radius")
    for i,(left,right) in enumerate(zip(faces[1:],faces[2:])):
        if right-left != (2 if i<count else 1):
            raise ValueError("Unexpected number of children in logarithmic shell")
        if i<count:
            x,y,z = map(math.log10,b[left:right+1])
            # Each sampled log radius is obtained by subtraction, scaling,
            # addition and a power/log round trip. Include the two endpoints.
            if abs(y-(x+z)/2)>8*math.ulp(max(abs(x),abs(z))):
                raise ValueError("Inserted radius is not a logarithmic midpoint")
    return faces


def support_pair(base, first, trial, second, *, bisect_log=None):
    # The fitted interior is independently sampled on each grid.
    # Keep the usual matched() test strict for unchanged initial profiles.
    x, y = snapshot(base, first), snapshot(trial, second)
    if x.config != y.config or (x.time,x.time_lo) != (y.time,y.time_lo):
        raise ValueError("Different configuration or physical clock")
    if (base/"boundary.toml").read_bytes() != (trial/"boundary.toml").read_bytes():
        raise ValueError("Different inflow or halo")
    a,b = x.initial,y.initial
    faces = nested_faces(a["r"],b["r"],bisect_log)
    i,j = support_join(base,a["m"]), support_join(trial,b["m"])
    if not i or faces[i] != j:
        raise ValueError("Pressure fit moved to a different physical radius")
    for name in ("m","u"):
        if a[name][i:] != [b[name][index] for index in faces[i:]]:
            raise ValueError(f"Initial exterior {name} differs")
    pair = x,y,faces
    verify_gravity(base,pair)
    return pair,i


def summary(pair, edge):
    a,b,faces = pair
    row = dict(time_s=a.time,time_lo_s=a.time_lo,edge_pc=a.state["r"][edge]/PC_CM,
               fit_msun=a.initial["m"][edge]/M_SUN)
    for prefix,s,k in (("base",a,edge),("fine",b,faces[edge])):
        state = s.state
        motion = blue_motion(s,k,report_origin=True)
        fields = dict(shells=len(s.mass),T_K=state["T"][0],rho=state["rho"][0],
                      xH2=state["x_chem_2"][0],**motion)
        row.update({prefix+"_"+key:v for key,v in fields.items()})
    for name in ("m","u"):
        def delta(i):
            return b.state[name][faces[i]]-a.state[name][i]
        idx = max(range(1,edge+1),key=lambda i:abs(delta(i)))
        # Include the initial mismatch and isolate how each face evolved.
        def evolution(i):
            return delta(i)-(b.initial[name][faces[i]]-a.initial[name][i])
        j = max(range(1,edge+1),key=lambda i:abs(evolution(i)))
        unit = "g" if name=="m" else "cm_s"
        row.update({f"{name}_face":idx,f"{name}_delta_{unit}":delta(idx),
                    f"{name}_change_face":j,f"{name}_change_delta_{unit}":evolution(j)})
    return row


def integrals(root, step, shells, prefix):
    with (root/"conservation.csv").open() as stream:
        accepted = [r for r in csv.DictReader(stream) if int(r["step"]) <= step]
    if [int(r["step"]) for r in accepted] != list(range(1,step+1)):
        raise ValueError("Missing energy records")
    return dict(step=step, escaped_erg=math.fsum(float(r["h2_escaped_erg"]) for r in accepted),
                imbalance_erg=math.fsum(float(r["imbalance"]) for r in accepted),
                **{key:math.fsum(float(s[prefix+key]) for s in shells)
                   for key in ("mass_g","hydrogen","molecules","line_erg_s","gas_loss_erg_s")})


def check(base, first, trial, second, out, history=False, bisect_log=None):
    provenance = [json.loads((r/"provenance.json").read_text()) for r in (base,trial)]
    if (any(p["args"][:2] != ["run","z19"] for p in provenance) or
            any(provenance[0][k]!=provenance[1][k] for k in ("git","files","patch_sha256","threads"))):
        raise ValueError("Need two fresh z19 runs of the same solver")
    compare_histories(base,first,trial,second,out,history,bisect_log)


def compare_histories(base, first, trial, second, out, history, bisect_log, observe=None):
    """Compare the two trajectories after the caller validates their provenance."""
    for r in (base,trial):
        list(audit(r))
    initial, edge = support_pair(base,0,trial,0,bisect_log=bisect_log)
    final, end_edge = support_pair(base,first,trial,second,bisect_log=bisect_log)
    if edge != end_edge or final[0].time <= 0:
        raise ValueError("Need a common evolved endpoint")
    if history and first != second:
        raise ValueError("Need identical step numbers for a shared history")
    shared = []
    for step in (range(first+1) if history else (0,first)):
        if step==0:
            pair = initial
        elif step==first:
            pair = final
        else:
            pair, join = support_pair(base,step,trial,step,bisect_log=bisect_log)
            if join != edge:
                raise ValueError("Pressure fit moved")
        shared.append(summary(pair,edge))
        if observe is not None:
            observe(step,pair)
    # Sum all children before computing an abundance or temperature.
    shells = nested_rows(final,base,first,trial,second)
    totals = [dict(shells=len(x.mass),**integrals(root,k,shells,prefix))
              for x,root,k,prefix in ((final[0],base,first,""),(final[1],trial,second,"trial_"))]
    out.mkdir()
    for name, records in (("shared",shared),
                          ("shells",shells),("totals",totals)):
        with (out/(name+".csv")).open("x") as stream:
            writer = csv.DictWriter(stream,records[0],lineterminator="\n")
            writer.writeheader()
            writer.writerows(records)
    return edge,shells


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name, kind in (("base",Path),("first",int),("trial",Path),("second",int),("out",Path)):
        parser.add_argument(name,type=kind)
    parser.add_argument("--history",action="store_true")
    parser.add_argument("--bisect-log",type=int,help="Require only this prefix of the log grid to split")
    check(**vars(parser.parse_args()))
