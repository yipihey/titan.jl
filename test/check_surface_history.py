"""Independent surface budget from records and bracketing HDF5 profiles.

python3 -B test/check_surface_history.py RUN OUTPUT
Use the original run or the compact verification archive.
For Run 100 through step 1437, use --run100 RUN OUTPUT.
For a pinned cloud_slice, use --slice RUN OUTPUT FIRST LAST.
"""
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import sys
import tomllib

from cloud_centre import M_SUN
from cloud_prefix import INPUTS, file_digest, history, valid_advance, pinned_provenance
from compare_cloud_forces import R_SUN
from compare_cloud_states import checkpoint_config, read, shell_volume
from compare_projection_window import records, save

YEAR = 31557600
START, END = 577, 1000


def check(root,out,*,run100=False):
    start,end = (576,1437) if run100 else (START,END)
    faces = range(13,23) if run100 else range(14,20)
    config = tomllib.loads((root/"config.toml").read_text())
    mesh = config["mesh"]
    assert mesh["regular_centre"] and mesh["mode"]=="eulerian" and mesh["inner_mass"]==0
    diagnostics_data,records = history(root/"diagnostics.csv",((i,None) for i in range(end+1)))
    solver_data,solver = history(root/"solver.csv",((i,None) for i in range(1,end+1)))
    frames = json.loads((root/"export/frames.json").read_text())
    keys = ("step","time_s","time_lo_s","dt_s","j_surface","has_protostar",
            "M_surface","R_surface","R_accretion_shock","M_enclosed_shock")
    rows = []
    for i,record in enumerate(records):
        assert int(float(record["step"]))==i
        row = {k:float(record[k]) for k in keys}
        frame = frames["frames"][i]
        for k,v in row.items():
            raw = frame["s"][frames["scalars"].index(k)]
            assert raw==v or raw is None and math.isnan(v),(i,k)
        assert row["has_protostar"]==int(i>=start)
        if i:
            assert all(row[k]==float(solver[i-1][k]) for k in ("dt_s","time_s","time_lo_s"))
            assert valid_advance(clock(rows[-1]),clock(row),row["dt_s"])
        rows.append(row)

    # At a face change use full precision masses on both sides, directly
    # from the conserved grid fields. For constant radii the reported
    # scalar difference is sufficient. Include endpoint controls.
    anchors = {start-1,start,end}
    for i in range(start+1,end+1):
        # Run 96 only retreats in this window. Run 100 also advances.
        assert rows[i-1]["j_surface"]-rows[i]["j_surface"] in ((-1,0,1) if run100 else (0,1))
        if rows[i]["j_surface"]!=rows[i-1]["j_surface"]:
            anchors.update((i-1,i))
    grid = None
    mass = {}
    profiles = []
    for i in sorted(anchors):
        raw,t,state = read(root/"ck"/f"ck_{i:09d}.h5",precise=True)
        s = rows[i]
        assert t==clock(s) and checkpoint_config(raw)==config
        r,m,rho = (state[k] for k in ("r","m","rho"))
        if grid is None:
            grid = r
        assert r==grid and m[0]==r[0]==0
        assert all(x>0 for x in rho) and len(r)==len(m)==len(rho)+1
        mass[i] = [x/M_SUN for x in m]
        if i>=start:
            j = int(s["j_surface"])-1
            assert mass[i][j]==s["M_surface"] and r[j]/R_SUN==s["R_surface"]
            assert mass[i][j+1]==s["M_enclosed_shock"] and r[j+1]/R_SUN==s["R_accretion_shock"]
        dm = [d*shell_volume(a,b) for d,a,b in zip(rho,r[:-1],r[1:],strict=True)]
        for j in faces:
            gas = math.fsum(dm[:j])
            profiles.append(dict(step=i,face=j,radius_solar=r[j]/R_SUN,
                enclosed_solar=mass[i][j],density_integral_solar=gas/M_SUN,
                relative_mass_difference=(gas-m[j])/m[j]))

    ledger = flow_history(rows,mass,grid,start,end)
    out.mkdir()
    save(out/"surface.csv",ledger)
    save(out/"profiles.csv",profiles)
    if run100:
        # Pin only the finite prefix. The original run continues to append rows.
        paths = [*INPUTS,*(f"ck/ck_{i:09d}.h5" for i in sorted(anchors))]
        with (out/"inputs.sha256").open("x") as f:
            for path in paths:
                print(file_digest(root/path),path,sep="  ",file=f)
            for name,data in (("solver.csv",solver_data),("diagnostics.csv",diagnostics_data)):
                print(hashlib.sha256(data).hexdigest(),f"{name}.through-{end}",sep="  ",file=f)
    print(len(ledger),"steps,",len(anchors),"profiles,",len(ledger)-sum(r["selection_solar"]==0 for r in ledger),"switches")


def flow_history(rows,mass,grid,start,stop):
    """Measure net accumulation inside the larger of the selected radii."""
    total = elapsed = Fraction()
    ledger = []
    for i in range(start+1,stop+1):
        a,b = rows[i-1],rows[i]
        left,right = int(a["j_surface"])-1,int(b["j_surface"])-1
        assert min(left,right)>0 and grid[left]/R_SUN==a["R_surface"] and grid[right]/R_SUN==b["R_surface"]
        j = max(left,right)
        initial = a["M_surface"] if left==j else mass[i-1][j]
        end = b["M_surface"] if right==j else mass[i][j]
        flow = Fraction(end)-Fraction(initial)
        total += flow
        elapsed += Fraction(b["dt_s"])
        growth = Fraction(b["M_surface"])-Fraction(rows[start]["M_surface"])
        shift = Fraction(b["M_surface"])-Fraction(a["M_surface"])-flow
        ledger.append(dict(step=i,elapsed_s=float(elapsed),surface_start_step=start,surface_flow=float(total),
            surface_shift=float(growth-total),surface_growth=float(growth),
            surface_flow_radius=grid[j]/R_SUN,surface_inflow_rate=float(flow*YEAR/Fraction(b["dt_s"])),
            through_face=j,flow_solar=float(flow),selection_solar=float(shift)))
    assert float(elapsed)==math.fsum([*clock(rows[stop]),*(-v for v in clock(rows[start]))])
    return ledger


def check_slice(root,out,start,stop):
    from check_spectrum_onset import support
    pin=root/"pin"
    diagnostic=list(records(pin/"diagnostics.csv"))
    first=int(float(diagnostic[0]["step"]))
    assert first<=start<stop and float(diagnostic[-1]["step"])==stop
    pinned_provenance(root,pin/"prefix.sha256",range(first,stop+1))
    keys=("dt_s","time_s","time_lo_s","j_surface","M_surface","R_surface")
    rows,mass={},{}
    grid=read(root/"ck"/f"ck_{first:09d}.h5")[2]["r"]
    for i,d in enumerate(diagnostic,first):
        assert float(d["step"])==i
        if i<start:
            continue
        assert float(d["has_protostar"])==1
        row=rows[i]={key:float(d[key]) for key in keys}
        if i>start:
            assert valid_advance(clock(rows[i-1]),clock(row),row["dt_s"])
        _,t,s=read(root/"ck"/f"ck_{i:09d}.h5",precise=True)
        assert t==clock(row) and grid==s["r"]
        mass[i]=[x/M_SUN for x in s["m"]]
    assert max(rows)==stop
    epoch=tuple(float(diagnostic[0][k]) for k in ("time_s","time_lo_s"))
    if first==0:
        assert epoch==(0.,0.)
    checked=list(support(root.parent,root.name,{i:["accretion"] for i in rows},source=pin,anchor=(first,epoch)))
    ledger=flow_history(rows,mass,grid,start,stop)
    out.mkdir()
    save(out/"support.csv",checked)
    save(out/"surface.csv",ledger)


def clock(row):
    return row["time_s"],row["time_lo_s"]


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if sys.argv[1]=="--slice":
        check_slice(*map(Path,sys.argv[2:4]),*map(int,sys.argv[4:]))
    elif sys.argv[1]=="--run100":
        check(*map(Path,sys.argv[2:]),run100=True)
    else:
        check(*map(Path,sys.argv[1:]))
