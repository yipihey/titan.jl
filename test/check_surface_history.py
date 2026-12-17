"""Independent Run 96 surface budget from records and bracketing HDF5 profiles.

python3 -B test/check_surface_history.py RUN OUTPUT
Use the original run or the compact verification archive.
"""
from fractions import Fraction
import json
import math
from pathlib import Path
import sys
import tomllib

from cloud_centre import M_SUN
from cloud_prefix import history, valid_advance
from compare_cloud_forces import R_SUN
from compare_cloud_states import checkpoint_config, read, shell_volume
from compare_projection_window import save

YEAR = 31557600
START, END = 577, 1000


def check(root,out):
    config = tomllib.loads((root/"config.toml").read_text())
    mesh = config["mesh"]
    assert mesh["regular_centre"] and mesh["mode"]=="eulerian" and mesh["inner_mass"]==0
    _,records = history(root/"diagnostics.csv",((i,None) for i in range(END+1)))
    _,solver = history(root/"solver.csv",((i,None) for i in range(1,END+1)))
    frames = json.loads((root/"export/frames.json").read_text())
    keys = ("step","time_s","time_lo_s","dt_s","j_surface","has_protostar",
            "M_surface","R_surface","R_accretion_shock","M_enclosed_shock")
    rows = []
    for i,record in enumerate(records):
        row = {k:float(record[k]) for k in keys}
        frame = frames["frames"][i]
        for k,v in row.items():
            raw = frame["s"][frames["scalars"].index(k)]
            assert raw==v or raw is None and math.isnan(v),(i,k)
        assert row["has_protostar"]==int(i>=START)
        if i:
            assert all(row[k]==float(solver[i-1][k]) for k in ("dt_s","time_s","time_lo_s"))
            assert valid_advance(clock(rows[-1]),clock(row),row["dt_s"])
        rows.append(row)

    # At a face change use full precision masses on both sides, directly
    # from the conserved grid fields. For constant radii the reported
    # scalar difference is sufficient. Include endpoint controls.
    anchors = {START-1,START,END}
    for i in range(START+1,END+1):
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
        if i>=START:
            j = int(s["j_surface"])-1
            assert mass[i][j]==s["M_surface"] and r[j]/R_SUN==s["R_surface"]
            assert mass[i][j+1]==s["M_enclosed_shock"] and r[j+1]/R_SUN==s["R_accretion_shock"]
        dm = [d*shell_volume(a,b) for d,a,b in zip(rho,r[:-1],r[1:],strict=True)]
        for j in range(14,20):
            gas = math.fsum(dm[:j])
            profiles.append(dict(step=i,face=j,radius_solar=r[j]/R_SUN,
                enclosed_solar=mass[i][j],density_integral_solar=gas/M_SUN,
                relative_mass_difference=(gas-m[j])/m[j]))

    # All Run 96 switches through 1000 are inward. The original face is
    # therefore the common radius. Sum differences as exact rationals.
    total = elapsed = Fraction()
    ledger = []
    for i in range(START+1,END+1):
        a,b = rows[i-1:i+1]
        j = int(a["j_surface"])-1
        assert grid[j]/R_SUN==a["R_surface"]
        assert b["j_surface"] in (j,j+1)
        end = b["M_surface"] if b["j_surface"]==j+1 else mass[i][j]
        flow = Fraction(end)-Fraction(a["M_surface"])
        total += flow
        elapsed += Fraction(b["dt_s"])
        growth = Fraction(b["M_surface"])-Fraction(rows[START]["M_surface"])
        ledger.append(dict(step=i,elapsed_s=float(elapsed),surface_start_step=START,surface_flow=float(total),
            surface_shift=float(growth-total),surface_growth=float(growth),
            surface_flow_radius=grid[j]/R_SUN,surface_inflow_rate=float(flow*YEAR/Fraction(b["dt_s"])),
            through_face=j,flow_solar=float(flow),selection_solar=float(Fraction(b["M_surface"])-Fraction(end))))
    assert float(elapsed)==math.fsum([*clock(rows[END]),*(-v for v in clock(rows[START]))])
    out.mkdir()
    save(out/"surface.csv",ledger)
    save(out/"profiles.csv",profiles)
    print(len(ledger),"steps,",len(anchors),"profiles,",len(ledger)-sum(r["selection_solar"]==0 for r in ledger),"switches")


def clock(row):
    return row["time_s"],row["time_lo_s"]


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check(*map(Path,sys.argv[1:]))
