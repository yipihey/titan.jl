"""Check the pressure response to the neutral HD association sensitivity at step 440."""
from math import isfinite
from pathlib import Path
import sys
import tomllib

from check_hd_cycle import f32
from check_hd_response import measure_trials
from compare_cloud_forces import check_gravity, snapshot
from compare_cloud_states import read, shell_volume
from compare_projection_window import records, save

SOLVER = "d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb"
CASES = ("control","association")


def endpoint(trial,forces,case,n,reference,halo):
    path = trial/case/str(n)
    step = 439+n
    _,clock,state = read(path/f"trial-{step}.h5",precise=True)
    assert clock==(reference.time,reference.time_lo)
    pressures = list(records(path/"pressure.csv"))
    assert len(pressures)==len(state["rho"])
    for i,p in enumerate(pressures):
        assert int(p["shell"])==i+1 and float(p["r_cm"])==state["r"][i+1]
        assert float(p["rho"])==state["rho"][i] and float(p["T"])==state["T"][i]
        assert 0<float(p["p_gas"])<float("inf")
    rows = list(records(forces/f"{case}-{n}.csv"))
    assert len(rows)==len(pressures)-1
    for i,raw in enumerate(rows):
        row = {k:float(v) for k,v in raw.items()}
        assert all(map(isfinite,row.values()))
        assert (row["time_s"],row["time_lo_s"])==clock
        assert row["step"]==step and row["face"]==i+1
        assert row["radius_cm"]==state["r"][i+1] and row["u_cm_s"]==state["u"][i+1]
        assert row["p_gas"]==float(pressures[i]["p_gas"])
        assert row["du_dt"]==row["momentum_per_mass"]+row["mass_term"]
        if case=="control" and n==1:
            for name in ("pressure","gravity","advection","viscosity","radiation","net"):
                key = "momentum_per_mass" if name=="net" else name
                assert f32(row[key])==reference.frame["mom_"+name][i], (name,i+1)
    # Re-integrate the gas and add the static halo independently, using
    # the pressure/force export precision even for the sensitivity trials.
    r = state["r"]
    mass = [rho*shell_volume(a,b) for rho,a,b in zip(state["rho"],r[:-1],r[1:],strict=True)]
    frame = {"mom_gravity":[f32(float(row["gravity"])) for row in rows]}
    check_gravity(reference._replace(state=state,mass=mass,frame=frame),halo)
    return dict(T=state["T"],rho=state["rho"],xH2=state["x_chem_2"],xHD=state["x_chem_6"],
                p_gas=[float(p["p_gas"]) for p in pressures],
                **{key:[float(r[key]) for r in rows]
                   for key in ("u_cm_s","gravity","pressure","du_dt","pressure_separate")})


def contrasts(values):
    # Retain the signed sensitivity and both truncation differences at
    # the very same radius. Positions are outer faces or cell numbers.
    for field,a in values["control",1].items():
        b = values["control",2][field]
        x = values["association",1][field]
        y = values["association",2][field]
        for i,(c1,c2,s1,s2) in enumerate(zip(a,b,x,y,strict=True),1):
            yield dict(field=field,index=i,control=c2,association=s2,
                       full_change=s1-c1,half_change=s2-c2,
                       control_refinement=c2-c1,association_refinement=s2-s1,
                       change_refinement=(s2-c2)-(s1-c1))


def verify(root,trial,forces,out):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    work,profiles = measure_trials(root,trial,440,CASES,"inner_response.jl",
                                   solver=SOLVER,subdivisions=(1,2))
    reference = snapshot(root,440)
    halo = tomllib.loads((root/"boundary.toml").read_text())["ext_halo"]
    values = {(case,n):endpoint(trial,forces,case,n,reference,halo) for case in CASES for n in (1,2)}
    out.mkdir()
    save(out/"work.csv",work)
    save(out/"profiles.csv",profiles)
    save(out/"response.csv",contrasts(values))


if __name__=="__main__":
    verify(*map(Path,sys.argv[1:]))
