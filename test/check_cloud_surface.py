"""Cross-check selected faces, fixed-radius mass changes and inflow."""
import csv
import math
from pathlib import Path
import sys


def rows(path):
    with path.open() as f:
        for row in csv.DictReader(f):
            yield {k: float(v) if v != "missing" else math.nan for k,v in row.items()}


def selection(face, nz):
    # Reconstruct Titan's diagnostic from replayed fields. Face numbers
    # count shell outer edges, so the first interior face is 1 here.
    sub = 0
    for i in range(1,nz):
        f = face(i)
        if f["rho"] < 1e-10 or abs(f["u_cm_s"]) >= .25*max(f["cs_inner"],f["cs_outer"]):
            break
        sub = i
    rho = face(1)["rho"]
    sonic = 0
    if sub and rho >= 1e-5:
        for i in range(sub+1,min(nz,sub+7)):
            f = face(i)
            sound = min(f["cs_inner"],f["cs_outer"])
            if -f["u_cm_s"] >= sound:
                sonic = i
                break
    jump = sonic > 1 and face(sonic)["u_cm_s"]-face(sub)["u_cm_s"] < -.5*sound
    atomic = rho >= 1e-3 or (rho >= 1e-4 and face(1)["xH2"] < .25)
    if atomic and (jump or (rho >= 1e-2 and sub >= 2)):
        return (sonic-1 if sonic else sub), (sonic if jump else 0)
    return 0,0


def check(path, diagnostic):
    archive = {r["step"]:r for r in rows(diagnostic)}
    faces = {(r["step"],r["face"]):r for r in rows(path/"faces.csv")}
    prev = None
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["step","dt_s","old_core","new_core","old_face_change_sun",
                     "core_selection_sun","old_edge_change_sun","edge_selection_sun",
                     "inflow_estimate_over_flux","peak_core_static_error"])
    for r in rows(path/"surface.csv"):
        step = r["step"]
        sample = archive[step]
        core,edge,shock,acc = (int(r[k]) for k in ("core","edge","shock","acc"))
        for key in ("M_hydrostatic","R_hydrostatic","M_surface","R_surface",
                    "time_s","time_lo_s","Mdot_surface"):
            x,y = sample[key],r[key]
            assert x==y or math.isnan(x) and math.isnan(y), (step,key,x,y)
        assert core+1 == sample["j_hydrostatic"] and edge+1 == sample["j_surface"]
        assert (edge>0) == bool(sample["has_protostar"])
        def face(i):
            return faces[step,i]
        assert selection(face,int(sample["nz"])) == (edge,shock), step
        if not shock:
            assert math.isnan(sample["R_accretion_shock"]) and math.isnan(sample["M_enclosed_shock"])
        def slow(i):
            return abs(face(i)["u_cm_s"]) < 0.1*face(i)["cs_inner"]
        assert all(slow(i) for i in range(1,core+1)) and not slow(core+1)
        for name,i in (("hydrostatic",core),("surface",edge)):
            if i:
                assert r["M_"+name]==face(i)["mass_sun"]
                assert r["R_"+name]==face(i)["radius_cm"]/6.957e10
        ratio = math.nan
        if shock:
            assert shock==edge+1
            assert -face(shock)["u_cm_s"]>=min(face(shock)["cs_inner"],face(shock)["cs_outer"])
            assert sample["R_accretion_shock"]==face(shock)["radius_cm"]/6.957e10
            assert sample["M_enclosed_shock"]==face(shock)["mass_sun"]
        if edge:
            assert acc==min(edge+2,int(sample["nz"])-1)
            # Estimate from the densities on both sides of the sampling face.
            avg = 0.5*(face(acc)["rho"]+face(acc+1)["rho"])
            est = -4*math.pi*face(acc)["radius_cm"]**2*avg*face(acc)["u_cm_s"]*3.15576e7/1.98847e33
            assert math.isclose(est,r["Mdot_surface"],rel_tol=8*sys.float_info.epsilon)
            assert face(acc)["inward_sun_yr"]==r["flux_sun_yr"]
            ratio = est/r["flux_sun_yr"]
        if prev:
            assert step == prev["step"]+1
            assert (r["time_s"]-prev["time_s"])+(r["time_lo_s"]-prev["time_lo_s"]) == r["dt_s"]
            def split(key):
                old,new = prev[key],r[key]
                if not old or not new:
                    return math.nan,math.nan
                at_old = face(old)["mass_sun"]
                return at_old-faces[step-1,old]["mass_sun"],face(new)["mass_sun"]-at_old
            writer.writerow([int(step),r["dt_s"],int(prev["core"]),core,
                             *split("core"),*split("edge"),ratio,r["max_force_rel"]])
        prev = r


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check(*map(Path,sys.argv[1:]))
