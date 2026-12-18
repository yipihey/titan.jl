"""Cross-check selected faces, fixed-radius mass changes and inflow."""
import csv
import math
from pathlib import Path
import sys


def rows(path):
    with path.open() as f:
        for row in csv.DictReader(f):
            yield {k: float(v) if v != "missing" else math.nan for k,v in row.items()}


def surface_criteria(face, nz, *, reach=6):
    # Reconstruct Titan's diagnostic from replayed fields. Face numbers
    # count shell outer edges, so the first interior face is 1 here.
    if not isinstance(reach,int) or reach<1:
        raise ValueError("Expected a positive face count")
    sub = 0
    for i in range(1,nz):
        f = face(i)
        if f["rho"] < 1e-10 or abs(f["u_cm_s"]) >= .25*max(f["cs_inner"],f["cs_outer"]):
            break
        sub = i
    rho = face(1)["rho"]
    sonic = 0
    if sub and rho >= 1e-5:
        for i in range(sub+1,min(nz,sub+reach+1)):
            f = face(i)
            sound = min(f["cs_inner"],f["cs_outer"])
            if -f["u_cm_s"] >= sound:
                sonic = i
                break
    jump = sonic > 1 and face(sonic)["u_cm_s"]-face(sub)["u_cm_s"] < -.5*sound
    atomic = rho >= 1e-3 or (rho >= 1e-4 and face(1)["xH2"] < .25)
    formed = atomic and (jump or (rho >= 1e-2 and sub >= 2))
    edge = (sonic-1 if sonic else sub) if formed else 0
    shock = sonic if formed and jump else 0
    return dict(sub=sub,sonic=sonic,jump=jump,atomic=atomic,edge=edge,shock=shock)


def selection(face, nz):
    result = surface_criteria(face,nz)
    return result["edge"],result["shock"]


def check(path, diagnostic, balance=False):
    archive = {r["step"]:r for r in rows(diagnostic)}
    faces = {(r["step"],r["face"]):r for r in rows(path/"faces.csv")}
    prev = None
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["step","core","peak_face","mach","peak_static","peak_current_on_previous_core",
                     "first_static","gravity","pressure","radiation","viscosity","advection","du_dt"]
                    if balance else ["step","dt_s","old_core","new_core","old_face_change_sun",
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
        def static(i):
            v = face(i)
            return (v["pressure"]+v["gravity"]+v["radiation"])/abs(v["gravity"])
        def peak(n):
            return max((abs(static(i)) for i in range(1,n+1)),default=math.nan)
        if core:
            assert peak(core)==r["max_force_rel"]
        else:
            assert math.isnan(r["max_force_rel"])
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
            if not balance:
                writer.writerow([int(step),r["dt_s"],int(prev["core"]),core,
                                 *split("core"),*split("edge"),ratio,r["max_force_rel"]])
        if balance:
            i = max(range(1,core+1),key=lambda j:abs(static(j)),default=0)
            v = face(i) if i else {}
            mach = v["u_cm_s"]/v["cs_inner"] if i else math.nan
            old = peak(int(prev["core"])) if prev else math.nan
            writer.writerow([int(step),core,i,mach,peak(core),old,static(1),
                             *(v.get(k,math.nan) for k in
                               ("gravity","pressure","radiation","viscosity","advection","du_dt"))])
        prev = r


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if len(sys.argv)!=3 and not (len(sys.argv)==4 and sys.argv[3]=="--balance"):
        sys.exit("Expected SURFACE_DIR DIAGNOSTICS [--balance]")
    check(Path(sys.argv[1]),Path(sys.argv[2]),balance=len(sys.argv)==4)
