"""Reconstruct first surface selection and measure support around dissociation.

python3 -B test/check_spectrum_onset.py ARCHIVE COMPARISON_DIR
Run after scripts/cloud_spectrum.py. Reads only saved profiles and checkpoints.
"""
import math
from pathlib import Path
import sys
import tomllib

from check_cloud_surface import surface_criteria
from cloud_acoustics import sound_speed
from cloud_centre import M_SUN
from cloud_density import audit_gravity
from cloud_resolution import resolution
from compare_cloud_forces import R_SUN, snapshot, through_radius
from compare_projection_window import records, save
from refinement_cost import stamp


def selection(snap):
    """Replay with inferred sound speeds at both Float32 rounding limits."""
    s,f = snap.state,snap.frame
    nz = len(s["rho"])
    speeds = [sound_speed(f,s,k) for k in range(nz)]
    def trial(sign):
        def cs(k):
            assert speeds[k] and f["cv_mach"][k]>=2**-126
            return speeds[k]*(1+sign*2**-24)
        def face(j):
            return dict(u_cm_s=s["u"][j],rho=s["rho"][j-1],xH2=s["x_chem_2"][j-1],
                        cs_inner=cs(j-1),cs_outer=cs(j))
        core = next((i for i in range(1,nz) if abs(s["u"][i])>=.1*cs(i-1)),nz)-1
        return dict(core=core,**surface_criteria(face,nz))
    low,high = trial(-1),trial(1)
    assert low==high, "Surface decision uncertain at saved Mach precision"
    return low


def support(root,model,events,*,source=None,anchor=(0,(0.,0.))):
    directory = root/model
    diagnostic = list(records((source or directory)/"diagnostics.csv"))
    first=int(float(diagnostic[0]["step"]))
    halo = tomllib.loads((directory/"boundary.toml").read_text()).get("ext_halo")
    for i in sorted(events):
        snap = snapshot(directory,i,anchor=anchor)
        s,f = snap.state,snap.frame
        assert first<=i<first+len(diagnostic)
        d = diagnostic[i-first]
        assert float(d["step"])==i
        assert stamp(d,"time")==(snap.time,snap.time_lo) and float(d["T_c"])==s["T"][0]
        limits = selection(snap)
        j,edge,shock = (limits[k] for k in ("core","edge","shock"))
        assert j+1==float(d["j_hydrostatic"]) and edge+1==float(d["j_surface"])
        assert bool(edge)==bool(float(d["has_protostar"]))
        for k,mass,radius in ((j,"M_hydrostatic","R_hydrostatic"),
                              (edge,"M_surface","R_surface"),(shock,"M_enclosed_shock","R_accretion_shock")):
            if k:
                assert s["m"][k]/M_SUN==float(d[mass]) and s["r"][k]/R_SUN==float(d[radius])
        assert j>0
        local = list(resolution(i,snap))[:j]
        assert all(r["jeans_over_dr"] is not None for r in local)
        forces = through_radius(snap,j)
        ratio = [(f["mom_pressure"][k]+f["mom_radiation"][k])/abs(f["mom_gravity"][k])
                 for k in range(j)]
        worst = max(range(j),key=lambda k:abs(ratio[k]-1))
        yield dict(model=model,step=i,events=" ".join(events[i]),**limits,
            central_K=s["T"][0],central_h2=s["x_chem_2"][0],rho=s["rho"][0],
            central_K_over_next=s["T"][0]/s["T"][1],rho_over_next=s["rho"][0]/s["rho"][1],
            core_radius_solar=s["r"][j]/R_SUN,surface_solar=float(d["M_surface"]),
            surface_radius_solar=float(d["R_surface"]),first_face_support=ratio[0],
            worst_core_face=worst+1,support_at_worst=ratio[worst],
            core_min_jeans_per_cell=min(r["jeans_over_dr"] for r in local),
            **audit_gravity(snap,halo),**forces)


def compare(root,out,models=("dunham","racppk")):
    events = {model:{} for model in models}
    for r in records(out/"brackets.csv"):
        for model,column in zip(events,("base_step","trial_step"),strict=True):
            for i in (int(r[column])-1,int(r[column])):
                events[model].setdefault(i,[]).append(r["event"])
    save(out/"support.csv",(r for m in events for r in support(root,m,events[m])))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    compare(*map(Path,sys.argv[1:]))
