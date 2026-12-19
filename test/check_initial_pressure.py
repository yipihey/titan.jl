"""Check z=19 startup forces against the pressure differences the grid can represent."""
from itertools import groupby
from math import fsum, isfinite, pi, ulp
from pathlib import Path
from struct import Struct
import sys

from abn02_initial import audit, support_join
from abn02_density import M_SUN
from check_cloud_resume import require
from cloud_prefix import pinned_provenance
from compare_cloud_forces import snapshot, through_radius
from compare_projection_window import save
from verification_csv import records


F32 = Struct("<f")


def steps(path):
    for k, group in groupby(records(path), key=lambda r: int(r["step"])):
        yield k, [{key:float(x) for key,x in r.items() if key!="case"} for r in group]


def verify_row(row, i, snap):
    state = snap.state
    r, dual, p, q = (row[key] for key in ("r","dual","p","q"))
    require(all(map(isfinite,row.values())) and p>0 and q>0, "Invalid pressure row")
    require((row["j"],r,row["u"],row["w"],row["rho"],row["T"])==
            (i+1,state["r"][i+1],state["u"][i+1],state["w"][i+1],state["rho"][i],state["T"][i]),
            "Pressure row differs from saved state")
    # Rebuild area in the same order as the offline pressure probe.
    area=4*pi*(r*r)
    require(dual>0 and row["pressure"]==area*(p-q)/dual and
            row["spacing"]==area*max(ulp(p),ulp(q))/dual, "Invalid pressure difference")
    require(F32.unpack(F32.pack(row["pressure"]))[0] == snap.frame["mom_pressure"][i],
            "Different pressure acceleration in explorer")


def fit(rows,faces,n):
    # Each prescribed pressure drop is f times g M_dual/A. Sum the
    # unscaled drops across the whole fit to recover f independently of
    # the rounded or zero gradients on individual faces.
    def gravity(face):
        return -face["g_gas_cm_s2"]-face["g_dm_cm_s2"]
    drops = [gravity(a)*b["dual"]/(4*pi*b["r"]**2)
             for a,b in zip(faces[:n],rows[:n],strict=True)]
    f=(rows[0]["p"]-rows[n-1]["q"])/fsum(drops)
    require(0<f<=1, "Invalid inferred support")
    for row,face,drop in zip(rows[:n],faces[:n],drops,strict=True):
        unit=max(ulp(row["p"]),ulp(row["q"]))
        yield dict(face=face["face"],gas_msun=face["gas_msun"],r_pc=face["r_pc"],
                   pressure_spacing=unit,gravity=gravity(face),support_fit=f,
                   target_spacings=f*drop/unit,actual_spacings=(row["p"]-row["q"])/unit,
                   support=row["pressure"]/gravity(face))


def measure(root,path,stop):
    """Recheck all profile accelerations and compare the fitted core separately."""
    faces=list(audit(root))
    data=[]
    for k,(step,rows) in zip(range(stop+1),steps(path),strict=True):
        require(step==k, "Incomplete pressure history")
        snap=snapshot(root,k)
        require(len(rows)==len(snap.mass)-1, "Missing interior faces")
        for i,row in enumerate(rows):
            verify_row(row,i,snap)
            require(i==0 or rows[i-1]["q"]==row["p"], "Inconsistent adjacent pressure")
        if k==0:
            n=support_join(root,snap.state["m"])
            require(n>0, "No pressure fit")
            detail=list(fit(rows,faces,n))
            # Include the last face with zero initial acceleration and all
            # faces inward of it, even resolved ones. Use this same region
            # for the subsequent steps.
            last=max((d["face"] for d in detail if d["actual_spacings"]==0),default=0)
            initial=rows
        delta=[abs(x["u"]-y["u"]) for x,y in zip(rows,initial,strict=True)]
        scale=-snap.frame["mom_gravity"][0]
        moments=through_radius(snap,n)
        data.append(dict(step=k,time_s=snap.time,time_lo_s=snap.time_lo,
                         zero_faces=sum(x["pressure"]==0 for x in rows[:n]),
                         signed_first_over_g=rows[0]["pressure"]/scale,
                         spacing_first_over_g=rows[0]["spacing"]/scale,
                         last_initial_zero=last,inner_du_max=max(delta[:last],default=None),
                         core_du_max=max(delta[:n]),core_pressure=moments["pressure"],
                         core_net=moments["net"],core_msun=moments["mass_g"]/M_SUN))
    return detail,data


def write(root,pin,pressure,out,stop):
    pinned_provenance(root,pin,range(stop+1))
    detail,data=measure(root,pressure,stop)
    out.mkdir()
    save(out/"fit.csv",detail)
    save(out/"startup.csv",data)


if __name__=="__main__":
    write(*map(Path,sys.argv[1:5]),int(sys.argv[5]))
