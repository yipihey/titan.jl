"""Check when inner faces reverse and separate stress sampling from evolution."""
from itertools import pairwise
from math import fsum, pi
from pathlib import Path
from struct import pack
import sys

from aperture_history import elapsed, series
from cloud_prefix import pinned_provenance
from cloud_spectrum import check
from cloud_viscosity import tensor_stress
from compare_cloud_forces import snapshot, R_SUN
from compare_cloud_states import shell_volume
from compare_projection_window import save


def reversal(sequence,face):
    changes = [(a,b) for a,b in pairwise(sequence)
               if (a[face]["u_outer_cm_s"]>0)!=(b[face]["u_outer_cm_s"]>0)]
    check(len(changes)==1,"Need one velocity reversal")
    a,b = changes[0]
    x,y = a[face],b[face]
    check(x["u_outer_cm_s"]<=0<y["u_outer_cm_s"],"Expected expansion")
    frac = -x["u_outer_cm_s"]/(y["u_outer_cm_s"]-x["u_outer_cm_s"])
    peak = max(sequence,key=lambda r:r[face]["enclosed"])
    check(peak is a or peak is b,"Mass maximum outside velocity bracket")
    return a,b,frac


def stress(q,face,stride):
    """Recalculate the stress moment inside a shared sphere, in erg."""
    h = q.config["hydro"]
    check(h["cq1"]==0 and not h["hydrostatic"],"Requires pure quadratic viscosity")
    n = face//stride
    check(n*stride==face and face+stride<len(q.mass),"Bad grouping")
    r,u = (q.state[key][::stride] for key in ("r","u"))
    mass,stress_moment,heating = [],[],[]
    for j in range(n+1):
        m = fsum(q.mass[j*stride:(j+1)*stride])
        rho = q.state["rho"][j] if stride==1 else m/shell_volume(r[j],r[j+1])
        # The sound speed drops out exactly with cq1=0.
        qf,heat = tensor_stress(h,r[j],r[j+1],u[j],u[j+1],rho,0.)
        mass.append(m)
        stress_moment.append(4*pi*((r[j]+r[j+1])/2)**3*qf)
        heating.append(heat)
    if stride==1:
        for i in range(1,n+1):
            acc = (stress_moment[i-1]-stress_moment[i])/(r[i]*((mass[i-1]+mass[i])/2))
            check(pack("<f",acc)==pack("<f",q.frame["mom_viscosity"][i-1]) or
                  acc==q.frame["mom_viscosity"][i-1]==0,"Viscous acceleration mismatch")
    # Use only the inner shell's share of the dual mass on the last face.
    f = mass[n-1]/(mass[n-1]+mass[n])
    moment = stress_moment[0]-(1-f)*stress_moment[n-1]-f*stress_moment[n]
    return moment,fsum(heating[:n])


def measure(root,history,name,anchor,faces,reference):
    seq = series(history/(name+".csv"))
    centre_peak = max(seq,key=lambda r:r[anchor]["T_c"])[anchor]
    for k in faces:
        a,b,f = reversal(seq,k)
        left,right = a[k],b[k]
        def blend(l,r):
            return (1-f)*l+f*r
        def field(key):
            return blend(left[key],right[key])
        steps = [int(t["step"]) for t in (left,right)]
        pinned_provenance(root,history/name/"prefix.sha256",steps)
        index = int(left["native"])
        stride = index//k
        check(stride in (1,2) and index==stride*k,"Unexpected shell split")
        snapshots = [snapshot(root,i) for i in steps]
        for q,t in zip(snapshots,(left,right)):
            check(q.state["r"][:index+stride+1:stride]==reference[:k+2],
                  "Grouping changed the aperture or its neighbour")
            check((q.time,q.time_lo,q.state["r"][index]/R_SUN,q.state["u"][index])==
                  (t["time_s"],t["time_lo_s"],t["r_Rsun"],t["u_outer_cm_s"]),"Unmatched reversal")
        result = {}
        for prefix,group in (("native",1),("shared",stride)):
            moments,heat = zip(*(stress(q,index,group) for q in snapshots))
            result[prefix+"_erg"] = blend(*moments)
            result[prefix+"_erg_s"] = blend(*heat)
        yield dict(grid=name,face=k,r_Rsun=left["r_Rsun"],left=steps[0],right=steps[1],fraction=f,
                   anchor=anchor,anchor_left=a[anchor]["enclosed"],anchor_right=b[anchor]["enclosed"],
                   anchor_mass=blend(a[anchor]["enclosed"],b[anchor]["enclosed"]),
                   local_mass=field("enclosed"),peak_T=centre_peak["T_c"],
                   peak_step=int(centre_peak["step"]),peak_anchor=centre_peak["enclosed"],
                   since_peak_s=elapsed(centre_peak,left)+f*elapsed(left,right),
                   **{key:field(key) for key in ("T_c","static","static_abs","viscosity","advection","net")},
                   **result)


if __name__=="__main__":
    base,fine,history,out = map(Path,sys.argv[1:5])
    anchor,*faces = map(int,sys.argv[5:])
    reference = snapshot(base,0).state["r"]
    save(out,(r for root,name in ((base,"base"),(fine,"fine"))
              for r in measure(root,history,name,anchor,faces,reference)))
