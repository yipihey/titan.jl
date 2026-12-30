"""Probe force geometry at a fixed face without evolving or remapping a checkpoint."""
import csv
import math
from pathlib import Path
import sys

from compare import rows
from core_support import limited
from graded_force_rate import inflow, response, transport_response
from gravity import G
from profiles import RSUN, checkpoint


def stencil(m,r,u,d,p,j,stride):
    # Three grouped shells around j suffice for the inward momentum stencil.
    # Keep the origin and interior data needed by the density limiter too.
    if stride<1 or j<2*stride or j+3*stride>len(p):
        raise ValueError("incomplete stencil")
    ids = [j+i*stride for i in range(-2,4)]
    def mean(q,a,b):
        volume = r[b]**3-r[a]**3
        return math.fsum((r[k+1]**3-r[k]**3)*q[k] for k in range(a,b))/volume
    R = [r[i] for i in ids]
    V = [u[i] for i in ids]
    D = [mean(d,a,b) for a,b in zip(ids,ids[1:])]
    dm = (m[j+stride]-m[j-stride])/2
    if not math.isclose(dm,2*math.pi/3*(D[1]*(R[2]**3-R[1]**3)+D[2]*(R[3]**3-R[2]**3)),rel_tol=1e-6):
        raise ValueError("mass mismatch")
    g = G*m[j]/r[j]**2
    jump = mean(p,j-stride,j)-mean(p,j,j+stride)
    support = 4*math.pi*r[j]**2*jump/(dm*g)
    mdot,pdot = inflow(R,V,D,2)
    adv = (pdot-u[j]*mdot)/(dm*g)
    cap = (limited(R,V,D,2)-u[j]*mdot)/(dm*g)
    return (r[j]/RSUN,math.log(R[3]/R[2]),response(*R[1:4]),transport_response(R,2),
            support,adv,cap,support-1+adv,support-1+cap)


def audit(raw,fresh,archive,parent):
    data = {}
    for row in rows(raw):
        data.setdefault(int(row["step"]),[]).append(row)
    for root,step,n,faces in [(fresh,175,100,(18,19,24,25)),(archive,225,100,(18,19,24,25)),
                              *((parent,s,209,(26,27,51,52)) for s in (601,602,636,637))]:
        _,(m,r,u,d) = checkpoint(root,step,n,("m","r","u","rho"))
        profile = data[step]
        if len(profile)!=n-1 or any(int(q["shell"])!=i or float(q["rho"])!=d[i-1] or
                float(q["r_Rsun"])!=r[i]/RSUN or float(q["u"])!=u[i] for i,q in enumerate(profile,1)):
            raise ValueError("wrong pressure profile")
        p = [float(q["p_gas"])+float(q["p_turb"]) for q in profile]
        for j in faces:
            for stride in ((1,) if n==100 else (1,2,4,5)):
                result = stencil(m,r,u,d,p,j,stride)
                if stride==1 and not math.isclose(result[4],float(profile[j-1]["support"]),rel_tol=1e-10):
                    raise ValueError("native pressure mismatch")
                yield step,n,j,stride,*result


if __name__=="__main__":
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow("step nz face stride r_Rsun log_width quadratic_response linear_response support harmonic_g limited_g subtotal_g limited_subtotal_g".split())
    for record in audit(*map(Path,sys.argv[1:])):
        writer.writerow([f"{x:.10g}" for x in record])
