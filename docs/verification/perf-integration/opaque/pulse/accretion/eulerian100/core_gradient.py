"""Resolve an endpoint pressure jump using logarithmic means, retaining the EOS remainder."""
import csv
import math
from pathlib import Path
import sys

from collapse import MH
from compare import rows
from gravity import G
from profiles import checkpoint

KB, MHE, NA = 1.380649e-16, 6.646477e-24, 6.02214076e23


def particles(y,x):
    # Reference gas only. Follow _chem_comp_from_nuc and species_densities.
    hp,h2,hep,hepp,dp,hd = x
    h = (y[0]+2*y[1])/MH
    he = (3*y[2]+4*y[3])/MHE
    ratio = y[1]/math.sqrt(y[0]**2+1e-120)
    d = h*ratio/(1+ratio**4)**.25
    return (h+he+d+NA*y[-1], h*hp, -h*h2/2, he*(hep+2*hepp), d*(dp-hd))


def logmean(a,b):
    if min(a,b)<=0 or not math.isfinite(a+b):
        raise ValueError("nonpositive or nonfinite pressure factor")
    return a if a==b else (a-b)/math.log1p((a-b)/b)


def gradient(a,b):
    # P = k rho T q Z, with q the reference particle count per gram.
    # L(P) times the log jump of each factor sums to the pressure jump.
    rho,t,p,q = a
    d,temp,pr,qr = b
    n,nr = math.fsum(q),math.fsum(qr)
    z,zr = p/(KB*rho*t*n),pr/(KB*d*temp*nr)
    lp = logmean(p,pr)
    scale = lp/logmean(n,nr)
    return [lp*math.log1p((rho-d)/d),lp*math.log1p((t-temp)/temp),
            *(scale*(v-w) for v,w in zip(q,qr,strict=True)),lp*math.log1p((z-zr)/zr)]


def audit(raw,fresh,archive,parent):
    data = {}
    for row in rows(raw):
        data.setdefault(int(row["step"]),[]).append({k:float(v) for k,v in row.items()})
    for step,profile in data.items():
        root = fresh if step==175 else archive if step==225 else parent
        n = int(profile[0]["nz"])
        _,(m,r,d,t,y,x) = checkpoint(root,step,n,("m","r","rho","T","Y_nuc","x_chem"))
        if len(y)!=19*n or len(x)!=6*n or len(profile)!=n-1:
            raise ValueError("unexpected network")
        def state(i):
            if profile[i]["rho"]!=d[i] or profile[i]["T"]!=t[i] or profile[i]["shell"]!=i+1:
                raise ValueError("profile mismatch")
            return d[i],t[i],profile[i]["p_gas"],particles(y[i*19:i*19+19],x[i*6:i*6+6])
        for j in ((18,19,24,25) if n==100 else (26,27,51,52)):
            a = profile[j-1]
            factor = 8*math.pi*r[j]**4/(G*m[j]*(m[j+1]-m[j-1]))
            terms = [factor*v for v in gradient(state(j-1),state(j))]
            terms.append(a["a_turb"]/a["g_self"])
            if not math.isclose(math.fsum(terms),a["support"],rel_tol=1e-10):
                raise ValueError("pressure budget mismatch")
            yield step,n,j,a["r_Rsun"],*terms,a["support"]


if __name__=="__main__":
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow("step nz face r_Rsun density temperature nuclei Hplus H2 He_ions D_chem EOS_remainder turbulent support".split())
    for record in audit(*map(Path,sys.argv[1:])):
        writer.writerow([f"{x:.10g}" for x in record])
