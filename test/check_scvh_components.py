"""Separate pressure differences at common density and T, then at common u."""
from itertools import permutations
import math
from pathlib import Path
import sys

from scvh_core import CORE, CELL, EPS, TABLES, table, stencil, indexed, numeric, save
from scvh_energy import OFFSET

METHODS={"linear":2,"cubic":4}
TERMS=("atomic","trace","H2","Hp","He_ions","separate","H_material","He_material")


def close(a,b,scale):
    # Allow rounding in the two four-node polynomial evaluations or
    # the telescoping thermodynamic differences at the specified scale.
    assert abs(a-b)<=128*EPS*scale,(a,b,scale)


def species(tables,r,size):
    t,p=map(math.log10,(r["T"],r["P"]))
    def interp(tb):
        return math.fsum(w*z*tb[1][j][1][i] for j,w in stencil(tb[0],t,size)
                         for i,z in stencil(tb[1][j][0],p,size))
    for name,source in tables.items():
        a,b,d,e=map(interp,source)
        for key,val in (("density",d),("energy",e)):
            close(val,math.log10(r[f"{name}_{key}"]),max(1,abs(val)))
        # Per-nucleus conversion, SCVH95 equations 36 and 37.
        if name=="h":
            norm=1+3*a+b
            close(r["h2"],4*a/norm,1)
            close(r["hp"],1-4*a/norm-2*b/norm,1)
        else:
            norm=1+2*a+b
            close(r["hep"],3*b/norm,1)
            close(r["hepp"],1-3*(a+b)/norm,1)
    return min(r["h2"],r["hp"],1-r["h2"]-r["hp"],r["hep"],r["hepp"],1-r["hep"]-r["hepp"])>=0


def differences(field,original,thermal,states,r):
    # Average marginal changes across all six orders for the three
    # population adjustments. Their individual increments interact.
    y=[states[str(i)][field] for i in range(8)]
    changes={k:[] for k in TERMS[2:5]}
    for order in permutations(range(3)):
        start=0
        for bit in order:
            end=start+(1<<bit)
            changes[TERMS[2+bit]].append(y[end]-y[start])
            start=end
    H,He=states["H"][field],states["He"][field]
    X=r["X"]
    if field=="u":
        a,b=X,1-X
        h_ref,he_ref=r["h_energy"]-OFFSET,r["he_energy"]
    else:
        # Project the separate pressure responses using volume fractions
        # so that equal pressures reproduce the imposed common pressure.
        a,b=X*r["rho"]/r["h_density"],(1-X)*r["rho"]/r["he_density"]
        close(a+b,1,1)
        h_ref=he_ref=r["P"]
    return dict(atomic=thermal-original,trace=y[0]-thermal,
                **{k:math.fsum(v)/6 for k,v in changes.items()},
                separate=a*H+b*He-y[7],
                H_material=a*(h_ref-H),He_material=b*(he_ref-He))


def audit(tab,folder):
    tables={n:[table(tab/name,c) for c in (2,3,4,6)] for n,name in zip(("h","he"),TABLES)}
    native=indexed(CORE/"ions/equilibrium/targets.csv","step","k")
    directory=CELL/"scvh"
    saved=indexed(directory/"energy.csv","step","k")
    fixed=indexed(directory/"cells.csv","step","k","model","case")
    faces=indexed(CORE/"support/faces.csv","step","face")
    reference=indexed(directory/"decomposition.csv","step","face","method")
    pop=indexed(folder/"populations.csv","step","k","method")
    atomic=indexed(folder/"atomic.csv","step","k","method")
    eos=indexed(folder/"eos.csv","step","k","method","name")
    assert len(pop)==2*len(saved)==364
    costs={}
    output=[]
    for key in saved:
        step,k=key
        gas=numeric(native[key],("checkpoint",))
        old=saved[key]
        for method,size in METHODS.items():
            label=(*key,method)
            r=numeric(pop[label],("method","valid"))
            assert (r["T"],r["rho"])==(gas["T"],gas["rho"])
            assert r["P"]==float(fixed[(*key,"archive","stored")][method])
            assert r["X"]==float(old["X"])
            valid=species(tables,r,size)
            assert str(valid).lower()==pop[label]["valid"]
            if not valid:
                assert method=="cubic" and r["hepp"]<0 and label not in atomic
                continue
            th=numeric(atomic[label],("method",))
            assert (th["u0"],th["p0"])==(gas["u"],gas["p"])
            states={i:numeric(eos[(*label,i)],("method","name")) for i in (*map(str,range(8)),"H","He")}
            assert max(abs(z[f]) for z in states.values() for f in ("du","dp"))<=64*EPS
            dp,du=(differences(q,gas[q],th[q],states,r) for q in ("p","u"))
            # Use an exact finite secant for the thermal readjustment.
            # Each contribution to the energy difference is assigned
            # the same response, so the terms sum to the fixed-u step.
            gap=r["X"]*r["h_energy"]+(1-r["X"])*r["he_energy"]-gas["u"]-r["X"]*OFFSET
            slope=(r["P"]-float(old[method]))/gap
            close(math.fsum(du.values()),gap,OFFSET)
            close(math.fsum(dp.values()),r["P"]-gas["p"],gas["p"])
            final={k:dp[k]-slope*du[k] for k in TERMS}
            close(math.fsum(final.values()),float(old[method])-gas["p"],gas["p"])
            costs[label]=final
            for term in TERMS:
                output.append(dict(step=step,k=k,method=method,term=term,
                    du=du[term],dp=dp[term],secant=slope,fixed_u=final[term]))
    assert len(atomic)==len(costs)==310 and len(eos)==10*len(costs)
    summary=[]
    for (step,face,method),record in reference.items():
        a,b=(costs.get((step,str(i),method)) for i in (int(face),int(face)+1))
        if a is None or b is None:
            continue
        row=numeric(faces[step,face])
        scale=4*math.pi*row["radius_cm"]**2/row["dual_g"]
        parts={key:scale*(a[key]-b[key]) for key in TERMS}
        end=float(record["same_u"])
        close(row["du_dt"]+math.fsum(parts.values()),end,scale*(row["p"]+row["p_right"]))
        summary.append(dict(step=step,face=face,method=method,original=row["du_dt"],**parts,final=end))
    return output,summary


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Expected SCVH95 RAW NEW_OUT")
    result,acceleration=audit(*map(Path,sys.argv[1:3]))
    out=Path(sys.argv[3])
    out.mkdir()
    save(out/"components.csv",result)
    save(out/"acceleration.csv",acceleration)
