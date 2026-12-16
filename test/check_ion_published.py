"""Bound interpolation errors in the published H₂⁺ partition function."""
import hashlib
import itertools
import math
from pathlib import Path
import sys

from check_ion_sound import KB, EPS
from check_mixed_lw import rows, save
from scvh_core import CORE, numeric, indexed
from cloud_dissociation import PLANCK, C

WIDTH=21376*PLANCK*C/KB
FIELDS=("rs","T0","step","k","phase","dissolve")


def basis(x,nodes):
    # Value and two derivatives of a product by the product rule,
    # also valid when x coincides exactly with a node.
    a,b,c=1.,0.,0.
    for z in nodes:
        a,b,c=a*(x-z),b*(x-z)+a,c*(x-z)+2*b
    return a,b,c


def centered(x,vec,absolute=False):
    a,b,c=vec
    sign=1 if absolute else -1
    return tuple(y*math.exp(-x/2) for y in (a,b+sign*a/2,c+sign*b+a/4))


def interpolant(table):
    assert hashlib.sha256(table.read_bytes()).hexdigest()=="967b4e3438ef307661b58c9b95fdb14ac0f18b445939640b37ae9904f531b3f1"
    points=[line.split() for line in table.read_text().splitlines()[6:14]]
    values=[(0.,44350.,0.)]
    for line in reversed(points):
        t,q=map(float,line[:2])
        if t>=5040:
            x=WIDTH/t
            values.append((x,4*q*math.exp(x/2),0.2*math.exp(x/2)))
    nodes=[p[0] for p in values]
    n=len(nodes)
    assert n==6
    # Convexity bounds the centered sum throughout by the endpoint max.
    cap=max(v+error for _,v,error in (values[0],values[-1]))
    def evaluate(t):
        assert t>=5040
        x=WIDTH/t
        sums=[0.]*3
        rnd=[0.]*3
        for z,v,err in values:
            sub=[w for w in nodes if w!=z]
            for i,w in enumerate(basis(x,sub)):
                k=w/basis(z,sub)[0]
                sums[i]+=k*v
                rnd[i]+=abs(k)*err
        # Differentiate the divided-difference remainder. The kth
        # derivative repeats the query knot k additional times.
        omega=basis(x,nodes)
        dd=[cap*math.factorial(k)/2**(n+k)/math.factorial(n+k) for k in range(3)]
        rem=[sum(math.comb(k,i)*abs(omega[i])*dd[k-i] for i in range(k+1)) for k in range(3)]
        bounds=centered(x,[a+b for a,b in zip(rem,rnd)],True)
        return centered(x,sums),bounds
    return evaluate


def verify_scan(scan):
    curves=list(rows(scan/"curve.csv"))
    roots=list(rows(scan/"stationary.csv"))
    assert len(curves)==1020 and len(roots)==8
    for case,dissolve in itertools.product(("bound_min","bound_max"),("true","false")):
        def select(data):
            return [r for r in data if (r["case"],r["dissolve"])==(case,dissolve)]
        coarse,fine=select(roots)
        assert (coarse["n"],fine["n"])==("128","256")
        assert coarse["fraction"]==fine["fraction"]
        assert fine["kind"]=="min" and abs(float(fine["slope"]))<=1e-11
        x=float(fine["fraction"])
        assert abs(x-float(fine["unconstrained"]))<=1e-11
        assert abs(float(fine["delta"]))<=1e-11
        for i,q in enumerate(select(curves),1):
            assert float(q["fraction"])==i/256
            assert float(q["delta"])>=0 and float(q["err"])<=1e-11
            assert (i/256-x)*float(q["slope"])>0


def audit(table,path,out):
    compute=interpolant(table)
    moments=[]
    for r in rows(path/"moments.csv"):
        a=numeric(r)
        expected,bounds=compute(a["T"])
        for i,k in enumerate(("Q","first","second")):
            # Compare independent Lagrange and Newton polynomials in
            # units of the complete spin count before cancellations.
            assert abs(expected[i]-a[k])<=128*EPS*44350
            a[k+"_bound"]=bounds[i]
        moments.append(a)
    assert len(moments)==9
    save(out/"moments.csv",moments)
    records={tuple(r[k] for k in FIELDS):r for r in rows(path/"published.csv")}
    assert len(records)==384
    errors=[]
    for row in rows(path/"direct.csv"):
        src=records[tuple(row[k] for k in FIELDS)]
        diff={k:abs(float(row[k+"_fd"])-float(src[k]))/max(1,abs(float(src[k])))
              for k in ("cv","chi_rho","chi_T","gamma")}
        assert all(float(row[k+"_fd"])*float(src[k])>0 for k in diff)
        errors.append(dict(**{k:row[k] for k in (*FIELDS,"h")},**diff,maxwell=abs(float(row["maxwell"]))))
    assert len(errors)==3*len(records)
    save(out/"direct.csv",errors)
    core={(r["step"],r["k"],r["dissolve"]):r for r in records.values() if r["phase"]=="core"}
    assert len(core)==364
    faces=indexed(CORE/"support/faces.csv","step","face")
    forces=[]
    for step,dissolve in itertools.product(map(str,range(279,293)),("true","false")):
        a,b=(core[step,k,dissolve] for k in ("1","2"))
        f=numeric(faces[step,"1"])
        change=math.fsum((float(a["P"]),-float(b["P"]),-f["p"],f["p_right"]))
        acc=f["du_dt"]+4*math.pi*f["radius_cm"]**2*change/f["dual_g"]
        forces.append(dict(step=step,dissolve=dissolve,original=f["du_dt"],corrected=acc,
                           T=a["T"],H2p=a["H2p"],gamma=a["gamma"]))
    save(out/"faces.csv",forces)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected TABLE4 SCAN PUBLISHED OUT")
    verify_scan(Path(sys.argv[2]))
    audit(Path(sys.argv[1]),Path(sys.argv[3]),Path(sys.argv[4]))
