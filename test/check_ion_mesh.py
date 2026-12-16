"""Independent mass-grid reconstruction and checks of the coupled evolution."""
import argparse
import math
from itertools import accumulate,groupby
from pathlib import Path
import sys
import tomllib

from check_ion_clock import verify
from check_ion_paired import lw_limits
from check_ion_radhydro import EPS,GROUPS,SPECIES,initial_inventory,shell_volume,table

BAND=range(11,26)
# First scheme retained for the unsloped control and two failed starts.
ENERGY="16fd108e70c7048c309f64c4fc283da46d8176928e71c080c7289453f7f8477b"
THERMAL="86690111a62d8a15ef4ed4781a3e29d905225b51411961d7b5a653a1b177fa63"
CASES={"flat":(2,False,ENERGY),"t2":(2,True,THERMAL),"t4":(4,True,THERMAL)}
VANLEER="bde2232805cd8d49feaad6ba6d76df7d83081136c708afa095afaf91a6753fe1"
HARMONIC={"v2":(2,True,VANLEER),"v4":(4,True,VANLEER)}
GRADED="8f4cb40ec529fc8ccc53e7d12c067fc904c08a032babb014b2fa447fd58cf6ae"
GRIDS={**CASES,**HARMONIC,"t8":(8,True,THERMAL),"g8":(8,True,GRADED)}
LIMIT=.1


def lw_alone(run,steps,costs):
    """Count corrections that would pass the other ordinary equation tests."""
    total=0
    for n,group in groupby(costs,key=lambda row:row["n"]):
        item,=lw_limits(run/f"step-{n+1}",list(group))
        assert item["above_target"]==steps[n]["work"]
        total+=item["lw_alone"]
    return total


def centroid(a,b):
    return .75*(a+b)*(a*a+b*b)/(a*a+a*b+b*b)


def limited(r,x,k,bounds=None):
    left=(x[k]-x[k-1])/(r[k]-r[k-1])
    right=(x[k+1]-x[k])/(r[k+1]-r[k])
    if left*right<=0:
        return 0.
    if bounds is None:
        return math.copysign(min(abs(left),abs(right)),left)
    a,b=bounds
    slope=2*left*right/(left+right)
    return math.copysign(min(abs(slope),abs(x[k]-x[k-1])/(r[k]-a),
                             abs(x[k+1]-x[k])/(b-r[k])),slope)


def subdivisions(k,parts,graded=False):
    if graded and k<BAND.start:
        return max(1,parts//(2**(BAND.start-k)))
    return parts if k in BAND else 1


def reconstruct(snap,reference,start,parts,linear,*,harmonic=False,graded=False):
    """Preserve cell averages and audit the discrete kinetic quadrature separately."""
    src=table(reference,"start")
    children=table(start,"start")
    assert len(src)==100 and len(children)==sum(subdivisions(k,parts,graded) for k in range(1,101))
    old=snap["r"]
    centers=[centroid(a,b) for a,b in zip(old,old[1:])]
    new=dict(r=[0.],u=[0.],ir_lo=[])
    for g in GROUPS:
        new[f"E_{g}"]=[]
        new[f"F_{g}"]=[0.]
    report=[]
    j=0
    for k,a in enumerate(src):
        inv=initial_inventory(snap,k)
        assert a["k"]==k+1 and all(a[q]==inv[q] for q in a.keys() & inv.keys())
        assert a["nHm"]==a["nH2p"]==0 and a["ir_lo"]==snap["ir_lo"][k]
        l,h=old[k:k+2]
        low,high=snap["u"][k:k+2]
        if k==0:
            assert abs(low)<sys.float_info.min
            low=0.
        count=subdivisions(k+1,parts,graded)
        bounds=(l,h) if harmonic else None
        slope=limited(centers,snap["rho"],k,bounds) if linear and count>1 else 0.
        cells=children[j:j+count]
        radii=[l]+[l+(h-l)*(t/count) for t in range(1,count)]+[h]
        vols=[shell_volume(x,y) for x,y in zip(radii,radii[1:])]
        V=shell_volume(l,h)
        m=V*a["rho"]
        velocities=[low]
        masses=[]
        for t,b in enumerate(cells):
            x,y=radii[t:t+2]
            rho=a["rho"]+slope*(centroid(x,y)-centers[k])
            assert b["rho"]==rho>0 and b["k"]==j+t+1 and min(b["T"],b["pressure"])>0
            assert all(b[key]==a[key]*(rho/a["rho"]) for key in SPECIES)
            assert b["ir_lo"]==a["ir_lo"]
            masses.append(rho*vols[t])
            new["r"].append(y)
            new["ir_lo"].append(a["ir_lo"])
            for g in GROUPS:
                new[f"E_{g}"].append(snap[f"E_{g}"][k])
                fl,fr=snap[f"F_{g}"][k:k+2]
                f=shell_volume(l,y)/V
                value=fr if y==h else ((1-f)*(l*l)*fl+f*(h*h)*fr)/(y*y)
                new[f"F_{g}"].append(value)
        # Use the solver's sequential sum for the face interpolation.
        # Python 3.12 sum() compensates the rounding of these short vectors.
        cum=list(accumulate(masses))
        for t in range(count):
            w=cum[t]/cum[-1]
            velocities.append(high if t+1==count else low+w*(high-low))
        new["u"].extend(velocities[1:])
        pairs=list(zip(masses,velocities[:-1],velocities[1:],strict=True))
        dm=math.fsum([*masses,-m])/m
        dv=math.fsum([*vols,-V])/V
        # Normalize thermal defects with the larger of internal energy and
        # PV. Energy relative to neutral atoms can pass through zero.
        de=math.fsum([b["energy"]*w for b,w in zip(cells,masses)]+[-m*a["energy"]])
        de/=max(abs(m*a["energy"]),V*a["pressure"])
        p=math.fsum([w*.5*(u+v) for w,u,v in pairs]+[-.5*m*(low+high)])
        dp=p/(m*max(abs(low),abs(high))) if low or high else 0.
        kinetic=.25*m*(low*low+high*high)
        dk=math.fsum([.25*w*(u*u+v*v) for w,u,v in pairs]+[-kinetic])
        # The trapezoidal rule for linear u(m) overestimates its squared
        # integral. Subdivision removes a predictable fraction of that excess.
        predicted=-m*(high-low)**2/12*(1-math.fsum((w/m)**3 for w in masses))
        assert abs(dk-predicted)<=64*EPS*kinetic,(k,dk,predicted,kinetic)
        assert max(map(abs,(dm,dv,de,dp)))<=64*EPS,(k,dm,dv,de,dp)
        report.append(dict(k=k+1,first=j+1,last=j+count,mass=m,dm=dm,dv=dv,de=de,dp=dp,
                           kinetic=kinetic,kinetic_change=dk,predicted=predicted,pv=V*a["pressure"]))
        j+=count
    return new,children,report


def check(run,name,reference,source,boundary,stop=None,*,observe=None,limit=LIMIT):
    if not 0<limit<math.inf:
        raise ValueError("Expected a finite positive mechanical change limit")
    parts,linear,driver=GRIDS[name]
    first=run/"step-1"
    meta=tomllib.loads((first/"checkpoint/latest.toml").read_text())
    contract=meta["contract"]
    if contract["limit"]!=limit:
        raise ValueError(f"Expected change limit {limit}, checkpoint records {contract['limit']}")
    assert contract["driver"]["ion_mesh"]==driver
    grid=dict(parts=parts,linear=linear,band=list(BAND))
    if name in HARMONIC:
        grid["limiter"]="vanleer"
    if name=="g8":
        grid["inner_grading"]="dyadic"
    assert contract["grid"]==grid
    report=[]
    def prepare(snap):
        new,children,terms=reconstruct(snap,reference,first,parts,linear,harmonic=name in HARMONIC,graded=name=="g8")
        report.extend(terms)
        return new,lambda _,k:children[k]
    steps,front,cost,rejected,target=verify(run,source,boundary,limit,stop,refine=prepare,observe=observe)
    return report,steps,front,cost,rejected,target


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Verification requires assertions")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("name",choices=GRIDS)
    for arg in ("reference","source","boundary"):
        parser.add_argument(arg,type=Path)
    parser.add_argument("stop",type=int,nargs="?")
    parser.add_argument("--limit",type=float,default=LIMIT,help="Expected mechanical change limit")
    args=parser.parse_args()
    report,steps,_,_,rejected,_=check(args.root/args.name,args.name,args.reference,args.source,
                                       args.boundary,args.stop,limit=args.limit)
    print(args.name,len(steps),len(rejected),steps[-1]["time"],max(abs(a["de"]) for a in report))
