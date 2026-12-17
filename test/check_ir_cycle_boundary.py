"""Trace the transient exterior IR flux from prescribed stage data.

Use the same impact annuli but independent cylinder volumes. No intermediate
storage of segment means or numerical stepping along a characteristic.
"""
from decimal import Decimal as D, localcontext
from itertools import groupby
import math
from pathlib import Path
import sys
from typing import NamedTuple

from check_ir_schedule import C, initial_profile, reference
from cloud_ray_balance import weights, history
from compare_projection_window import records, save

LIGHT=float(C)
GAMMA=2-math.sqrt(2.)
C2=(1-GAMMA)/(2-GAMMA)


class Segment(NamedTuple):
    length: float
    mean: float
    start: float
    chi: float
    source: float


class Slab(NamedTuple):
    width: float
    cells: dict
    beams: dict


def geometry(columns,medium):
    radii=[D(0)]+[m["r"] for m in medium]
    grid=weights(radii)
    disk={}
    for k,m in enumerate(medium,1):
        if k<32:
            continue
        for ring,(index,volume) in enumerate(grid[k-1],1):
            area=radii[ring]**2-radii[ring-1]**2
            length=4*volume*(radii[k]**3-radii[k-1]**3)/(3*area)
            for direction in (0,1):
                excess=columns[direction][index]+columns[direction+2][index]
                bath=m["bath"]
                a,b=initial_profile(excess,bath,m["chi"],m["q"],length)
                total=(length,excess+bath,a+bath,m["chi"],b+m["chi"]*bath)
                assert min(total)>=0
                disk[k,ring,direction]=Segment(*map(float,total))
    return disk,list(map(float,radii))


def effective(chi,q,bath,gain,ratio,h,project):
    # The projection adds (chi+1/h)*delta_I to the angular equation.
    # As a sensitivity test distribute it in proportion to projected I.
    if project:
        chi_eff=chi-(chi+1/h)*ratio/(1+ratio)
    else:
        chi_eff=chi
    return chi_eff,q+chi*bath,gain


def propagate(i,chi,q,x):
    if not chi:
        return i+q*x
    return i*math.exp(-chi*x)+q*(-math.expm1(-chi*x)/chi)


def beam(disk,slabs,anchor,face,ring,direction,bath):
    """Total intensity at a face for constant and reconstructed initial data.

    Shell k is bounded by faces k and k+1. Boundary samples precede the
    outgoing gain at that face. March backwards in light distance.
    """
    k=face-direction
    p=len(slabs)-1
    left=slabs[p].width
    trans,emission=1.,0.
    while True:
        if direction and k<anchor:
            value=emission+trans*slabs[p].beams[anchor,ring]
            return value,value
        if (k,ring,direction) not in disk:
            assert not direction and k>max(slabs[p].cells)
            value=emission+trans*bath
            return value,value
        s=disk[k,ring,direction]
        x=s.length
        while True:
            chi,q,_=slabs[p].cells[k]
            travel=min(x,left)
            emission+=trans*propagate(0.,chi,q,travel)
            trans*=math.exp(-chi*travel)
            left-=travel
            x-=travel
            if left==0:
                if p==0:
                    # At an exact interface use the downstream initial limit.
                    return (emission+trans*s.mean,
                            emission+trans*propagate(s.start,s.chi,s.source,x))
                p-=1
                left=slabs[p].width
            if x==0:
                break
        if direction and k>ring:
            trans*=slabs[p].cells[k][2]
            k-=1
        elif direction:
            direction=0
        else:
            k+=1


def flux(disk,radii,slabs,anchor,face,bath):
    outward=[]
    inward=[]
    for ring in range(1,face):
        weight=LIGHT*(radii[ring]**2-radii[ring-1]**2)/(4*radii[face-1]**2)
        for direction,store in enumerate((inward,outward)):
            pair=beam(disk,slabs,anchor,face,ring,direction,bath)
            assert all(math.isfinite(v) and v>=0 for v in pair)
            store.append(tuple(v*weight for v in pair))
    return tuple(math.fsum(a[i]-b[i] for a,b in zip(outward,inward,strict=True)) for i in range(2))


def stages(folder,probe,n,bath):
    def key(r):
        return r["case"],int(r["step"]),r["point"]
    data=groupby(records(probe/"media.csv"),key)
    beams=groupby(records(probe/"beams.csv"),key)
    for mode in ("constant","shape"):
        for path in ([mode] if mode=="constant" else [mode,"continued"]):
            for row in records(folder/path/"sequence.csv"):
                step,dt=int(row["step"]),float(row["dt_s"])
                pair=[]
                for point in ("tr","bdf"):
                    name,part=next(data)
                    index,light=next(beams)
                    assert index==name==(mode,step,point)
                    grid=list(part)
                    assert [int(r["k"]) for r in grid]==list(range(1,n+1))
                    assert all(float(r["dt"])==dt and float(r["bath"])==bath and
                               float(r["chi"])>0 and float(r["gain"])>=0 and
                               0<=float(r["defect"])<=8*n*sys.float_info.epsilon for r in grid)
                    assert next(int(r["k"])+1 for r in grid if float(r["tie"])>0)==32
                    assert next(int(r["k"])+1 for r in grid if float(r["tie"])==1)==35
                    assert all(float(r["tie"])==1 and float(r["gain"])==1 for r in grid[34:])
                    rays={}
                    for face in (32,35):
                        for j in range(1,face):
                            r=next(light)
                            assert (int(r["face"]),int(r["ring"]))==(face,j)
                            rays[face,j]=float(r["incident"])
                            assert 0<=rays[face,j]<math.inf
                    assert next(light,None) is None
                    pair.append((grid,rays))
                yield mode,step,dt,pair
    assert next(data,None) is next(beams,None) is None


def crossing(medium,boundary):
    """Impose one beam history on another medium over equal time spans."""
    def ends(slabs):
        return [math.fsum(s.width for s in slabs[:i+1]) for i in range(len(slabs))]
    a,b=ends(medium),ends(boundary)
    # Each duration was split and multiplied by c in binary64.
    assert abs(a[-1]-b[-1])<=4*math.ulp(a[-1])
    b[-1]=a[-1]
    i=j=0
    start=0.
    result=[]
    while i<len(a):
        end=min(a[i],b[j])
        assert end>start
        result.append(Slab(end-start,medium[i].cells,boundary[j].beams))
        i+=int(end==a[i])
        j+=int(end==b[j])
        start=end
    assert j==len(b)
    return result


def split(disk,r,bath,paired):
    """Separate the two input effects, averaging the two substitution orders."""
    a,b=paired["constant"],paired["shape"]
    for name in a:
        x,y=a[name],b[name]
        schedules=(x,crossing(x,y),crossing(y,x),y)
        for anchor in (32,35):
            for face in range(anchor+1,42):
                cases=[flux(disk,r,s,anchor,face,bath) for s in schedules]
                for profile,(aa,ab,ba,bb) in zip(("flat","reconstructed"),zip(*cases),strict=True):
                    yield dict(source=name,anchor=anchor,face=face,profile=profile,
                               aa=aa,ab=ab,ba=ba,bb=bb,boundary=((ab-aa)+(bb-ba))/2,
                               medium=((ba-aa)+(bb-ab))/2,interaction=(bb-ba)-(ab-aa))


def short_flight(medium,columns,disk,r,bath):
    # At half the shortest segment no face can see an inner boundary.
    # Compare the two unprojected profiles to a whole-sphere decimal
    # integration using excess intensities and no temporal slabs.
    distance=min(s.length for s in disk.values())/2
    exact=reference(medium,columns,D(distance))
    cells={i:effective(float(m["chi"]),float(m["q"]),bath,1.,0.,distance,False)
           for i,m in enumerate(medium,1)}
    slabs=[Slab(distance/4,cells,{}),Slab(distance*0.75,cells,{})]
    peak=max(abs(f) for row in exact[31:40] for f in row[:2])
    for face in range(33,42):
        trial=flux(disk,r,slabs,32,face,bath)
        for name,x,y in zip(("flat","reconstructed"),trial,exact[face-2][:2],strict=True):
            # At most 2*(face-1) incident streams, compared on a common
            # absolute flux scale to avoid division by nearly zero flux.
            assert abs(x-y)<=2*(face-1)*math.ulp(peak)
            yield dict(face=face,profile=name,duration_s=distance/LIGHT,
                       split=x,decimal=y,over_peak=abs(x-y)/peak)


def sample(folder,probe):
    medium=[{k:D(float(v)) for k,v in m.items()} for m in records(folder/"fixed/medium.csv")]
    bath=float(medium[0]["bath"])
    columns=history(folder/"input/ck/ck_000001042.h5",len(medium))
    disk,r=geometry(columns,medium)
    check=list(short_flight(medium,columns,disk,r,bath))
    mode=None
    paired={}
    rows=[]
    for case,step,dt,pair in stages(folder,probe,len(medium),bath):
        if mode!=case:
            mode=case
            profiles={name:[] for name in ("stages","projected","endpoint")}
            durations=[]
        durations.append(dt)
        for index,(grid,rays) in enumerate(pair):
            h=(GAMMA/2 if index==0 else C2)*dt*LIGHT
            for name,slices in profiles.items():
                if name=="endpoint" and index==0:
                    continue
                fraction=1. if name=="endpoint" else (1-C2 if index==0 else C2)
                cells={int(m["k"]):effective(*(float(m[key]) for key in ("chi","q","bath","gain","ratio")),
                                             h,name=="projected") for m in grid}
                slices.append(Slab(dt*LIGHT*fraction,cells,rays))
        # Include the first fully tied face and the leading disturbance,
        # extending beyond the radial light front for the whole interval.
        elapsed=math.fsum(durations)
        assert r[40]-r[34]>elapsed*LIGHT
        if (mode,step) in (("constant",1048),("shape",1051)):
            paired[mode]={k:v.copy() for k,v in profiles.items()}
        for name,slices in profiles.items():
            for anchor in (32,35):
                for face in range(anchor+1,42):
                    a,b=flux(disk,r,slices,anchor,face,bath)
                    target=float(pair[1][0][face-2]["flux"])
                    rows.append(dict(case=mode,step=step,elapsed_s=elapsed,source=name,anchor=anchor,
                                     face=face,solver=target,flat=a,reconstructed=b,
                                     delta_flat=target-a,delta_reconstructed=target-b))
    matched={(m["case"],m["source"],m["anchor"],m["face"]):m for m in rows
             if (m["case"],m["step"]) in (("constant",1048),("shape",1051))}
    decomposition=[]
    for item in split(disk,r,bath,paired):
        key=item["source"],item["anchor"],item["face"]
        a,b=(matched[mode,*key] for mode in ("constant","shape"))
        assert a["elapsed_s"]==b["elapsed_s"]
        assert item["aa"]==a[item["profile"]] and item["bb"]==b[item["profile"]]
        delta=b["solver"]-a["solver"]
        radial=(r[item["face"]-1]-r[item["anchor"]-1])/LIGHT
        if radial>a["elapsed_s"]:
            # Outside the light cone, swapping beam histories can affect
            # only rounding from the different time partitions.
            for x,y in (("aa","ab"),("ba","bb")):
                assert abs(item[x]-item[y])<=len(paired["shape"][item["source"]])*math.ulp(item[x])
        decomposition.append(dict(**item,radial_s=radial,solver_difference=delta,
                                  remainder=delta-(item["bb"]-item["aa"])))
    return rows,decomposition,check


def summarize(rows):
    def key(r):
        return r["case"],r["step"],r["anchor"]
    groups={}
    for row in rows:
        groups.setdefault(key(row),{}).setdefault(row["source"],[]).append(row)
    for (case,step,anchor),series in groups.items():
        base=series["stages"]
        peak=max(abs(r["solver"]) for r in base)
        assert peak>0
        row=dict(case=case,step=step,elapsed_s=base[0]["elapsed_s"],anchor=anchor,peak=peak)
        for method in ("flat","reconstructed"):
            worst=max(base,key=lambda r:abs(r["delta_"+method]))
            row["error_"+method]=abs(worst["delta_"+method])/peak
            row["face_"+method]=worst["face"]
        row["initial"]=max(abs(r["flat"]-r["reconstructed"]) for r in base)/peak
        for name in ("endpoint","projected"):
            row[name]=max(abs(r[m]-s[m]) for r,s in zip(base,series[name],strict=True)
                          for m in ("flat","reconstructed"))/peak
        yield row


if __name__=="__main__":
    if not __debug__:
        raise ValueError("Run with assertions on")
    folder,probe,out=map(Path,sys.argv[1:])
    with localcontext() as ctx:
        ctx.prec=80
        rows,decomposition,check=sample(folder,probe)
    out.mkdir()
    save(out/"profiles.csv",rows)
    save(out/"differences.csv",summarize(rows))
    save(out/"split.csv",decomposition)
    save(out/"check.csv",check)
