"""Close the energy balance over fixed material intervals of a staggered grid."""
from collections import defaultdict
import math
from pathlib import Path
import sys

from check_ion_clock import save, verify
from check_ion_dynamics import FOUR, G, halo_mass
from check_ion_mesh import BAND, GRIDS, LIMIT, check, subdivisions
from check_ion_radhydro import EPS, TOL
from report_ion_mesh import first_after

# Resolve the two adjacent shells with opposite storage changes and
# compare their union, with a neighbour on each side and the full band.
WINDOWS=((21,22),(20,23),(BAND.start,BAND.stop-1))
INTERVALS=tuple((k,k) for k in BAND)+WINDOWS


def flux(inside, outside, left_mass, right_mass, displacement):
    """Outward work at a face. The two cells own half their own mass there."""
    return displacement*(right_mass*inside+left_mass*outside)/(left_mass+right_mass)


def face(old, new, masses, halo, j, dt):
    a,b=old[j-1],new[j-1]
    l,r=masses[j-1:j+1]
    x,y=a["r"],b["r"]
    mid=.5*(x+y)
    area=FOUR/3*(x*x+x*y+y*y)
    v=.5*(a["u"]+b["u"])
    d=v*dt
    g=G*(math.fsum(masses[:j])/x/y+halo_mass(halo,mid)/mid**2)
    pl=area*.5*(a["pressure"]+b["pressure"])
    pr=area*.5*(old[j]["pressure"]+new[j]["pressure"])
    ql,qr=b["hi"],new[j]["lo"]
    # The gross momentum scale is the same one checked by audit().
    scale=abs(a["u"])+abs(b["u"])+dt*(g+abs(b["accel"])+2*(pl+pr+ql+qr)/(l+r))
    return dict(pressure=flux(pl,pr,l,r,d), stress=flux(ql,qr,l,r,d),
                kinetic=.5*v*(b["u"]-a["u"]), gravity=-.5*g*d,
                radiation=.5*b["accel"]*d, scale=.5*scale*abs(v))


def interval(faces, gains, masses, start, stop):
    """Specific energies in erg/g. start and stop are bounding face indices."""
    left,right=faces[start],faces[stop]
    mass=math.fsum(masses[start:stop])
    def average(terms):
        return math.fsum(m*x for m,x in zip(masses[start:stop],terms,strict=True))/mass
    def on_faces(key):
        return average(faces[i][key]+faces[i+1][key] for i in range(start,stop))
    rows=gains[start:stop]
    terms={k:average(row[k] for row in rows)
           for k in ("compression","viscosity","stored","line","error")}
    terms["continuum"]=average(math.fsum(row["group"+str(g)] for g in range(1,7)) for row in rows)
    terms.update({k:on_faces(k) for k in ("kinetic","gravity","radiation")})
    for k in ("pressure","stress"):
        terms[k+"_in"]=left[k]/mass
        terms[k+"_out"]=right[k]/mass
    t=terms
    terms["mechanical_error"]=math.fsum((t["kinetic"],t["compression"],t["viscosity"],
        -t["pressure_in"],t["pressure_out"],-t["stress_in"],t["stress_out"],
        -t["gravity"],-t["radiation"]))
    return terms,on_faces("scale")


class Work:
    def __init__(self, name, parts):
        self.name=name
        self.parts=parts
        self.offset=sum(subdivisions(k,parts,name=="g8") for k in range(1,BAND.start))
        self.history=defaultdict(list)
        self.masses={}
        self.peak=0.

    def __call__(self, step, old, new, masses, halo, gains):
        start=self.offset
        end=start+self.parts*len(BAND)
        faces={j:face(old,new,masses,halo,j,step["dt"]) for j in range(start,end+1)}
        for k,last in INTERVALS:
            start=self.offset+(k-BAND.start)*self.parts
            stop=start+(last-k+1)*self.parts
            mass=math.fsum(masses[start:stop])
            assert self.masses.setdefault((k,last),mass)==mass
            terms,scale=interval(faces,gains,masses,start,stop)
            # The coupled momentum tolerance plus the same rounding
            # allowance for force times displacement as in audit().
            bound=(TOL+336*EPS)*scale
            assert abs(terms["mechanical_error"])<=bound,(k,step["step"],terms,bound)
            self.peak=max(self.peak,abs(terms["mechanical_error"])/scale if scale else 0.)
            self.history[k,last].append(terms)

    def totals(self, step, intervals=INTERVALS):
        n=step["step"]
        for k,last in intervals:
            mass=self.masses[k,last]
            history=self.history[k,last][:n]
            assert len(history)==n
            terms={key:math.fsum(t[key] for t in history) for key in history[0]}
            yield dict(case=self.name,k=k,last=last,mass=mass,step=n,time=step["time"],time_lo=step["time_lo"],**terms)


def study(root, control, source, boundary, out, time, names):
    summary,parents,history=[],[],[]
    for name in names:
        run=control if name=="base" else root/name
        stop=first_after(run,time)
        ledger=Work(name,1 if name=="base" else GRIDS[name][0])
        if name=="base":
            steps,*_=verify(run,source,boundary,LIMIT,stop,observe=ledger)
        else:
            _,steps,*_=check(run,name,control/"step-1",source,boundary,stop,observe=ledger)
        assert len(steps)==stop and (stop==1 or steps[-2]["time"]<time) and time<=steps[-1]["time"]
        summary.append(dict(case=name,steps=stop,time=steps[-1]["time"],peak=ledger.peak))
        for step in steps[-2:]:
            parents.extend(ledger.totals(step))
        for step in steps:
            history.extend(ledger.totals(step,((21,22),)))
        print(name,stop,steps[-1]["time"],ledger.peak,flush=True)
    out.mkdir()
    save(out/"summary.csv",summary)
    save(out/"parents.csv",parents)
    save(out/"history.csv",history)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)<8:
        raise SystemExit("Expected ROOT CONTROL SOURCE BOUNDARY NEW_OUT TIME CASE...")
    study(*map(Path,sys.argv[1:6]),float(sys.argv[6]),sys.argv[7:])
