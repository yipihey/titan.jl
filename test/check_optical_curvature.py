"""Compare the measured optical controller coordinate with prescribed transport."""
from itertools import groupby
from math import fsum, isfinite, pi
from pathlib import Path
from statistics import median
import sys

from check_optical_transport import DAY, INNER, OUTER, SUN, medium, snapshots
from cloud_curvature import curvature, GAMMA
from cloud_ledger_balance import consistent
from cloud_prefix import curvature as check_record
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read
from compare_projection_window import save
from optical_transport import Linear, Shell, implicit, retarded, QUAD
from verification_csv import records


class Incident:
    """Face luminosity from cubic Hermite shell energy and linear speed.

    Recover energy slopes at snapshot times from the *spatial* donor
    balance. Neither the implicit stage nor a future light curve enters
    these slopes. The donor relation is used only at the incident face.
    """
    def __init__(self,cell,energy,upstream,power):
        self.v = cell.speed
        self.t = self.v.t
        self.area = 4*pi*cell.outer**2
        slopes = [fsum((a,-b,q))/cell.volume for a,b,q in
                  zip(upstream,power,cell.source.y,strict=True)]
        self.controls = []
        self.total = [0.]
        for i,(a,b) in enumerate(zip(self.t,self.t[1:])):
            width = (b-a)/3
            coeff = (energy[i],energy[i]+width*slopes[i],
                     energy[i+1]-width*slopes[i+1],energy[i+1])
            # Nonnegative Bernstein coefficients certify the entire segment.
            check(all(isfinite(x) and x>=0 for x in coeff),"Uncertified incident interpolant")
            self.controls.append(coeff)
            self.total.append(self.total[-1]+self.segment(i,b))

    def power(self,i,x):
        a,b,c,d = self.controls[i]
        u = (x-self.t[i])/(self.t[i+1]-self.t[i])
        v = 1-u
        return self.area*self.v(x)*(a*v**3+3*u*v*(b*v+c*u)+d*u**3)

    def __call__(self,x):
        return self.power(self.v.index(x),x)

    def segment(self,i,x):
        # The product has degree four on a segment.
        left = self.t[i]
        h = (x-left)/2
        return h*fsum(w*self.power(i,left+h*(1+q)) for q,w in QUAD)

    def integral(self,x):
        i = self.v.index(x)
        return self.total[i]+self.segment(i,x)


def boundary(blocks,stride):
    chosen = blocks[::stride]
    if chosen[-1] is not blocks[-1]:
        chosen.append(blocks[-1])
    inward,grid = medium(chosen)
    power = [b[1]["luminosity"] for b in chosen]
    curve = Incident(grid[0],[b[1]["E"] for b in chosen],inward.y,power)
    return curve,Linear(inward.t,power),grid[1:]


def omitted(blocks):
    """Check withheld incident powers independently of downstream timing."""
    cubic,linear,_ = boundary(blocks,2)
    for b in blocks[1:-1:2]:
        row = b[1]
        t = row["t"]
        check(t not in linear.t,"Observation used to construct interpolant")
        yield dict(step=int(row["step"]),days=t/DAY,measured=row["luminosity"]/SUN,
                   linear=linear(t)/SUN,cubic=cubic(t)/SUN)


def stored(incoming,shells,t):
    """Energy in the final shell after a complete path from the input.

    Each face integral omits the initially present photons. After a
    crossing these constants differ by the initial energy in this cell,
    which cancels the starting inventory in the conservation equation.
    """
    left = retarded(incoming,shells[:-1],t)[2] if len(shells)>1 else incoming.integral(t)
    right = retarded(incoming,shells,t)[2]
    value = fsum((left,shells[-1].source.integral(t),-right))
    check(isfinite(value) and value>=0,"Invalid energy in transit")
    return value


def midpoint_grid(incoming,shells):
    """Insert exact TR times in the tabulation without changing its interpolant."""
    knots = [incoming.t[0]]
    for a,b in zip(incoming.t,incoming.t[1:]):
        knots.extend((a+GAMMA*(b-a),b))
    def resample(s):
        return Linear(knots,[s(t) for t in knots])
    class Driver:
        # Evaluate the original signal, including any nonlinear segments.
        t = knots
        def __call__(self,x):
            return incoming(x)
    return Driver(),[Shell(s.inner,s.outer,resample(s.speed),resample(s.source),s.initial)
                     for s in shells]


def replay(incoming,shells,parts=1,split=1,radial=False):
    """Recover the three coordinates, even on a finer time or radial mesh."""
    values = {}
    direct = parts==1
    def collect(i,sub,j,before,mid,after):
        step = i if direct else (i+1)//2
        key = step,j//split
        if key not in values:
            values[key] = [[],[],[]]
        u,v,w = values[key]
        if sub==0 and (direct or i%2):
            u.append(before)
        if direct:
            v.append(mid)
        if sub==parts-1:
            (w if direct or i%2==0 else v).append(after)
    problem = (incoming,shells) if direct else midpoint_grid(incoming,shells)
    for _ in implicit(*problem,parts=parts,split=split,radial=radial,observe=collect):
        pass
    for (i,j),groups in values.items():
        check(all(len(g)==split for g in groups),"Incomplete subcell sample")
        values[i,j] = tuple(fsum(g)/shells[j].volume for g in groups)
    return values


def coordinates(blocks,attempts):
    """Keep accepted optical maxima only. A failed endpoint is not a saved state."""
    steps = []
    for s in records(attempts):
        check_record(s)
        if s["accepted"]!="true":
            continue
        step,k = int(s["step"]),int(s["k"])
        i = len(steps)+1
        check(i<len(blocks) and blocks[i][0]["step"]==step,"Wrong clock order")
        steps.append((s["family"],int(s["component"])))
        if steps[-1]!=("E",2):
            continue
        j = k-INNER-1
        check(INNER<k<=OUTER and float(s["before"])==blocks[i-1][j+1]["E"]
              and float(s["after"])==blocks[i][j+1]["E"],"Optical history changed")
        yield i,j,s
    check(len(steps)==len(blocks)-1,"Missing accepted checks")


def extract(blocks,attempts,root):
    """Keep the other five bands at the accepted state for reweighting."""
    for i,j,s in coordinates(blocks,attempts):
        k,step = int(s["k"]),int(s["step"])
        _,_,state = read(checkpoint(root,step),precise=True)
        inner,outer = state["r"][k-1:k+1]
        check((inner,outer)==(blocks[i][j]["r"],blocks[i][j+1]["r"])
              and state["E_2"][k-1]==float(s["after"]),"Mismatched shell")
        def other(name,index):
            return fsum(abs(state[f"{name}_{g}"][index]) for g in (1,3,4,5,6))
        yield dict(step=step,k=k,T=state["T"][k-1],other_E=other("E",k-1),
                   other_in=other("F",k-1),other_out=other("F",k))


def interval(record,cell,energy,lin,lout,dt,rtol):
    """Bound the score for the new optical state without invoking a new EOS."""
    check(0<record["T"]<2500,"Outside the cool, unit core-weight regime")
    total = record["other_E"]+energy[-1]
    flux = max(record["other_in"]+abs(lin)/(4*pi*cell.inner**2),
               record["other_out"]+abs(lout)/(4*pi*cell.outer**2))
    check(flux>0 and total>1e-30,"Expected resolved energy and flux")
    # In these shells the thermal fraction can only increase this weight.
    memory = min(1.,(cell.outer-cell.inner)*total/(dt*flux))
    shift = 0.05*total
    full = curvature(energy,rtol,shift)
    return memory,shift,memory*full,full


def compare(blocks,attempts,others):
    incoming,shells = medium(blocks)
    # Separate the integrator error at fixed spatial resolution from
    # the spatial error after temporally resolving both parts of a step.
    states = dict(donor=replay(incoming,shells),
                  half=replay(incoming,shells,parts=4),
                  fine=replay(incoming,shells,parts=8),
                  radial=replay(incoming,shells,parts=8,radial=True),
                  split4=replay(incoming,shells,parts=8,split=4))
    sparse = medium(blocks,stride=2)
    free = medium(blocks,vacuum=True)
    cubic,linear,downstream = boundary(blocks,1)
    thin,sampled,coarse = boundary(blocks,2)
    refine = {name:replay(cubic,downstream,parts=parts,split=split) for name,parts,split in
              (("mesh1",8,1),("mesh4",8,4),("mesh16",8,16),("dt_half",16,16))}
    for (i,j,s),raw in zip(coordinates(blocks,attempts),records(others),strict=True):
        step,k = int(s["step"]),int(s["k"])
        a,b = incoming.t[i-1:i+1]
        check(j>=1,"Incident shell cannot be a target")
        times = (a,a+GAMMA*(b-a),b)
        w,shift,rtol = (float(s[key]) for key in ("weight","scale","rtol"))
        def score(e):
            return w*curvature(e,rtol,shift)
        def path(problem,skip=0):
            signal,grid = problem
            group = grid[:j+1-skip]
            check(group and group[-1].outer==shells[j].outer,"Mismatched target radius")
            return tuple(stored(signal,group,t)/group[-1].volume for t in times)
        measured = tuple(float(s[key]) for key in ("before","mid","after"))
        predicted = states["donor"][i,j]
        exact = path((incoming,shells))
        adjacent = [path(p) for p in (sparse,free)]
        check(shift>0 and w>0 and all(x>0 for x in exact),"Invalid optical scale")
        record = {key:float(v) for key,v in raw.items()}
        check(record["step"]==step and record["k"]==k and all(map(isfinite,record.values())),
              "Unmatched other groups")
        dt = float(s["dt_s"])
        mem,scale,_,_ = interval(record,shells[j],measured,blocks[i][j]["luminosity"],
                                 blocks[i][j+1]["luminosity"],dt,rtol)
        consistent(scale,shift,shift,7)
        consistent(mem,min(w,mem),w,16)
        trial = path((cubic,downstream),1)
        def emitted(n):
            return retarded(cubic,downstream[:n],b)[1] if n else cubic(b)
        _,_,low,high = interval(record,shells[j],trial,emitted(j-1),emitted(j),dt,rtol)
        yield dict(step=step,k=k,days=b/DAY,dt_s=float(s["dt_s"]),weight=w,scale=shift,
                   limit=float(s["limit"]),native=float(s["value"]),
                   replay_gap=max(abs(x-y) for x,y in zip(measured,predicted))/max(measured),
                   **{name:score(values[i,j]) for name,values in states.items()},
                   retarded=score(exact),sparse=score(adjacent[0]),vacuum=score(adjacent[1]),
                   face47=score(path((linear,downstream),1)),cubic=score(trial),
                   reweighted_low=low,reweighted_high=high,
                   face47_sparse=score(path((sampled,coarse),1)),cubic_sparse=score(path((thin,coarse),1)),
                   **{name:score(values[i,j-1]) for name,values in refine.items()},
                   native_E=measured[-1],retarded_E=exact[-1],energy_ratio=exact[-1]/measured[-1])


def episodes(data):
    for _,items in groupby(enumerate(data),lambda p:p[1]["step"]-p[0]):
        rows = [r for _,r in items]
        stats = dict(first=rows[0]["step"],last=rows[-1]["step"],steps=len(rows),
                     seconds=fsum(r["dt_s"] for r in rows),
                     inner=min(r["k"] for r in rows),outer=max(r["k"] for r in rows),
                     min_weight=min(r["weight"] for r in rows),
                     max_replay_gap=max(r["replay_gap"] for r in rows))
        for key in ("native","donor","half","fine","radial","split4","retarded","sparse","vacuum",
                    "face47","face47_sparse","cubic","cubic_sparse","mesh1","mesh4","mesh16","dt_half",
                    "reweighted_low","reweighted_high"):
            stats[key] = median(r[key] for r in rows)
            stats[key+"_over"] = sum(r[key]>r["limit"] for r in rows)
        for key,other in (("donor","native"),("donor","fine"),("half","fine"),("fine","retarded"),
                          ("radial","retarded"),("split4","retarded"),("sparse","retarded"),
                          ("vacuum","retarded"),("face47","retarded"),("face47_sparse","face47"),
                          ("cubic_sparse","cubic"),("cubic","face47"),("cubic","native"),
                          ("mesh1","cubic"),("mesh4","cubic"),("mesh16","cubic"),("dt_half","mesh16")):
            gaps = [abs(r[key]-r[other]) for r in rows]
            stats[key+"_"+other+"_median"] = median(gaps)
            stats[key+"_"+other+"_max"] = max(gaps)
        yield stats


if __name__=="__main__":
    sample,attempts,others,dest = map(Path,sys.argv[1:5])
    blocks = snapshots(sample)
    if len(sys.argv)>5:
        save(others,extract(blocks,attempts,Path(sys.argv[5])))
    data = list(compare(blocks,attempts,others))
    dest.mkdir()
    save(dest/"scores.csv",data)
    save(dest/"episodes.csv",episodes(data))
    save(dest/"omitted.csv",omitted(blocks))
