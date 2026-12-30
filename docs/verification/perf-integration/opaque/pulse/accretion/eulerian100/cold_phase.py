"""Compare cooling of shell 133 at matched clocks and temperature crossings."""
import csv
import math
from pathlib import Path
from subprocess import run
import sys
import tomllib

from compare import rows
from drain import evaluate
from force_window import saved_frames
from nested_clock import elapsed
from profiles import checkpoint


def validate(base, trial):
    a,b = [tomllib.loads((root/"config.toml").read_text()) for root in (base,trial)]
    if b["solver"].pop("h2_opaque_core") is not True or a!=b:
        raise ValueError("unexpected solver difference")
    if (base/"boundary.toml").read_bytes() != (trial/"boundary.toml").read_bytes():
        raise ValueError("different boundary")
    for group in ("/state","/controller","/meta"):
        run(["h5diff","-q",base/"ck/ck_000006046.h5",trial/"ck/ck_000006046.h5",group,group],check=True)


def series(root, last, grid, origin):
    start = 7155
    log = {int(s["step"]):s for s in rows(root/"solver.csv") if start<=int(s["step"])<=last}
    out = []
    for i,time,f in saved_frames(root,start,last):
        s = log[i]
        clock = float(s["time_s"]),float(s["time_lo_s"])
        t = elapsed(clock,origin)
        _,data = checkpoint(root,i,209,("m","r","u","rho","T","x_chem"))
        m,r,u,rho,T,x = data
        if (s["mode"]!="trbdf2" or r!=grid or time!=clock[0] or len(x)!=6*209 or
                not math.isclose(math.log10(T[132]),f["logT"][132],abs_tol=1e-6)):
            raise ValueError("mismatched frame")
        if out and not math.isclose(elapsed(clock,previous),float(s["dt_s"]),rel_tol=1e-12):
            raise ValueError("inconsistent clock")
        previous = clock
        _,_,_,g,k,v,c,_ = next(evaluate(data[:5],f,i,[132]))
        out.append((t,T[132],T[141],rho[132],x[6*132+1],x[6*132+5],-(g+k)/c,
                    -f["h2_line_net"][132]/rho[132],i))
    return out


def interval(points, target, index):
    # A decreasing temperature or an increasing clock. Require a unique crossing.
    sign = -1 if index==1 else 1
    pairs = [(a,b) for a,b in zip(points,points[1:])
             if sign*a[index] < sign*target <= sign*b[index]]
    if len(pairs)!=1:
        raise ValueError("ambiguous or missing crossing")
    return pairs[0]


def crossing(points, target, index):
    a,b = interval(points,target,index)
    f = (target-a[index])/(b[index]-a[index])
    return [x+f*(y-x) for x,y in zip(a[:-1],b[:-1],strict=True)], b[-1], b[0]-a[0]


def stage_series(root, data):
    peaks = {int(r["step"]):r for r in rows(root/"step_errors.csv")
             if r["accepted"]=="true" and data[0][-1]<int(r["step"])<=data[-1][-1]}
    yield data[0][0],data[0][1],data[0][-1]
    for a,b in zip(data,data[1:]):
        p = peaks[b[-1]]
        if (p["family"],p["k"]) == ("T","133"):
            if float(p["before"])!=a[1] or float(p["after"])!=b[1]:
                raise ValueError("stage endpoint mismatch")
            yield a[0]+(2-math.sqrt(2))*float(p["dt_s"]),float(p["mid"]),b[-1]
        yield b[0],b[1],b[-1]


def delay_bounds(a,b,target):
    def bracket(data):
        point,_,_ = crossing(data,target,1)
        left,right = interval(data,target,1)
        return point[0],left[0],right[0]
    u,start,end = bracket(a)
    v,early,late = bracket(b)
    return u-v,start-late,end-early


def compare(base, trial, last, targets):
    validate(base,trial)
    _,(grid,) = checkpoint(base,7155,209,("r",))
    s = next(r for r in rows(base/"solver.csv") if int(r["step"])==7155)
    origin = float(s["time_s"]),float(s["time_lo_s"])
    a = series(base,last,grid,origin)
    b = series(trial,7274,grid,origin)
    stages = list(stage_series(base,a)),list(stage_series(trial,b))
    for target in targets:
        u,i,h = crossing(a,target,1)
        v,j,k = crossing(b,target,1)
        w,l,_ = crossing(b,u[0],0)
        yield (target,i,j,l,h,k,u[0]-v[0],w[1]-u[1],u[2],v[2],
               v[3]/u[3]-1,v[4]-u[4],v[5]-u[5],u[6],v[6],u[7],v[7],*delay_bounds(*stages,target))


if __name__=="__main__":
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow("T133_K base_step screen_step same_time_step base_dt screen_dt delay_s same_time_dT_K T142_base T142_screen rho_rel dxH2 dxHD drain_base drain_screen h2_base h2_screen stage_delay_s lower_s upper_s".split())
    for row in compare(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]),map(float,sys.argv[4:])):
        writer.writerow([f"{x:.9g}" for x in row])
