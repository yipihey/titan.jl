"""Run 100 and trial face 20. Compare forecasts and heat inferred from frames."""
from fractions import Fraction
from math import fsum, isfinite, pi
from pathlib import Path
import struct
import sys

from check_managed_trial import handoff
from check_precision_convection import screen
from cloud_common_time import bracket, clock, history, time
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read
from compare_projection_window import save
from force_window import saved_frames


def integrate(times, power):
    """Integral of the piecewise linear interpolant, with no extrapolation."""
    check(len(times)==len(power)>=2 and all(map(isfinite,power)) and
          all(a<b for a,b in zip(times,times[1:])), "Invalid heat samples")
    return fsum(float(b-a)*(x+y)/2 for a,b,x,y in zip(times,times[1:],power,power[1:]))


def thermal_samples(root,states,start,end,face):
    left = bracket(states,start)[0]
    right = bracket(states,end)[1]
    offset = int(float(states[0]["step"]))
    samples = []
    grid = None
    for n,t,f in saved_frames(root,left+offset,right+offset,precise=True):
        row = states[n-offset]
        _,stamp,x = read(checkpoint(root,n),precise=True)
        if grid is None:
            grid = x["r"]
        check(x["r"]==grid and t==stamp==clock(row),"Changed grid or clock")
        w = x["w"][face-1]
        radius = grid[face-1]
        def field(key):
            return f["parcel_"+key][face-2]
        check(field("speed")==struct.unpack("f",struct.pack("f",w))[0],"Wrong face speed")
        check(w>=0 and (w>0 or field("flux")==0),"Turbulent heat flux at rest")
        samples.append(dict(step=n,elapsed_s=float(time(row)-start),face=face,
                            radius_cm=radius,w=w,buoyancy=field("buoyancy"),
                            drag=-w*field("renewal")/2,deficit=field("deficit"),
                            flux=field("flux"),lum_erg_s=4*pi*radius*radius*field("flux")))
    # Clip the linear segments to exactly the requested physical interval.
    times = [start]+[time(r) for r in states[left+1:right]]+[end]
    def power(t):
        i,j,f = bracket(states,t)
        a,b = (samples[k-left]["lum_erg_s"] for k in (i,j))
        return a+float(f)*(b-a)
    powers = [power(t) for t in times]
    return samples,dict(segments=len(times)-1,first_power=powers[0],last_power=powers[-1],
                        integral_erg=integrate(times,powers))


def compare(root,out):
    seed,_ = handoff(root/"parent",root/"trial")
    runs = {name:history(root/name/"pin")[0] for name in ("parent","trial")}
    check(seed==1454,"Expected the accretion trial")
    origin = time(runs["trial"][1477-seed])
    start,end = (time(runs["trial"][i-seed]) for i in (1488,1489))
    forecasts,frames,heat = [],[],[]
    for name,states in runs.items():
        folder = root/name
        check(int(float(states[0]["step"]))==seed,"Unexpected seed")
        for r in screen(folder):
            t = time(states[r["step"]-1-seed])
            delta = r["prediction_s"]
            predicted = None if delta is None else float(t-origin+Fraction(delta))
            forecasts.append(dict(path=name,**r,prior_s=float(t-origin),predicted_s=predicted))
        samples,integral = thermal_samples(folder,states,start,end,20)
        frames.extend(dict(path=name,**s) for s in samples)
        heat.append(dict(path=name,duration_s=float(end-start),**integral))
    check(len({s["radius_cm"] for s in frames})==1,"Different physical radii")
    out.mkdir()
    save(out/"forecasts.csv",forecasts)
    save(out/"frames.csv",frames)
    save(out/"heat.csv",heat)


if __name__=="__main__":
    compare(*map(Path,sys.argv[1:]))
