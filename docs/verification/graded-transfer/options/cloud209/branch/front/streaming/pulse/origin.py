"""Measure group 2 face power and storage at the two shells nearest the shock."""
from math import fsum, pi
from pathlib import Path
from struct import pack
import sys
import tomllib

from compare_cloud_states import read
from force_window import saved_frames
from graded_crossing import write
from phase import records, cycles, maxima


def measure(root, rows):
    rad = tomllib.loads((root/"config.toml").read_text())["radiation"]
    lo,hi = rad["flux_tie_lo"],rad["flux_tie_hi"]
    if not 0<=lo<hi:
        raise ValueError("Expected an active thin flux tie")
    by_step = {r["step"]:r for r in rows}
    for peak in maxima(rows,cycles(rows)):
        if peak["observer"]!=125:
            continue
        step,k = peak["step"],peak["shell"]
        states = []
        for i in range(step-1,step+2):
            cfg,clock,s = read(root/"ck"/f"ck_{i:09d}.h5",precise=True,include_h2=False)
            if clock!=by_step[i]["clock"] or (states and (cfg!=config or s["r"]!=states[0]["r"])):
                raise ValueError("Different time, problem or mesh")
            states.append(s)
            config = cfg
        before,s,after = states
        def luminosity(i):
            return 4*pi*s["r"][i]**2*s["F_2"][i]/3.828e33
        if pack("<f",(luminosity(124)+luminosity(125))/2)!=pack("<f",peak["L"]):
            raise ValueError("Different optical peak")
        (_,_,profile), = saved_frames(root,step,step)
        def depth(i):
            return 10**profile["logkap_2"][i-1]*s["rho"][i-1]*(s["r"][i]-s["r"][i-1])
        for j in (k-1,k,k+1,k+2):
            vol = (4*pi/3)*(s["r"][j]**3-s["r"][j-1]**3)
            E = s["E_2"][j-1]
            # Quadratic through three unequally spaced accepted times.
            a,b = peak["before_s"],peak["after_s"]
            left = (E-before["E_2"][j-1])/a
            right = (after["E_2"][j-1]-E)/b
            storage = (b*left+a*right)/(a+b)*vol/3.828e33
            inner,outer = luminosity(j-1),luminosity(j)
            extinction = 10**profile["logkap_2"][j-1]
            pair = (depth(j)+depth(j+1))/2
            # IRPower._face_tie and MultigroupRad.flux_tie_weight.
            t = min(1.,max(0.,(pair-lo)/(hi-lo)))
            tie = 1-t**3*(10+t*(-15+6*t))
            yield dict(step=step,shell=k,zone=j,T=s["T"][j-1],rho=s["rho"][j-1],
                       xH2=s["x_chem_2"][j-1],E=E,inner=inner,outer=outer,
                       gain=outer-inner,extinction=extinction,depth=depth(j),
                       pair_depth=pair,outer_tie=tie,storage=storage,left=left*vol/3.828e33,
                       right=right*vol/3.828e33,required=fsum((outer,-inner,storage)))


if __name__=="__main__":
    root,out = map(Path,sys.argv[1:])
    write(out,list(measure(root,list(records(root,3150,3860)))))
