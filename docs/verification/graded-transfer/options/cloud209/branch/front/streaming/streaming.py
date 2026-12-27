"""Diagnose group 2 error peaks and compare equal-clock checkpoint refinements."""
from math import isclose, pi
from pathlib import Path
import sys

from compare_cloud_states import read
from force_window import saved_frames
from graded_crossing import write
from graded_front_error import split
from graded_timestep import read as ledger
from refinement_cost import cost

C = 2.99792458e10
LSUN = 3.828e33


def peaks(root,start,end):
    steps = {int(r["step"]):r for r in ledger(root/"solver.csv") if start<=int(r["step"])<=end}
    accepted = [r for r in ledger(root/"step_errors.csv")
                if start<=int(r["step"])<=end and r["accepted"]=="true"]
    for (step,t,p),r in zip(saved_frames(root,start,end),accepted,strict=True):
        s = steps[step]
        if int(r["step"])!=step or float(s["time_s"])!=t or float(r["dt_s"])!=float(s["dt_s"]):
            raise ValueError("Unmatched accepted step")
        if (r["family"],r["component"])!=("E","2"):
            continue
        k = int(r["k"])-1
        energy = float(r["after"])
        if not isclose(10**p["logE_2"][k],energy,rel_tol=2e-6):
            raise ValueError("Explorer and solver energy mismatch")
        parts = split(r)
        if not isclose(abs(parts["signed"]),float(r["value"]),abs_tol=1e-10):
            raise ValueError("Curvature mismatch")
        yield dict(step=step,k=k+1,dt=float(s["dt_s"]),weight=float(r["weight"]),
                   energy=energy,energy_share=0.05*energy/float(r["scale"]),
                   tau=10**p["logtau_2"][k],eddington=p["f_2"][k],
                   L2=p["L_2"][k],L=p["L"][k],**parts)


def compare(root,out):
    previous = None
    for trial in cost(root,out):
        step,n = trial["step"],trial["bins"]
        row, = (r for r in peaks(root,step,step))
        k = row["k"]-1
        cfg,clock,s = read(out/f"bins-{n}.h5",precise=True)
        r = s["r"]
        vol = 4*pi/3*(r[k+1]**3-r[k]**3)
        E = s["E_2"][k]
        inner,outer = (4*pi*r[j]**2*s["F_2"][j] for j in (k,k+1))
        L2 = (inner+outer)/2/LSUN
        if n==1:
            if E!=row["energy"] or not isclose(L2,row["L2"],rel_tol=2**-24):
                raise ValueError("Full step differs from published values")
            key = cfg,clock,r
        elif key!=(cfg,clock,r):
            raise ValueError("Mismatched grid, configuration or physical clock")
        delta = {} if previous is None else dict(
            delta_E_frac=E/previous["E_2"][k]-1,
            delta_F_frac=s["F_2"][k+1]/previous["F_2"][k+1]-1,
            delta_T_K=s["T"][k]-previous["T"][k],
            max_delta_T_K=max(abs(a-b) for a,b in zip(s["T"],previous["T"],strict=True)),
            max_delta_H2=max(abs(a-b) for a,b in zip(s["x_chem_2"],previous["x_chem_2"],strict=True)))
        yield dict(step=step,bins=n,k=k+1,E=E,L2=L2,light_s=(r[k+1]-r[k])/C,
                   residence_s=vol*E/outer,**delta)
        previous = s


if __name__=="__main__":
    root,out,dest = map(Path,sys.argv[1:])
    rows = list(compare(root,out))
    write(dest/"refinement.csv",[{k:r.get(k,"") for k in rows[-1]} for r in rows])
    write(dest/"peaks.csv",list(peaks(root,3542,3741)))
