"""Compare the saved timestep to a frozen, unscreened D+p capture time."""
import csv
import math
from pathlib import Path
import sys

from compare import rows
from isotope_stages import GAMMA
from profiles import checkpoint


def rate(T):
    # Same as NucNet.rate_dp at 82ab0736 for these temperatures.
    t = T*1e-9
    a = t**(1/3)
    return 2.24e3/a**2*math.exp(-3.720/a)*(1+.112*a+3.38*a*a+2.65*t)


def decay(z):
    # Stability functions for y'=-lambda y with constant coefficients.
    if not math.isfinite(z) or z<0:
        raise ValueError("expected finite nonnegative stiffness")
    w = GAMMA*z/2
    return (1-w)/(1+w),(1-(1-GAMMA)*z)/(1+w)**2


def sample(root):
    history = {int(row["step"]):row for row in rows(root/"steps_eulerian.csv")}
    for step,k in [(1300,26),(1325,26),(1350,24),(1375,24),(1400,22),(1425,22)]:
        log = history[step]
        if log["mode"]!="trbdf2":
            raise ValueError("expected TR-BDF2")
        dt = float(log["dt_s"])
        _,(T,rho,y) = checkpoint(root,step,100,("T","rho","Y_nuc"))
        p,d = y[19*(k-1):19*(k-1)+2]
        tau = 1/(rho[k-1]*p*rate(T[k-1]))
        yield step,k,T[k-1],rho[k-1],d,dt,tau,dt/tau,*decay(dt/tau)


if __name__=="__main__":
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow("step k T rho d dt tau z tr_factor final_factor".split())
    writer.writerows(sample(Path(sys.argv[1])))
