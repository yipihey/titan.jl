"""Check gas and photon scales at pinned Run 92 endpoints.

The input probes are checked separately by check_native_lw_competition.py.
The isolated absorption equation is a diagnostic, never a solver update.
"""
import argparse
import csv
import math
from pathlib import Path
import sys

from check_native_cloud_lw import read, require

C = 2.99792458e10
BAND_EDGE = 11.2*1.602176634e-12
TERMS = ("ion_ff","hm_ff","hm_abs","hm_stim","dissolved","H_bf","He_bf","Heplus_bf")


def isolated(dt,rho,cs,opacity,delta):
    """Hold all coefficients constant and turn off transport for the perturbation."""
    require(min(dt,rho,cs)>0 and opacity>=0,"Expected positive gas scales and passive absorption")
    depth = dt*C*rho*opacity
    stored = delta/(rho*cs**2)
    return depth,stored*depth,stored*(-math.expm1(-depth))


def numeric(rows):
    for row in rows:
        v = {k:float(x) for k,x in row.items()}
        require(all(map(math.isfinite,v.values())),"Invalid endpoint")
        yield v


def audit(bands,probes):
    data = numeric(read(bands/"bands.csv"))
    for path in probes:
        pairs = numeric(read(path/"pairs.csv"))
        for response in numeric(read(path/"response.csv")):
            n = int(response["step"])
            cells = []
            for k in range(1,102):
                a,p = next(data),next(pairs)
                require(a["step"]==p["step"]==n and a["k"]==p["k"]==k and
                        a["net_lw"]==p["lw"] and a["dt"]==response["dt"] and
                        all(a[key]==p[key] for key in ("dt","E","T","nH2")),"Probe mismatch")
                require(a["E"]>=0 and a["E1"]==a["E"]*(1+1e-6),"Different LW perturbation")
                parts = [a[key] for key in TERMS]
                error = abs(math.fsum(parts)-a["opacity"])/math.fsum(map(abs,parts))
                # Allow for separately weighted Float64 quadrature sums.
                require(error<=128*sys.float_info.epsilon,"Incomplete continuum decomposition")
                h,rho,cs = a["dt"],a["rho"],a["cs"]
                depth,fixed,relaxed = isolated(h,rho,cs,a["opacity"],a["E1"]-a["E"])
                require(0<=relaxed<=fixed,"Inconsistent relaxation")
                thermal = rho*cs**2
                # At least one LW photon per forward dissociation. This is a
                # gross energy scale, not a net rate including inverse processes.
                photons = BAND_EDGE*p["direct"]*a["nH2"]
                actual = (C*a["opacity1"]*a["E1"] - C*a["opacity"]*a["E"]
                          -(a["emiss1"]-a["emiss"])-(a["line1"]-a["line"]))*h/cs**2
                cells.append(dict(k=k,T=a["T"],depth=depth,fixed=fixed,relaxed=relaxed,
                                  group_change=abs(actual),forward=photons/thermal,
                                  net_scale=BAND_EDGE*abs(a["net_lw"])*h/thermal,
                                  H_share=a["H_bf"]/a["opacity"],ff_share=a["ion_ff"]/a["opacity"],
                                  opacity=a["opacity"],error=error))
            peak = int(response["small_shell"])
            require(1<=peak<=len(cells),"Invalid peak shell")
            cell = cells[peak-1]
            require(max(x["group_change"] for x in cells)<=response["small_heat"]*
                    (1+8*sys.float_info.epsilon),"LW group response exceeds sum across groups")
            yield dict(step=n,dt=response["dt"],shell=peak,T=cell["T"],
                       outside=sum(not 10<=x["T"]<=1e4 for x in cells),
                       opacity=cell["opacity"],H_share=cell["H_share"],ff_share=cell["ff_share"],
                       t_abs=response["dt"]/cell["depth"],dt_over_t_abs=cell["depth"],
                       all_groups=response["small_heat"],group3=cell["group_change"],
                       held=cell["fixed"],relaxed=cell["relaxed"],
                       max_relaxed=max(x["relaxed"] for x in cells),
                       max_forward=max(x["forward"] for x in cells),
                       max_net_scale=max(x["net_scale"] for x in cells),
                       opacity_error=max(x["error"] for x in cells))
        require(next(pairs,None) is None,"Extra chemical rates")
    require(next(data,None) is None,"Extra band rows")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bands",type=Path)
    parser.add_argument("probes",nargs="+",type=Path)
    rows = list(audit(**vars(parser.parse_args())))
    out = csv.DictWriter(sys.stdout,rows[0].keys(),lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
