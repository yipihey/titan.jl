"""Independently recover systemic H₂ line depths and spontaneous powers.

python3 -B scripts/check_line_depths.py TABLES RUN PREFIX_DIR LINE_DIR [--chords]
With --chords also bound each transition on all rays and frequency offsets.
The prefix must start at step zero. Use a primordial fixed spherical run
with Titan's 63 levels. Read the original ExoMol A coefficients and the
saved populations, independently of Titan's Einstein B coefficients.
"""
import argparse
import csv
import itertools
import math
from pathlib import Path
import sys
import tomllib

from compare_cloud_states import read, shell_volume
from cloud_columns import envelope
from cloud_prefix import file_digest, recorded_span

H = 6.62607015e-27
C = 2.99792458e10
M_H = 1.6735575e-24
K = 1.380649e-16


def transitions(tables):
    hashes = tomllib.loads((Path(__file__).resolve().parents[1] /
        "docs/verification/h2/tables.toml").read_text())
    def records(ext):
        name = "H2lines/1H2__RACPPK." + ext
        if file_digest(tables/name) != hashes[name]:
            raise ValueError("Unexpected ExoMol file " + name)
        with (tables/name).open() as f:
            for line in f:
                yield line.split()

    levels = sorted((float(e),int(id_),int(g),int(v),int(j))
                    for id_,e,g,j,v in records("states") if int(v)<=2 and int(j)<=20)
    index = {state[1]:i for i,state in enumerate(levels)}
    if len(index)!=63 or len(levels)!=len(index):
        raise ValueError("Expected 63 levels")
    for a,b,rate,*_ in records("trans"):
        if int(a) in index and int(b) in index:
            u,l = index[int(a)],index[int(b)]
            eu,_,gu,vu,ju = levels[u]
            el,_,gl,vl,jl = levels[l]
            yield u,l,float(rate),1/(eu-el),gu/gl,(vu,ju,vl,jl)


def coefficients(state):
    r,v = state["r"],state["u"]
    pops = state["h2_pops"]
    n = len(state["rho"])
    if not n or r[0]!=0 or len(r)!=n+1 or len(v)!=len(r) or len(pops)!=63*n or min(pops)<0:
        raise ValueError("Invalid sphere or populations")
    depth, number, peak = [], [], []
    for k in range(n):
        p,d = state["Y_nuc_1"][k],state["Y_nuc_2"][k]
        mol = state["rho"][k]*(p+2*d)*state["x_chem_2"][k]/(2*M_H)
        if mol < 0:
            raise ValueError("Negative molecular density")
        width = math.sqrt(K*state["T"][k]/M_H)
        speed = ((v[k] if k else 0)+v[k+1])/2
        profile = math.exp(-(speed/width)**2)/(math.sqrt(math.pi)*width)
        depth.append(2*(r[k+1]-r[k])*mol*profile/(8*math.pi))
        number.append(mol*shell_volume(r[k],r[k+1]))
        peak.append(mol/(8*math.pi**1.5*width))
    return pops,depth,number,peak


def check_lines(state, model, rows, step, *, chords=False):
    pops,depth,number,peak_opacity = coefficients(state)
    taus,powers = [],[]
    bounds,static,tangents = [],[],[]
    if chords:
        radii = state["r"]
        widths = [b-a for a,b in zip(radii,radii[1:])]
        lengths = [math.sqrt((b-a)*(b+a)) for a,b in zip(radii,radii[1:])]
    for i,(transition,row) in enumerate(zip(model,rows,strict=True),1):
        u,l,A,wave,g,quantum = transition
        if ((int(row["step"]),int(row["line"]))!=(step,i) or
                tuple(int(row[k]) for k in ("vu","Ju","vl","Jl"))!=quantum):
            raise ValueError("Unexpected step or transition")
        upper,lower = pops[u::63],pops[l::63]
        tau = A*wave**3*math.fsum(d*(g*pl-pu) for d,pl,pu in zip(depth,lower,upper,strict=True))
        power = A*H*C/wave*math.fsum(a*b for a,b in zip(number,upper,strict=True))
        if not all(map(math.isfinite,(tau,power))) or power<0:
            raise ValueError("Invalid line")
        taus.append((tau,float(row["tau_systemic"])))
        powers.append((power,float(row["spontaneous_erg_s"])))
        if chords:
            alpha = [A*wave**3*q*(g*pl-pu) for q,pl,pu in zip(peak_opacity,lower,upper,strict=True)]
            diameter = 2*math.fsum(a*d for a,d in zip(alpha,widths,strict=True))
            tangent = 2*math.fsum(abs(a)*d for a,d in zip(alpha,lengths,strict=True))
            static.append((diameter,float(row["tau_static"])))
            tangents.append((tangent,float(row["abs_bound"])))
            # Each bound applies independently to every ray of this line.
            bounds.append(min(envelope(radii,alpha),tangent))
    def error(pairs):
        if not all(math.isfinite(y) for _,y in pairs):
            raise ValueError("Invalid reference line")
        scale = max(abs(x) for x,_ in pairs)
        if scale == 0:
            if any(y for _,y in pairs):
                raise ValueError("Nonzero reference for a zero spectrum")
            return 0.
        return max(abs(x-y) for x,y in pairs)/scale
    peak = max(range(len(taus)),key=lambda i:abs(taus[i][0]))
    total = math.fsum(a for a,_ in powers)
    result = dict(line=peak+1,tau=taus[peak][0],above_one=sum(a>=1 for a,_ in taus),
                  spontaneous_erg_s=total,tau_error=error(taus),power_error=error(powers))
    if chords:
        strongest = max(range(len(bounds)),key=bounds.__getitem__)
        result.update(bound_line=strongest+1,abs_bound=bounds[strongest],
                      possible_thick=sum(x>=1 for x in bounds),
                      tangent_bound=max(x for x,_ in tangents),
                      static_error=error(static),tangent_error=error(tangents))
    return result


def audit(tables,run,pin,out,*,chords=False,explorer=False):
    start,stop = recorded_span(pin,1)
    if start!=0:
        raise ValueError("Need the initial checkpoint")
    manifest = pin/"prefix.sha256"
    digest = file_digest(manifest)
    hashes = {name:h for h,name in (line.split() for line in manifest.read_text().splitlines())}
    model = list(transitions(tables))
    if not model:
        raise ValueError("No transitions")
    with (pin/"diagnostics.csv").open() as diag,(out/"lines.csv").open() as log:
        lines = csv.DictReader(log)
        for step,row in zip(range(stop+1),csv.DictReader(diag),strict=True):
            key = f"ck/ck_{step:09d}.h5"
            if float(row["step"])!=step or file_digest(run/key)!=hashes[key]:
                raise ValueError("Invalid checkpoint sequence")
            _,clock,state = read(run/key,precise=True)
            if clock!=(float(row["time_s"]),float(row["time_lo_s"])):
                raise ValueError("Inconsistent time")
            data = check_lines(state,model,itertools.islice(lines,len(model)),step,chords=chords or explorer)
            if explorer:
                _,_,_,wave,_,(vu,ju,vl,jl) = model[data["line"]-1]
                data.update(prefix_sha256=digest,dt_s=float(row["dt_s"]),transitions=len(model),
                            wavelength_um=wave*1e4,vu=vu,Ju=ju,vl=vl,Jl=jl)
            yield dict(step=step,time_s=clock[0],time_lo_s=clock[1],**data,escape_erg_s=float(row["h2_escape"]))
        if next(lines,None) is not None:
            raise ValueError("Unexpected additional lines")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("tables","run","pin","out"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--chords",action="store_true")
    parser.add_argument("--explorer",action="store_true",help="Include chord bounds, line identity and checkpoint prefix")
    for row in audit(**vars(parser.parse_args())):
        if row["step"]==0:
            writer = csv.DictWriter(sys.stdout,fieldnames=row,lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
