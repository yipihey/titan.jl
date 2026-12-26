"""Sensitivity of common-sphere density matches to the two adjacent quadratics."""
import csv
import json
from fractions import Fraction
from math import fsum
from pathlib import Path
import sys

from audit_inner_density import M_H, X, SOURCES
from cloud_prefix import file_digest
from compare_cloud_states import read, shell_volume, checkpoint_config


def sample(root, zones, step):
    path = root/"ck"/f"ck_{step:09d}.h5"
    sha = file_digest(path)
    cfg, clock, s = read(path, include_h2=False, precise=True)
    if file_digest(path)!=sha or checkpoint_config(cfg)["microphysics"]["x_primordial"]!=X:
        raise ValueError("Changed checkpoint or composition")
    if len(s["T"])!=zones or s["r"][0]!=0 or s["u"][0]!=0:
        raise ValueError("Unexpected mesh")
    count = 1 if zones==101 else 2
    dm = [s["rho"][k]*shell_volume(s["r"][k],s["r"][k+1]) for k in range(count)]
    h = [m*(s["Y_nuc_1"][k]+2*s["Y_nuc_2"][k])/M_H for k,m in enumerate(dm)]
    return (s["r"][count],sum(map(Fraction,clock)),fsum(dm),
            fsum(m*s["T"][k] for k,m in enumerate(dm)),fsum(h),
            fsum(n*s["x_chem_2"][k] for k,n in enumerate(h)))


def interpolate(rows,target):
    mass = [s[2] for s in rows]
    if len(rows)!=4 or not mass[1]<target<=mass[2] or any(
            a[1]>=b[1] or a[2]>=b[2] or a[0]!=b[0] for a,b in zip(rows,rows[1:])):
        raise ValueError("Need an increasing, fixed-volume crossing stencil")
    span = mass[2]-mass[1]
    w = (target-mass[1])/span
    for label,extra in (("linear",None),("earlier",0),("later",3)):
        def fit(j):
            # Time is measured relative to the lower endpoint before conversion.
            def relative(i):
                return float(rows[i][j]-rows[1][j])
            delta = w*relative(2)
            if extra is not None:
                x = (mass[extra]-mass[1])/span
                delta += w*(w-1)*(relative(extra)/x-relative(2))/(x-1)
            return rows[1][j]+(Fraction(delta) if j==1 else delta)
        yield label, (fit(1),fit(3)/target,fit(5)/fit(4))


def measure(coarse,fine,ages):
    for root,zones in ((coarse,101),(fine,137)):
        if json.loads((root/"provenance.json").read_text())["git"]!=SOURCES[zones]:
            raise ValueError("Wrong run revision")
    for row in ages:
        n = int(row["logn"])
        if n<11:
            continue
        def window(root,zones,key):
            end = int(row[key])
            return [sample(root,zones,k) for k in range(end-2,end+2)]
        a,b = window(coarse,101,"step"),window(fine,137,"fine_cross")
        if a[0][0]!=b[0][0]:
            raise ValueError("Different central sphere")
        target = 10**n*M_H*shell_volume(0.,a[0][0])/X
        for (label,c),(name,f) in zip(interpolate(a,target),interpolate(b,target),strict=True):
            if label!=name:
                raise ValueError("Mismatched fits")
            yield dict(logn=n,fit=label,delay_s=float(f[0]-c[0]),T_K=c[1],delta_T=f[1]-c[1],
                       xH2=c[2],delta_xH2=f[2]-c[2])


if __name__=="__main__":
    coarse,fine,path = map(Path,sys.argv[1:])
    with path.open() as f:
        rows = list(measure(coarse,fine,csv.DictReader(f)))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
