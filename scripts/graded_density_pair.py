"""Compare two graded clouds at a common central density before their clocks overlap."""
import json
from hashlib import sha256
from fractions import Fraction
from math import fsum
from pathlib import Path
import sys
import tomllib

from audit_inner_density import M_H, X, samples
from cloud_prefix import file_digest
from force_window import TERMS
from compare_cloud_forces import shared_faces, snapshot
from compare_cloud_states import shell_volume
from compare_line_profiles import combine, endpoint, write_table


def bracket(root,nz,faces,n,*,central=False):
    last = tomllib.loads((root/"latest.toml").read_text())["step"]
    # The diagnostic crossing uses the innermost cell. On the fine
    # mesh the entire first coarse volume may reach the target later.
    _,candidate = samples(root,nz,last,[n])
    k = int(candidate["step"])
    target = 10**n*M_H*shell_volume(0.,candidate["radius_cm"])/X
    def load(step):
        path = root/"ck"/f"ck_{step:09d}.h5"
        sha = file_digest(path)
        s = snapshot(root,step)
        if file_digest(path)!=sha or s.state["r"][faces[1]]!=candidate["radius_cm"]:
            raise ValueError("Changed checkpoint or central aperture")
        zones = list(endpoint(root,step,s,integrals=True))
        def group(lo,hi):
            values = {key:fsum(z[key] for z in zones[lo:hi]) for key in zones[lo]}
            return dict(**values,u_cm_s=s.state["u"][hi])
        groups = [group(0,faces[36])]+[group(i,j) for i,j in zip(faces,faces[1:])]
        if central:
            for i in range(2):
                rho = s.state["rho"][i]
                groups[1][f"rho_cell{i+1}"] = rho
                for key in ("T","x_chem_2"):
                    groups[1][f"{key}_cell{i+1}"] = rho*s.state[key][i]
            for term in TERMS:
                groups[1][term] = s.frame["mom_"+term][faces[1]-1]
        return groups,Fraction(s.time)+Fraction(s.time_lo),sha
    a,t0,h0 = load(k-1)
    while k<=last:
        b,t1,h1 = load(k)
        m0,m1 = a[1]["mass_g"],b[1]["mass_g"]
        if not m0<target or t0>=t1:
            raise ValueError("Need a rising crossing of the common aperture")
        if target<=m1:
            w = (target-m0)/(m1-m0)
            profile = [combine([{key:v+w*(y[key]-v) for key,v in x.items()}])
                       for x,y in zip(a,b,strict=True)]
            pins = dict(nz=nz,left=k-1,right=k,weight=w,left_sha=h0,right_sha=h1)
            if central:
                for i in (1,2):
                    for key in ("T","x_chem_2"):
                        profile[1][f"{key}_cell{i}"] /= profile[1][f"rho_cell{i}"]
                for side,values in (("left",a[1]),("right",b[1])):
                    core = combine([values])
                    pins["T_"+side] = core["T_mass_K"]
                    pins["x_"+side] = core["xH2"]
                    pins["dT_"+side] = (core["T_cell1"]/core["rho_cell1"]
                                        -core["T_cell2"]/core["rho_cell2"])
            return profile,t0+Fraction(w)*(t1-t0),pins
        a,t0,h0 = b,t1,h1
        k += 1
    raise ValueError("Common aperture has not crossed yet")


def controls(base,fine):
    for name in ("config.toml","boundary.toml","Manifest.toml"):
        if (base/name).read_bytes()!=(fine/name).read_bytes():
            raise ValueError(f"Different {name}")
    def settings(root):
        meta = json.loads((root/"provenance.json").read_bytes())
        if meta["patch_sha256"]!=sha256(b"").hexdigest():
            raise ValueError("Modified solver")
        args = meta["args"].copy()
        if "--existing-cache" in args:
            args.remove("--existing-cache")
        if "--refine-log" in args:
            i = args.index("--refine-log")
            del args[i:i+3]
        for opt in ("--out","--wall","--steps","--nz","--core-cells","--bisect-log"):
            if opt in args:
                i = args.index(opt)
                del args[i:i+2]
        return args,meta["threads"]
    if settings(base)!=settings(fine):
        raise ValueError("Different physical launch options")
    # The pressure fit is evaluated on each mesh. The initial enclosed
    # masses may differ at interior faces even with the same total mass.
    start,other = (snapshot(root,0) for root in (base,fine))
    indices = shared_faces(start.initial["r"],other.initial["r"])
    if start.initial["m"][-1]!=other.initial["m"][-1]:
        raise ValueError("Different initial total masses")
    factor = {137:2,209:4}[len(other.mass)]
    if start.config!=other.config or indices!=[i+(factor-1)*min(i,36) for i in range(102)]:
        raise ValueError("Expected nested graded shell controls")
    return indices,start.state["r"]


def compare(base,fine,n):
    indices,radii = controls(base,fine)
    a,ta,pa = bracket(base,101,range(102),n)
    b,tb,pb = bracket(fine,indices[-1],indices,n)
    rows = []
    for i,(x,y) in enumerate(zip(a,b,strict=True)):
        for key in ("mass_g","T_mass_K","xH2","u_cm_s","net_molecules_s","line_erg_s"):
            rows.append(dict(logn=n,shell=i,r_cm=radii[i or 36],field=key,
                             base=x[key],fine=y[key],change=y[key]-x[key]))
    return rows,[dict(logn=n,delay_s=float(tb-ta),**p) for p in (pa,pb)]


if __name__=="__main__":
    base,fine,out = map(Path,sys.argv[1:4])
    rows,pins = compare(base,fine,int(sys.argv[4]))
    out.mkdir()
    for name,data in (("matched",rows),("inputs",pins)):
        with (out/(name+".csv")).open("x") as f:
            write_table(f,data)
