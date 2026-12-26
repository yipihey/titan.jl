"""Compare Run 106 central molecular losses to an independent HD LTE sum."""
import csv
from decimal import Decimal
from hashlib import sha256
from math import exp,fsum,isfinite,log10
from pathlib import Path
import struct
import sys

from force_window import saved_frames
from graded_ledger import read
from cloud_prefix import history

HC = 6.62607015e-27*2.99792458e10
KB = 1.380649e-16


def table(path,digest):
    data = path.read_bytes()
    if sha256(data).hexdigest()!=digest:
        raise ValueError(f"Changed spectrum in {path}")
    return (line.split() for line in data.decode("ascii").splitlines())


def transitions(folder):
    states = table(folder/"HD.states","c7cc707794ed6781816c14f1b2e8a3ee9e266d2b219ffd5bf878ff70eaaa44b4")
    lines = table(folder/"HD.trans","604c5f0c3c05d7bc61305ed252fee9b4a737fcecf5506b722bd08880575dd2ba")
    levels = {int(i):(Decimal(e),int(g),int(j),int(v),kind)
              for i,e,g,j,_,v,kind in states}
    power = {i:0. for i,r in levels.items() if r[-1]=="b"}
    excluded = power.copy()
    rejected = []
    count = 0
    for upper,lower,einstein,nu in lines:
        u,l = int(upper),int(lower)
        a,b = levels[u],levels[l]
        # Two energies and one wavenumber rounded to six decimal places.
        gap = a[0]-b[0]-Decimal(nu)
        if abs(gap)>Decimal("0.0000015"):
            rejected.append((u,l,gap))
            if u in power and l in power:
                excluded[u] += float(einstein)*HC*float(nu)
        elif u in power and l in power:
            power[u] += float(einstein)*HC*float(nu)
            count += 1
    # This is an audit of a particular release. The two entries with
    # identical J,v differ in bound status. Never silently reassign lines.
    if (len(rejected)!=11 or levels[397][2:4]!=levels[438][2:4] or
        not all(397 in (u,l) and abs(levels[438 if u==397 else u][0]-
            levels[438 if l==397 else l][0]-(levels[u][0]-levels[l][0]-gap))
            <=Decimal("0.0000015") for u,l,gap in rejected)):
        raise ValueError("Unrecognized level inconsistency")
    print(f"{count} consistent bound transitions, {len(rejected)} inconsistent lines",file=sys.stderr)
    return [(float(levels[i][0])*HC/KB,levels[i][1],p,i==397,excluded[i]) for i,p in power.items()]


def lte(levels,T):
    weights = [g*exp(-e/T) for e,g,_,_,_ in levels]
    z = fsum(weights)
    suspect = fsum(w for w,s in zip(weights,levels,strict=True) if s[3])
    loss = fsum(w*s[2] for w,s in zip(weights,levels,strict=True))
    omitted = fsum(w*s[4] for w,s in zip(weights,levels,strict=True))
    return loss/z,suspect/z,omitted/loss


def compare(root,folder,states):
    levels = transitions(folder)
    _,diag = history(root/"diagnostics.csv",((i,None) for i in range(167)))
    for row,(k,t,f) in zip(read(states),saved_frames(root,0,166),strict=True):
        if (row["step"]!=k or row["time"]!=t or
            float(diag[k]["time_lo_s"])!=row["lo"] or float(diag[k]["T_c"])!=row["T"] or
            struct.pack("<f",log10(row["T"]))!=struct.pack("<f",f["logT"][0]) or
            struct.pack("<f",row["xHD"])!=struct.pack("<f",f["xHD"][0])):
            raise ValueError("Wrong HD profile")
        hd,h2 = row["loss"],f["h2_line_net"][0]
        ref,pop,omitted = lte(levels,row["T"])
        low,fit = row["low"],row["lte"]
        if not (hd>0 and h2>0 and low>0 and ref>0 and fit>0):
            raise ValueError("Expected cooling and a populated reference")
        # Fixed abundance, density and radiation. Replace only the LTE
        # power in the existing low-density to LTE interpolation.
        factor = (ref/fit)*(fit+low)/(ref+low)
        result = dict(**row,h2=h2,hd_fraction=hd/(hd+h2),reference=ref,
                      suspect_fraction=pop,excluded_ratio=omitted,
                      hd_factor=factor,pair_factor=(hd*factor+h2)/(hd+h2))
        if not all(map(isfinite,result.values())):
            raise ValueError("Nonfinite comparison")
        yield result


if __name__=="__main__":
    results = list(compare(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=results[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(results)
