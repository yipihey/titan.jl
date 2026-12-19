"""Check operator pairs and whole-step sampling against the three Run 98 slices."""

import hashlib
from math import fsum
from pathlib import Path
import re
from statistics import median
import struct
import sys

from cloud_prefix import file_digest, pinned_provenance
from cloud_spectrum import checkpoint, check
from compare_cloud_states import read
from compare_projection_window import records, save


def profile_counts(path,*,leg_lines=("152","154")):
    # Use method entry frames for inclusive counts. A second line in the
    # same function can cover a subset of the very same stacks.
    entries={"profile_step!":"solver","newton_solve!":"newton","jv_ad!":"jacobian",
             "_zone_conv_thermo_lresp":"convection","solve_h2_ali!":"line",
             "_leg!":"leg"}
    counts={}
    for line in path.read_text().splitlines():
        parts=line.split()
        if len(parts)!=5 or parts[-1] not in entries or not parts[2].startswith("@Titan/"):
            continue
        key=entries[parts[-1]]
        if key=="leg":
            diagnostic,population = leg_lines
            key={diagnostic:"diagnostic",population:"population"}[parts[3]]
        check(key not in counts,"Duplicate entry in profile")
        counts[key]=int(parts[0])
    check(counts["diagnostic"]+counts["population"]<=counts["line"]<=counts["solver"]
          and counts["jacobian"]<=counts["newton"]<=counts["solver"]
          and 0<counts["convection"]<=counts["solver"],"Inconsistent stack totals")
    return counts


def coupled(root,folder,*,sample):
    yield from profile_window(root,folder,649,652,sample=sample,leg_lines=("152","154"))


def profile_window(root,folder,first,last,*,sample,leg_lines):
    """Check an exact step replay including the initial cold-cache cost."""
    check(1<=first<last,"Expected warmup followed by timed steps")
    pinned_provenance(root,root/"pin/prefix.sha256",range(first-1,last+1))
    managed=list(records(root/"pin/solver.csv"))[:last-first+1]
    check(len(managed)==last-first+1,"Missing solver steps")
    for k,(row,ref) in enumerate(zip(records(folder/"cost.csv"),managed,strict=True),first):
        check(int(row["step"])==int(ref["step"])==k and
              row["warmup"]==str(k==first).lower(),"Unexpected step")
        for key in ("dt_s","gmres","newton","rejected_newton","rejected_error"):
            check(row[key]==ref[key],"Changed solver decisions")
        check(int(row["transfers"])==int(ref["h2_transfers"])+int(k==first) and
              int(row["reuses"])==int(ref["h2_reuses"])-int(k==first),"Unexpected cache reuse")
        if k==first:
            continue
        check(0<float(row["wall_s"])<float("inf") and
              0<=float(row["compile_s"])<float(row["wall_s"]),"Invalid timing")
        counts=profile_counts(folder/f"{k}-flat.txt",leg_lines=leg_lines) if sample else {}
        yield dict(**row,**{key+"_samples":n for key,n in counts.items()})


def timed_work(rows):
    check([r["step"] for r in rows]==["650","651","652"],"Incomplete timing interval")
    for r in rows:
        check(float(r["compile_s"])==0 and 0<=float(r["gc_s"])<=float(r["wall_s"])
              and r["warmup"]=="false","Timing includes warmup or compilation")
    def total(key):
        return fsum(float(r[key]) for r in rows)
    def count(key):
        return sum(int(r[key]) for r in rows)
    return dict(duration_s=total("dt_s"),newton=count("newton"),gmres=count("gmres"),
                transfers=count("transfers"),reuses=count("reuses"),wall_s=total("wall_s"),
                gc_s=total("gc_s"),allocated_bytes=count("allocated_bytes"),
                peak_rss_bytes=max(int(r["peak_rss_bytes"]) for r in rows))


def timings(root,data):
    for case,rev in (("base","c65077b53d199de2a43b4af495bbd7a31755e6ea"),
                     ("fast","a586c5563a8cf702f1f69d593960c66a7e139ea6")):
        folder=data/case
        check((folder/"solver.txt").read_text().strip()==rev,"Unexpected solver revision")
        yield dict(case=case,solver=rev,**timed_work(list(coupled(root,folder,sample=False))))


def operators(folder,roots):
    fields=list(records(folder/"fields.csv"))
    trials=list(records(folder/"timings.csv"))
    sizes=dict(pops=6363,Jbar=23331,Lstar=23331,β_eff=23331,J_eff=23331,
               Λ_net=101,Λ_coll=101,Λ_cont=101,luminosity=102)
    for (k,root),support in zip(roots.items(),records(folder/"support.csv"),strict=True):
        check(int(support["step"])==k and support["run"]==root.name,"Mixed transfer cases")
        pinned_provenance(root,root/"pin/prefix.sha256",[k])
        path=checkpoint(root,k)
        digest=file_digest(path)
        _,_,s=read(path,precise=True)
        population=hashlib.sha256(struct.pack("<6363d",*s["h2_pops"])).hexdigest()
        for name,n in sizes.items():
            f=fields.pop(0)
            check(f["name"]==name and int(f["step"])==k and f["run"]==root.name
                  and f["checkpoint"]==digest and int(f["count"])==n
                  and re.fullmatch("[0-9a-f]{64}",f["sha"]) and
                  (name!="pops" or f["sha"]==population),"Field manifest mismatch")
        pairs,trials=trials[:4],trials[4:]
        check(len(pairs)==4,"Need four alternating pairs")
        for i,r in enumerate(pairs,1):
            check(int(r["step"])==k and r["run"]==root.name and int(r["pair"])==i and
                  int(r["lines"])==231 and int(r["nz"])==int(r["rays"])==101 and
                  r["converged"]=="true" and 0<=float(r["max_dp"])<1e-12 and
                  r["base_bytes"]==r["trial_bytes"] and
                  all(0<float(r[t])<float("inf") for t in ("base_s","trial_s")),
                  "Transfer pair mismatch")
            check(all(r[key]==pairs[0][key] for key in ("niters","max_dp","bins","escape_erg_s")),
                  "Transfer changed between repeats")
        total,active,local=map(int,(support["total"],support["active"],support["local_bins"]))
        bins=int(pairs[0]["bins"])
        check(total==101*102*bins and 0<local<=active<=total,"Bad bin counts")
        base,trial=(median(float(r[key]) for r in pairs) for key in ("base_s","trial_s"))
        yield dict(step=k,centre_K=s["T"][0],bins=bins,omitted=1-active/total,
                   base_s=base,trial_s=trial,saved=1-trial/base,
                   faster=sum(float(r["trial_s"])<float(r["base_s"]) for r in pairs))
    check(not trials and not fields,"Unexpected extra data")


if __name__=="__main__":
    if sys.argv[1:2]==["--timing"]:
        data,run,out=map(Path,sys.argv[2:])
        save(out,timings(run,data))
        sys.exit()
    data,run,out=map(Path,sys.argv[1:])
    out.mkdir()
    roots={490:data/"infall/reference",596:data/"hot/reference",650:run}
    save(out/"operators.csv",operators(data/"paired",roots))
    save(out/"samples.csv",coupled(run,data/"profile",sample=True))
