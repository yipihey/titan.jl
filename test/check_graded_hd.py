"""Compare native HD gas losses with H2 endpoint powers on the graded cloud pair.

Use the two managed runs and the output of graded_hd.jl. Read only the
pinned prefix ending at the common 10^8 cm^-3 step of the archived pair.
"""
import argparse
import csv
from hashlib import sha256
from math import fsum, isfinite, log10
from pathlib import Path

from check_cloud_stress import single
from cloud_chemistry import M_H
from cloud_common_time import bracket, clock, time
from cloud_face import A_RAD
from cloud_hd_opacity import C_LIGHT, group_balance
from cloud_hd_spectrum import hd_fit
from cloud_prefix import history, pinned_provenance
from cloud_spectrum import check
from compare_cloud_states import shell_volume
from compare_projection_window import save
from force_window import saved_frames


def verify(row,stamp,k,i,r,f):
    check(row["step"]==k and clock(row)==stamp and row["shell"]==i+1,"Wrong sample")
    check(all(map(isfinite,row.values())) and row["V"]==shell_volume(r,row["r_cm"]),
          "Invalid shell record")
    for key,field in (("T","logT"),("rho","logrho"),("xHD","xHD"),("xH2","xH2")):
        val=log10(row[key]) if field.startswith("log") else row[key]
        check(single(val)==f[field][i],"Different "+key+" in the Explorer frame")
    T=row["T"]
    j=hd_fit(T,row["nH"])*row["nHD"]
    check(j>0 and row["j"]>0 and 0<row["b"]<=1,"Invalid HD source")
    net=j*group_balance(T,row["E"],0.7551)
    alpha=j/(C_LIGHT*A_RAD*T**4*row["b"])
    # Normalize the balance error by emission in case the net source vanishes.
    return abs(row["j"]/j-1),abs(row["net"]-net)/j,abs(row["alpha"]/alpha-1)


def exchange(cells,f):
    def integral(key):
        return fsum(c[key]*c["V"] for c in cells)
    h2=fsum(c["V"]*f["h2_line_net"][i] for i,c in enumerate(cells))
    hd=integral("net")
    check(isfinite(h2+hd),"Incomplete line power")
    return dict(HD=hd,H2=h2,molecules=integral("nHD"),emission=integral("j"))


def series(run,path,pin,last):
    pinned_provenance(run,pin,range(last+1))
    _,diag=history(run/"diagnostics.csv",((k,None) for k in range(last+1)))
    radii=None
    with path.open() as stream:
        rows=csv.DictReader(stream)
        for k,stamp,f in saved_frames(run,0,last,precise=True):
            check(stamp==clock(diag[k]) and len(f["logT"])==101,"Different run clock or grid")
            cells=[]
            errors=[]
            inner=0.
            for i in range(84):
                raw=next(rows,None)
                check(raw is not None,"Incomplete HD replay")
                c={key:float(v) for key,v in raw.items()}
                errors.append(verify(c,stamp,k,i,inner,f))
                inner=c["r_cm"]
                cells.append(c)
            grid=[c["r_cm"] for c in cells]
            check(radii is None or grid==radii,"Grid changed")
            radii=grid
            a,b,d=map(max,zip(*errors))
            centre=cells[0]
            yield dict(step=k,time_s=stamp[0],time_lo_s=stamp[1],dt_s=float(diag[k]["dt_s"]),
                       r_cm=grid[35],n_c=centre["rho"]*.75/M_H,
                       T=centre["T"],xHD=centre["xHD"],xHD82=cells[81]["xHD"],
                       **exchange(cells[:36],f),j_error=a,net_error=b,alpha_error=d)
        check(next(rows,None) is None,"Extra HD replay data")


def matched(old,new):
    """Bracket the time of each older sample, preserving exact double-word matches."""
    for row in old:
        epoch=time(row)
        if epoch>time(new[-1]):
            break
        lo,hi,w=bracket(new,epoch)
        w=float(w)
        result=dict(step=row["step"],time_s=row["time_s"],lo=lo,hi=hi,weight=w)
        for key in ("n_c","T","xHD","xHD82","HD","H2"):
            left,right=new[lo][key],new[hi][key]
            base=row[key]
            check(base!=0,"Undefined relative difference")
            result[key]=(left+w*(right-left)-base)/base
            result[key+"_span"]=abs((right-left)/base)
            if key in ("T","xHD"):
                # The two brackets can straddle a local maximum or minimum.
                result[key+"_min"]=min(left,right)/base-1
                result[key+"_max"]=max(left,right)/base-1
        yield result


def milestones(rows,reference):
    for r in reference:
        k=int(r["step"])
        if r["point"]!="linear":
            continue
        a,b=rows[k-1:k+1]
        n=10**int(r["logn"])
        w=float(r["weight"])
        check(a["n_c"]<n<=b["n_c"] and 0<w<=1,"Different density bracket")
        check(a["step"]==k-1 and b["step"]==k,"Missing bracket endpoint")
        def mean(key):
            return a[key]+w*(b[key]-a[key])
        h2=mean("H2")
        check(h2==float(r["gas_loss_erg_s"]),"H2 power differs from graded comparison")
        hd=mean("HD")
        check(hd>0 and h2>0,"Expected both molecular channels to cool")
        yield dict(solver=r["solver"],logn=r["logn"],step=k,HD=hd,H2=h2,
                   total=hd+h2,share_HD=hd/(hd+h2),HD_count=mean("molecules"),
                   HD_per_molecule=hd/mean("molecules"),emission=mean("emission"))


def report(base,trial,work,out):
    with (work/"brackets.csv").open() as stream:
        table=list(csv.DictReader(stream))
    histories=[]
    summary=[]
    for root,label in ((base,"d8a19c71"),(trial,"471c4992")):
        reference=[r for r in table if r["solver"]==label]
        check([r["logn"] for r in reference if r["point"]=="linear"]==["6","7","8"],
              "Expected three checked crossings")
        data=list(series(root,work/(label+".csv"),work/(label+".sha256"),int(reference[-1]["step"])))
        summary.extend(milestones(data,reference))
        histories.append(data)
    out.mkdir()
    save(out/"powers.csv",summary)
    save(out/"ages.csv",matched(*histories))
    save(out/"crossings.csv",(dict(solver=label,before=a["step"],after=b["step"],
                                    start_s=a["time_s"],end_s=b["time_s"],
                                    n_before=a["n_c"],n_after=b["n_c"],
                                    dominant_after="HD" if b["HD"]>b["H2"] else "H2")
        for label,data in zip(("d8a19c71","471c4992"),histories,strict=True)
        for a,b in zip(data,data[1:]) if (a["HD"]>a["H2"])!=(b["HD"]>b["H2"])))
    for label,rows in zip(("d8a19c71","471c4992"),histories,strict=True):
        save(out/(label+".csv"),rows)
        digest=sha256((work/(label+".sha256")).read_bytes()).hexdigest()
        save(out/(label+"-explorer.csv"),(dict(prefix_sha256=digest,step=r["step"],
             time_s=r["time_s"],time_lo_s=r["time_lo_s"],dt_s=r["dt_s"],inner36_cm=r["r_cm"],
             inner36_HD_erg_s=r["HD"],inner36_H2_erg_s=r["H2"]) for r in rows[1:]))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("base","trial","work","out"):
        parser.add_argument(name,type=Path)
    report(**vars(parser.parse_args()))
