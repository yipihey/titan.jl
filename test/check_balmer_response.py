"""Replay the seven Run 104 Balmer peaks with a responding hydrogen atom."""
from math import fsum, isfinite
from pathlib import Path
import lzma
import shutil
import sys

from balmer_response import Atom, iterate
from check_balmer_shell import C, L_SUN, replay_table
from cloud_ledger_balance import rows
from cloud_prefix import file_digest
from cloud_spectrum import check
from compare_projection_window import save
from verification_csv import records


def pack(raw,doc,root):
    """Keep the measured rate matrix and the Balmer subset of verified line tables."""
    root.mkdir()
    hashes={}
    for source in (doc.parent,doc/"next"):
        for line in (source/"products.sha256").read_text().splitlines():
            digest,name=line.split()
            hashes[name]=digest
    components=[]
    for m in rows(raw/"material.csv"):
        name=f"{int(m['step'])}.csv"
        check(file_digest(raw/name)==hashes["lines/"+name],"Modified line replay")
        for r in rows(raw/name):
            if r["atom"]==r["photons"]==1 and r["lower_n"]==2:
                keys="u l upper_n ev pref nu nl g_ratio w occupation".split()
                components.append(dict(step=int(m["step"]),**{k:r[k] for k in keys}))
    save(root/"components.csv",components)
    for name in ("summary.csv","material.csv","levels.csv"):
        shutil.copyfile(raw/name,root/name)
    with lzma.open(root/"rates.csv.xz","xb") as stream:
        stream.write((raw/"rates.csv").read_bytes())


def atoms(root,doc):
    inputs=[pair for d in (doc,doc/"next") for pair in replay_table(d/"power.csv")
            if pair[0]["event"]=="maximum"]
    tables={}
    for name in ("levels","rates","components","summary"):
        table=tables[name]={}
        for r in records(root/(name+".csv")):
            values={k:float(v) for k,v in r.items()}
            check(all(map(isfinite,values.values())),"Nonfinite rate input")
            table.setdefault(values["step"],[]).append(values)
    seen=set()
    for m in rows(root/"material.csv"):
        step=int(m["step"])
        tags,layers=zip(*[(tag,l) for tag,l in inputs if tag["step"]==step])
        summary,=tables["summary"][step]
        check(step not in seen and [t["n"] for t in tags]==list(range(3,17))
              and all(t["shell"]==summary["k"] for t in tags) and m["T"]==summary["temperature"],
              "Inconsistent event")
        seen.add(step)
        parts=tables["components"][step]
        check(len(parts)==31 and len(tables["levels"][step])==26,"Incomplete hydrogen model")
        for r in parts:
            tag=tags[int(r["upper_n"])-3]
            check(r["occupation"]==tag["occupation"] and r["ev"]==tag["ev"],"Changed line field")
        a=Atom(m,tables["levels"][step],tables["rates"][step],parts,layers,summary["volume"])
        for (q,d),tag in zip(a.update(a.base),tags):
            check(abs((d+q.line)/tag["spontaneous"]-1)<1e-13,"Changed gross power")
        yield step,a,summary
    check(seen=={t["step"] for t,l in inputs},"Missing peaks")


def balance_error(a,x,y):
    p=a.matrix(y)
    n=x+[a.material["nHp"]]
    def defect(i):
        terms=[float(p[j][i])*v for j,v in enumerate(n)]
        terms.extend(-float(r)*n[i] for r in p[i])
        return abs(fsum(terms))/fsum(map(abs,terms))
    neutral=fsum(v*(1+l["tail"]) for v,l in zip(x,a.levels))
    return max(abs(neutral/a.material["nH"]-1),*(defect(i) for i in range(1,a.n)))


def measure(step,a,summary):
    mid=iterate(a,dict(angles=8,pieces=16,panels=1),1e-12)
    fine=iterate(a,dict(angles=16,pieces=64,panels=2),1e-12,y=mid["y"],jac=mid["jac"])
    x=fine["x"]
    dx=[v-b for v,b in zip(x,a.base)]
    def n2(values):
        return fsum(v for v,l in zip(values,a.levels) if l["n"]==2)
    # Neither the ion reservoir nor any bound-free transition rate responds here.
    out=[v*float(a.p[i][-1]) for i,v in enumerate(a.base)]
    inc=[-a.material["nHp"]*float(r) for r in a.p[-1]]
    ion_gap=abs(fsum(out+inc)-a.material["net_ion"])/fsum(map(abs,out+inc))
    delta_ion=fsum(v*float(a.p[i][-1]) for i,v in enumerate(dx))
    dbf=fsum(v*l["absorption"] for v,l in zip(dx,a.levels))*a.volume/L_SUN
    q=a.layers[0]
    gross=summary["energy"]*C*q.continuum_depth/(q.outer-q.inner)*a.volume/L_SUN
    zero=[0.]*len(a.layers)
    checks=dict(native=balance_error(a,a.base,zero),
                recovery=max(abs(v/b-1) for v,b in zip(a.populations(zero),a.base)),
                ion_gap=ion_gap,responding=balance_error(a,x,fine["y"]),
                residual=max(map(abs,fine["f"])))
    lines=[]
    for k,((q,d),r) in enumerate(zip(fine["layers"],fine["rays"])):
        lines.append(dict(step=step,n=k+3,shift=fine["y"][k],depth=q.line_depth,
                          coarse=mid["rays"][k]["net"],**r,defect=d*fine["f"][k]))
    totals={k:fsum(l[k] for l in lines) for k in ("coarse","net","deposit","inward","outward")}
    report=dict(step=step,shell=int(summary["k"]),T=a.material["T"],**totals,alpha=lines[0]["net"],
                relative_n2=n2(dx)/n2(a.base),max_relative=max(abs(v/b) for v,b in zip(dx,a.base)),
                ion=a.material["net_ion"],delta_ion=delta_ion,delta_bf=dbf,relative_abs=dbf/gross,
                mid=mid["count"],fine=fine["count"],**checks,
                max_defect=max(abs(l["defect"]) for l in lines),
                max_gap=max(abs(l["gap"]) for l in lines))
    return report,lines


def replay(root,doc,dest):
    for line in (doc/"populations"/"inputs.sha256").read_text().splitlines():
        digest,name=line.split()
        path=(root/name.removeprefix("input/") if name.startswith("input/")
              else doc/name.removeprefix("../"))
        check(file_digest(path)==digest,f"Changed response input {name}")
    dest.mkdir()
    peaks=[]
    lines=[]
    for step,a,s in atoms(root,doc):
        peak,series=measure(step,a,s)
        print(step,peak["net"],peak["fine"],flush=True)
        peaks.append(peak)
        lines.extend(series)
    save(dest/"peaks.csv",peaks)
    save(dest/"lines.csv",lines)


if __name__=="__main__":
    mode,source,doc,dest=sys.argv[1:]
    {"pack":pack,"replay":replay}[mode](Path(source),Path(doc),Path(dest))
