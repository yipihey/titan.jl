"""Compare accepted TR-BDF2 stage work at matching clocks for the density trial."""
from csv import DictReader
from math import fsum, isfinite, ulp
from pathlib import Path
import sys

from check_formation_transport import closure
from cloud_common_time import time
from compare_projection_window import save


def read(path):
    with path.open() as f:
        for row in DictReader(f):
            yield {k:(v if k in ("name","thermal") else float(v)) for k,v in row.items()}


def peak_group(rad,rows):
    """Check the saved peak against the independent no-held-line replay."""
    if [(r["part"],r["g"]) for r in rows]!=[(p,g) for p in (1,2) for g in range(1,7)]:
        raise ValueError("Expected both stages in six radiation groups")
    for r in rows:
        if (r["step"],r["k"],r["shell_energy"])!=(rad["step"],rad["shell"],rad["energy_erg"]):
            raise ValueError("Wrong peak or energy")
        if r["work"]!=r["seconds"]*r["residual"]:
            raise ValueError("Misweighted residual")
        terms=(r["transport"],r["exchange"],-r["lines"],-r["residual"])
        closure(terms,fsum(map(abs,terms)))
    gross=[abs(a["work"])+abs(b["work"]) for a,b in zip(rows[:6],rows[6:],strict=True)]
    closure([fsum(gross),-rad["gross_erg"]],rad["gross_erg"])
    idx=gross.index(max(gross))
    if idx+1!=rad["group"] or rad["relative"]!=rad["gross_erg"]/rad["energy_erg"]:
        raise ValueError("Unexpected leading group or normalization")
    for r in (rows[idx],rows[idx+6]):
        # Perturb the represented stage mean, holding all coefficients,
        # transport and sources fixed. This is a conditioning diagnostic.
        shift=-r["residual"]/r["absorption"]
        yield dict(name=r["name"],step=r["step"],part=r["part"],k=r["k"],g=r["g"],
                   thermal=r["thermal"],relative=rad["relative"],share=abs(r["work"])/rad["gross_erg"],
                   relative_shift=shift/r["E"],ulps=shift/ulp(r["E"]))


def validate_peaks(root,peaks):
    rows=list(read(peaks))
    for name in ("control","area","half","reference"):
        for rad in read(root/name/"radiation.csv"):
            if any(r["name"]!=name for r in rows[:12]):
                raise ValueError("Wrong trial")
            yield from peak_group(rad,rows[:12])
            del rows[:12]
    if rows:
        raise ValueError("Extra peak measurements")


def report(root,stages):
    terms=list(read(stages))
    for name in ("control","area","half","reference"):
        seq=list(read(root/name/"sequence.csv"))
        rad=list(read(root/name/"radiation.csv"))
        if name=="control":
            if len(seq)!=1 or seq[0]["step"]!=624:
                raise ValueError("Expected step 624")
            stop=time(seq[0])
            span=seq[0]["dt_s"]
        if time(seq[-1])!=stop or any(time(a)>=time(b) for a,b in zip(seq,seq[1:])):
            raise ValueError("Wrong endpoint")
        def total(k):
            return fsum(x[k] for x in seq)
        closure([total("dt_s"),-span],span)
        for k,(s,t) in enumerate(zip(seq,rad,strict=True),624):
            if s["step"]!=k or t["step"]!=k or s["dt_s"]!=t["dt_s"]:
                raise ValueError("Wrong radiation interval")
        for through in (34,101):
            energy=[r for r in terms if r["through"]==through and r["name"]==name]
            if [(r["step"],r["part"]) for r in energy]!=[(s["step"],j) for s in seq for j in (1,2)]:
                raise ValueError("Missing or misaligned stages")
            def work(k):
                return fsum(x[k] for x in energy)
            closure([work("seconds"),-span],span)
            gross=fsum(abs(x[k]) for k in ("dE_tot","flux_work","src_net") for x in seq)
            result=dict(name=name,through=through,steps=len(seq),seconds=span,
                        newton=total("accepted_newton"),gmres=total("gmres"),
                        rejects=total("rejected_newton")+total("rejected_error"),
                        gravity=work("gravity"),gross=work("gross"),pressure=work("pressure"),
                        visc=work("visc"),ratio=work("gravity")/work("pressure"),
                        imbalance=total("imbalance"),absolute_relative=fsum(abs(x["imbalance"]) for x in seq)/gross,
                        line_gap=(total("escaped_erg")-total("held_erg"))/total("escaped_erg"),
                        radiation_peak=max(t["relative"] for t in rad))
            if not all(isfinite(v) for k,v in result.items() if k!="name"):
                raise ValueError("Nonfinite measurement")
            yield result
    if any(r["name"] not in ("control","area","half","reference") or r["through"] not in (34,101)
           for r in terms):
        raise ValueError("Unexpected stage record")


if __name__=="__main__":
    trials,stage,out=map(Path,sys.argv[1:])
    out.mkdir()
    save(out/"summary.csv",report(trials,stage/"stages.csv"))
    save(out/"sensitivity.csv",validate_peaks(trials,stage/"peaks.csv"))
