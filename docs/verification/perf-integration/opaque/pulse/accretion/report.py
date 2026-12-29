"""Measure the long interval. Run from the repository root with PYTHONPATH=scripts."""
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from analyze import analyze
from compare import ledger, summarize, write
from refinement_cost import remaining

FIELDS = ("rho_c","T_c","radius_02","gas_02","M_surface","M_enclosed_shock","Mdot_surface")
LABELS = ("reference","rtol02","loose","opaque","scheduled")


def brackets(rows):
    for a,b in zip(rows,rows[1:]):
        if a["R_accretion_shock"]!=b["R_accretion_shock"]:
            yield dict(start_s=a["seconds"],end_s=b["seconds"],
                       from_Rsun=a["R_accretion_shock"],to_Rsun=b["R_accretion_shock"])


def report(root,dest):
    curves = ledger(dest/"curves.csv")
    data = ledger(dest/"structure.csv")
    paths = {label:[] for label in LABELS}
    reference = {int(float(r["step"])):r for r in ledger(root/"diagnostics.csv")}
    for c,d in zip(curves,data,strict=True):
        i = int(d["step"])
        label = d["label"]
        assert (label,d["step"],d["T_c"])==(c["label"],c["step"],c["T_c"])
        clock = float(d["time"]),float(d["time_lo"])
        if not paths[label]:
            assert i==5200
            start = clock
        assert remaining(start,clock)==float(c["seconds"])
        if label=="reference" and i<5500:
            for k in ("T_c","R_accretion_shock","M_surface","M_enclosed_shock","Mdot_surface"):
                assert float(d[k])==float(reference[i][k]),(i,k,d[k],reference[i][k])
        paths[label].append(dict(seconds=float(c["seconds"]),**{k:float(d[k]) for k in (*FIELDS,"R_accretion_shock")}))
    write(dest/"crossings.csv",[dict(label=l,**r) for l in LABELS for r in brackets(paths[l])])
    write(dest/"structure_errors.csv",[dict(label=l,**row) for l in LABELS[1:]
          for row in summarize(paths["reference"],paths[l],FIELDS)])


def retry_summary(root,out):
    archive = [r for r in ledger(root/"solver.csv") if 5200<int(r["step"])<5500]
    assert [int(r["step"]) for r in archive]==list(range(5201,5500))
    for label in LABELS:
        # The reference includes 299 archived steps and a scheduled final step.
        records = [(float(r["wall_s"]), int(r["gmres"]), int(r["rejected_newton"]),
                    int(r["rejected_error"])) for r in archive] if label=="reference" else []
        steps=ledger(out/label/"steps.csv")
        detail=ledger(out/label/"detail.csv")
        for s,d in zip(steps,detail,strict=True):
            assert (s["step"],s["label"])==(d["step"],d["label"])
            if s["label"]=="both":
                records.append((float(s["wall"]),int(s["gmres"]),int(d["reject_newton"]),int(d["reject_error"])))
        retries=[r for r in records if r[2] or r[3]]
        wall=sum(r[0] for r in records)
        retried=sum(r[0] for r in retries)
        yield dict(label=label,retried_steps=len(retries),stage_retries=sum(r[2] for r in retries),
                   accuracy_retries=sum(r[3] for r in retries),wall_s_on_retried_steps=retried,
                   retried_wall_fraction=retried/wall,gmres_on_retried_steps=sum(r[1] for r in retries))


if __name__=="__main__":
    mode,root,out = sys.argv[1:]
    root,out = Path(root),Path(out)
    if mode=="curves":
        analyze(root,out,out/"results",first=5200,last=5500,target=136594571930000.,labels=LABELS)
        write(out/"results/retries.csv",list(retry_summary(root,out)))
    elif mode=="structure":
        report(root,out/"results")
    else:
        raise ValueError(mode)
