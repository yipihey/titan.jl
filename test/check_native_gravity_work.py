"""Audit central work trends, including the run termination and replayed rates."""
import csv
from pathlib import Path
import sys
import tomllib

from check_native_cloud_lw import read, require


def summary(run, table, rates):
    status = tomllib.loads((run/"status.toml").read_text())
    require(status["state"]=="failed" and status["step"]==190 and
            status["attempt_dt_s"] < tomllib.loads((run/"config.toml").read_text())["solver"]["dt_min"],
            "Expected the failed step after 190")
    steps = read(table)
    require([int(r["step"]) for r in steps]==list(range(1,191)), "Incomplete trajectory")
    core = [r for r in read(rates/"energy.csv") if r["zone"]=="1"]
    for i,(step,heat,row) in enumerate(zip(steps[154:],core,read(rates/"gravity.csv"),strict=True),155):
        require(int(step["step"])==int(heat["step"])==int(row["step"])==i and
                float(step["T_c"])==float(heat["T_K"]) and
                float(step["rho_c"])==float(heat["rho"]), "Unmatched profile")
        b,k,m = [float(row[key]) for key in ("binding","kinetic","dual")]
        require(min(b,k,m)>0 and float(row["rate"])<0, "Expected infall")
        q = (b-k)/(2*m)
        require(q==float(row["correction"]), "Wrong specific gravity power")
        rest = float(heat["other"])-float(row["adv"])-float(row["nuclear"])-q
        yield dict(step=i,T_K=heat["T_K"],density_contrast=step["rho1_over_rho2"],
                   jeans_ratio=row["jeans"],binding_over_kinetic=b/k,
                   gravity=q,assembly_difference=q-float(row["assembled"]),
                   pressure=heat["work"],advection=heat["advection"],
                   radiation=heat["exchange"],h2=heat["line"],kinetic_advection=row["adv"],
                   net=heat["total"],unassigned=rest)


if __name__=="__main__":
    rows = list(summary(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
