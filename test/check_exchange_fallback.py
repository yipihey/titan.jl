"""Compare work from the same proposal, allowing different final times."""
import csv
from pathlib import Path
import subprocess
import sys
import tomllib

from check_exchange_trial import accepted_trial, clock, cost, path, proposed, read, require
from check_native_retry_work import account
from check_thermal_fallback import audit


def report(root,trial):
    source = root/"original"
    original = list(audit(source,root/"replay"))
    for name in ("config.toml","boundary.toml"):
        require((source/name).read_bytes()==(trial/name).read_bytes(),"Changed settings")
    cfg = tomllib.loads((source/"config.toml").read_text())
    initial = path(source,244)
    subprocess.run(["h5diff","-q",initial,path(trial,244)],check=True)
    duration = proposed(initial)
    old, = read(root/"replay/solver.csv")
    event, = read(trial/"solver.csv")
    require(float(old["dt_s"])*4==duration==float(event["dt_s"]) and
            event["step"]=="245" and event["rejected_error"]==event["rejected_newton"]=="0",
            "Changed step or proposal")
    end,metrics = cost(trial,clock(initial,precise=True)[1::2],cfg)
    require(metrics["lost"]==0 and end==clock(path(trial,245),precise=True)[1::2],
            "Unexpected endpoint")
    errors,gates = accepted_trial(trial,event,cfg,duration)
    calls = list(account(trial,event,cfg,newton_only=True))
    for label,row,steps,peak,failed in (
            ("original",old,original,"",sum(g["failures"]>0 for g in original)),
            ("exchange",event,calls,errors["E3"],sum(g["failures"]>0 for g in gates))):
        yield dict(case=label,mode=row["mode"],duration_s=row["dt_s"],calls=len(steps),
                   newton_retained=row["newton"],linear=row["gmres"],gas_failures=failed,
                   lw_update_only=sum(c["lw_only"] for c in steps),
                   lw_residual_only=sum(c["lw_residual_only"] for c in steps),
                   transfers=row["h2_transfers"],error=row["error_estimate"] if peak!="" else "",
                   lw_error=peak)


if __name__=="__main__":
    data = list(report(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,data[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
