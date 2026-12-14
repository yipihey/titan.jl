"""Match a traced H2-limited step to its time refinement at the shock."""
import csv
from pathlib import Path
import subprocess
import sys

from check_radiation_trace import rows
from cloud_prefix import clock_after, pinned_provenance
from compare_cloud_states import read
from refinement_cost import stamp


def check(root, prefix, trace, trial):
    results = rows(trial/"resolution.csv")
    assert [r["bins"] for r in results] == ["1", "2", "4"]
    step = int(results[0]["step"])
    pinned_provenance(root, prefix/"prefix.sha256", [step-1, step])
    winner, = [r for r in rows(trace/"winners.csv")
               if int(r["step"]) == step and r["accepted"] == "1"]
    assert (winner["family"], winner["component"], winner["bounded_by_surface_and_shock"]) == ("x","2","1")
    k = int(winner["k"])-1
    cfg, start, initial = read(root/"ck"/f"ck_{step-1:09d}.h5", precise=True)
    reference = root/"ck"/f"ck_{step:09d}.h5"
    subprocess.run(["h5diff","-q",reference,trial/"bins-1.h5"], check=True)
    _, target, previous = read(reference, precise=True)
    assert 0 <= k < len(initial["T"])
    assert initial["x_chem_2"][k] == float(winner["before"])
    for name, key in (("T","T_K"),("rho","rho"),("x_chem_2","after")):
        assert previous[name][k] == float(winner[key])
    assert [v/6.957e10 for v in initial["r"][k:k+2]] == [
        float(winner[key]) for key in ("rin_solar","rout_solar")]
    substeps = iter(rows(trial/"substeps.csv"))
    for result in results:
        n = int(result["bins"])
        assert int(result["step"]) == step and stamp(result,"time") == target
        assert int(result["accepted"]) == n
        time, state = start, initial
        for i in range(1,n+1):
            r = next(substeps)
            assert (r["step"],int(r["bins"]),int(r["bin"])) == (str(step),n,i)
            assert stamp(r,"from") == time and r["mode"] == "trbdf2"
            path = trial/f"bins-{n}-step-{i}-end.h5"
            config, epoch, end = read(path, precise=True)
            dt = float(r["dt_used"])
            assert config == cfg and end["r"] == initial["r"]
            assert time < epoch == stamp(r,"time") == clock_after(time,dt)
            x = end["x_chem_2"][k]
            assert 0 <= x <= 1 and end["rho"][k] > 0 and end["T"][k] > 0
            if n == 1:
                assert (dt,float(r["err_est"])) == (float(winner["dt"]),float(winner["value"]))
            yield dict(step=step,bins=n,bin=i,shell=k+1,dt_s=dt,err_est=r["err_est"],
                       T_K=end["T"][k],rho_g_cm3=end["rho"][k],xH2=x,
                       dxH2=x-state["x_chem_2"][k],u_in_cm_s=end["u"][k],u_out_cm_s=end["u"][k+1],
                       delta_T_K=end["T"][k]-previous["T"][k] if i == n else "",
                       delta_xH2=x-previous["x_chem_2"][k] if i == n else "")
            time, state = epoch, end
        assert time == target
        subprocess.run(["h5diff","-q",path,trial/f"bins-{n}.h5"], check=True)
        for name, col in (("T","delta_T_max"),("rho","delta_rho_max"),("x_chem_2","delta_xH2_max")):
            diffs = [abs(a-b) if name=="x_chem_2" else abs((a-b)/b)
                     for a,b in zip(state[name],previous[name],strict=True)]
            assert max(diffs) == float(result[col])
        previous = state
    assert next(substeps,None) is None


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    data = list(check(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=data[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
