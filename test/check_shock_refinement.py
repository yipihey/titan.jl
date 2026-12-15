"""Match a traced chemical limit to time refinement at the shock.

Default checks the original H₂ case between the surface and shock.
--transition also accepts H⁺ and the adjacent upstream shell.
"""
import argparse
import csv
import math
from pathlib import Path
import subprocess
import sys

from check_radiation_trace import rows
from cloud_prefix import clock_after, pinned_provenance
from compare_cloud_states import checkpoint_config, read
from refinement_cost import stamp


def shock_position(winner, diagnostic):
    inner,outer = (float(winner[name]) for name in ("rin_solar","rout_solar"))
    surface,shock = (float(diagnostic[name]) for name in ("R_surface","R_accretion_shock"))
    assert 0 < surface < shock and 0 < inner < outer
    inside = (inner,outer)==(surface,shock)
    assert int(winner["bounded_by_surface_and_shock"])==int(inside)
    assert inside or inner==shock
    return "inside" if inside else "outside"


def check(root, prefix, trace, trial, *, transition=False):
    results = rows(trial/"resolution.csv")
    assert [r["bins"] for r in results] == ["1", "2", "4"]
    step = int(results[0]["step"])
    pinned_provenance(root, prefix/"prefix.sha256", [step-1, step])
    winner, = [r for r in rows(trace/"winners.csv")
               if int(r["step"]) == step and r["accepted"] == "1"]
    assert winner["family"]=="x" and winner["component"] in ("1","2")
    if transition:
        diagnostic, = [r for r in rows(prefix/"diagnostics.csv") if float(r["step"])==step]
        position = shock_position(winner,diagnostic)
    else:
        assert (winner["component"], winner["bounded_by_surface_and_shock"]) == ("2","1")
    field = "x_chem_"+winner["component"]
    k = int(winner["k"])-1
    cfg, start, initial = read(root/"ck"/f"ck_{step-1:09d}.h5", precise=True)
    reference = root/"ck"/f"ck_{step:09d}.h5"
    subprocess.run(["h5diff","-q",reference,trial/"bins-1.h5"], check=True)
    _, target, previous = read(reference, precise=True)
    assert 0 <= k < len(initial["T"])
    assert initial[field][k] == float(winner["before"])
    for name, key in (("T","T_K"),("rho","rho"),(field,"after")):
        assert previous[name][k] == float(winner[key])
    coarse = previous[field][k]
    solver = checkpoint_config(cfg)["solver"]
    rtol = solver["dterr_rtol"]
    assert rtol == float(winner["rtol"]) > 0
    offset = float(winner["scale"])
    assert offset > 0
    assert [v/6.957e10 for v in initial["r"][k:k+2]] == [
        float(winner[key]) for key in ("rin_solar","rout_solar")]
    substeps = iter(rows(trial/"substeps.csv"))
    closure = iter(rows(trial/"line-closure.csv")) if transition else iter(())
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
            extra = {}
            if transition:
                for part in ("tr", "bdf"):
                    line = next(closure)
                    assert (int(line["step"]), int(line["bins"]), int(line["bin"]), line["part"]) == (step, n, i, part)
                    limit = float(line["limit"])
                    assert limit == solver["h2_coupling_tol"] > 0
                    assert all(0 <= float(line[key]) <= limit for key in ("relative", "thermal"))
                hp = end["x_chem_1"][k]
                assert 0 <= hp <= 1
                if n==1:
                    _,_,mid = read(trial/"bins-1-step-1-tr-only.h5",precise=True)
                    assert mid[field][k]==float(winner["mid"])
                # The offset and tolerance come from the actual winning row.
                # This is a distance between endpoints, not an error estimate.
                y = end[field][k]
                extra = dict(position=position,component=winner["component"],xHP=hp,
                             delta_xHP=hp-previous["x_chem_1"][k] if i==n else "",
                             delta_log_over_rtol=math.log1p((y-coarse)/(coarse+offset))/rtol if i==n else "")
            yield dict(step=step,bins=n,bin=i,shell=k+1,dt_s=dt,err_est=r["err_est"],
                       T_K=end["T"][k],rho_g_cm3=end["rho"][k],xH2=x,
                       dxH2=x-state["x_chem_2"][k],u_in_cm_s=end["u"][k],u_out_cm_s=end["u"][k+1],
                       delta_T_K=end["T"][k]-previous["T"][k] if i == n else "",
                       delta_xH2=x-previous["x_chem_2"][k] if i == n else "",**extra)
            time, state = epoch, end
        assert time == target
        subprocess.run(["h5diff","-q",path,trial/f"bins-{n}.h5"], check=True)
        for name, col in (("T","delta_T_max"),("rho","delta_rho_max"),("x_chem_2","delta_xH2_max")):
            diffs = [abs(a-b) if name=="x_chem_2" else abs((a-b)/b)
                     for a,b in zip(state[name],previous[name],strict=True)]
            assert max(diffs) == float(result[col])
        previous = state
    assert next(substeps,None) is None
    assert next(closure,None) is None


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("root","prefix","trace","trial"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--transition",action="store_true")
    data = list(check(**vars(parser.parse_args())))
    writer = csv.DictWriter(sys.stdout,fieldnames=data[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
