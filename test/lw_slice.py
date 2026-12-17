"""Screen accepted cloud checkpoints for chemical leverage of the LW group."""
import math
from pathlib import Path
import sys
from types import SimpleNamespace

from check_lw_dose import measure
from cloud_retry_cost import GAMMA
from cloud_prefix import clock_after, pinned_provenance
from compare_cloud_states import checkpoint_config, read
from compare_projection_window import records, save
from lw_budget import band
from refinement_cost import stamp


def weights(old, new, rtol):
    """Reconstruct endpoint Newton weights and invert the TR-BDF2 curvature test.

    Set both optional timestep weights to one. For nonnegative midpoint
    energy the largest error up to any specified peak occurs at either
    zero or that peak. Solve for the least peak giving unit error, in
    multiples of the larger endpoint. Interior peaks remain unobserved.
    """
    cells = list(zip(*(new[f"E_{i}"] for i in range(1,7)),strict=True))
    assert all(min(c)>=0 and sum(c)>0 for c in cells)
    def ratio(scale, total):
        return min(1.,scale/(1e-10*max(total,1e-30)))
    ew = max(ratio(c[2],sum(c)) for c in cells)
    fw = 0.
    for a,b,f in zip([cells[0],*cells],[*cells,cells[-1]],new["F_3"],strict=True):
        face = [(x+y)*0.5 for x,y in zip(a,b,strict=True)]
        fw = max(fw,ratio(max(abs(f)/2.99792458e10,face[2]),sum(face)))
    p,q = 1/GAMMA,1/(1-GAMMA)
    scale = (1-GAMMA)/(3*rtol)
    midpoint_factor = math.inf
    for e0,c in zip(old["E_3"],cells,strict=True):
        e1 = c[2]
        floor = 0.05*max(sum(c),1e-30)
        end = p*math.log1p(e0/floor)+q*math.log1p(e1/floor)
        if end*scale>=1:
            midpoint_factor = 0.
        elif max(e0,e1)>0:
            need = floor*math.expm1((end+1/scale)/(p+q))
            midpoint_factor = min(midpoint_factor,need/max(e0,e1))
    return dict(energy_weight=ew,flux_weight=fw,midpoint_factor=midpoint_factor)


def screen(root):
    if not __debug__:
        raise ValueError("Assertions required for molecular checks")
    pin = root/"pin"
    log = list(records(pin/"solver.csv"))
    first = int(log[0]["step"])-1
    pinned_provenance(root,pin/"prefix.sha256",range(first,first+len(log)+1))

    def snapshot(n):
        cfg, time, data = read(root/"ck"/f"ck_{n:09d}.h5",precise=True)
        return SimpleNamespace(config=checkpoint_config(cfg),time=time,state=data)

    old = snapshot(first)
    rad = old.config["radiation"]
    group, factor = band(rad["edges_ev"])
    assert group == 3 and rad["ngroups"] == 6 and rad["enabled"]
    for n,row in enumerate(log,first+1):
        new = snapshot(n)
        dt = float(row["dt_s"])
        assert dt>0 and n==int(row["step"]) and old.config==new.config
        assert old.state["r"]==new.state["r"]
        assert new.time==stamp(row,"time")==clock_after(old.time,dt)
        direct = measure(n,dt,old,new)
        # Allow even a different peak shell at each endpoint. This upper
        # envelope assumes no unresolved peak between stored profiles.
        free = dt*factor*max(max(s.state["E_3"]) for s in (old,new))
        assert free>=direct["peak"]>=0
        energies = [new.state[f"E_{i}"] for i in range(1,7)]
        share = max(v[2]/sum(v) for v in zip(*energies,strict=True))
        yield dict(step=n,dt_s=dt,peak_share=share,unshielded=free,
                   shielded=direct["peak"],held_defect=direct["held"],
                   outside_fit=direct["hot"],gmres=row["gmres"],
                   **weights(old.state,new.state,new.config["solver"]["dterr_rtol"]))
        old = new


if __name__ == "__main__":
    save(Path(sys.argv[2]),screen(Path(sys.argv[1])))
