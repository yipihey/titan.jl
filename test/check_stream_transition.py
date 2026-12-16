"""Compare the angular and scalar IR ledgers of isolated proposals.

A closed angular ledger does not imply the scalar state agrees with it.
Keep the local discrepancy, divergence, nonlinear residual and remaining
scattering correction separate. Do not use these reports as checkpoints.
"""
import math
from pathlib import Path
import sys

from check_ir_coupled import C_LIGHT, GAMMA, B, C2, clock_after, fields, rows, save, shell_volume
from check_stream_closure import digest


def numeric(path):
    data = [{k:float(v) for k,v in r.items()} for r in rows(path)]
    assert data and all(math.isfinite(x) for r in data for x in r.values())
    return data


def guard(path, profile, dt):
    left,right = numeric(path)
    for key in ("face","dt","theta","tau","weight","limit"):
        assert left[key]==right[key]
    j = int(left["face"])
    assert [left["k"],right["k"]]==[j-1,j]
    assert left["theta"]==1 and left["dt"]==C2*dt
    for r in (left,right):
        k = int(r["k"])
        assert r["width"]==profile["r"][k]-profile["r"][k-1]
        assert r["density"]*r["opacity"]*r["width"]==r["depth"]
    tau = 0.5*(left["depth"]+right["depth"])
    assert left["limit"]==0.1 < tau < 1 and tau==left["tau"]
    t = (tau-0.1)/(1-0.1)
    assert left["weight"]==1-t*t*t*(10+t*(-15+6*t))


def subdivision(series, split):
    restart = {int(r["step"]):r for r in rows(series/"restart.csv")}
    dt = float(restart[230]["dt_next"])
    original = next(r for r in rows(series/"steps.csv") if int(r["step"])==230)
    half, = rows(split/"steps.csv")
    assert int(half["step"])==231 and float(half["dt"])==dt/2
    t = float(original["time"]),float(original["time_lo"])
    middle = float(half["time"]),float(half["time_lo"])
    assert clock_after(t,dt/2)==middle and clock_after(middle,dt/2)==clock_after(t,dt)
    profile = fields(series/"step-230.h5")
    data = fields(split/"step-231.h5")
    assert data["r"]==profile["r"] and data["1/stored"]==profile["2/energy"]
    assert max(data["1/depth"],data["2/depth"])<=0.1
    guard(split/"ir-guard.csv",profile,dt/2)
    return dt


def audit(folder, series, step, control=False, *, absorbed=None):
    p, = rows(folder/"proposal.csv")
    scripts = Path(__file__).resolve().parents[1]/"scripts"
    assert p["observer"]==digest(scripts/"stream_mixed_probe.jl")
    assert p["power"]==digest(scripts/"ir_transport_power.jl")
    assert p["parent"]==digest(series/f"checkpoint-{step-1}/stream.h5")
    assert sorted(f.name for f in folder.iterdir())==["budget.csv","faces.csv","proposal.csv"]
    previous = fields(series/f"step-{step-1}.h5")
    if control:
        reference = fields(series/f"step-{step}.h5")
        assert float(p["centre_T"])==reference["T"][0]
        assert float(p["centre_rho"])==reference["rho"][0]
        assert float(p["centre_h2"])==reference["xH2"][0]
    def by_step(name):
        return {int(r["step"]):r for r in rows(series/(name+".csv"))}
    dt = float(p["dt"])
    assert 0 < dt <= float(p["requested"])==float(by_step("restart")[step-1]["dt_next"])
    def clock(r): return float(r["time"]), float(r["time_lo"])
    steps = by_step("steps")
    assert int(p["step"])==step and clock(p)==clock_after(clock(steps[step-1]),dt)
    assert float(p["err_est"])<=1.2
    if control:
        assert all(p[k]==steps[step][k] for k in ("time","time_lo","dt","niters","err_est"))
        assert p["nlinear"]==steps[step]["gmres"]
    budgets,faces = (numeric(folder/f"{key}.csv") for key in ("budget","faces"))
    assert len(budgets)==200 and len(faces)==202
    prior,stored = previous["2/scalar"],previous["2/energy"]
    for i in (1,2):
        data = [r for r in budgets if r["i"]==i]
        edges = [r for r in faces if r["i"]==i]
        assert [r["k"] for r in data]==list(range(1,101))
        assert [r["j"] for r in edges]==list(range(1,102))
        assert all(r["step"]==step for r in data+edges)
        depth = float(p["mid_depth" if i==1 else "end_depth"])
        h = C_LIGHT*(GAMMA*dt*(1+B) if i==1 else C2*dt)
        ray = [r["ray"] for r in edges]
        transport = [r["transport"] for r in edges]
        assert ray[0]==transport[0]==0 and ray[-1]==transport[-1]
        if depth<=float(p["threshold"]):
            assert ray==transport
        if control:
            assert depth==reference[f"{i}/depth"]
            assert ray==reference[f"{i}/power_c"]
            assert [r["lab"] for r in edges]==reference[f"{i}/lab"]
        gas_gap,ray_gap = [],[]
        for k,r in enumerate(data):
            v = r["volume"]
            assert math.isclose(v,shell_volume(*previous["r"][k:k+2]),rel_tol=64*math.ulp(1.))
            assert r["h"]==h and r["prior"]==prior[k] and r["stored"]==stored[k]
            assert r["delta_erg"]==v*(r["scalar"]-r["angular"])
            assert r["div_erg"]==h*((transport[k+1]-ray[k+1])-(transport[k]-ray[k]))
            source = [v*h*r["chi"]*r["mean"],-v*h*r["source"]]
            a = [v*r["angular"],-v*r["stored"],h*ray[k+1],-h*ray[k],*source]
            b = [v*r["scalar"],-v*r["prior"],h*transport[k+1],-h*transport[k],
                 *source,r["scatter_erg"],-r["residual_erg"]]
            if absorbed is not None:
                b.append(absorbed.get((step,i,k+1),0.))
            # Same gross-fluence roundoff test as the independent ray audit.
            assert abs(math.fsum(a))<=64*math.ulp(1.)*math.fsum(map(abs,a))
            ray_gap.append(math.fsum(a))
            gas_gap.append(math.fsum(b))
        prior,stored = ([r[key] for r in data] for key in ("scalar","angular"))
        def norm(key): return math.fsum(abs(r[key]) for r in data)
        def fraction(r):
            return abs(r["scalar"]-r["angular"])/(r["bath"]+r["angular"])
        peak = max(data,key=fraction)
        yield dict(step=step,stage=i,depth=depth,changed=sum(a!=b for a,b in zip(ray,transport)),
                   transfer_l1=norm("div_erg"),scalar_l1=norm("delta_erg"),
                   scatter_l1=norm("scatter_erg"),residual_l1=norm("residual_erg"),
                   ray_gap=math.fsum(map(abs,ray_gap)),gas_gap=math.fsum(map(abs,gas_gap)),
                   stored_total=math.fsum(r["volume"]*(r["bath"]+r["angular"]) for r in data),
                   zone=int(peak["k"]),max_fraction=fraction(peak),
                   max_new_fraction=max(abs(r["delta_erg"]-r["volume"]*(r["prior"]-r["stored"]))/
                                        (r["volume"]*(r["bath"]+r["angular"])) for r in data))


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected SERIES TRANSITION_DIR PROBES NEW_SUMMARY")
    series,diagnostics,root,out = map(Path,sys.argv[1:])
    dt = subdivision(series,diagnostics/"split")
    guard(diagnostics/"ir-guard.csv",fields(series/"step-230.h5"),dt)
    varied = (root/"passes.csv").is_file()
    if varied:
        passes = rows(root/"passes.csv")
        assert [int(r["step"]) for r in passes]==[230,231]
        assert len({int(r["passes"]) for r in passes})==1 and int(passes[0]["passes"])>=2
        method = Path(__file__).resolve().parents[1]/"scripts/stream_scatter_probe.jl"
        assert all(r["observer"]==digest(method) for r in passes)
    save(out,[r for k in (230,231) for r in audit(root/f"step-{k}",series,k,k==230 and not varied)])
