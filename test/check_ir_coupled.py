"""Compare time-resolved IR, the gas energy row and direct retarded transport."""
import math
from pathlib import Path
import re
import subprocess
import sys

from check_radiation_trace import B, C2, GAMMA, rows, save
from cloud_ir_balance import C_LIGHT
from cloud_ir_retarded import Emission
from cloud_ir_subdivide import geometry
from cloud_prefix import clock_after, pinned_provenance
from cloud_ray_balance import ray_grid
from compare_cloud_states import read, shell_volume


def fields(path, *, mixed=False, integral=False):
    # The saved fields are all scalars and vectors. Ask for specific
    # datasets in a fixed order and round-trip the Float64 values.
    scalars = ("bath", "h", "depth", "pieces")
    vectors = ("lab", "χ", "q", "first", "scatter", "energy", "power_c",
               "average", "pressure", "stored", "residual", "scalar")
    if mixed:
        scalars += ("defect","pass")
        vectors += ("transport","shift","change","ray")
    if integral:
        assert mixed
        vectors += ("direct",)
    names = ["r", "T", "rho", "u", "w", "xH2", "flux"]
    names.extend(f"{i}/{name}" for i in (1, 2) for name in scalars + vectors)
    args = [arg for name in names for arg in ("-d", name)]
    text = subprocess.check_output(["h5dump", "-m", "%.17g", "-y", *args, path], text=True)
    data = {}
    blocks = re.findall(r"DATA \{\n(.*?)\n\s*\}", text, re.S)
    for name, block in zip(names, blocks, strict=True):
        values = list(map(float, block.split(",")))
        assert all(map(math.isfinite, values))
        key = name.split("/")[-1]
        if key in scalars:
            data[name], = values
        else:
            assert len(values) == (101 if key in ("r", "u", "w", "flux", "lab", "power_c", "transport") else 100)
            data[name] = values
    return data


def stage(data, i, row, old, angular, v, bath, source, ray_rows=False):
    # Account for both TR-BDF2 weights when integrating scalar storage.
    # The first effective endpoint is the extrapolated BDF history.
    f = {k[2:]: x for k, x in data.items() if k.startswith(f"{i}/")}
    dt = float(row["dt"])
    h = f["h"]
    assert f["bath"] == bath and f["stored"] == angular
    assert h == C_LIGHT * (GAMMA*dt*(1+B) if i == 1 else C2*dt)
    assert 0 <= f["depth"] <= 0.1 and 0 < f["pieces"] <= 128*10100
    assert f["lab"][0] == f["power_c"][0] == 0
    source.append(h, f["q"], f["χ"])
    scalar = f["scalar"]
    if i == 1:
        scalar = [e+B*(e-prior) for e, prior in zip(scalar, old, strict=True)]
    raw, net, defect, ray_gap, gas_gap, residual = [], [], [], [], [], []
    transport = f["power_c" if ray_rows else "lab"]
    peak = 0.
    for k, volume in enumerate(v):
        mean = f["average"][k]
        assert 0 <= bath/3 + f["pressure"][k] <= bath + mean
        assert min(scalar[k], f["energy"][k]) >= -bath
        emit = volume*h*f["q"][k]
        loss = volume*h*f["χ"][k]*mean
        # Scattering cancels from material exchange. Its residual in
        # the second sweep is proportional to the change of mean.
        delta = volume*h*f["scatter"][k]*(f["first"][k]-mean)
        raw.append(emit)
        net.append(emit-loss)
        defect.append(delta)
        left, right = h*f["power_c"][k], h*f["power_c"][k+1]
        a, b = volume*angular[k], volume*f["energy"][k]
        d = math.fsum([b, -a, right, -left, loss, -emit])
        ray_gap.append(d)
        scale = abs(b)+abs(a)+abs(left)+abs(right)+abs(emit)+abs(loss)
        if scale:
            peak = max(peak, abs(d)/scale)
        residual.append(h/C_LIGHT*f["residual"][k])
        gas_gap.append(math.fsum([volume*(scalar[k]-old[k]), h*transport[k+1],
                                  -h*transport[k], loss, -emit, delta, -residual[-1]]))
    assert peak < 64*math.ulp(1.)
    record = dict(step=int(row["step"]), stage=i, depth=f["depth"], pieces=int(f["pieces"]),
                  raw=math.fsum(raw), net=math.fsum(net), ray=h*f["power_c"][-1],
                  lab=h*f["lab"][-1], scatter=math.fsum(defect), residual=math.fsum(residual),
                  scatter_l1=math.fsum(map(abs, defect)), shell=peak, ray_l1=math.fsum(map(abs, ray_gap)),
                  gas_l1=math.fsum(map(abs, gas_gap)), row_l1=math.fsum(map(abs, residual)))
    return scalar, f["energy"], record


def gas_difference(state, control):
    assert state["r"] == control["r"]
    diff = {}
    for name in ("T", "rho", "xH2", "u", "w"):
        ref = control["x_chem_2" if name == "xH2" else name]
        relative = name in ("T", "rho", "xH2")
        errors = [abs(a-b)/(b if relative else 1.)
                  for a, b in zip(state[name], ref, strict=True)]
        diff[name] = max(errors)
        diff[name+"_index"] = errors.index(max(errors))+1 if max(errors) else None
    return diff


def audit(run, dest, ray_rows, *, root=None, pin=None, control=None, sequence=None):
    steps = rows(run/"steps.csv")
    assert len(steps) in (23, 90)
    times = {}
    if sequence is None:
        pinned_provenance(root, pin, range(24))
        cfg, r, bath, _ = ray_grid(root/"ck/ck_000000000.h5")
        _, _, initial = read(root/"ck/ck_000000000.h5")
        f0 = initial["F_1"][-1]
        speed = initial["u"][-1]
        assert speed < 0 < f0
        for k in range(1, 24):
            config, t, _ = read(root/f"ck/ck_{k:09d}.h5", precise=True)
            assert cfg == config
            times[t] = k
        schedule = rows(control/"sequence.csv")
    else:
        first = fields(run/"step-1.h5")
        r, bath, speed = first["r"], first["1/bath"], first["u"][-1]
        bins = "1" if len(steps) == 23 else "2"
        original = [s for s in rows(sequence) if s["method"] == "constant"]
        schedule = [s for s in original if s["bins"] == bins]
        for s in original:
            if s["bins"] == "1":
                times[float(s["time_s"]), float(s["time_lo_s"])] = int(s["step"])
    area = 4*math.pi*r[-1]**2
    v = [shell_volume(a,b) for a,b in zip(r[:-1],r[1:],strict=True)]
    grids = {m: geometry(r, m, 100) for m in (1, 16)}
    dest.mkdir()
    previous = (0., 0.)
    source = Emission(100)
    old, angular = [0.]*100, [0.]*100
    budgets, points, gas, surface = [], [], [], []
    lines, imbalance, adjusted = [], [], []
    for step, (row, base) in enumerate(zip(steps, schedule, strict=True), 1):
        assert step == int(row["step"]) == int(base["step"])
        t = float(row["time"]), float(row["time_lo"])
        assert float(row["dt"]) == float(base["dt_s"])
        assert previous < t == (float(base["time_s"]), float(base["time_lo_s"]))
        assert clock_after(previous, float(row["dt"])) == t
        assert float(row["balance"]) <= 1e-6
        data = fields(run/f"step-{step}.h5")
        assert data["r"] == r and data["u"][-1] == speed
        # Outer velocity and imposed inflow energy are fixed. At the
        # endpoint, subtract the initial comoving flux before multiplying
        # by area to expose cancellation against the bath.
        if control is not None:
            delta_f = data["flux"][-1]-f0
            work = speed*data["2/pressure"][-1]
            surface.append(dict(step=step, time=t[0], original=f0, ulp=math.ulp(f0),
                                delta_f=delta_f, work=work, paired=delta_f+work,
                                ray=data["2/power_c"][-1]*C_LIGHT/area,
                                lab=data["2/lab"][-1]*C_LIGHT/area))
        for i in (1, 2):
            old, angular, record = stage(data, i, row, old, angular, v, float(bath), source, ray_rows)
            budgets.append(record)
        previous = t
        lines.append(float(row["escaped_erg"]))
        imbalance.append(float(row["imbalance"]))
        # The standard ledger always reconstructs the lab power. Use
        # the boundary integral of the tested equation in a second sum.
        shift = math.fsum(q["ray"]-q["lab"] for q in budgets[-2:]) if ray_rows else 0.
        adjusted.append(imbalance[-1]+shift)
        if t not in times:
            continue
        goal = times[t]
        assert goal == len(points)+1
        if control is not None:
            config, reference_clock, reference = read(control/f"trial-{step}.h5", precise=True)
            assert config == cfg and reference_clock == t
            gas.append(dict(goal=goal, step=step, **gas_difference(data, reference)))
        sums = {key: math.fsum(item[key] for item in budgets)
                for key in ("raw", "net", "lab", "ray", "scatter", "residual",
                            "scatter_l1", "ray_l1", "gas_l1", "row_l1")}
        raw = sums["raw"]
        stored = math.sumprod(v, old)
        field = math.sumprod(v, angular)
        storage_diff = math.fsum(a*abs(b-c) for a,b,c in zip(v,old,angular,strict=True))
        lo, hi = source.escape(grids[1])
        lo16, hi16 = source.escape(grids[16])
        assert lo <= hi and lo16 <= hi16 and raw > 0
        outside = max(0., lo-sums["ray"], sums["ray"]-hi)
        transport = sums["ray" if ray_rows else "lab"]
        points.append(dict(goal=goal, step=step, time=t[0], lo=t[1], crossings=t[0]*C_LIGHT/r[-1],
                           **sums, stored=stored, angular=field, storage_l1=storage_diff,
                           ray_gap=field+sums["ray"]-sums["net"],
                           scalar_gap=stored+transport-sums["net"]+sums["scatter"]-sums["residual"],
                           lab_fraction=sums["lab"]/raw, ray_fraction=sums["ray"]/raw,
                           native_lo=lo/raw, native_hi=hi/raw, outside=outside/raw,
                           refined_lo=lo16/raw, refined_hi=hi16/raw,
                           h2=math.fsum(lines), total_signed=math.fsum(imbalance),
                           total_l1=math.fsum(map(abs,imbalance)),
                           transport_signed=math.fsum(adjusted),
                           transport_l1=math.fsum(map(abs,adjusted))))
    assert len(points) == 23
    save(dest/"stages.csv", budgets)
    save(dest/"clocks.csv", points)
    if control is not None:
        save(dest/"gas.csv", gas)
        save(dest/"surface.csv", surface)


def compare(trial, baseline, dest):
    """Pointwise sensitivity at common two-part clocks."""
    matches = {(row["time"], row["time_lo"]): row["step"] for row in rows(trial/"steps.csv")}
    diffs = []
    for item in rows(baseline/"steps.csv"):
        t = (item["time"], item["time_lo"])
        n = matches[t]
        ref = fields(baseline/("step-"+item["step"]+".h5"))
        data = fields(trial/f"step-{n}.h5")
        ref["x_chem_2"] = ref["xH2"]
        diffs.append(dict(reference_step=item["step"], step=n, time=t[0], lo=t[1],
                          **gas_difference(data, ref)))
    assert len(diffs) == 23
    save(dest, diffs)


if __name__ == "__main__":
    use_ray = sys.argv[1] == "--ray-rows"
    args = sys.argv[2 if use_ray else 1:]
    if args[0] == "--compare":
        compare(*map(Path, args[1:]))
    elif args[0] == "--profiles":
        source, trial, output = map(Path, args[1:])
        audit(trial, output, use_ray, sequence=source)
    else:
        archive, manifest, baseline, trial, output = map(Path, args)
        audit(trial, output, use_ray, root=archive, pin=manifest, control=baseline)
