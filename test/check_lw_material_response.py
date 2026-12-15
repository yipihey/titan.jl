"""Validate the offline LW perturbations against an unobserved step."""
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import tomllib

from check_lw_endpoint import corrections, rows, write_rows
from lw_budget import band
from stream_series import checksum


def same_step(control, observed):
    checks = corrections(control)
    assert checks and checks == corrections(observed)
    for name in ("incoming", "material", "block", "shells"):
        assert rows(control/f"{name}.csv") == rows(observed/f"{name}.csv")
    step, = rows(control/"steps.csv")
    measured, = rows(observed/"steps.csv")
    # Every probe performs one IR evaluation. Include the baseline and
    # restoration evaluations on either side of the sweep at each solve.
    extra = len(rows(observed/"response.csv")) + 2*len(checks)
    assert measured == dict(step,calls=str(int(step["calls"])+extra))
    k = step["step"]
    # Compare every embedded state and controller dataset. Bytewise
    # comparison of the native HDF5 containers can include timestamps.
    with TemporaryDirectory() as tmp:
        files = []
        for trial in (control,observed):
            bundle = trial/f"checkpoint-{k}"
            checksum(bundle)
            files.append(Path(tmp)/f"{len(files)}.h5")
            subprocess.run(["h5dump","-b","NATIVE","-d","/native","-o",files[-1],
                            bundle/"stream.h5"],check=True,stdout=subprocess.DEVNULL)
        subprocess.run(["h5diff","-q",*files],check=True)
    file = f"step-{k}.h5"
    subprocess.run(["h5diff","-q",control/file,observed/file],check=True)
    file = f"checkpoint-{k}/stream.h5"
    for key in ("step","contract","angular_sha256","h","χ","q","bath"):
        subprocess.run(["h5diff","-q",control/file,observed/file,"/"+key],check=True)


def verify(config, control, observed):
    same_step(control,observed)
    cfg = tomllib.loads(config.read_text())
    group, factor = band(cfg["radiation"]["edges_ev"])
    tol = cfg["solver"]["newton_tol"]
    assert group == 3 and tol > 0
    probes = iter(rows(observed/"response.csv"))
    exposures = (0.,tol/1000,tol,tol*1000,1.)
    levels = [[] for _ in exposures]
    for material, check in zip(rows(control/"material.csv"),rows(control/"incoming.csv"),strict=True):
        for target, samples in zip(exposures,levels,strict=True):
            r = next(probes)
            assert all(r[key]==material[key]==check[key] for key in ("step","solve","theta"))
            assert r["dt"] == material["dt"] and float(r["tol"]) == tol
            a = {key:float(value) for key,value in r.items()}
            assert all(0 <= value < math.inf for value in a.values())
            assert 0 < a["min_shield"] <= a["max_shield"] <= 1
            assert 1 <= int(r["zone"]) <= 100 and a["centre"] <= a["peak"]
            assert target == a["exposure"]
            assert math.isclose(a["dt"]*factor*a["delta_E"],target,rel_tol=16*sys.float_info.epsilon)
            assert a["joint"] == max(a["rest"],a["radiation"])
            assert a["rest"] >= max(a["thermal"],a["momentum"],a["hydrogen"])
            if target == 0:
                assert a["joint"] == float(check["norm"]) <= tol
                assert a["peak"] == a["gas"] == 0
            else:
                # Compare at the least shielded shell in this cold cloud.
                # Even the weakest test increment is comparable to the
                # background. Allow roundoff from adding the increment,
                # stage averaging, rate calculation and subtraction.
                assert int(r["zone"]) == 100
                assert math.isclose(a["peak"],target*a["max_shield"],
                                    rel_tol=64*sys.float_info.epsilon)
            samples.append(a)
    assert next(probes,None) is None
    assert all(r["joint"] > tol for level in levels[1:] for r in level)
    assert all(r["rest"] <= tol for level in levels[:3] for r in level)
    assert all(r["hydrogen"] > tol for level in levels[3:] for r in level)
    for target,samples in zip(exposures,levels,strict=True):
        def peak(key):
            return max(r[key] for r in samples)
        def failed(key):
            return sum(r[key] > tol for r in samples)
        yield dict(exposure=target,checks=len(samples),peak_direct=peak("peak"),
                   centre_direct=peak("centre"),thermal_change=peak("gas"),
                   max_hydrogen=peak("hydrogen"),max_thermal=peak("thermal"),
                   max_momentum=peak("momentum"),max_rest=peak("rest"),max_joint=peak("joint"),
                   hydrogen_above=failed("hydrogen"),rest_above=failed("rest"),
                   joint_above=failed("joint"))


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 5:
        raise SystemExit("Enable assertions and supply CONFIG CONTROL OBSERVED SUMMARY.csv")
    write_rows(Path(sys.argv[4]),list(verify(*map(Path,sys.argv[1:4]))))
