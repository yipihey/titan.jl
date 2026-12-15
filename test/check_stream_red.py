"""Does time-dependent IR remove the ABN02 red cloud mismatch at similar density?"""
import hashlib
import math
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import tomllib
from types import SimpleNamespace

from check_ir_coupled import read, rows
from check_radiation_trace import save
from compare_cloud_states import checkpoint_config
from abn02_compare import ROOT, YEAR, compare_snapshot, summarize
from force_window import G

BASE = ROOT/"docs/verification/z19-ion-secant/characteristics/coupled/restart"
CROSSING = ROOT/"docs/verification/z19-gravity-time/crossing"


def snapshot(path, contract):
    file = path/"stream.h5"
    checksum = (path/"sha256").read_text().strip()
    assert hashlib.sha256(file.read_bytes()).hexdigest() == checksum
    text = subprocess.check_output(["h5dump","-y","-d","/contract","-d","/step",file],text=True)
    metadata, number = re.findall(r"DATA \{\n(.*?)\n\s*\}",text,re.S)
    assert checkpoint_config(metadata) == contract
    assert path.name == f"checkpoint-{int(number)}"
    with tempfile.TemporaryDirectory() as tmp:
        native = Path(tmp)/"material.h5"
        subprocess.run(["h5dump","-b","NATIVE","-d","/native","-o",native,file],
                       stdout=subprocess.DEVNULL,check=True)
        cfg, (time,low), state = read(native,precise=True)
    assert hashlib.sha256(file.read_bytes()).hexdigest() == checksum
    return SimpleNamespace(config=checkpoint_config(cfg),time=time,time_lo=low,state=state)


def compare(root,out):
    contract = tomllib.loads((BASE/"contract.toml").read_text())
    reference = rows(CROSSING/"peak.csv")
    target, = set(float(row["target_g_cm3"]) for row in reference)
    tff = math.sqrt(3*math.pi/(32*G*target))
    series,points,summary = [],[],[]
    for row in reference:
        step = int(row["step"])
        snap = snapshot(root/f"checkpoint-{step}",contract)
        data = snap.state
        result = list(compare_snapshot(snap,step,"red",red=False))
        summary.extend(summarize(result))
        points.extend(result)
        peak = max(data["rho"])
        series.append(dict(step=step,years=snap.time/YEAR,target=target,
                           centre=data["rho"][0],peak=peak,shell=data["rho"].index(peak)+1,
                           T=data["T"][0],xH2=data["x_chem_2"][0],time=snap.time,low=snap.time_lo))
    a,b = series
    assert a["step"]+1 == b["step"] and a["peak"] < target <= b["centre"]
    dt = math.fsum([b["time"],b["low"],-a["time"],-a["low"]])
    assert dt>0
    out.mkdir()
    save(out/"bracket.csv",[dict(**r,dt=dt,dt_over_tff=dt/tff) for r in series])
    save(out/"vertices.csv",points)
    save(out/"summary.csv",summary)
    print(dt/tff,series)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    compare(*map(Path,sys.argv[1:]))
