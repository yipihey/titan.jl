"""Match error-control and transport traces of one archived TR-BDF2 step.

Usage: check_cloud_ir_retries.py RUN PREFIX ERROR_TRACE FACE_TRACE STEP
"""
import csv
import math
from pathlib import Path
import subprocess
import sys

from check_radiation_trace import rows
from cloud_ir_chords import stages
from cloud_ir_link import check_stage
from cloud_prefix import pinned_provenance
from cloud_ray_balance import history
from compare_cloud_states import read


def audit(root, prefix, tracer, folder, step):
    pin = prefix/"prefix.sha256"
    pinned_provenance(root,pin,[step-1,step])
    saved = root/"ck"/f"ck_{step:09d}.h5"
    for trial in (folder,tracer/str(step)):
        subprocess.run(["h5diff","-q",trial/"bins-1.h5",saved],check=True)
    first, = rows(folder/"ends.csv")
    assert int(first["step"])==step and int(first["bins"])==int(first["bin"])==1
    closed = [x for x in rows(tracer/"angular.csv")
              if int(x["step"])==step and x["reason"]!="material"]
    assert len(closed)==int(first["last"])>0
    state = read(saved)[2]
    h = history(saved,len(state["T"]))
    for index,(reference,(i,data,old)) in enumerate(zip(closed,stages(folder),strict=True),1):
        assert i==index and data[0]["step"]==step
        last = i==len(closed)
        r = check_stage(data,old,None,expected=h if last else None)
        assert float(reference["dt"])==r["dt"] and float(reference["theta"])==r["theta"]
        assert (reference["reason"]=="ok")==r["ok"]
        assert (reference["reason"]=="mean")==r["bad"]
        if reference["reason"]=="direction":
            assert int(reference["shell"])==r["at_shell"]
            assert int(reference["annulus"])==r["annulus"]
            assert int(reference["direction"])==1+(r["direction"]=="out")
            assert math.isclose(float(reference["minimum_I"]),r["min_I"],rel_tol=1.e-12,
                                abs_tol=data[0]["bath"]*1.e-12)
        if last:
            assert r["history_error"]<1e-12 and r["ok"] and r["theta"]==1.
            assert state["E_1"]==[x["end_E"] for x in data]
            assert state["F_1"][1:]==[x["F"] for x in data]
        yield r
    pinned_provenance(root,pin,[step-1,step])


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    records = list(audit(*map(Path,sys.argv[1:5]),int(sys.argv[5])))
    writer = csv.DictWriter(sys.stdout,fieldnames=records[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
