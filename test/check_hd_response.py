"""Measure HD-rate sensitivity against time refinement at the same two-word clock."""
from pathlib import Path
import subprocess
import sys
import tomllib

from check_growth_window import trajectory
from check_hd_crossing import describe
from cloud_prefix import clock_after, file_digest, pinned_provenance
from compare_cloud_states import compare
from compare_projection_window import records, save, summary
from refinement_cost import stamp


def verify(root,trial,out):
    pin = root/"pin/prefix.sha256"
    pinned_provenance(root,pin,[436,437])
    before,stop = [r for r in records(root/"pin/solver.csv") if int(r["step"]) in (436,437)]
    dt = float(stop["dt_s"])
    endpoints,measurements,profiles = {},[],[]
    for case in ("control","association","shared"):
        folder = trial/case
        assert tomllib.loads((folder/"branch.toml").read_text())==dict(
            model=case,driver=file_digest(Path(__file__).with_name("hd_response.jl")),
            prefix=file_digest(pin))
        for parts in (1,2,4):
            targets = [clock_after(stamp(before,"time"),dt*(j/parts)) for j in range(1,parts+1)]
            rows,final = trajectory(root,folder/str(parts),436,before,[stop],targets=targets)
            assert len(rows)==parts and all(float(r["dt_s"])==dt/parts for r in rows)
            label = f"{case}-{parts}"
            cost = summary(label,rows)
            assert cost["duration_s"]==dt and cost["rejected_newton"]==cost["rejected_error"]==0
            if label=="control-1":
                subprocess.run(["h5diff","-q",root/"ck/ck_000000437.h5",final],check=True)
                assert cost["gmres"]==int(stop["gmres"])
                assert cost["transfers"]==int(stop["h2_transfers"])+int(stop["h2_reuses"])
            endpoints[label] = final
            metrics = describe(label,final)
            assert metrics["centre_K"]>2000
            measurements.append(dict(**metrics,**cost,newton=sum(int(r["accepted_newton"]) for r in rows)))
            refs = []
            if parts>1:
                refs.append(f"{case}-{parts//2}")
            if case!="control":
                refs.append(f"control-{parts}")
            if case=="shared":
                refs.append(f"association-{parts}")
            for ref in refs:
                for diff in compare(endpoints[ref],final):
                    profiles.append(dict(reference=ref,case=label,**diff))
    out.mkdir()
    save(out/"profiles.csv",profiles)
    save(out/"response.csv",measurements)


if __name__=="__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    verify(*map(Path,sys.argv[1:]))
