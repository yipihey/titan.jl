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


def measure_trials(root,trial,target,cases,driver,*,solver=None,subdivisions=(1,2,4)):
    """Compare each branch with coarser time grids and earlier cases.

    The first case must reproduce the managed checkpoint exactly.
    """
    pin = root/"pin/prefix.sha256"
    start = target-1
    pinned_provenance(root,pin,[start,target])
    before,stop = [r for r in records(root/"pin/solver.csv") if int(r["step"]) in (start,target)]
    dt = float(stop["dt_s"])
    endpoints,measurements,profiles = {},[],[]
    for index,case in enumerate(cases):
        folder = trial/case
        expected = dict(model=case,driver=file_digest(Path(__file__).with_name(driver)),prefix=file_digest(pin))
        if solver is not None:
            expected["solver"] = solver
        assert tomllib.loads((folder/"branch.toml").read_text())==expected
        for parts in subdivisions:
            # Julia constructs each target from the initial time. The
            # rounded 3/4 offset can move the last two durations by one ulp.
            offsets = [dt*(j/parts) for j in range(parts+1)]
            targets = [clock_after(stamp(before,"time"),x) for x in offsets[1:]]
            rows,final = trajectory(root,folder/str(parts),start,before,[stop],targets=targets)
            assert [float(r["dt_s"]) for r in rows]==[y-x for x,y in zip(offsets,offsets[1:])]
            assert [stamp(r,"time") for r in rows]==targets
            label = f"{case}-{parts}"
            cost = summary(label,rows)
            assert cost["duration_s"]==dt and cost["rejected_newton"]==cost["rejected_error"]==0
            if index==0 and parts==1:
                subprocess.run(["h5diff","-q",root/"ck"/f"ck_{target:09d}.h5",final],check=True)
                assert cost["gmres"]==int(stop["gmres"])
                assert cost["transfers"]==int(stop["h2_transfers"])+int(stop["h2_reuses"])
            endpoints[label] = final
            metrics = describe(label,final)
            measurements.append(dict(**metrics,**cost,newton=sum(int(r["accepted_newton"]) for r in rows)))
            refs = []
            if parts>1:
                refs.append(f"{case}-{parts//2}")
            refs.extend(f"{earlier}-{parts}" for earlier in cases[:index])
            for ref in refs:
                for diff in compare(endpoints[ref],final):
                    profiles.append(dict(reference=ref,case=label,**diff))
    return measurements,profiles


def verify(root,trial,out):
    measurements,profiles = measure_trials(root,trial,437,("control","association","shared"),"hd_response.jl")
    assert all(r["centre_K"]>2000 for r in measurements)
    out.mkdir()
    save(out/"profiles.csv",profiles)
    save(out/"response.csv",measurements)


if __name__=="__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    verify(*map(Path,sys.argv[1:]))
