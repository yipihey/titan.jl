"""Compare the 151 gas exits to equal-clock subdivisions of the reference."""
from pathlib import Path
import subprocess
import sys

from check_lw_convergence import comparison
from check_stream_lw_stage import native, rows, save


def same_solution(a, b, k):
    # Controller history and experiment contracts may differ. Compare the
    # physics datasets and ray inputs separately from the HDF5 wrappers.
    assert native(a,k) == native(b,k)
    subprocess.run(["h5diff","-q",a/f"step-{k}.h5",b/f"step-{k}.h5"],check=True)
    for key in ("h","χ","q","bath","angular_sha256"):
        subprocess.run(["h5diff","-q",a/f"checkpoint-{k}/stream.h5",
                        b/f"checkpoint-{k}/stream.h5","/"+key],check=True)


def verify(energy, study, out):
    k = 151
    control = energy/"gas/151/control"
    held = energy/"gas/151/held"
    fixed = study/"fixed/151/fixed"
    combo = energy/"combo/151/combined"
    half, quarter = study/"half/151", study/"quarter/151"
    same_solution(fixed,combo,k)
    same_solution(held,half,k)
    # Identical accepted trajectories with different solver accounting.
    for left,right in ((fixed,combo),(held,half)):
        a,b = (rows(d/"steps.csv")[0] for d in (left,right))
        assert all(a[key] == b[key] for key in a if key not in ("gmres","calls"))
    stages = rows(study/"audit/matched.csv")
    baseline,clock,full = native(control,k)
    dt = float(rows(control/"steps.csv")[0]["dt"])
    states = {"control":full}
    for label,n,directory in (("fixed",1,fixed),("half",2,half),("quarter",4,quarter)):
        steps = rows(directory/"steps.csv")
        assert len(steps) == n and all(float(r["dt"]) == dt/n for r in steps)
        config,t,state = native(directory,k+n-1)
        assert (config,t,state["r"]) == (baseline,clock,full["r"])
        states[label] = state
    result = []
    for coarse,fine in (("control","half"),("fixed","half"),("control","quarter"),
                        ("fixed","quarter"),("half","quarter")):
        match, = (r for r in stages if r["reference"] == fine and r["mode"] == coarse
                  and int(r["step"]) == k)
        for d in comparison([states[coarse],states[fine]]):
            d.update(coarse=coarse,fine=fine)
            del d["ratio_to_previous"]
            key = {"T":"T_K","x_chem_2":"hydrogen","E_3":"LW_delta"}.get(d["field"])
            if key:
                assert d["max_abs"] == float(match[key])
            result.append(d)
    save(out,result)


if __name__ == "__main__":
    verify(*map(Path,sys.argv[1:]))
