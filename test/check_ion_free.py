"""Verify a native restart with only the final clock imposed."""
from pathlib import Path
import sys

from check_growth_window import series_summary,trajectory
from check_ion_line import profiles
from check_ion_window import ion_samples
from check_radiation_trace import rows,save
from cloud_prefix import pinned_provenance
from compare_cloud_states import checkpoint_config,read
from compare_projection_window import reference_window
from refinement_cost import stamp


def check(root,prefix,native,start,stop,trial,out):
    pinned_provenance(root,prefix/"prefix.sha256",range(start,stop+1))
    anchor=native/f"trial-{start}.h5"
    prev=rows(native/"sequence.csv")[-1]
    control=rows(prefix/"solver.csv")[start-1]
    assert int(control["step"])==start==int(prev["step"])
    assert stamp(prev,"time")==stamp(control,"time")
    original=reference_window(prefix,start,stop)
    log,end=trajectory(root,trial,start,prev,original,anchor=anchor)
    for r,path,epoch in ion_samples(trial,log):
        assert r["goal"]=="1"
        assert (epoch==stamp(original[-1],"time"))==(path==end)
    work=[]
    for name,initial,data in (("reference",control,original),("free",prev,log)):
        total=series_summary(name,float(initial["dt_s"]),data)
        del total["wall_s"]
        work.append(total)
    assert work[0]["duration_s"]==work[1]["duration_s"]
    changes=[]
    centres=[]
    for step,file in ((start,anchor),(stop,end)):
        base,t,x=read(root/"ck"/f"ck_{step:09d}.h5",precise=True)
        cfg,u,y=read(file,precise=True)
        expected=checkpoint_config(base)
        expected["solver"]["h2_iteration"]="picard"
        assert checkpoint_config(cfg)==expected and u==t
        changes.extend(profiles(str(step),t,x,y))
        for name,z in (("reference",x),("free",y)):
            centres.append(dict(reference=step,path=name,time_s=t[0],time_lo_s=t[1],
                **{key:z[key][0] for key in ("T","rho","x_chem_2","x_chem_3","x_chem_4")}))
    out.mkdir()
    save(out/"profiles.csv",changes)
    save(out/"work.csv",work)
    save(out/"centres.csv",centres)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=8:
        raise RuntimeError("Expected RUN PREFIX NATIVE START STOP TRIAL OUT with assertions")
    check(*map(Path,sys.argv[1:4]),*map(int,sys.argv[4:6]),*map(Path,sys.argv[6:]))
