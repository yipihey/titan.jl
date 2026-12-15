"""Inflow in the managed Run 63 trajectory and the matched distributed trial."""
import hashlib
import math
from pathlib import Path
import sys

from check_cloud_ir_window import dataset_digest
from check_radiation_trace import save
from cloud_prefix import clock, clock_after, pinned_provenance
from compare_cloud_states import read
from refinement_mass import fixed_inflow, mass_change


def measure(root,archive,trial):
    pin=archive/"prefix.sha256"
    rho,u=fixed_inflow(root)
    pinned_provenance(root,pin,range(580,760))
    chain=hashlib.sha256()
    ck=lambda k:root/"ck"/f"ck_{k:09d}.h5"
    config,initial,state=read(ck(580),precise=True)
    r=state["r"]
    assert state["u"][-1]==u and r[0]==0
    supply=-4*math.pi*r[-1]*r[-1]*u*rho
    _,goal,_,lo=clock(ck(741),precise=True)
    for name,last in (("original",759),("distributed",613)):
        prev,before=initial,state
        for i in range(581,last+1):
            file=ck(i) if name=="original" else trial/f"trial-{i}.h5"
            if name=="distributed":
                chain.update(dataset_digest(file))
            cfg,time,end=read(file,precise=True)
            k,hi,dt,tail=clock(file,precise=True)
            assert (k,hi,tail)==(i,*time) and clock_after(prev,dt)==time
            assert cfg==config and r==end["r"] and end["u"][-1]==u
            m=mass_change(r,before["rho"],end["rho"])
            expected=supply*dt
            gap=m["delta_g"]-expected
            yield dict(run=name,step=i,dt_s=dt,inflow_g=expected,**m,
                       gap_g=gap,relative=gap/expected,over_spacing=gap/m["spacing_g"])
            if (name,i) in (("original",741),("distributed",613)):
                assert time==(goal,lo)
            prev,before=time,end
    assert chain.hexdigest()=="b4c96f24583f6069267de0ba19ed8f2666d774ca1ee9f7f6136eb31c7b68dfec"
    pinned_provenance(root,pin,range(580,760))


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise RuntimeError("Expected RUN PREFIX_DIR DISTRIBUTED_TRIAL NEW_CSV with assertions")
    save(Path(sys.argv[4]),list(measure(*map(Path,sys.argv[1:4]))))
