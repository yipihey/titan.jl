"""Compare two 101-shell starts at bracketed central hydrogen densities.

Use PYTHONPATH=test:scripts on managed runs. Only checkpoint hashes and
integrals for the first 36 shells are retained, with no permanent copies.
"""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory
import tomllib

from check_inner_collapse import at_density, capture, evaluate, milestones, select
from check_inner_start import ORIGINAL, GRADED
from cloud_chemistry import M_H
from cloud_common_time import history, time
from cloud_lineage import provenance
from cloud_prefix import history as committed_rows, pinned_provenance
from cloud_spectrum import check, checkpoint, density_crossing
from compare_cloud_forces import snapshot
from compare_cloud_states import check_enabled, shell_volume, verify_same_start
from compare_line_profiles import combine
from compare_projection_window import save


def samples(run,levels,config):
    end=tomllib.loads((run/"latest.toml").read_text())["step"]
    _,records=committed_rows(run/"diagnostics.csv",((k,None) for k in range(end+1)))
    last=density_crossing(records,config,levels[-1])
    with TemporaryDirectory() as tmp:
        root=Path(tmp)/"samples"
        capture(run,root,last)
        states,_=history(root/"pin")
        steps=[density_crossing(states,config,n) for n in levels]
        keep={0,*steps,*(k-1 for k in steps)}
        select(run,root,states,keep)
        pinned_provenance(root,root/"pin/prefix.sha256",keep)
        milestones(root,run,states,levels,config)
        radii=snapshot(root,0).state["r"]
        check(len(radii)==102 and radii[0]==0,"Expected a 101-shell sphere")
        rows=[]
        for n,k in zip(levels,steps,strict=True):
            start,finish=(time(states[j]) for j in (k-1,k))
            pair=[evaluate(root,states,j,range(102),deuterium=True) for j in (k-1,k)]
            target=10**n*M_H*shell_volume(0.,radii[1])/config["microphysics"]["x_primordial"]
            t,w,values=at_density(*pair,start,finish,target)
            for point,when,group in (("before",start,combine([pair[0][0]])),
                                     ("linear",t,values[0]),
                                     ("after",finish,combine([pair[1][0]]))):
                fields=("mass_g","T_mass_K","xH2","u_cm_s","gas_loss_erg_s",
                        "line_erg_s","neutral_molecules_s","net_molecules_s")
                rows.append(dict(logn=n,step=k,point=point,weight=w,time_s=float(when),
                                 r_cm=radii[36],xHD=group["hd"]/group["deuterium"],
                                 **{key:group[key] for key in fields}))
        return rows,(root/"pin/prefix.sha256").read_bytes()


def report(base,trial,out,through):
    check(through>=6,"Begin at the first 10^6 milestone")
    runs=base.resolve(),trial.resolve()
    info=list(map(provenance,runs))
    check([r["git"] for r in info]==[ORIGINAL[0],GRADED[0]],"Unexpected solver revisions")
    check(all(r["threads"]=="1" and r["args"][:2]==["run","z19"] for r in info),
          "Expected single-threaded z19 starts")
    for name in ("Manifest.toml","boundary.toml"):
        check((base/name).read_bytes()==(trial/name).read_bytes(),"Changed "+name)
    configs=[tomllib.loads((r/"config.toml").read_text()) for r in runs]
    check_enabled(*configs,"solver","compensated_atomic_lines")
    verify_same_start(checkpoint(base,0),checkpoint(trial,0),compensated_atomic_lines=True)
    rows=[]
    pins={}
    for run,cfg,meta in zip(runs,configs,info,strict=True):
        label=meta["git"][:8]
        data,pins[label]=samples(run,range(6,through+1),cfg)
        rows.extend(dict(solver=label,**row) for row in data)
    out.mkdir()
    save(out/"brackets.csv",rows)
    for name,raw in pins.items():
        (out/(name+".sha256")).write_bytes(raw)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("base","trial","out"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--through",type=int,required=True,help="Last log10 n_H in cm^-3")
    report(**vars(parser.parse_args()))
