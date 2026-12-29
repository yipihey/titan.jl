"""Run from repository root with PYTHONPATH=scripts."""
from pathlib import Path
import sys
from statistics import median

sys.path.insert(0,"docs/verification/graded-transfer/options/cloud209/branch/front/streaming/pulse")
from compare import accepted_errors, compare, ledger, read, write


def analyze(root,out,dest,*,first=5300,last=5330,target=136594561701500.,
            labels=("reference","opaque","loose","rtol02")):
    compare(root,out,dest,variants=labels[1:],first=first,last=last,
            target=(target,0.),front=122,tolerance_factors={"loose":4,"rtol02":64})
    paths,errors = accepted_errors(dest/"curves.csv",
        ("T122","H2_122","L125","L162","L166","T_c"),labels,"reference")
    write(dest/"accepted.csv",errors)
    costs,profiles = [],[]
    archive = [r for r in ledger(root/"solver.csv") if first<int(r["step"])<last]
    for label in labels:
        directory = out/label
        rows = ledger(directory/"steps.csv")
        steps = rows[:-1]
        old = archive if label=="reference" else []
        wall = [float(r["wall_s"]) for r in old]+[float(r["wall"]) for r in steps]
        if len(wall)+1!=len(paths[label]):
            raise ValueError("Missing timing")
        iters = []
        if not old:
            iters = [int(r["niters"]) for r in ledger(directory/"ali.csv")]
            if len(iters)!=sum(int(r["transfers"]) for r in rows):
                raise ValueError("Missing ALI solve")
        costs.append(dict(label=label,wall_s=sum(wall),median_s=median(wall),
                          one=iters.count(1) if iters else "",
                          three=iters.count(3) if iters else "",
                          above_three=sum(i>3 for i in iters) if iters else ""))
        state = read(directory/f"step-{steps[-1]['step']}.h5",precise=True)[2]
        if old:
            ref = state
            continue
        for key in ("T","rho","u","x_chem_2","E_1","E_2","F_1","F_2"):
            a,b = ref[key],state[key]
            delta = [v-u for u,v in zip(a,b,strict=True)]
            k = max(range(len(a)),key=lambda j:abs(delta[j]))
            profiles.append(dict(label=label,field=key,index=k+1,delta=delta[k],
                                 relative_sup=abs(delta[k])/max(map(abs,a))))
    write(dest/"cost.csv",costs)
    write(dest/"profiles.csv",profiles)


if __name__=="__main__":
    analyze(*map(Path,sys.argv[1:]))
