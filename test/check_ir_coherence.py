"""Local scalar vs characteristic IR energy in fully streaming profiles.

Use the effective BDF history at the end of the first angular interval.
Each energy difference includes inherited error from earlier intervals.
"""
import math
from pathlib import Path
import sys
from check_ir_coupled import B, C_LIGHT, fields, rows, save, shell_volume


def trace(folder):
    result = []
    for step,record in enumerate(rows(folder/"steps.csv"),1):
        assert int(record["step"])==step
        data = fields(folder/f"step-{step}.h5")
        if step==1:
            r = data["r"]
            v = [shell_volume(a,b) for a,b in zip(r[:-1],r[1:],strict=True)]
            # Run 66 starts at the isotropic bath.
            scalar = angular = [0.]*len(v)
        assert r==data["r"]
        for i in (1,2):
            f = {k[2:]:x for k,x in data.items() if k.startswith(f"{i}/")}
            assert f["stored"]==angular and f["depth"]<=0.1
            h,bath = f["h"],f["bath"]
            prior,stored = scalar,angular
            scalar,angular = f["scalar"],f["energy"]
            if i==1:
                scalar = [x+B*(x-y) for x,y in zip(scalar,prior,strict=True)]
            delta,scatter,residual,gap,relative = [],[],[],[],[]
            for j,V in enumerate(v):
                total = bath+angular[j]
                assert total>0
                relative.append((scalar[j]-angular[j])/total)
                delta.append(V*(scalar[j]-angular[j]))
                scatter.append(V*h*f["scatter"][j]*(f["first"][j]-f["average"][j]))
                residual.append(h/C_LIGHT*f["residual"][j])
                gap.append(math.fsum([delta[j],-V*(prior[j]-stored[j]),scatter[j],-residual[j]]))
            k = max(range(len(v)),key=lambda j:abs(relative[j]))
            def norm(values):
                return math.fsum(map(abs,values))
            result.append(dict(step=step,stage=i,zone=k+1,r_outer_cm=r[k+1],depth=f["depth"],
                     signed_fraction=relative[k],centre_fraction=relative[0],
                     total_scalar=bath+scalar[k],total_angular=bath+angular[k],
                     delta_erg=delta[k],inherited_erg=v[k]*(prior[k]-stored[k]),
                     scatter_erg=scatter[k],row_erg=residual[k],gap_erg=gap[k],
                     delta_l1=norm(delta),scatter_l1=norm(scatter),row_l1=norm(residual),
                     gap_l1=norm(gap)))
    return result


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=3:
        raise SystemExit("Expected UNPACKED_SERIES NEW_CSV")
    save(Path(sys.argv[2]),trace(Path(sys.argv[1])))
