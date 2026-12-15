"""Check the endpoint quadrature against the full-precision saved gas.
Usage: check_line_grid.py RUN PREFIX GRID.csv > costs.csv
"""
import csv
import math
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_chemistry import M_H
from cloud_enthalpy import K_BOLTZ
from cloud_line_work import records, work
from cloud_prefix import pinned_provenance
from compare_cloud_states import read


def check(root,prefix,grid):
    data=list(records(grid))
    steps=[int(r["step"]) for r in data]
    pinned_provenance(root,prefix/"prefix.sha256",steps)
    for row,stats in zip(data,work(prefix,steps[0],steps[-1]),strict=True):
        k=stats["step"]
        assert k==int(row["step"])
        _,_,s=read(root/"ck"/f"ck_{k:09d}.h5")
        temperatures=sorted(s["T"])
        assert row["zone"]!=row["second_zone"]
        for label,col,t in (("zone","T_min",temperatures[0]),
                            ("second_zone","T_second",temperatures[1])):
            assert 1<=int(row[label])<=len(temperatures)
            assert s["T"][int(row[label])-1]==t==float(row[col])
        speed=max(map(abs,s["u"][1:]))  # closed centre
        assert speed==float(row["u_max"]) and temperatures[-1]==float(row["T_max"])
        narrow=math.sqrt((K_BOLTZ/M_H)*temperatures[0])
        extent=speed+6*math.sqrt((K_BOLTZ/M_H)*temperatures[-1])
        # Two samples per narrowest width, symmetric half grid only at rest.
        n=math.ceil(extent/(narrow/2))
        assert int(row["bins"])==1+(2 if speed else 1)*n
        assert narrow==float(row["width_min"]) and extent/n==float(row["dv"])
        # The last bin is computed by dividing by n and multiplying back.
        assert abs(float(row["span"])-extent)<=2*math.ulp(extent)
        calls=int(stats["transfers"])
        yield dict(step=k,bins=row["bins"],newton=stats["newton"],gas_solves=stats["gas_solves"],
                   gmres=stats["gmres"],transfers=calls,wall_s=stats["wall_s"],
                   wall_per_transfer_s=float(stats["wall_s"])/calls if calls else "")


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise RuntimeError("Expected RUN PREFIX GRID with assertions enabled")
    result=list(check(*map(Path,sys.argv[1:])))
    writer=csv.DictWriter(sys.stdout,fieldnames=result[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(result)
