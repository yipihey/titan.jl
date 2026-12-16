"""How much of the LW difference under refinement follows the central temperature?"""
from pathlib import Path
import sys

from check_lw_shielding import planck
from check_ir_mixed_trial import mixed_contract
from check_scatter_window import clock, clock_after, digest, rows, save, snapshot


def contrast(origin, parent, reference, half, quarter):
    steps=rows(reference/"steps.csv")
    start=int(steps[0]["step"])-1
    seed,original=mixed_contract(origin)
    assert start>=origin
    restart=None if start==origin else (origin,parent)
    if restart is None:
        assert digest(parent/f"checkpoint-{start}/stream.h5")==original["ancestor"]
    records=[]
    for parts,folder in ((1,reference),(2,half),(4,quarter)):
        if parts==1:
            initial=seed if restart is None else snapshot(parent/f"checkpoint-{start}",original)
            contract=original
        else:
            initial,contract=mixed_contract(start,reference,parts,restart=restart)
        prior=initial.time,initial.time_lo
        edges=initial.config["radiation"]["edges_ev"]
        assert edges[1:3]==[11.2,13.58993546844375]
        fine=rows(folder/"steps.csv")
        assert len(fine)==len(steps)*parts
        matched=[]
        for j,r in enumerate(fine):
            goal=steps[j//parts]
            assert int(r["step"])==start+j+1
            assert float(r["dt"])==float(goal["dt"])/parts
            prior=clock_after(prior,float(r["dt"]))
            assert prior==clock(r)
            if (j+1)%parts:
                continue
            snap=snapshot(folder/f"checkpoint-{r['step']}",contract)
            assert snap.config==initial.config and prior==(snap.time,snap.time_lo)==clock(goal)
            T=snap.state["T"][0]
            energy=snap.state["E_3"]
            assert T>0 and min(energy)>=0 and energy[0]>0
            matched.append((T,energy,planck(T,edges[1:3])))
        records.append(matched)
    for step,full,medium,fine in zip(steps,*records,strict=True):
        for parts,(left,right) in enumerate(((full,medium),(medium,fine)),1):
            t,x,p=left
            u,y,q=right
            # Normalize both differences on the same scale.
            scale=max(fine[1])
            delta=[a-b for a,b in zip(x,y,strict=True)]
            peak=max(range(len(x)),key=lambda k:abs(delta[k]))
            yield dict(step=step["step"],parts=parts,zone=peak+1,peak=abs(delta[peak])/scale,
                       T_left=t,T_right=u,E_left=x[0],E_right=y[0],over_planck_left=x[0]/p,
                       over_planck_right=y[0]/q,centre_delta=delta[0]/scale,
                       thermal_delta=(p-q)/scale,remainder=((x[0]-p)-(y[0]-q))/scale)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=7:
        raise SystemExit("Expected ORIGIN PARENT REFERENCE HALF QUARTER NEW_CSV")
    out=Path(sys.argv[6])
    assert not out.exists()
    save(out,list(contrast(int(sys.argv[1]),*map(Path,sys.argv[2:6]))))
