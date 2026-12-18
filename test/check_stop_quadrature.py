"""Separate TR-BDF2 sampling of a truncated straight line from changes in the flow."""
from math import fsum, isfinite
from pathlib import Path
import sys

from check_precision_convection import B, C, GAMMA
from cloud_spectrum import check
from compare_projection_window import records, save


def integral(targets,stop):
    """Integral in seconds for a unit initial speed declining to zero at stop."""
    check(0<stop<=targets[-1] and all(map(isfinite,targets)),"Invalid stopping interval")
    def speed(t):
        return max(0.,1-t/stop)
    def step(t,end):
        h=end-t
        check(h>0,"Repeated or unordered targets")
        trapezoid=(speed(t)+speed(t+GAMMA*h))/2
        return h*((1+B)*GAMMA*trapezoid+C*speed(end))
    return fsum(step(a,b) for a,b in zip([0.]+targets[:-1],targets,strict=True))


def compare(table):
    """Use the same prior quadratic forecast on every schedule of one replay."""
    data=list(records(table))
    cases={r["schedule"]:r for r in data}
    check(len(cases)==len(data),"Repeated replay")
    stop=float(cases["quadratic"]["first_dt_s"])
    duration=float(cases["1"]["first_dt_s"])
    def estimate(name):
        if name in ("linear","quadratic"):
            targets=[float(cases[name]["first_dt_s"]),duration]
        else:
            n=int(name)
            targets=[duration*i/n for i in range(1,n+1)]
        check(len(targets)==int(cases[name]["parts"]),"Wrong step count")
        return integral(targets,stop)
    fine=max((k for k in cases if k.isdigit()),key=int)
    ref=cases[fine]
    for name,r in cases.items():
        value=estimate(name)
        yield dict(schedule=name,reference=fine,stop_s=stop,
                   sample_vs_exact=value/(stop/2)-1,
                   sample_vs_fine=value/estimate(fine)-1,
                   heat_vs_fine=float(r["integrated_lum_erg"])/float(ref["integrated_lum_erg"])-1,
                   mixing_vs_fine=float(r["mix_cm2"])/float(ref["mix_cm2"])-1)


if __name__=="__main__":
    save(Path(sys.argv[2]),compare(Path(sys.argv[1])))
