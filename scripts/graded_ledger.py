"""Cross-check the recorded equations and rank shells by unsigned gas residual."""
import csv
from math import fsum, isfinite, ulp
from pathlib import Path
import sys


def read(path):
    with path.open() as f:
        return [{key:float(x) for key,x in row.items()} for row in csv.DictReader(f)]


def key(r):
    return r["step"],r["bins"],r["bin"]


def verify(terms,ledger,cells):
    # Sum in a different order. Allow one rounding per term at the
    # magnitude of the unsigned sum, including the final reduction.
    def same(total,values):
        gross = fsum(map(abs,values))
        if abs(total-fsum(values)) > (len(values)+1)*ulp(gross):
            raise ValueError("Inconsistent energy sum")
    if not all(isfinite(v) for row in [terms,ledger,*cells] for v in row.values()):
        raise ValueError("Nonfinite energy record")
    if (key(terms)!=key(ledger) or terms["imbalance"]!=ledger["imbalance"] or
            terms["dt"]!=ledger["dt_used"] or any(key(s)!=key(terms) for s in cells) or
            [s["k"] for s in cells]!=list(range(1,102))):
        raise ValueError("Wrong ledger interval or mesh")
    same(ledger["dE_tot"],[terms[k] for k in ("internal","kinetic","turb","potential","radiation")])
    same(ledger["imbalance"],[ledger["dE_tot"],ledger["flux_work"],-ledger["src_net"]])
    same(terms["line"],[ledger["escaped_erg"],-ledger["held_erg"]])
    same(terms["gas"],[s[k] for s in cells for k in ("mid","endpoint")])
    same(terms["rad"],[s["radiation"] for s in cells])
    same(terms["imbalance"],[terms[k] for k in
         ("gas","rad","momentum","gravity","gas_storage","rad_storage","line","remainder")])
    for s in cells:
        for count,jump in (("nd","down"),("nu","up")):
            n = int(s[count])
            if n<=0 or s[count]!=n or n&(n-1) or s[jump]==0 or s["spacing"]<=0:
                raise ValueError("Invalid EOS spacing probe")
    gross = [abs(s["mid"])+abs(s["endpoint"]) for s in cells]
    peak = max(range(len(cells)),key=gross.__getitem__)
    return dict(step=int(terms["step"]),bins=int(terms["bins"]),bin=int(terms["bin"]),
                peak=peak+1,gross=fsum(gross),peak_erg=gross[peak],
                peak_spacing=cells[peak]["spacing"],outer10=fsum(gross[-10:])/fsum(gross),
                flat_neighbors=sum(min(s["nd"],s["nu"])>1 for s in cells[-10:]),
                max_ulps_down=max(int(s["nd"]) for s in cells[-10:]),
                max_ulps_up=max(int(s["nu"]) for s in cells[-10:]))


def audit(root, steps=()):
    cells = read(root/"shells.csv")
    terms = read(root/"terms.csv")
    if steps and any(b != a + 1 for a,b in zip(steps,steps[1:])):
        raise ValueError("Expected consecutive steps")
    schedule = [(k,(1,2,4)) for k in steps] if steps else [(488,(1,4)),(530,(1,))]
    ledgers = [r for step,_ in schedule for r in read(root/f"{step}.csv")]
    expected = [(step,n,i) for step,bins in schedule for n in bins for i in range(1,n+1)]
    if list(map(key,terms))!=expected or len(cells)!=101*len(expected):
        raise ValueError("Incomplete ledger")
    for i,(t,l) in enumerate(zip(terms,ledgers,strict=True)):
        zones = cells[101*i:101*(i+1)]
        result = verify(t,l,zones)
        if steps:
            # Thermalized rows already include exchange. Combine within
            # each shell before attributing the net energy residual.
            net = [fsum((s["mid"],s["endpoint"],s["radiation"])) for s in zones]
            result.update(net=fsum(net),outer_net=fsum(net[-10:]),
                          unsigned=fsum(map(abs,net)),outer_unsigned=fsum(map(abs,net[-10:])),
                          net_peak=1+max(range(len(net)),key=lambda j:abs(net[j])))
        yield result


if __name__=="__main__":
    rows = list(audit(Path(sys.argv[1]),list(map(int,sys.argv[2:]))))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
