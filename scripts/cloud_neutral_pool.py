"""Stationary neutral H, H₂, D, HD at fixed temperature and coefficients.

Read cloud_hd_cycle.jl output. Hold the collider factor, thermodynamic
constants and ionic reservoirs at the saved state. No solver feedback.
"""
import csv
from decimal import Decimal, localcontext
import sys


def root(lo, hi, residual):
    """Bisect a positive-to-negative crossing to arithmetic resolution."""
    if not residual(lo) >= 0 >= residual(hi):
        raise ValueError("Unbracketed neutral solution")
    while True:
        mid = (lo + hi)/2
        if mid in (lo, hi):
            return mid
        if residual(mid) > 0:
            lo = mid
        else:
            hi = mid


def stationary(H, D, m, K2, Kd, k54, k55):
    """Return H, H₂, D, HD and net H₂ formation by association."""
    if not H > D > 0 or min(m, K2, Kd, k54, k55) <= 0:
        raise ValueError("Expected positive rates and a trace D pool")
    if Kd < K2/2:
        raise ValueError("Outside the monotone temperature range")

    def state(y):
        # A+B=0, where A and B are the two net association rates.
        # h² + (D-y+K₂/2)h = K₂(H-y)/2 + Kd y. Use the positive root.
        d = D-y
        b = d+K2/2
        c = K2*(H-y)/2 + Kd*y
        h = 2*c/(b+(b*b+4*c).sqrt())
        x = (H-h-y)/2
        return h, x, d, m*(h*h-K2*x)

    def balance(y):
        # As y increases, h grows, H₂ falls and A increases. Exchange
        # decreases on the physical interval. A negative H₂ trial also
        # has a negative residual and cannot be a root.
        h, x, d, A = state(y)
        return k54*x*d-k55*h*y-A

    y = root(Decimal(0), D, balance)
    h, x, d, A = state(y)
    if min(h,x,d,y) <= 0:
        raise ValueError("Unphysical stationary state")
    return h,x,d,y,A


def balanced(H, D, K2, Kd):
    # Independent detailed-balance solution. Each pair has zero current.
    h = root(Decimal(0), H, lambda h: H-h-2*h*h/K2-D*h/(h+Kd))
    return h*h/K2, D*h/(h+Kd)


def assess(r):
    h,x,d,y = (r[key] for key in ("nH","nH2","nD","nHD"))
    H,D = h+2*x+y,d+y
    m = r["a"]/h
    Kd = r["b"]/m
    K2 = Kd*r["required"]
    k54,k55 = r["e"]/x,r["f"]/h
    _,xs,_,ys,A = stationary(H,D,m,K2,Kd,k54,k55)
    # Close by changing the exchange ratio, or by changing K_HD.
    xe,ye = balanced(H,D,K2,Kd)
    xa,ya = balanced(H,D,K2,K2*k55/k54)
    return dict(step=int(r["step"]), T=r["T"], current=A,
                H2_pool=2*xs/H, HD_pool=ys/D,
                H2_saved_delta=2*(x-xs)/H, HD_saved_delta=(y-ys)/D,
                H2_exchange_delta=2*(xe-xs)/H, HD_exchange_delta=(ye-ys)/D,
                H2_assoc_delta=2*(xa-xs)/H, HD_assoc_delta=(ya-ys)/D)


def main(path):
    with open(path) as src, localcontext() as ctx:
        # Extra arithmetic precision resolves small differences of large
        # rates. Precision of inputs remains limited by their export.
        ctx.prec = 50
        writer = None
        for raw in csv.DictReader(src):
            row = assess({k: Decimal(v) for k,v in raw.items()})
            if writer is None:
                writer = csv.DictWriter(sys.stdout, row.keys(), lineterminator="\n")
                writer.writeheader()
            writer.writerow({k:float(v) if isinstance(v,Decimal) else v for k,v in row.items()})
        if writer is None:
            raise ValueError("Empty cycle file")


if __name__ == "__main__":
    main(*sys.argv[1:])
