"""Prescribed old profiles on the discrete angular mesh, in total intensity units."""
import math
from typing import NamedTuple


def weights(d):
    """phi=(1-exp(-d))/d and psi=(1-phi)/d, including zero extinction."""
    if not 0<=d<math.inf:
        raise ValueError("Invalid optical depth")
    if d>=1:
        phi=-math.expm1(-d)/d
        return phi,(1-phi)/d
    term=psi=.5
    k=3
    while True:
        term*=-d/k
        if psi+term==psi:
            return 1-d*psi,psi
        psi+=term
        k+=1


class Source(NamedTuple):
    exit: float
    mean: float
    minimum: float
    maximum: float
    binding: str


def response(L,chi,q,invh,M,upstream,kind):
    """Source-only solution. Add incident intensity times exp(-a) or phi(a).

    M is the known average of the old profile R. Solve for its incident
    intensity and integrated emissivity using continuity with the previous
    profile under a common temporal derivative. The previous segment is
    represented by its unconstrained exit at zero derivative and its
    response length. No slope information propagates beyond this pair.
    """
    x,y,Q=chi*L,invh*L,q*L
    w,v=weights(x)
    e=math.exp(-x)
    # H is the exit response to unit emission at fixed mean.
    H=(w-v)/w if x<1 else (w-e)/(x*w)
    lower=-e*M/(w*H)
    upper=M/v
    binding=""
    if kind=="fit":
        incident,length=upstream
        rate=(incident*w+v*Q-M)/(length*w+v*L)
        B=Q-L*rate
        if M>=0 and B<lower:
            binding="exit"
            B=lower
    elif kind=="shape":
        B=Q
    else:
        raise ValueError("Unknown history")
    # Zero incident branch of the fitted sweep. For a signed history
    # this is only an algebraic rule, not a positivity guarantee.
    if B>upper:
        binding="incident"
        B=upper
    # Express the endpoints as distances from their zero-intensity
    # bounds. Near a binding limit the two terms of A*e+w*B cancel.
    A=(v/w)*(upper-B)
    end=H*(B-lower)
    previous=(e*M/w+H*Q,H*L)
    # Integrate the two basis functions of R analytically. The old
    # incoming and emission terms have weights g and (phi(x+y)-g)/x.
    a=x+y
    wa,va=weights(a)
    wy,vy=weights(y)
    g=e*wy
    ramp=((x*(w-v) if x<1 else w-e)+e*y*vy)/a
    deposited=A*g+B*ramp
    return Source(Q*wa+y*deposited,Q*va+(y/a)*(M-deposited),
                  q+invh*min(A,end),q+invh*max(A,end),binding),previous


def sources(rows,old,chords,kind):
    """Construct each source once per stage, independently of the new illumination."""
    r=[0.]+[x["r"] for x in rows]
    bath=rows[0]["bath"]
    n=len(rows)
    src=[None]*len(old)
    for j in range(n):
        (_,lengths),=chords(r,j,0)
        first=j*n-j*(j-1)//2
        upstream=(bath,0.)
        for offset,order in ((0,range(n-1,j-1,-1)),(len(old)//2,range(j,n))):
            for i in order:
                row=rows[i]
                idx=offset+first+i-j
                q=row["emit"]+row["chi"]*bath
                src[idx],upstream=response(lengths[i-j],row["chi"],q,1/row["h"],
                                           old[idx]+bath,upstream,kind)
    return src
