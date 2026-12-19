"""Frozen, uniform spherical shell with a Doppler line and true continuum absorption.

Only the projected radial velocity varies inside the layer. See the Run 104
Balmer diagnostic for the normalization of the two signed source contrasts.
"""
from dataclasses import dataclass
from math import ceil, exp, expm1, fsum, hypot, isfinite, pi, sqrt

from compare_cloud_states import shell_volume
from ir_static_reference import quadrature


@dataclass(frozen=True)
class Layer:
    inner: float
    outer: float
    u_inner: float  # signed radial velocities in thermal Doppler widths
    u_outer: float
    line_depth: float  # radial, at the rest-frame line centre
    continuum_depth: float
    line: float  # line power evaluated in the incident field
    continuum: float  # continuum source contrast in the same units


def paths(inner,outer,angles):
    """Parallel rays along +z. Weight by projected area, splitting at tangency."""
    span=(outer-inner)*(outer+inner)
    for t,w in quadrature(angles):
        # Rays that meet the inner sphere have two independent segments.
        z=inner*t
        end=sqrt(span+z*z)
        p=inner*sqrt(1-t*t)
        area=2*pi*inner**2*t*w
        if area:
            yield p,-end,-z,area,True
            yield p,z,end,area,False
        # All other rays turn inside the shell.
        end=sqrt(span)*t
        yield sqrt(inner**2+span*(1-t*t)),-end,end,2*pi*span*t*w,False


def ray(x,centres,a0,c,line,continuum):
    """Return net line loss, extra continuum uptake and emerging excess.

    Subtract the constant continuum source from both transfer solutions.
    The continuum-only intensity then decays exponentially. Incoming light
    is identical in the two solutions. Integrate the mean analytically on
    each constant-velocity piece and propagate the difference directly.
    """
    contrast=line-continuum
    background=-continuum
    excess=loss=uptake=0.
    ec=exp(-c)
    qc=-expm1(-c)/c if c else 1.
    for centre in centres:
        a=a0*exp(-(x-centre)**2)
        depth=a+c
        if not depth:
            continue
        absorbed=-expm1(-depth)
        q=absorbed/depth
        source=a/depth*contrast
        # L - I_mean, avoiding subtraction of nearly equal line sources.
        loss+=a*(c/depth*contrast+q*(source-background-excess))
        uptake+=c*(source*(1-q)+excess*q+background*(q-qc))
        excess=exp(-depth)*excess+source*absorbed+ec*background*expm1(-a)
        background*=ec
    return loss,uptake,excess


def solve(layer,*,angles,pieces,panels,wing=6.):
    """Integrate both faces and both volume terms over angle and frequency.

    panels specifies the minimum number of six-point Gauss panels per
    thermal width. Each ray extends wing widths beyond its extreme shifts.
    """
    a,b=layer.inner,layer.outer
    volume=shell_volume(a,b)
    if not (all(map(isfinite,vars(layer).values())) and layer.line_depth>0
            and layer.continuum_depth>=0 and min(angles,pieces,panels,wing)>0):
        raise ValueError("Invalid optical layer or quadrature")
    dr=b-a
    norm=dr/(volume*layer.line_depth*sqrt(pi))
    nodes=list(quadrature(6))
    totals=[]
    for p,lo,hi,area,inward in paths(a,b,angles):
        dz=(hi-lo)/pieces
        def shift(z):
            r=hypot(p,z)
            u=layer.u_inner+(layer.u_outer-layer.u_inner)*((r-a)/dr)
            return u*z/r
        centres=[shift(lo+(j+.5)*dz) for j in range(pieces)]
        start=min(centres)-wing
        span=max(centres)+wing-start
        count=ceil(span*panels)
        dx=span/count
        alpha=layer.line_depth*dz/dr
        c=layer.continuum_depth*dz/dr
        terms=[]
        for j in range(count):
            for t,w in nodes:
                x=start+(j+t)*dx
                l,h,f=ray(x,centres,alpha,c,layer.line,layer.continuum)
                terms.append((w*l,w*h,w*f))
        loss,deposit,out=[fsum(col)*dx*area*norm for col in zip(*terms)]
        totals.append((loss,deposit,out if inward else 0.,0. if inward else out))
    loss,deposit,inward,outward=map(fsum,zip(*totals))
    return dict(net=loss,deposit=deposit,inward=inward,outward=outward,
                gap=fsum((loss,-deposit,-inward,-outward)))
