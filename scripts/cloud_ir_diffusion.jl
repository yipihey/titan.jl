# Exercise the production angular sweep on a prescribed smooth medium.
# Lengths in units of sphere radius R, c Δt = R, boundary intensity = 1.
# The initial isotropic field equals the local source S = 2 - r².
# Backward Euler then has constant effective opacity a = χ + 1 and the
# same source S. Along n, I = S + 2 n⋅r/a - 2/a² solves n⋅∇I = a(S-I).
# The boundary correction reaching r=1/2 is at most
# (2/a+2/a²) exp(-a/2) for every direction.
using Titan
import Titan.TimeRays as Rays

function sphere_flux(n,a)
    iseven(n) && n>0 && a>1 || error("Need a midpoint face and positive opacity")
    r = collect(0:n)./n
    grid = Rays.disk(r)
    S = [2-(3/5)*(r[k+1]^5-r[k]^5)/(r[k+1]^3-r[k]^3) for k in 1:n]
    old = Rays.isotropic(grid,S)
    out = Rays.isotropic(grid,zero(S))
    χ = fill(a-1.,n)
    Rays.advance!(out,old,grid,χ,χ.*S,1.,1.)
    k = n÷2
    exact = 2*r[k+1]/(3a)
    bound = (2/a+2/a^2)*exp(-a/2)
    measured = out.power_c[k+1]/(4π*r[k+1]^2)
    jump = (S[k]-S[k+1])/4
    (;n,a,tau=a/n,exact,bound,measured,jump,ratio=measured/exact)
end

function report()
    println("n,a,tau,exact,bound,measured,jump,ratio")
    for a in (128.,1024.,2.0^20,2.0^38), n in (16,32,64,128,256,512,1024)
        row = sphere_flux(n,a)
        println(join(values(row),','))
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && report()
