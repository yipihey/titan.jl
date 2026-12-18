# Independent stationary solution for the transient IR sweep.
# Units R = chi = bath = 1, contrast = source function / bath - 1.
import Titan.TimeRays as Rays
using Test, LinearAlgebra

function sphere(n,contrast,h)
    grid = Rays.disk(collect(range(0.,1.,length=n+1)))
    old = Rays.isotropic(grid,zeros(n))
    out = Rays.isotropic(grid,zeros(n))
    # Stationary mean excess on a segment starting at path coordinate z.
    # Use a direct exponential integral for each half chord.
    mean(z,l) = contrast*(1-exp(-z)*(-expm1(-l))/l)
    i = 0
    disk = 0.
    for j in 1:n
        last = i+n-j+1
        half = sum(view(grid.length,i+1:last))
        disk += grid.area[j]*contrast*(-expm1(-2half))
        z = 0.
        while i < last
            i += 1
            l = grid.length[i]
            old.inward[i] = mean(half-z-l,l)
            old.outward[i] = mean(half+z,l)
            z += l
        end
    end
    Rays.advance!(out,old,grid,ones(n),fill(contrast,n),h,0.;profile_bath=1.)
    # Normalize luminosity/c by projected area, i.e. incident magnitude.
    flux = out.power_c[end]/pi
    # Integral 2 int_0^1 mu (1-exp(-2mu)) dmu.
    continuum = contrast*(1+3exp(-2))/2
    clip = sum(max(-E,0.)*V for (E,V) in zip(out.energy,grid.volume))/sum(grid.volume)
    # O(n) additions and exponentials per path. Budget 16 roundoffs
    # per half chord, measured relative to the departure, even when tiny.
    tol = 32n*eps()*abs(contrast)
    @test abs(flux-disk/pi)<=tol
    @test maximum(abs,out.change)<=tol
    @test maximum(abs,out.inward-old.inward)<=tol
    @test maximum(abs,out.outward-old.outward)<=tol
    @test all(E->sign(E)==sign(contrast) && 1+E>0,out.energy)
    @test sign(flux)==sign(contrast)
    @test (clip>0)==(contrast<0)
    @test abs(flux+sum(grid.volume.*(out.energy.-contrast))/pi)<=tol
    (;n,contrast,h,flux,continuum,clip)
end

@testset "Signed CMB departure on an absorbing and emitting sphere" begin
    @test Threads.nthreads()==BLAS.get_num_threads()==1
    open(only(ARGS),"w") do io
        println(io,"n,contrast,cdt_over_R,flux,continuum,clip")
        for d in (-0.5,-1e-11,0.,1e-11,0.5), h in (1e-4,1.,1e4)
            last_error = Inf
            for n in (8,32,128)
                r = sphere(n,d,h)
                err = abs(r.flux-r.continuum)
                @test d==0 ? err==0 : err<last_error
                last_error = err
                println(io,join(values(r),','))
            end
        end
    end
end
