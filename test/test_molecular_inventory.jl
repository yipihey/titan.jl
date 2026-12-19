using Test
using Titan
import Titan.PrimordialNet as Net
using Titan.Residuals: planck_group_fracs!
include("../scripts/molecular_inventory.jl")
import .MolecularInventory as MI

function local_test(T,rho,hp,m,he,dt)
    d = Net.species_densities(rho,0.75,0.25,hp,m,he,0.;include_D=true,
                              xDp=hp,xHD=m)
    pt = Net.DEFAULT_PHOTO_MG6
    b = zeros(6)
    planck_group_fracs!(b,T,6,pt.edges_ev)
    E = Net.A_RAD*T^4 .* b
    interval = (dt,0.,1.e9)
    args = (T,d,E,b,pt)
    f(y) = MI.coupled(args...,interval...,y)
    r = MI.solve(args...;include_D=true,interval)
    seed = (d.nH*0.8,d.ne*1.1,d.nH2*1.2)
    s = MI.solve(args...;include_D=true,interval,start=seed)
    for x in (r,s)
        @test maximum(abs,x.defects)<=64eps()
        @test min(x.h,x.e,x.m,x.ions.nHm,x.ions.nH2p)>0
        @test isapprox(x.h+2x.m+2x.ions.nH2p+x.ions.nHm+d.nHp+d.nHD,d.nH_tot;rtol=128eps())
        @test isapprox(x.e+x.ions.nHm,d.ne+x.ions.nH2p;rtol=128eps())
        # The two starts should agree substantially more closely than
        # the 1e-6 integration tolerance, including trace ions.
        for k in (:h,:e,:m)
            @test isapprox(getproperty(x,k),getproperty(r,k);rtol=1e-10)
        end
        for k in (:nHm,:nH2p)
            @test isapprox(getproperty(x.ions,k),getproperty(r.ions,k);rtol=1e-10)
        end
    end

    # Centered directional difference on the raw equations with fixed row
    # scales. Balance O(u/h) cancellation against O(h²) truncation.
    y = MI.SVector(r.h,r.e,r.m)
    direction = MI.SVector(1.,-0.5,0.75)
    g(t) = f(y .* exp.(t .* direction)).raw ./ MI.SVector(1.,1.,r.scale)
    a = cbrt(eps())
    fd = (g(a)-g(-a))/(2a)
    ad = MI.ForwardDiff.derivative(g,0.)
    for i in 1:3
        @test isapprox(fd[i],ad[i];atol=128a^2,rtol=128a^2)
    end
    @test_throws ArgumentError MI.solve(args...;include_D=false)
    @test_throws ArgumentError MI.solve(args...;include_D=true,tol=0.)
    @test_throws ArgumentError MI.solve(args...;include_D=true,interval=(-dt,0.,1.e9))
    @test_throws DimensionMismatch MI.solve(T,d,E[1:5],b,pt;include_D=true)
end

@testset "Conserved molecular inventory at fixed temperature" begin
    local_test(900.,1.e-22,1.e-4,1.e-3,1.e-7,1.e6)
    local_test(3000.,1.e-6,1.e-10,0.8,1.e-12,1.e4)
    local_test(50000.,0.08,0.48,0.03,0.2,1.e3)
end
