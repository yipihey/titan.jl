using Test, Titan, ForwardDiff, StaticArrays
import Titan.PrimordialNet as Net
using Titan.Residuals: planck_group_fracs!
include("../scripts/molecular_inventory.jl")
include("../scripts/hydrogen_inventory.jl")
import .HydrogenInventory as HI

function check_hydrogen(T,rho,hp,m,he,dt)
    d = Net.species_densities(rho,0.75,0.25,hp,m,he,0.;include_D=true,xDp=hp,xHD=m)
    pt = Net.DEFAULT_PHOTO_MG6
    b = zeros(6)
    planck_group_fracs!(b,T,6,pt.edges_ev)
    E = Net.A_RAD*T^4 .* b
    width = 1.e9
    x = (;T,d,pt,b,E,interval=(dt,0.,width))
    columns = (0.,d.nHe*width,d.nHep*width)
    @test_throws ArgumentError HI.solve(x,columns;tol=0.)
    @test_throws ArgumentError HI.solve(x,(-1.,0.,0.))
    for use in (true,false)
        r = HI.solve(x,columns;with_molecules=use)
        trial = HI.solve(x,columns;with_molecules=use,start=(0.9*d.nH,1.1*d.ne,1.1*d.nH2,0.9*d.nHp))
        @test maximum(abs,r.defects)<=64eps()
        @test isapprox(r.h+2r.m+r.p+2r.ions.nH2p+r.ions.nHm+d.nHD,d.nH_tot;rtol=256eps())
        @test isapprox(r.e+r.ions.nHm,r.p+d.nHep+2d.nHepp+d.nDp+r.ions.nH2p;rtol=256eps())
        for k in (:h,:e,:m,:p)
            @test isapprox(getproperty(r,k),getproperty(trial,k);rtol=1e-10)
        end
        y = SVector(r.h,r.e,r.m,r.p)
        v = SVector(1.,0.5,-0.75,-1.)
        scales = SVector(1.,1.,r.scale,r.proton_scale)
        g(t) = HI.residual(x,columns,y .* exp.(t .* v),use).raw ./ scales
        ad = ForwardDiff.derivative(g,0.)
        a = cbrt(eps())
        fd = (g(a)-g(-a))/(2a)
        for i in eachindex(ad)
            @test isapprox(ad[i],fd[i];atol=128a^2,rtol=128a^2)
        end
    end
end

@testset "Local proton and molecular response" begin
    check_hydrogen(900.,1.e-22,1.e-4,1.e-3,1.e-7,1.e6)
    check_hydrogen(3000.,1.e-6,1.e-10,0.8,1.e-12,1.e4)
    check_hydrogen(50000.,0.08,0.48,0.03,0.2,1.e3)
end
