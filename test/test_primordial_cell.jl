using Test, Titan, StaticArrays, ForwardDiff
using Titan.Residuals: planck_group_fracs!
import Titan.PrimordialNet as Net
include("../scripts/molecular_inventory.jl")
include("../scripts/hydrogen_inventory.jl")
include("../scripts/primordial_cell.jl")
import .PrimordialCell as Cell

function example(T,rho,hp,m,he,he2,dt)
    d=Net.species_densities(rho,0.75,0.25,hp,m,he,he2;include_D=true,xDp=hp,xHD=m)
    pt=Net.DEFAULT_PHOTO_MG6
    b=zeros(6)
    planck_group_fracs!(b,T,6,pt.edges_ev)
    E=Net.A_RAD*T^4 .* b
    (;T,d,pt,b,E,interval=(dt,0.,1.e9))
end

function check_cell(x)
    cols=(0.,0.,0.)
    prior=(nHm=0.,nH2p=0.)
    @test_throws ArgumentError Cell.advance(x,cols,(nHm=0.,nH2p=x.d.nH_tot))
    @test_throws ArgumentError Cell.advance(x,cols,prior;tol=0.)
    @test_throws ArgumentError Cell.advance(merge(x,(interval=(-1.,0.,1.e9),)),cols,prior)
    first=Cell.advance(x,cols,prior)
    for step in 1:2
        r=step==1 ? first : Cell.advance(x,cols,prior)
        @test maximum(abs,r.defects)<=64eps()
        d=r.d
        hm,mp=r.ions.nHm,r.ions.nH2p
        @test min(hm,mp)>0
        @test isapprox(d.nH+2d.nH2+d.nHp+2mp+hm+d.nHD,d.nH_tot;rtol=64eps())
        @test isapprox(d.ne+hm,d.nHp+d.nHep+2d.nHepp+d.nDp+mp;rtol=64eps())
        @test isapprox(d.nHe+d.nHep+d.nHepp,d.nHe_tot;rtol=64eps())
        @test isapprox(d.nD+d.nDp+d.nHD,d.nD_tot;rtol=64eps())
        y=Cell.densities(d)
        v=SVector(1.,0.5,-0.75,-1.,0.3,-0.4,0.7,0.1,-0.9,0.2)
        g(t)=Cell.residual(x,cols,prior,y .* exp.(t .* v)).raw ./ r.scales
        ad=ForwardDiff.derivative(g,0.)
        # Wider fourth-order stencils reduce cancellation when the
        # derivative is a small difference of opposing gross rates.
        tol=128cbrt(eps())^2
        for a in (eps()^0.2,eps()^0.2/2)
            fd=(8*(g(a)-g(-a))-(g(2a)-g(-2a)))/(12a)
            for i in eachindex(ad)
                @test isapprox(ad[i],fd[i];atol=tol,rtol=tol)
            end
        end
        x=merge(x,(;d))
        prior=Cell.ion_pair(r.ions)
    end
end

@testset "Coupled H, He, D and finite molecular storage" begin
    check_cell(example(900.,1.e-22,1.e-4,1.e-3,1.e-7,1.e-13,1.e6))
    check_cell(example(3000.,1.e-6,1.e-10,0.8,1.e-12,1.e-24,1.e4))
    check_cell(example(50000.,0.08,0.48,0.03,0.2,1.e-5,1.e3))
end
