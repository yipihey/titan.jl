# Run from the science checkout. Read the archived operator without replacing Titan methods.
using Titan
using Titan.MultigroupRad: interface_chi
using SpecialFunctions: expint
using LinearAlgebra: SymTridiagonal, eigen
using Titan.Residuals: _face_tie, _thin_flux_over_c, _absorbing_front_chi
using Test

module Archived
using ForwardDiff: value
source = read(`git show f441d875:src/radiation/MultigroupRad.jl`,String)
i = first(findfirst("@inline function interface_chi(",source))
j = last(findnext("\nend\n",source,i))
Base.include_string(@__MODULE__,source[i:j])
end

# In a static planar grey slab with constant F, P_left-P_right = (F/c) Δτ.
# Each subinterval joins two point samples of opacity in column coordinates.
function smooth(io)
    println(io,"profile,n,arithmetic,archive,science")
    for (name,opacity,integral) in (
            ("linear",x->1+99x,50.5),
            ("exponential",x->100.0^x,99/log(100)),
            ("inverse_square",x->inv(1-0.9x)^2,10.0))
        for n in (1,2,4,8,16,32,64,128,256,512)
            # Keep every subinterval thick. The overall column only sets the flux scale.
            dm = 1e6/n
            function ratio(mean,slab)
                depth = sum(dm*mean(opacity(i/n),opacity((i+1)/n),dm,dm,1.,slab) for i in 0:n-1)
                1e6*integral/depth
            end
            arithmetic = ratio(interface_chi,false)
            archive = ratio(Archived.interface_chi,true)
            science = ratio(interface_chi,true)
            name=="linear" && @test arithmetic ≈ 1
            name=="inverse_square" && @test science ≈ 1
            n==512 && @test all(x->abs(x-1)<1e-4,(arithmetic,archive,science))
            println(io,join((name,n,arithmetic,archive,science),','))
        end
    end
end

# Two constant source functions on opposite sides of a planar discontinuity.
# P denotes the exact angular second moment divided by c in physical units.
# Each half contributes 2∫₀¹ μ²(1-exp(-τ/μ))dμ to c ΔP/F_face.
point(t) = 2*(1/3-expint(4,t))
average(t) = 2*(1/3-(1/4-expint(5,2t))/(2t))

# Independent hemispheric quadrature with μ=x⁴ to resolve grazing rays.
function quadrature(n)
    i = 1:n-1
    x,V = eigen(SymTridiagonal(zeros(n),i ./ sqrt.(4 .* i.^2 .- 1)))
    x = (x .+ 1)./2
    μ = x.^4
    weights = V[1,:].^2 .* (4 .* x.^3)
    t -> sum(2 .* weights .* μ.^2 .* (-expm1.(-t ./ μ)))
end

# Exact surface intensities for unit source to the left and zero to the right.
# F/c = 1 in these units, E_face=2. Only the static VEF case uses h E_left.
function blended(g,a,b,m,p,d,science)
    t,u = a*m/2,b*p/2
    left,right = 4-2expint(2,t),2expint(2,u)
    h = 0.5
    cfg = (;flux_tie_lo=0.1,flux_tie_hi=1.,transient_ir=true)
    w = (;rθ=[-1.,0.,1.],dθ=[m,p],chi_m=repeat([a b],2,1),h_edd=fill(h,2,3))
    weight = _face_tie(w,g,2,cfg)
    chi = _absorbing_front_chi(a,b,0.,0.,m,p,1.,h,true,left,right,4a,0.,a,b)
    @test chi*(m+p)/2 ≈ science
    target = g==1 ? 1. : _thin_flux_over_c(h,left,right)
    ratio = ((1-weight)*d+weight*target)/((1-weight)*science+weight)
    weight,ratio
end

function jump(io)
    integrate = quadrature(128)
    println(io,"group,n,depth,arithmetic,archive,science,point,average,point_over_science,average_over_science,tie,blended_ratio")
    records = [parse.(Float64,split(line,',')) for line in readlines(joinpath(@__DIR__,"face.csv"))[2:end]]
    for g in 1:2
        l,r = filter(row->row[2]==g,records)
        @assert (l[1],r[1])==(122,123)
        for n in 2 .^ (0:14)
            a,b = l[4],r[4]
            m,p = l[3]/n,r[3]/n
            t,u = a*m/2,b*p/2
            depth = t+u
            arithmetic = interface_chi(a,b,m,p,1.,false)*(m+p)/2
            archive = Archived.interface_chi(a,b,m,p,1.,true)*(m+p)/2
            science = interface_chi(a,b,m,p,1.,true)*(m+p)/2
            @test arithmetic ≈ depth
            @test 0 < point(t)+point(u) <= min(depth,4/3)
            @test 0 < average(t)+average(u) <= point(t)+point(u)
            # Only the moment branch. Actual streaming weights can replace this equation.
            d = point(t)+point(u)
            v = average(t)+average(u)
            @test d ≈ integrate(t)+integrate(u) rtol=1e-10
            weight,ratio = blended(g,a,b,m,p,d,science)
            println(io,join((g,n,depth,arithmetic,archive,science,d,v,d/science,v/science,weight,ratio),','))
        end
    end
end

@testset "Planar radiation limits" begin
    open(smooth,joinpath(only(ARGS),"smooth.csv"),"w")
    open(jump,joinpath(only(ARGS),"jump.csv"),"w")
end
