# Independent formal solution from each sample point. No forward sweep,
# stored intensities, or reconstructed profile enters the integration.
using HDF5
using Test
import Titan.TimeRays as Rays
include("../scripts/experiment.jl")

# pos indexes a directed segment, x is distance from its upstream end.
# elapsed is the length c*dt already elapsed within the current slab.
function trace(χ,q,h,i,elapsed,zones,lengths,pos,x;slabs_per_column=2,projection=nothing,ramp=nothing)
    result=0.
    trans=1.
    # An instantaneous rescaling at a time boundary acts once, before
    # tracing through the preceding slab. Only terminal samples include
    # the last rescaling. A face sampled inside the slab excludes it.
    at_end=elapsed==h[i]
    while pos>=1 && i>=1 && trans>0
        k=zones[pos]
        j=cld(i,slabs_per_column)
        if projection!==nothing && at_end
            ratio=projection.ratio[k,i]
            result+=trans*projection.bath*ratio
            trans*=1+ratio
        end
        width=min(x,elapsed)
        if ramp===nothing || i<=ramp.start
            a=χ[k,j]
            absorbed=-expm1(-a*width)
            result+=trans*q[k,j]*(iszero(a) ? width : absorbed/a)
            trans*=exp(-a*width)
        else
            source,transmission=ramp(χ,q,h,i,k,elapsed,width)
            result+=trans*source
            trans*=transmission
        end
        elapsed-=width
        x-=width
        at_end=elapsed==0
        if at_end
            i-=1
            i>0 && (elapsed=h[i])
        end
        if x==0
            pos-=1
            pos>0 && (x=lengths[pos])
        end
    end
    result
end

# Four-point Gauss integration per panel. A cubic change of variables
# clusters points at both ends, including the exponential boundary layer
# of a thick segment. Compare several panel counts for the moving fronts.
function samples(panels)
    pairs=Tuple{Float64,Float64}[]
    for panel in 0:panels-1, sign in (-1,1), side in (-1,1)
        x=side*sqrt((3+sign*2sqrt(6/5))/7)
        w=(18-sign*sqrt(30))/36
        u=(panel+(1+x)/2)/panels
        push!(pairs,(u^2*(3-2u),6u*(1-u)*w/(2panels)))
    end
    pairs
end

function direct(geo,χ,q,h,i,k,points)
    grid=geo.disk
    n=length(grid.volume)
    energy=pressure=power=0.
    top=0
    for j in 1:k
        top+=n-j+1
        zones=vcat(n:-1:j,j:n)
        lengths=[grid.length[top-(n-u)] for u in zones]
        inward=n-k+1
        outward=n-j+1+k-j+1
        L=lengths[inward]
        sumI=diffI=0.
        for (fraction,weight) in points
            # Terminal directional mean and time-averaged face power.
            for pos in (inward,outward)
                sumI+=weight*trace(χ,q,h,i,h[i],zones,lengths,pos,fraction*L)
            end
            diffI+=weight*(trace(χ,q,h,i,h[i]*fraction,zones,lengths,outward,L)-
                           trace(χ,q,h,i,h[i]*fraction,zones,lengths,inward,0.))
        end
        energy+=grid.area[j]*L*sumI
        pressure+=geo.weight[k,j]*sumI
        power+=grid.area[j]*diffI
    end
    (;E=energy/grid.volume[k],K=pressure/grid.volume[k],P=power)
end

function backward(file,out,nodes)
    ispath(out) && error("Need new output")
    data=h5open(read,file)
    data["format"]=="titan-endpoint-ir-v1" || error("Expected endpoint records")
    geo=Rays.geometry(data["r_cm"])
    χ,q,h=data["chi_cm_inv"],data["emit_erg_cm4"],data["cdt_cm"]
    for i in (1457,1458,1459,1481,1501), k in (27,28,29,32,33), n in nodes
        a=direct(geo,χ,q,h,i,k,samples(n))
        Experiment.append_row(out,(;i,k,n,a.E,a.K,a.P))
    end
end
if abspath(PROGRAM_FILE)==(@__FILE__)
    @testset "Independent backward integral" begin
        # A single annulus of full length two illuminated from t=0.
        # The exit intensity at time t≤2 is 1-exp(-t) for χ=q=1.
        geo=Rays.geometry([0.,1.5])
        solution=direct(geo,ones(1,1),ones(1,1),[1.,1.],2,1,samples(64))
        @test abs(solution.E-(1+exp(-2))/2)<64eps()
        @test abs(solution.E/3-solution.K)<64eps()
        @test abs(solution.P/only(geo.disk.area)-(1-exp(-1)+exp(-2)))<64eps()
        # A unit pulse from just the first pair of stages. Check all
        # crossovers of a shell, material update, and time boundary.
        for t in (.25,.5)
            pulse=trace(zeros(1,2),[1. 0.],fill(.5,4),4,t,[1,1],[1.,1.],2,1.)
            @test pulse==1.
        end
    end
    backward(ARGS[1:2]...,parse.(Int,ARGS[3:end]))
end
