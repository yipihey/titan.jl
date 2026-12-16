# A prescribed-medium test of the temporal reconstruction. The gas,
# scattering sources and instantaneous projection factors are external.
# Do not import these energies into any coupled solution.
include("check_mixed_retarded.jl")

struct LinearTime{T}
    start::Int
    nodes::T
end

# Traverse one ray in the direction of increasing lookback s. χ and
# q vary linearly with s within each step. Their slopes follow from
# the actual evaluation times γ/2 and 1, separated by Δt/√2.
@inline function (r::LinearTime)(χ,q,h,i,k,elapsed,width)
    j=i+isodd(i-r.start)
    lag=(i==j ? h[j] : h[j]+h[j-1])-elapsed
    a,b=χ[k,j],q[k,j]
    da=(χ[k,j-1]-a)/h[j-1]
    db=(q[k,j-1]-b)/h[j-1]
    a+=da*lag
    b+=db*lag
    # The optical depth is quadratic and is integrated exactly.
    # Compare two panel counts for the attenuated emission.
    emitted=0.
    for (x,w) in r.nodes
        s=x*width
        emitted+=w*(b+db*s)*exp(-s*(a+0.5da*s))
    end
    width*emitted,exp(-width*(a+0.5da*width))
end

function gauss4(parts)
    Tuple(((p+(1+side*sqrt((3+sign*2sqrt(6/5))/7))/2)/parts,
           (18-sign*sqrt(30))/(72parts))
          for p in 0:parts-1 for sign in (-1,1) for side in (-1,1))
end

function check_source(p,pre,bath,parts,out)
    @assert iseven(length(p.h)-pre)
    for j in pre+2:2:length(p.h)
        l,h=p.h[j-1],p.h[j]
        @assert isapprox(h/(l+h),1-1/sqrt(2);rtol=4eps())
        function endpoints(x)
            first,last=x[:,j-1],x[:,j]
            before=first.+(first.-last).*(h/l)
            integrated=(before.+last).*((l+h)/2)
            error=abs.(integrated.-(l.*first.+h.*last))
            # Normalize to gross contributions so a vanishing signed
            # source does not make the roundoff comparison singular.
            scale=l.*abs.(first).+h.*abs.(last)
            @assert all(error.<=16eps().*scale)
            before
        end
        chi=endpoints(p.χ)
        emit=endpoints(p.q).+bath.*chi
        @assert all(>=(0),chi) && all(>=(0),emit)
        @assert all(>=(0),p.χ[:,j]) && all(>=(0),p.q[:,j].+bath.*p.χ[:,j])
        Experiment.append_row(joinpath(out,"source.csv"),(;parts,n=230+div(j-pre,2),
            min_chi=minimum(chi),min_emission=minimum(emit)))
    end
end

function measure(parent,mixed,out,panels)
    @assert Threads.nthreads()==1 && issorted(panels) && minimum(panels)>0
    seed=bundle(parent,230)
    r=h5read(joinpath(mixed,"leg","step-231.h5"),"r")
    g=Rays.geometry(r).disk
    # Include every shell at the last clock. The maximum difference
    # can move to another shell when time reconstruction changes.
    targets=unique([(step,k) for (step,k,_) in peak_targets(mixed)])
    union!(targets,[(234,k) for k in eachindex(g.volume)])
    mkdir(out)
    for (parts,name) in ((1,"leg"),(2,"half"),(4,"quarter"))
        folder=joinpath(mixed,name)
        last=230+4parts
        ratios=Vector{Float64}[]
        for n in 231:last
            profile=h5open(read,joinpath(folder,"step-$n.h5"))
            @assert profile["r"]==r
            for stage in ("1","2")
                a=profile[stage]
                push!(ratios,a["shift"]./(a["bath"].+a["ray"]))
            end
        end
        p,projection,pre=source_record(folder,last,seed,ratios)
        check_source(p,pre,projection.bath,parts,out)
        for (step,k) in targets
            i=pre+2*(step-230)*parts
            for count in panels, sub in (2,4)
                ramp=LinearTime(pre,gauss4(sub))
                x=direct_energy(g,p,projection,i,k,samples(count);ramp)
                @assert isfinite(x.energy) && x.energy+projection.bath>0
                Experiment.append_row(joinpath(out,"energy.csv"),
                    (;step,parts,k,count,sub,x.energy,x.inward,x.outgoing))
            end
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    @testset "Time-dependent formal solution" begin
        # A unit-length interval. End coefficients 2 and 3,
        # initial coefficients 1 and 1. No attenuation gives 2.
        h=[1/sqrt(2),1-1/sqrt(2)]
        ramp=LinearTime(0,gauss4(4))
        for k in (0.,1.)
            χ=k.*[1+h[2] 2.]
            q=k==0 ? [1+2h[2] 3.] : 2 .* χ
            a,b=ramp(χ,q,h,1,1,h[1],h[1])
            c,d=ramp(χ,q,h,2,1,h[2],h[2])
            @test isapprox(b*d,exp(-1.5k);rtol=4eps())
            @test isapprox(c+d*a,k==0 ? 2. : -2expm1(-1.5);rtol=2e-10)
        end
    end
    measure(ARGS[1:3]...,parse.(Int,ARGS[4:end]))
end
