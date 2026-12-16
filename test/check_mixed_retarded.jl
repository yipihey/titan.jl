# Prescribe the accepted material and scattering sources. Compare the
# compressed restart with a replay retaining every subsequent strip,
# and with direct backward integration through the entire source history.
include("check_ir_mixed_history.jl")
include("check_ir_backward.jl")

function initial_field(packet,g)
    f,next=CT.Field(g),CT.Field(g)
    for i in eachindex(packet["h"])
        CT.advance!(next,f,g,packet["χ"][:,i],packet["q"][:,i],packet["h"][i],
                    packet["bath"];projection=Val(:moment))
        CT.reduce_history!(next,128)
        f,next=next,f
    end
    @assert angular_digest(f)==packet["angular_sha256"]
    f
end

function replay_free(initial,folder,last,out)
    g=initial.grid
    f,next=CT.Field(g),CT.Field(g)
    for name in (:ends,:pieces,:energy)
        copy!(getproperty(f,name),getproperty(initial,name))
    end
    results=Vector{Float64}[]
    ratios=Vector{Float64}[]
    for n in 231:last
        profile=h5open(read,joinpath(folder,"step-$n.h5"))
        for stage in (1,2)
            a=profile[string(stage)]
            bath=a["bath"]
            CT.advance!(next,f,g,a["χ"],a["q"],a["h"],bath;projection=Val(:moment))
            @assert project_increment!(next,a["shift"],bath)
            @assert all(p->abs(p.half)<=bath+p.mean,next.pieces)
            push!(ratios,a["shift"]./(bath.+a["ray"]))
            push!(results,copy(next.energy))
            diffs=abs.(next.energy.-a["energy"])./(bath.+a["energy"])
            peak,k=findmax(diffs)
            @assert n>231 || stage>1 || iszero(peak)
            Experiment.append_row(out,(;last,n,stage,retained=Int(a["pieces"]),
                free=length(next.pieces),peak,k))
            f,next=next,f
        end
    end
    results,ratios
end

function direct_energy(g,p,projection,i,k,points;ramp=nothing)
    n=length(g.volume)
    energy=outgoing=inward=0.
    top=0
    for j in 1:k
        top+=n-j+1
        zones=vcat(n:-1:j,j:n)
        lengths=[g.length[top-(n-u)] for u in zones]
        a=n-k+1
        b=n-j+1+k-j+1
        L=lengths[a]
        for pos in (a,b)
            mean=0.
            for (fraction,weight) in points
                mean+=weight*trace(p.χ,p.q,p.h,i,p.h[i],zones,lengths,pos,fraction*L;
                                  slabs_per_column=1,projection,ramp)
            end
            contribution=g.area[j]*L*mean/g.volume[k]
            if pos==a
                inward+=contribution
            else
                outgoing+=contribution
            end
            energy+=contribution
        end
    end
    (;energy,inward,outgoing)
end

# Double the time for which the final coefficients are held, keeping
# the two original projection times and factors. This moves one
# material discontinuity without changing a gas or radiation state.
function earlier_endpoint(p,projection,i)
    @assert p.h[i-1]>p.h[i]>0
    h=vcat(p.h[1:i-2],p.h[i-1]-p.h[i],p.h[i],p.h[i])
    source=[1:i-1;i;i]
    chi=p.χ[:,source]
    q=p.q[:,source]
    ratio=hcat(projection.ratio[:,1:i-2],zeros(size(q,1)),projection.ratio[:,i-1:i])
    (;χ=chi,q,h),(;ratio,projection.bath)
end

function source_record(folder,last,seed,ratios)
    packet=bundle(folder,last)
    p=(;χ=packet["χ"],q=packet["q"],h=packet["h"])
    pre=length(seed["h"])
    @assert length(p.h)==pre+length(ratios)
    for key in ("χ","q")
        @assert packet[key][:,1:pre]==seed[key]
    end
    @assert p.h[1:pre]==seed["h"] && packet["bath"]==seed["bath"]
    ratio=hcat(zeros(size(p.q,1),pre),ratios...)
    projection=(;ratio,bath=seed["bath"])
    @assert minimum(ratio)>-1
    p,projection,pre
end

function reference(folder,last,seed,initial,targets,out,panels)
    g=initial.grid
    free,ratios=replay_free(initial,folder,last,joinpath(out,"capacity.csv"))
    p,projection,pre=source_record(folder,last,seed,ratios)
    parts=div(last-230,4)
    r=h5read(joinpath(folder,"step-231.h5"),"r")
    for (step,k,coarse) in targets
        n=230+(step-230)*parts
        idx=2*(n-230)
        i=pre+idx
        a=h5open(read,joinpath(folder,"step-$n.h5"))["2"]
        @assert a["h"]==p.h[i] && a["q"]==p.q[:,i] && a["χ"]==p.χ[:,i]
        saved=a["energy"][k]
        @assert iszero(a["shift"][k])
        if parts==2coarse
            changed,jumps=earlier_endpoint(p,projection,i)
        end
        for count in panels
            x=direct_energy(g,p,projection,i,k,samples(count))
            scale=x.energy+projection.bath
            @assert scale>0
            Experiment.append_row(joinpath(out,"quadrature.csv"),
                (;step,parts,k,count,saved,uncapped=free[idx][k],bath=projection.bath,
                  x.energy,x.inward,x.outgoing,relative=(saved-x.energy)/scale))
            if parts==2coarse
                trial=direct_energy(g,changed,jumps,i+1,k,samples(count))
                Experiment.append_row(joinpath(out,"duration.csv"),
                    (;step,parts,k,count,inner=r[k],outer=r[k+1],length=p.h[i],
                      extended=trial.energy,change=trial.energy-x.energy))
            end
        end
    end
end

function peak_targets(mixed)
    targets=Tuple{Int,Int,Int}[]
    for row in readlines(joinpath(mixed,"quarter-check","compared","radiation.csv"))[2:end]
        step,coarse,k=parse.(Int,split(row,',')[1:3])
        push!(targets,(step,k,coarse))
    end
    @assert length(targets)==8 && allunique(targets)
    targets
end

function run(parent,mixed,out,panels)
    @assert Threads.nthreads()==1 && issorted(panels) && minimum(panels)>0
    # Check both limits of the affine jump and a ray crossing two shells
    # during one time interval. A rescaling must not apply twice.
    projection=(ratio=[0.25 0.5; 0.25 0.5],bath=2.)
    function probe(t)
        trace(zeros(2,2),[1. 0.;1. 0.],[1.,1.],2,t,[1,2],[2.,0.5],2,0.5;
              slabs_per_column=1,projection)
    end
    @assert probe(1.)==(2+1)*1.25*1.5-2 && probe(0.75)==(2+1)*1.25-2
    targets=peak_targets(mixed)
    seed=bundle(parent,230)
    @assert !haskey(seed,"shift")
    r=h5read(joinpath(mixed,"leg","step-231.h5"),"r")
    initial=initial_field(seed,Rays.geometry(r).disk)
    mkdir(out)
    for (dir,last) in (("leg",234),("half",238),("quarter",246))
        @assert h5read(joinpath(mixed,dir,"step-231.h5"),"r")==r
        reference(joinpath(mixed,dir),last,seed,initial,targets,out,panels)
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && run(ARGS[1:3]...,parse.(Int,ARGS[4:end]))
