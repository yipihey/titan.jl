# Replay only the cone of outward rays from the last matched IR face.
# The archived exterior sources stay identical across all comparisons.
include("ir_exterior_front.jl")

function slabs(source,input,r,edge)
    records=numeric_table(input)
    medium=filter(m->m["parts"]==4,numeric_table(joinpath(source,"medium.csv")))
    nz=length(r)-1
    @assert length(records)==8*(edge-1) && length(medium)==8*nz
    bath=first(records)["bath"]
    schedule=map(1:8) do s
        rays=records[(s-1)*(edge-1)+1:s*(edge-1)]
        cells=medium[(s-1)*nz+1:s*nz]
        key=(cld(s,2),isodd(s) ? 0.5 : 1.)
        dt=first(rays)["seconds"]
        @assert dt>0 && all((a["seq"],a["theta"])==key for a in Iterators.flatten((rays,cells)))
        @assert all((a["ray"],a["face"],a["bath"],a["seconds"])==(i,edge,bath,dt)
                    for (i,a) in enumerate(rays))
        @assert all(a["k"]==k && a["r"]==r[k+1] && a["chi"]>=0
                    for (k,a) in enumerate(cells))
        @assert all(a["jump"]==0 && a["tie"]==1 for a in cells[edge:end])
        (;h=C_LIGHT*dt,chi=[a["chi"] for a in cells],emit=[a["emit"] for a in cells],
          incident=[a["total"]-bath for a in rays])
    end
    bath,schedule
end

function measure(file,r,edge,bath,seed,schedule,mode,capacity,parts)
    g=Rays.disk(r)
    total=sum(a->a.h,schedule)
    weight=g.area[1:edge-1]/(pi*r[edge]^2)
    initial=sum(weight[i]*g.length[idx]*seed(idx)/total for i in 1:edge-1
                for idx in (g.offset[i]+edge):(g.offset[i]+length(r)-1))
    injected=emitted=escaped=0.
    average=zeros(length(r)-1)
    peak=0
    function observe(s,stage,endpoint,current,inventory,absorbed)
        a=schedule[s]
        incoming=sum(weight.*a.incident)
        injected+=incoming*a.h/total
        escaped+=last(stage)*a.h/total
        emitted+=sum(weight[i]*g.length[g.offset[i]+k]*a.emit[k]*a.h/total
                     for i in 1:edge-1 for k in edge:length(a.chi))
        average .+= stage ./ parts
        peak=max(peak,length(current.pieces))
        s%parts==0 || return
        # Integrate the *reduced* field independently of the edge sweep.
        stored=0.
        id=pos=0
        for i in 1:edge-1, k in edge:length(a.chi)
            id+=1
            start=CT.origin
            for j in pos+1:current.ends[id]
                p=current.pieces[j]
                @assert p.stop>start && bath+p.mean>=abs(p.half)
                stored+=weight[i]*CT.span(p.stop,start)*p.mean/total
                start=p.stop
            end
            @assert start==(g.length[g.offset[i]+k],0.)
            pos=current.ends[id]
        end
        balance=stored-initial+escaped-injected+absorbed-emitted
        scale=abs(stored)+abs(initial)+abs(escaped)+abs(injected)+abs(absorbed)+abs(emitted)
        for k in edge:length(stage)
            println(file,join((mode,capacity,s÷parts,k+1,incoming,average[k],endpoint[k],peak,
                               stored-inventory,balance,scale),','))
        end
        fill!(average,0.)
        peak=0
    end
    propagate(r,edge,total,schedule,bath,seed,capacity;observe)
end

function illuminated(checkpoint,source,input,output,subdivisions="1")
    st,_=Titan.load_checkpoint(checkpoint)
    r,_,edge,_=material(source)
    @assert r==st.r && !ispath(output)
    bath,schedule=slabs(source,input,r,edge)
    # Keep all prescribed stage values fixed. Only the number of
    # intermediate projections and reductions changes.
    parts=parse(Int,subdivisions)
    @assert parts>0
    schedule=[merge(a,(;h=a.h/parts)) for a in schedule for _ in 1:parts]
    seed(i)=st.ir_history[i,2]+st.ir_history[i,4]
    baseline=first(schedule).incident
    fixed=[merge(a,(;incident=baseline)) for a in schedule]
    delta=[merge(a,(;incident=a.incident-baseline,emit=zeros(st.nz))) for a in schedule]
    # An offset permits signed contrast in the existing physical intensity
    # limiter. The difference equation has no emission and no gain.
    offset=maximum(a->maximum(abs,a.incident),delta)
    @assert offset>0
    open(output,"w") do f
        println(f,"mode,cap,stage,face,incoming,mean,last,pieces,projection,balance,scale")
        for cap in (0,2,4,8,16)
            measure(f,r,edge,bath,seed,schedule,"variable",cap,parts)
            measure(f,r,edge,bath,seed,fixed,"fixed",cap,parts)
            measure(f,r,edge,offset,i->0.,delta,"delta",cap,parts)
            measure(f,r,edge,2offset,i->0.,delta,"double",cap,parts)
        end
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    illuminated(ARGS...)
end
