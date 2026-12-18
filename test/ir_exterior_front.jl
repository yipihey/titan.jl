# The same prescribed illumination using Titan's diagnostic characteristics.
include("ir_exterior_step.jl")
include("../scripts/ir_characteristics.jl")
import .Characteristics as CT

function front(r,chi,edge,duration,n,capacity)
    total=C_LIGHT*duration
    slab=(;h=total/n,chi,emit=zeros(length(chi)),incident=ones(edge-1))
    propagate(r,edge,total,fill(slab,n),1.,idx->0.,capacity)
end

# Follow only outward paths through the selected face, in sweep order.
# Means are normalized to the projected area of that face.
function propagate(r,edge,total,schedule,bath,seed,capacity;observe=nothing)
    g=Rays.disk(r)
    nz=length(r)-1
    old,current=CT.Field(g),CT.Field(g)
    empty!(old.pieces)
    empty!(old.ends)
    for i in 1:edge-1, k in edge:nz
        idx=g.offset[i]+k
        CT.uniform!(old.pieces,g.length[idx],seed(idx),Inf)
        push!(old.ends,length(old.pieces))
    end
    segments=length(old.ends)
    mean=zeros(nz)
    stage=zeros(nz)
    endpoint=similar(mean)
    inventory=absorbed=tail=0.
    peak=segments
    maxpieces=1
    for (s,slab) in enumerate(schedule)
        (;h,chi,emit,incident)=slab
        empty!(current.pieces)
        empty!(current.ends)
        left,right=current.left,current.right
        pos=id=0
        inventory=0.
        fill!(endpoint,0.)
        fill!(stage,0.)
        for i in 1:edge-1
            empty!(left)
            CT.uniform!(left,h,incident[i],Inf)
            weight=g.area[i]/(pi*r[edge]^2)
            for k in edge:nz
                id+=1
                L=g.length[g.offset[i]+k]
                input=view(old.pieces,pos+1:old.ends[id])
                E,P,J,_=CT.rectangle!(current.pieces,right,input,left,L,h,chi[k],
                                      emit[k],bath,Val(:moment))
                pos=old.ends[id]
                push!(current.ends,length(current.pieces))
                inventory+=weight*E/total
                absorbed,err=Titan.State.time_sum(absorbed,weight*chi[k]*J/total)
                tail+=err
                mean[k]+=weight*P/total
                stage[k]+=weight*P/h
                endpoint[k]+=weight*(last(right).mean+last(right).half)
                left,right=right,left
            end
        end
        @assert id==segments && pos==length(old.pieces)
        capacity>0 && CT.reduce_history!(current,capacity)
        peak=max(peak,length(current.pieces))
        maxpieces=max(maxpieces,maximum(diff(vcat(0,current.ends))))
        if observe!==nothing
            observe(s,stage,endpoint,current,inventory,absorbed+tail)
        end
        old,current=current,old
    end
    (;mean,endpoint,inventory,absorbed=absorbed+tail,segments,peak,maxpieces)
end

function fronts(source,output)
    r,chi,edge,duration=material(source)
    @assert !ispath(output)
    open(output,"w") do file
        println(file,"source,seconds,capacity,steps,face,mean,last,stored,absorbed,segments,peak,maxpieces")
        # Two linear pieces can separate a dark region from a single
        # illuminated region. Zero denotes the unreduced comparison.
        for cap in (0,2), steps in (1,2,4,8,16,32,64)
            v=front(r,chi,edge,duration,steps,cap)
            for k in edge:length(chi)
                println(file,join((edge,duration,cap,steps,k+1,v.mean[k],v.endpoint[k],
                    v.inventory,v.absorbed,v.segments,v.peak,v.maxpieces),','))
            end
        end
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    fronts(ARGS...)
end
