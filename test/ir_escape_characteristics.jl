# Compare the existing finite-speed characteristic sweep on the same
# sampled medium. The last flux is a mean over the final substep.
include("ir_escape_sweep.jl")
include("../scripts/ir_characteristics.jl")
import .Characteristics as CT

function pulse_check(n)
    g=Rays.disk([0.,.75])
    @assert only(g.length)==.5
    old,current=CT.Field(g),CT.Field(g)
    escaped=0.
    for j in 1:2n
        CT.advance!(current,old,g,[0.],[0.],1/n,0.;boundary=Float64(j<=n÷4),projection=Val(:moment))
        CT.reduce_history!(current,4)
        # The stored face power subtracts the incoming pulse.
        v=current.power_c[end]/only(g.area)+Float64(j<=n÷4)
        @assert v==Float64(n<j<=n+n÷4)
        escaped+=v/n
        old,current=current,old
    end
    @assert escaped==.25
end

function lightcone(data,r,bath,n,capacity,cut,reserve)
    g=Rays.disk(r)
    parent=collect(1:length(g.volume))
    old,current=CT.Field(g),CT.Field(g)
    peak=widest=extra=0
    low=bath
    defect=0.
    for (a,b) in zip(data,data[2:end])
        h=C_LIGHT*(((b.time-a.time)+(b.lo-a.lo))/n)
        for j in 1:n
            chi,q=escape_source(a,b,(j-.5)/n,cut,parent)
            CT.advance!(current,old,g,chi,q,h,bath;projection=Val(:moment))
            try
                CT.reduce_history!(current,capacity;reserve_fronts=reserve)
            catch error
                error isa ErrorException && error.msg=="Insufficient capacity to preserve dark intervals" || rethrow()
                return (;flux=missing,peak,low,defect,capacity_failure=a.step,widest,extra)
            end
            peak=max(peak,length(current.pieces))
            start=spill=0
            for stop in current.ends
                count=stop-start
                widest=max(widest,count)
                spill+=max(0,count-capacity)
                if count>capacity
                    @assert reserve
                    for u in start+1:stop-1
                        @assert CT.dark(current.pieces[u])!=CT.dark(current.pieces[u+1])
                    end
                end
                start=stop
            end
            extra=max(extra,spill)
            for p in current.pieces
                low=min(low,bath+p.mean-abs(p.half))
            end
            for k in eachindex(q)
                v=g.volume[k]
                stored=v*current.energy[k]
                prior=v*old.energy[k]
                emitted=v*h*q[k]
                removed=v*h*chi[k]*current.average[k]
                left=h*current.power_c[k]
                right=h*current.power_c[k+1]
                scale=v*bath+abs(stored)+abs(prior)+abs(left)+abs(right)+abs(emitted)+abs(removed)
                defect=max(defect,abs((stored-prior)+(right-left)+(removed-emitted))/scale)
            end
            old,current=current,old
        end
    end
    @assert low>=0 && isfinite(defect)
    (;flux=C_LIGHT*old.power_c[end]/(4*sum(g.area)),peak,low,defect,capacity_failure=missing,widest,extra)
end

function compare_lightcones(path,out)
    @assert !ispath(out)
    data,r,bath=escape_inputs(path)
    for n in (8,32,128,512)
        pulse_check(n)
    end
    open(out,"w") do io
        println(io,"capacity,steps,cut,reserve,flux,peak,low,defect,capacity_failure,widest,extra,seconds,bytes")
        for capacity in (2,4,8,16), n in (1,2,4), (cut,reserve) in ((false,false),(true,false),(true,true))
            (capacity==2 && n!=1 || capacity==16 && n!=4) && continue
            result=@timed lightcone(data,r,bath,n,capacity,cut,reserve)
            (;flux,peak,low,defect,capacity_failure,widest,extra)=result.value
            println(io,join((capacity,n,Int(cut),Int(reserve),flux,peak,low,defect,capacity_failure,
                widest,extra,result.time,result.bytes),','))
            flush(io)
        end
    end
end

compare_lightcones(ARGS...)
