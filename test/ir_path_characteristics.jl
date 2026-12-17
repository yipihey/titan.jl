# Use the existing time-resolved ray solver on exactly the same constant
# initial segment profiles as the prescribed TR-BDF2 experiment.
include("ir_schedule.jl")
include("../scripts/ir_characteristics.jl")
const CT=Characteristics

function load_history(g,history)
    f=CT.Field(g)
    n=length(g.volume)
    top=id=0
    for j in 1:n
        top+=n-j+1
        for (d,order) in ((1,n:-1:j),(2,j:n)), k in order
            idx=top-(n-k)
            id+=1
            @assert f.ends[id]==id && f.pieces[id].stop==(g.length[idx],0.)
            f.pieces[id]=CT.Piece((g.length[idx],0.),history[idx,d]+history[idx,d+2],0.)
        end
    end
    @assert id==length(f.pieces)
    f.energy.=Rays.moments!(Rays.field(g,history),g)
    f
end

function projection_gap(field,bath)
    g=field.grid
    stored=zero(field.energy)
    n=length(stored)
    first=1
    id=0
    for j in 1:n
        for order in (n:-1:j,j:n), k in order
            id+=1
            start=CT.origin
            integral=0.
            for i in first:field.ends[id]
                p=field.pieces[i]
                @assert start<p.stop && bath+p.mean>=abs(p.half)
                integral+=CT.span(p.stop,start)*p.mean
                start=p.stop
            end
            stored[k]+=integral*g.area[j]
            first=field.ends[id]+1
        end
    end
    @assert first==length(field.pieces)+1
    maximum(abs.((stored./g.volume.-field.energy)./(bath.+field.energy)))
end

reduce_profile!(field,capacity::Int)=CT.reduce_history!(field,capacity)

function transport(initial,chi,q,bath,steps,bins,projection,capacity)
    g=initial.grid
    old=initial
    spare=CT.Field(g)
    next=CT.Field(g)
    integrated=zero(old.power_c)
    peak=0.
    gap=0.
    before=0
    minimum_I=Inf
    for dt in steps, _ in 1:bins
        h=C_LIGHT*(dt/bins)
        CT.advance!(next,old,g,chi,q,h,bath;projection)
        for p in next.pieces
            minimum_I=min(minimum_I,bath+p.mean-abs(p.half))
        end
        for k in eachindex(chi)
            v=g.volume[k]
            a,b=v*next.energy[k],v*old.energy[k]
            r,l=h*next.power_c[k+1],h*next.power_c[k]
            emit,absorbed=v*h*q[k],v*h*chi[k]*next.average[k]
            scale=abs(a)+abs(b)+abs(r)+abs(l)+abs(emit)+abs(absorbed)
            defect=(a-b)+(r-l)-(emit-absorbed)
            peak=max(peak,iszero(scale) ? 0. : abs(defect)/scale)
        end
        @. integrated+=next.power_c*(dt/bins)
        before=max(before,length(next.pieces))
        if capacity!==0
            reduce_profile!(next,capacity)
            gap=max(gap,projection_gap(next,bath))
        end
        old,next=next,old===initial ? spare : old
    end
    (;mean=integrated/sum(steps),peak,minimum_I,pieces=length(old.pieces),before,gap)
end

function characteristics(lit,root,out)
    (;s,geo,χ,q,bath,control,paired)=schedule_inputs(lit,root)
    initial=load_history(geo.disk,s.ir_history)
    mkdir(out)
    for capacity in (0,2,4,8,16,32,64), (schedule,times) in ((:direct,control),(:matched,paired)), bins in (1,8,32,64)
        t=@timed transport(initial,χ,q,bath,times,bins,Val(:moment),capacity)
        (;mean,peak,minimum_I,pieces,before,gap)=t.value
        for k in 1:s.nz
            mean_flux=C_LIGHT*mean[k+1]/face_area(s.r[k+1],true)
            piece_bytes=sizeof(CT.Piece{Float64})*pieces
            Experiment.append_row(joinpath(out,"transport.csv"),(;schedule,bins,k,mean_flux,peak,minimum_I,
                                  pieces,capacity,before,gap,piece_bytes))
        end
        println((;capacity,schedule,bins,peak,gap,pieces,t.time,t.bytes))
        flush(stdout)
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && characteristics(ARGS...)
