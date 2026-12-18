# Replay the same prescribed histories as ir_escape_sweep.jl. No
# correction for a moment solve, no new physical sources or timestep rules.
include("ir_escape_sweep.jl")
include("../scripts/ir_spatial.jl")

mutable struct Audit
    count::Int
    outside::Int
    failed::Int
    tr_bad::Int
    retries::Int
    bad_steps::Int
    margin::Float64
    residual::Float64
end
Audit()=Audit(0,0,0,0,0,0,Inf,0.)

function advance_spatial!(out,grid,prior,chi,q,h,bath,audit,project)
    n=length(chi)
    flux=0.
    for j in eachindex(grid.turn)
        P=0.
        for (d,span) in ((1,n:-1:grid.turn[j]),(2,grid.turn[j]:n)), k in span
            i=grid.offset[j]+k
            L=grid.length[i]
            x,y,Q=chi[k]*L,L/h,q[k]*L
            m0,a0=prior[i,d],prior[i,d+2]
            O,m,a=SpatialIR.raw(P,Q,m0,a0,x,y)
            audit.count+=1
            if min(O,m-abs(a)/3) < -bath
                audit.outside+=1
                if project
                    trial=SpatialIR.feasible(P,Q,m0,a0,x,y,bath,O)
                    if isnothing(trial)
                        audit.failed+=1 # keep counting failures of the raw sweep
                    else
                        O,m,a=trial
                    end
                end
            end
            audit.margin=min(audit.margin,bath+min(O,m-abs(a)/3))
            e=O-P-Q+x*m+y*(m-m0)
            l=O+P-2m+(x*a+y*(a-a0))/3
            # The variation can underflow in a dark ray. Include one
            # incident bath intensity in the absolute roundoff scale.
            scale=bath+abs(O)+abs(P)+abs(Q)+2abs(m)+(x+y)*(abs(m)+abs(a)/3)+y*(abs(m0)+abs(a0)/3)
            audit.residual=max(audit.residual,max(abs(e),abs(l))/scale)
            out[i,d]=m
            out[i,d+2]=a
            P=O
        end
        flux+=P*grid.area[j]
    end
    C_LIGHT*flux/(4*sum(grid.area))
end

function spatial_sweep(data,r,bath,pieces,steps,cut,project,method;replay=Tuple{Int,Int}[])
    grid,parent=escape_grid(r,pieces)
    old=zeros(length(grid.length),4)
    stage,tr,bdf=similar(old),similar(old),similar(old)
    audit=Audit()
    trial=Audit()
    schedule=Tuple{Int,Int}[]
    flux=0.
    for (a,b) in zip(data,data[2:end])
        dt=((b.time-a.time)+(b.lo-a.lo))/steps
        function advance(h,prior,t,stats)
            chi,q=escape_source(a,b,t,cut,parent)
            advance_spatial!(stage,grid,prior,chi,q,C_LIGHT*h,bath,stats,project)
        end
        for j in 1:steps
            if method==:be || (a.step,j) in replay
                flux=advance(dt,old,j/steps,audit)
            else
                trial.margin=Inf
                trial.tr_bad=trial.failed=trial.count=trial.outside=0
                trial.residual=0.
                advance(dt*GAMMA/2,old,(j-1+GAMMA/2)/steps,trial)
                @. tr=2*stage-old
                for d in 1:2,i in axes(tr,1)
                    trial.tr_bad+=tr[i,d]+bath < abs(tr[i,d+2])/3
                end
                @. bdf=tr+B_BDF*(tr-old)
                flux=advance(dt*C2,bdf,j/steps,trial)
                bad=trial.margin<0 || trial.tr_bad>0 || trial.failed>0
                audit.bad_steps+=bad
                if method==:retry && bad
                    audit.retries+=1
                    push!(schedule,(a.step,j))
                    flux=advance(dt,old,j/steps,audit)
                else
                    audit.count+=trial.count
                    audit.outside+=trial.outside
                    audit.failed+=trial.failed
                    audit.tr_bad+=trial.tr_bad
                    audit.margin=min(audit.margin,trial.margin)
                    audit.residual=max(audit.residual,trial.residual)
                end
            end
            copyto!(old,stage)
        end
    end
    @assert isfinite(flux) && isfinite(audit.margin) && isfinite(audit.residual)
    (;segments=length(grid.length),flux,audit,schedule)
end

function experiment(path,out)
    data,r,bath=escape_inputs(path)
    @assert !ispath(out)
    open(out,"w") do io
        println(io,"pieces,steps,method,project,cut,segments,flux,count,outside,failed,tr_bad,retries,bad_steps,margin,residual,matched_flux,be_intervals,seconds,bytes")
        for p in (1,4,16), n in (1,2,4), method in (:tr,:be,:retry), project in (false,true), cut in (false,true)
            p>1 && (method!=:tr || cut || project) && continue
            trial=@timed spatial_sweep(data,r,bath,p,n,cut,project,method)
            (;segments,flux,audit,schedule)=trial.value
            matched=if !isempty(schedule)
                @assert cut
                control=spatial_sweep(data,r,bath,p,n,false,project,:tr;replay=schedule)
                @assert control.audit.bad_steps==0
                control.flux
            else
                missing
            end
            times=join(("$i.$j" for (i,j) in schedule)," ")
            println(io,join((p,n,method,Int(project),Int(cut),segments,flux,audit.count,audit.outside,
                audit.failed,audit.tr_bad,audit.retries,audit.bad_steps,audit.margin,audit.residual,
                matched,times,trial.time,trial.bytes),','))
            flush(io)
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && experiment(ARGS...)
