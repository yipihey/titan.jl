# Replay accepted first-pass Newton traces offline. A rejected proposal
# cannot be diagnosed from the leading row of the accepted iterate alone.
include("ion_mesh.jl")

function search_merit(s,dt)
    t=s.t
    lw=maximum(k->abs(t.raw[14,k]/t.scale[14,k]),eachindex(t.states))
    other=maximum(i->i[1]==14 ? 0. : abs(t.raw[i]/t.scale[i]),CartesianIndices(t.raw))
    helium,zone=findmax(k->abs(Moving.TR.helium_direction(t.states[k],s.a[k].history[10],dt).raw[10]),
                        eachindex(t.states))
    rest=max(s.force,helium,other)
    @assert max(rest,lw)==s.merit
    (;lw,other,rest,helium,zone)
end

function probe_search(base,old,dt,folder,label,j,out)
    s=Moving.initial_trial(base,old,dt,old)
    lines=readlines(joinpath(folder,"step-$j","newton.csv"))
    header=Tuple(Symbol.(split(first(lines),',')))
    tol=1e-8
    converged(x)=x.force<=tol && Transport.accepted(x.t,x.a,tol,0.) && Moving.inventory_error(x.t)<=64eps()
    iter=rejected=0
    for line in lines[2:end]
        a=NamedTuple{header}(Tuple(parse.(Float64,split(line,','))))
        a.pass==1 || break
        now=search_merit(s,dt)
        @assert (a.iter,a.dt,a.score,a.merit,a.other,a.force,a.row,a.k,a.u,a.T)==
            (iter,dt,s.score,s.merit,now.other,s.force,s.where[1],s.where[2],s.u[2],s.t.states[1].T) (j,iter)
        converged(s) && return (;s,iter,rejected)
        A,b=Moving.tangent(base,old,dt,s)
        change=reshape(A\b,Moving.B,:)
        factor=1.
        while true
            @assert factor>0
            trial=Moving.proposal(base,old,dt,s,change,factor,true,tol,converged)
            found=!isnothing(trial)
            check=found ? search_merit(trial,dt) : nothing
            accepted=found && (trial.merit<s.merit || converged(trial))
            Experiment.append_row(out,(;label,j,dt,iter,factor,row=s.where[1],k=s.where[2],
                now.lw,now.rest,found,trial_lw=found ? check.lw : NaN,
                trial_rest=found ? check.rest : NaN,trial_helium=found ? check.helium : NaN,
                helium_zone=found ? check.zone : 0,trial_row=found ? trial.where[1] : 0,accepted))
            if accepted
                s=trial
                break
            end
            rejected+=1
            factor/=2
        end
        iter+=1
    end
    error("Missing terminal iterate")
end

function search_history(source,boundary,tables,control,flash,mesh,out;visit=probe_search)
    ispath(out) && error("Choose a fresh output file")
    model,initial,cfg,_=clock_seed(source,boundary,tables,260)
    @assert cfg.radiation.edges_ev[1:2]==[0.7551,11.2] && model.cells[1].pt.g_lw==3
    for (label,folder,parts,steps) in ((:base,control,1,(1,42,100,123)),(:pulse,flash,1,(1,)),
                                      (:t2,joinpath(mesh,"t2"),2,(1,2,39,154,277,278,280,322)),
                                      (:t4,joinpath(mesh,"t4"),4,(1,2,42,43,187,370)))
        grid,start=subdivide(model,initial,parts,true)
        path(i)=joinpath(folder,"step-$i","checkpoint")
        contract=TOML.parsefile(joinpath(path(1),"latest.toml"))["contract"]
        @assert contract["inputs"]==[Experiment.digest(joinpath(source,"checkpoint-260/stream.h5"))]
        point(i)=IonCheckpoint.read_checkpoint(path(i),contract)
        for j in steps
            final=point(j)
            @assert final.mass==grid.mass
            if j==1
                old=start
                if label==:pulse
                    @assert contract["flash"]["exposure"]==0.1 && !contract["reuse_tangent"]
                    E=copy(initial.E)
                    E[3,:].+=contract["flash"]["added"]
                    old=merge(initial,(;E))
                end
                held=zeros(length(grid.mass))
            else
                prev=point(j-1)
                old=prev.state
                held=prev.held
            end
            visit(merge(grid,(linepower=held,)),old,final.dt,folder,label,j,out)
            println((;label,j))
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && search_history(ARGS...)
