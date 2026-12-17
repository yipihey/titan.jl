# Offline replay. Reconstruct the weighted GMRES residual after every
# rotation from the Arnoldi basis. Keep the solver and its workspaces intact.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
include("../scripts/cloud_gas_rows.jl")
using LinearAlgebra: BLAS

const call_id=Ref(0)
const current=Ref(0)
const traces=NamedTuple[]
const calls=NamedTuple[]
const choose=Ref(false)
const selected=Ref(3)
const first_check=Ref(true)
const choices=NamedTuple[]

function labels(L)
    names=["radius","mass","u","rho","gas"]
    for g in 1:L.ng
        push!(names,"E$g","F$g")
    end
    append!(names,["x$j" for j in 1:L.ns])
    append!(names,["Y$j" for j in 1:L.ny])
    L.iw>0 && push!(names,"w")
    @assert length(names)==L.neqn
    names
end

function record_residual(nk,L,k,relative)
    # With Q_k ... Q_1 H triangular, the normalized residual is
    # Q_1' ... Q_k' e_(k+1) in the original Krylov coordinates.
    v=zeros(nk.n)
    a=1.
    for j in k:-1:1
        @views v .+= (a*nk.cs[j]).*nk.V[:,j+1]
        a*=-nk.sn[j]
    end
    @views v .+= a.*nk.V[:,1]
    v .*= nk.ωe
    v .*= v
    names=labels(L)
    energy=vec(sum(reshape(v,L.neqn,:);dims=2))
    norm2=sum(energy)
    @assert isfinite(norm2) && norm2>0
    i=argmax(v)
    push!(traces,(;step=current[],id=call_id[],k,relative,norm2,
        peak=names[mod1(i,L.neqn)],location=cld(i,L.neqn),fraction=v[i]/norm2,
        family=names[argmax(energy)],share=maximum(energy)/norm2,
        NamedTuple{Tuple(Symbol.(names))}(energy./norm2)...))
end

function install_trace(root)
    file,body=source_function(root,"solver/GMRES.jl","_gmres_solve!";
        supported=("e331490899eeee2c8832d0b5d9a9e50e910c46ca5f3795a5c8b00b31cf2b7995",))
    for (line,extra) in (
        ("g[1] = β", "Main.call_id[] += 1; Main.record_residual(nk,L,0,1.)"),
        ("relres = abs(g[k + 1]) / β", "Main.record_residual(nk,L,k,relres)"),
        ("direct = sqrt(dotω(w, w)) / β", "Main.finish_trace(θ,dt,rtol,angular,precond_scale,row_precond_scale,k_used,relres,direct); Main.pick_group(w,ωe,L,direct,rtol)"),
        ("# Back-solve upper triangular",nothing))
        @assert count(line,body)==1
        if isnothing(extra)
            body=replace(body,line=>"angular === nothing && Main.finish_trace(θ,dt,rtol,angular,precond_scale,row_precond_scale,k_used,relres,NaN)\n"*line)
        else
            body=replace(body,line=>line*"\n"*extra)
        end
    end
    Base.include_string(Titan.NewtonKrylov,body,file)
end

function pick_group(w,weights,L,direct,rtol)
    choose[] && first_check[] || return
    first_check[]=false
    power=vec(sum(reshape((weights.*w).^2,L.neqn,:);dims=2))
    leader=argmax(power)
    if direct<=rtol && leader==Titan.Residuals.idx_F(L,2)
        selected[]=2
    end
    push!(choices,(;step=current[],id=call_id[],family=labels(L)[leader],
                     fraction=power[leader]/sum(power),group=selected[]))
end

function finish_trace(theta,dt,rtol,angular,pre,row,k,estimate,direct)
    push!(calls,(;step=current[],id=call_id[],theta,dt,rtol,corrected=angular!==nothing,
        column_reuse=pre!==nothing,row_reuse=row!==nothing,k,estimate,direct))
end

# Reuse the LW derivative construction for the adjacent Bezier group.
# Only the right preconditioner changes. Keep the original Jacobian
# products, metric, direct residual check, fallback and stopping rules.
function test_second_group(root)
    file,body=source_function(root,"solver/LWResponse.jl","_lw_response";
        supported=("a2afbabdf2b6ead7d374207d7057dc2df34635b302a69031fe67b5790af93de7",))
    @assert count("g = 3",body)==1
    Base.include_string(Titan.NewtonKrylov,replace(body,"g = 3"=>"g = Main.selected[]"),file)
end

function replay(mode,lit,root,out,steps...)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    cfg=Titan.load_config(joinpath(root,"config.toml"))
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    @assert cfg.solver.precond_lw && cfg.radiation.reconstruct_ir
    mkdir(out)
    for arg in steps
        control=mode==:control || startswith(arg,"control-")
        i=parse(Int,replace(arg,"control-"=>""))
        choose[]=mode==:choose && !control
        first_check[]=true
        selected[]=mode==:second ? 2 : 3
        current[]=i
        state=archived_cloud_state(root,cfg,i-1)
        target=archived_cloud_state(root,cfg,i)
        dir=mkdir(joinpath(out,arg))
        advance_window(lit,root,dir,state,cfg,bc,[_clock(target)],_->control)
        @assert state.step==i && _clock(state)==_clock(target)
        control && @assert isequal(state,target)
        for (name,rows) in (("calls",calls),("residuals",traces),("choices",choices))
            for row in rows
                Experiment.append_row(joinpath(out,name*".csv"),row)
            end
            empty!(rows)
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    @assert Base.isprecompiled(Base.PkgId(Titan))
    mode=first(ARGS)=="--group2" ? :second : first(ARGS)=="--choose" ? :choose : :control
    mode==:control || popfirst!(ARGS)
    install_trace(ARGS[2])
    mode==:control || test_second_group(ARGS[2])
    Base.invokelatest(replay,mode,ARGS...)
end
