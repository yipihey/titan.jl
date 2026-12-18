# Inspect one more local correction on a copy of each converged stage.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
using SHA: sha256
using LinearAlgebra: BLAS
const TS = Titan.Trbdf2
const stages = NamedTuple[]
const rows = NamedTuple[]
const all_shells = first(ARGS)=="--all-shells"
all_shells && popfirst!(ARGS)

function observe_trial(st,old,nk,cfg,bc,L,dt,θ,sink,status)
    check = nk.step_check
    @assert check !== nothing
    tol = cfg.solver.newton_tol
    trial = copy(st)
    # In this pinned routine only, the bit vector controls which
    # passing separate gas rows to skip. All equation choices in the
    # real residuals and all acceptance tests are unchanged.
    eligible = all_shells ? trues(st.nz) : check.combined
    change = TS._thermal_proposal!(trial,L,dt,θ,sink[:residual],sink[:dm],sink[:cs],
        sink[:kap_E],eligible,nk.floor_mask,tol,tol-status.dmax)
    scratch = copy(nk.R_try)
    tested = try
        TS._check_thermal_trial!(copy(st),trial,old,nk,cfg,bc,L,dt,θ,sink,status,check,change)
    finally
        copyto!(nk.R_try,scratch)
    end
    after = isnothing(tested) ? TS._line_snapshot(trial,old,cfg,bc,L,dt,θ,nothing) : first(tested)
    sumabs(s) = TS._radiation_residual_sum(s[:residual],L,st.nz)
    j = length(stages)+1
    gas = TS._held_gas_closed(after,L,dt,tol)
    same = after[:rad_therm]==check.combined==sink[:rad_therm]
    push!(stages,(;j,θ,dt,change,room=tol-status.dmax,same,gas,passed=(!isnothing(tested) && same),
                   initial=sumabs(sink),proposed=sumabs(after)))
    for k in 1:st.nz, g in 1:L.ng
        i = (k-1)*L.neqn + TS.idx_E(L,g)
        push!(rows,(;j,k,g,combined=check.combined[k],masked=nk.floor_mask[i],
                initial=sink[:residual][i],proposed=after[:residual][i],
                shift=(trial.E[g,k]-st.E[g,k])+(trial.E_lo[g,k]-st.E_lo[g,k])))
    end
end

function install_probe(;apply=false)
    closure = joinpath(pkgdir(Titan),"src","solver","ThermalClosure.jl")
    @assert bytes2hex(sha256(read(closure)))=="c76f263f433caaa444891b3e95f785dc12573d49e8ba7ceb09fabd251ce02ca6"
    file = joinpath(pkgdir(Titan),"src","solver","H2Coupling.jl")
    source = read(file,String)
    @assert bytes2hex(sha256(source))=="e1fee1f7f52f0a9cf920f9f96a8f70d14a880790b666033e72b5028600eee721"
    head = "function _solve_stage!(lines::H2Coupling,"
    body = head*first(split(last(split(source,head;limit=2)),"_with_budget(::Nothing";limit=2))
    anchor = apply ? "# A predicted iteration cannot close the endpoint." : "if small && !predicted"
    @assert count(anchor,body)==1
    call = "Main.observe_trial(st,coupled,nk,cfg,bc,L,dt,θ,sink,status)"
    insertion = apply ? "sink,status = Main.polish!(st,coupled,nk,cfg,bc,L,dt,θ,sink,status)\n        "*anchor :
                        anchor*"\n            "*call
    Base.include_string(TS,replace(body,anchor=>insertion),file)
end

function probe(lit,root,samples,out)
    mkdir(out)
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    for parts in (2,1,4)
        empty!(stages)
        empty!(rows)
        dir = mkdir(joinpath(out,string(parts)))
        start,cfg = Titan.load_checkpoint(joinpath(samples,"initial.h5"))
        @assert cfg.radiation.compensated_exchange
        function sample(step)
            st,c = Titan.load_checkpoint(joinpath(samples,string(parts),"trial-$step.h5"))
            @assert c==cfg
            st
        end
        goals = [_clock(sample(start.step+i)) for i in 1:parts]
        observe(s,_) = @assert isequal(s,sample(s.step))
        advance_window(lit,root,dir,start,cfg,bc,goals,_->false;record_thermal=true,observe)
        @assert length(stages)==2parts && all(s.θ==(isodd(s.j) ? 0.5 : 1.) for s in stages)
        for (name,data) in (("stages",stages),("rows",rows))
            open(joinpath(dir,name*".csv"),"w") do io
                println(io,join(keys(first(data)),","))
                for r in data
                    println(io,join(values(r),","))
                end
            end
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    @assert Base.isprecompiled(Base.PkgId(Titan))
    @assert BLAS.get_num_threads()==Threads.nthreads()==1 && length(ARGS)==4
    install_probe()
    Base.invokelatest(probe,ARGS...)
end
