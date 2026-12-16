# Intercept the integration loop only. Exercise the live driver's IO
# methods on the archived warm states without advancing a synthetic gas.
using Test
const archived_warm=pop!(ARGS)
include("../scripts/lw_budget_restart.jl")

# A replay bundle must never be a valid parent of a live integration.
lw_budget_source(cfg::Titan.TitanConfig)="offline-"*Experiment.digest(@__FILE__)

function replay_doses(step,cfg)
    decision=filter(x->first(x)==string(step),split.(readlines(joinpath(archived_warm,"decisions.csv"))[2:end],','))
    records=filter(x->first(x)==string(step),split.(readlines(joinpath(archived_warm,"stage-energy.csv"))[2:end],','))
    nz=length(skipped_band)
    @test !isempty(decision) && length(records)==nz*length(decision)
    for (i,row) in enumerate(decision)
        shells=records[(i-1)*nz+1:i*nz]
        @test all(k->shells[k][1:3]==row[1:3] && parse(Int,shells[k][4])==k,1:nz)
        inc=[parse(Float64,s[13]) for s in shells]
        @test row[9]=="true" && all(s->s[15]=="true",shells)
        dose=parse(Float64,row[7])
        @test max(parse(Float64,row[6]),predicted_dose[]+dose)<=cfg.solver.h2_coupling_tol
        @test stage_budget!(() -> true,skipped_band,inc,cfg.solver.newton_tol)
        predicted_dose[]+=dose
        @test predicted_dose[]==parse(Float64,row[10])
        @test skipped_band==[parse(Float64,s[14]) for s in shells]
    end
end

function run_cloud(lit,root,pin,schedule,dir::String,capacity,ray_rows,first_step::Int,resume_path)
    verify_cloud_inputs(root,pin,0,23)
    _,cfg,_=Experiment.restore(root;exact_runtime=true)
    initial=archived_cloud_state(root,cfg,0)
    contract=stream_contract(root,pin,schedule,capacity,ray_rows)
    @testset "LW budget replay $first_step to $lw_stop" begin
        input=read_reference(resume_path,cfg,initial,contract)
        @test input[1].step==first_step-1
        archived=deepcopy(contract)
        delete!(archived["trial"],"lw_budget_source")
        delete!(archived["methods"],"lw_budget_restart.jl")
        archived["methods"]["native_lw_window.jl"]=Experiment.digest(joinpath(@__DIR__,"../scripts/native_lw_window.jl"))
        archived["trial"]["last_step"]=202
        mkdir(dir)
        for step in first_step:lw_stop
            st,s,history=read_stream(joinpath(archived_warm,"checkpoint-$step"),cfg,initial,archived)
            @test st.step==step
            replay_doses(step,cfg)
            # Recover the original accepted bath for the writer. The reader
            # has verified this exact boundary against every initial shell.
            push!(s.stages,(;bath=initial.E[1,1]))
            path=joinpath(dir,"checkpoint-$step")
            write_stream(path,st,cfg,s,history,contract)
            @test !haskey(contract,"lw_budget")
            b=h5open(joinpath(path,"stream.h5"),"r") do f
                TOML.parse(read(f,"contract"))["lw_budget"]
            end
            @test validate_lw_budget(b,cfg,st.nz,step)===b
            @test b["energy"]==skipped_band && b["dose"]==predicted_dose[]
            @test_throws ErrorException validate_lw_budget(b,cfg,st.nz,step+1)
            @test_throws ErrorException validate_lw_budget(b,cfg,st.nz+1,step)
            for x in (-1.,NaN,Inf,nextfloat(cfg.solver.newton_tol))
                bad=deepcopy(b)
                bad["energy"][end]=x
                @test_throws ErrorException validate_lw_budget(bad,cfg,st.nz,step)
            end
            for x in (-1.,NaN,Inf,nextfloat(cfg.solver.h2_coupling_tol))
                @test_throws ErrorException validate_lw_budget(merge(b,Dict("dose"=>x)),cfg,st.nz,step)
            end
            v=copy(skipped_band)
            k=argmax(v)
            inc=zeros(st.nz)
            inc[k]=cfg.solver.newton_tol
            @test stage_budget!(() -> true,zeros(st.nz),inc,cfg.solver.newton_tol)
            @test !stage_budget!(() -> true,v,inc,cfg.solver.newton_tol)
            @test v==skipped_band
            Experiment.append_row(joinpath(dir,"budget.csv"),
                (;step,dose=predicted_dose[],energy=maximum(v),shell=k,angular=angular_digest(s.old)))
        end
    end
end
