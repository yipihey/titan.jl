# Compare two independent, fully checkpointed runs. The second must have
# been resumed in a fresh process. Pass the common table root first.
using Test, Titan
using Titan.Trbdf2, Titan.EnergyLedger
include("../scripts/experiment.jl")

function csv(path)
    rows = readlines(path)
    header = split(first(rows),',')
    [Dict(zip(header,split(s,','))) for s in rows[2:end]]
end

@testset "Restarted line-coupled trajectory" begin
    root,a,b = ARGS
    first_run = Experiment.restore(a)
    second_run = Experiment.restore(b)
    st,cfg,bc = first_run
    @test cfg == second_run.cfg
    @test isequal(st,second_run.st)
    @test st.step >= 2 && st.nh2lev == 63 && cfg.microphysics.include_h2_ali
    tables = Experiment.H2Inputs.load(root)
    lines = H2Coupling(tables,st.nz)
    @test isnothing(Trbdf2.check_h2_mode(st,cfg,lines))
    @test_throws ArgumentError Trbdf2.check_h2_mode(st,cfg)
    @test_throws ArgumentError initialize_h2!(st,cfg,bc,lines)
    @test_throws DimensionMismatch Trbdf2.check_h2_mode(st,cfg,H2Coupling(tables,st.nz+1))
    d = Titan.Config.config_to_dict(cfg)
    d["microphysics"]["h2_tables_sha256"] = repeat("0",64)
    @test_throws ArgumentError Trbdf2.check_h2_mode(st,Titan.Config.config_from_dict(d),lines)
    @test_throws ArgumentError EnergyLedger._line_work(st,cfg,nothing)
    @test_throws ArgumentError Titan.ExplorerFrame.explorer_frame(st,cfg;bc)
    for file in ("diagnostics.csv","conservation.csv","h2_stages.csv","export/frames.f32",
                 "export/frames.json","export/track.csv")
        @test read(joinpath(a,file)) == read(joinpath(b,file))
    end
    history = csv(joinpath(a,"solver.csv"))
    budget = csv(joinpath(a,"conservation.csv"))
    stages = csv(joinpath(a,"h2_stages.csv"))
    ck = readdir(joinpath(a,"ck"))
    @test length(history) == length(budget) == st.step == length(ck)-1
    @test length(stages) == 2st.step
    for (i,name) in enumerate(sort(ck))
        s,c = load_checkpoint(joinpath(a,"ck",name))
        other,cc = load_checkpoint(joinpath(b,"ck",name))
        @test isequal(s,other) && c == cc == cfg
        @test s.step == i-1
        @test all(>=(0),s.h2_pops)
        @test maximum(abs,vec(sum(s.h2_pops;dims=1)).-1) <= s.nh2lev*eps()
        i == 1 && continue
        step = i-1
        @test history[step]["mode"] == "trbdf2"
        midpoint,endpoint = stages[2step-1:2step]
        @test midpoint["stage"] == "midpoint" && endpoint["stage"] == "endpoint"
        for r in (midpoint,endpoint)
            @test parse(Int,r["step"]) == step
            @test 0 <= parse(Float64,r["relative"]) <= cfg.solver.h2_coupling_tol
            @test 0 <= parse(Float64,r["thermal"]) <= cfg.solver.h2_coupling_tol
        end
        for k in ("held","escaped")
            power(r) = parse(Float64,r[k*"_erg_s"])
            # For γ = 2 - √2 the midpoint weight is 1/√2.
            energy = s.dt*(power(midpoint)/sqrt(2)+(1-1/sqrt(2))*power(endpoint))
            @test energy ≈ parse(Float64,budget[step]["h2_"*k*"_erg"]) rtol=8eps()
        end
    end
end
