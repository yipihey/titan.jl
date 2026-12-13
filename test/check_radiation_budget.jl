# Compare a continuous interval and a restarted one with the archived
# states, including H₂ populations and controller history. Never write to RUN.
using Test, Titan
using Titan.Trbdf2: H2Coupling
using Printf: @sprintf
include("../scripts/experiment.jl")
include("../scripts/verified_cloud.jl")

function verify_budget(tables,root,manifest,out,first,last)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    1 <= first < last <= latest.step || error("Choose at least two published steps")
    verify_cloud_inputs(root,manifest,first-1,last)
    function saved(k)
        st,control = load_checkpoint(joinpath(root,@sprintf("ck/ck_%09d.h5",k)))
        st.step == k && control == cfg || error("Inconsistent input")
        st
    end
    function advance(dir,prob,stop)
        n = stop-prob.st.step
        lines = H2Coupling(tables,prob.st.nz)
        Experiment.run(dir,prob,n,Inf,1,1,Inf;lines)
        @test prob.st.step == stop
        @test isequal(prob.st,saved(stop))
    end
    mkdir(out)
    for (name,stop) in (("continuous",last),("split",first))
        dir = mkdir(joinpath(out,name))
        mkdir(joinpath(dir,"ck"))
        prob = (;st=saved(first-1),cfg,bc)
        Experiment.initialize(dir,prob)
        advance(dir,prob,stop)
        if stop < last
            # Only the scratch output receives a simulated torn tail.
            open(joinpath(dir,"radiation_budget.csv"),"a") do io
                write(io,"$(last),stale")
            end
            advance(dir,Experiment.restore(dir;exact_runtime=true),last)
        end
        for k in first:last
            actual,c = load_checkpoint(joinpath(dir,@sprintf("ck/ck_%09d.h5",k)))
            @test c == cfg && isequal(actual,saved(k))
        end
    end
    for name in ("radiation_budget.csv","h2_stages.csv","conservation.csv")
        @test read(joinpath(out,"continuous",name)) == read(joinpath(out,"split",name))
    end
    @test length(readlines(joinpath(out,"split","radiation_budget.csv"))) == last-first+2
    verify_cloud_inputs(root,manifest,first-1,last)
end

length(ARGS)==6 || error("Expected TABLES RUN PREFIX NEW_DIR FIRST LAST")
@testset "Spectral cloud radiation accounting" begin
    verify_budget(Experiment.H2Inputs.load(ARGS[1]),ARGS[2:4]...,parse.(Int,ARGS[5:6])...)
end
