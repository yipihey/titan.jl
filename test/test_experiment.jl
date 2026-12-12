module ExperimentIntegration
using Titan, Test, TOML
include(joinpath(@__DIR__,"..","scripts","experiment.jl"))
using .Experiment

@testset "Exact managed continuation" begin
    mktempdir() do tmp
        function start(name,n)
            dir = joinpath(tmp,name)
            mkpath(dir)
            Experiment.main(["run",dir,"eulerian","12","0.02","default","0.03",string(n),"1e6","1","1","1e15"])
            dir
        end
        cont = start("continuous",2)
        split_dir = start("split",1)
        before=read(joinpath(split_dir,"ck","ck_000000001.h5"))
        open(joinpath(split_dir,"solver.csv"),"a") do io
            println(io,"9999,stale")
        end
        Experiment.main(["resume",split_dir,"-","100","-1","default","0.03","1","1e6","1","1","1e15"])
        first_row = split(readlines(joinpath(split_dir,"conservation.csv"))[2],',')
        @test abs(parse(Float64, last(first_row))) < 1e-11
        @test before == read(joinpath(split_dir,"ck","ck_000000001.h5"))
        @test isequal(Experiment.restore(cont).st,Experiment.restore(split_dir).st)
        @test length(readlines(joinpath(split_dir,"solver.csv")))==3
        @test read(joinpath(cont,"diagnostics.csv"))==read(joinpath(split_dir,"diagnostics.csv"))
        @test read(joinpath(cont,"conservation.csv"))==read(joinpath(split_dir,"conservation.csv"))
        @test read(joinpath(cont,"export","frames.f32"))==read(joinpath(split_dir,"export","frames.f32"))
        @test TOML.parsefile(joinpath(split_dir,"status.toml"))["step"]==2
    end
end
end
