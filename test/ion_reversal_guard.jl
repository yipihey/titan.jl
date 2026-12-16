using Test, TOML
include(joinpath(dirname(Base.active_project()),"scripts/experiment.jl"))
include(joinpath(dirname(Base.active_project()),"scripts/ion_checkpoint.jl"))

@testset "Cold moving state and invalid continuation" begin
    src=only(ARGS)
    meta=TOML.parsefile(joinpath(src,"latest.toml"))
    contract=meta["contract"]
    point=IonCheckpoint.read_checkpoint(src,contract)
    @test point.start==1 && size(point.state.E)==(6,100) && size(point.state.F)==(6,101)
    @test_throws ErrorException IonCheckpoint.read_checkpoint(src,merge(contract,Dict("parts"=>0)))
    mktempdir() do d
        copy=joinpath(d,"copy")
        IonCheckpoint.write_checkpoint(copy,contract,point)
        @test isequal(point,IonCheckpoint.read_checkpoint(copy,contract))
        @test_throws Base.IOError IonCheckpoint.write_checkpoint(copy,contract,point)
        meta["runtime"]["threads"]+=1
        Experiment.toml(joinpath(copy,"latest.toml"),meta)
        @test_throws ErrorException IonCheckpoint.read_checkpoint(copy,contract)
        meta["runtime"]["threads"]-=1
        Experiment.toml(joinpath(copy,"latest.toml"),meta)
        open(joinpath(copy,"state.toml"),"a") do f
            println(f)
        end
        @test_throws ErrorException IonCheckpoint.read_checkpoint(copy,contract)
    end
end
