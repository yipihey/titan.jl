using Test
include("../scripts/cloud_ir_history.jl")

@testset "Isotropic scattering conserves the angular mean" begin
    grid = Rays.disk([0.,1.,2.,3.])
    a = Rays.isotropic(grid,[0.1,0.2,0.5])
    b = Rays.isotropic(grid,zeros(3))
    absorb = [0.05,0.,0.01]
    j = [0.4,0.,0.1]
    for σ in (zeros(3),[0.02,0.03,0.01])
        stats = scatter_step!(b,a,grid,absorb,σ,j,2.)
        @test (stats.iter==1)==all(iszero,σ)
        @test all(>(0),b.energy)
        for k in 1:3
            @test abs(Rays.balance(grid,b,absorb,j,2.,k)) <= 64eps()*grid.volume[k]
        end
    end
    @test_throws ErrorException scatter_step!(b,a,grid,absorb,ones(3),j,1.)
    @test_throws ErrorException scatter_step!(b,a,grid,-absorb,zeros(3),j,1.)
    @test_throws ErrorException scatter_step!(b,a,grid,ones(3),-ones(3),j,1.)
    # Compare the iterated solution with a direct solve of the linear
    # isotropic scattering equation for a signed absorption coefficient.
    σ = [0.01,0.03,0.01]
    κ = [-0.01,-0.015,0.02]
    function response(E)
        Rays.advance!(b,a,grid,κ+σ,j+σ.*E,2.,0.)
        copy(b.energy)
    end
    x = response(zeros(3))
    unit = [1. 0. 0.; 0. 1. 0.; 0. 0. 1.]
    M = hcat((response(col)-x for col in eachcol(unit))...)
    exact = (unit-M) \ x
    scatter_step!(b,a,grid,κ,σ,j,2.)
    @test b.energy ≈ exact rtol=32eps()
    for k in 1:3
        @test abs(Rays.balance(grid,b,κ,j,2.,k)) <= 64eps()*grid.volume[k]
    end
end

@testset "HD balance and input continuity" begin
    dir = mktempdir()
    input = joinpath(dir,"medium.csv")
    header = "step,time_s,dt_s,shell,r,B,evolved,absorb,scatter,continuum,group_lines,v,hd_emit,hd_absorb,atomic,time_lo_s"
    rows = ["$i,$i,1,$k,$k,2,4,0,0,0,-0.01,0,0.01,0.005,0,0" for i in 1:2 for k in 1:3]
    # The evolved energy 4 is above the HD equilibrium 2. Restoring
    # the HD dependence and starting from 2 should leave the bath alone.
    write(input,join([header;rows],"\n"))
    out = joinpath(dir,"sweep")
    replay_family(input,out)
    for name in ("base","both","hd")
        for row in readlines(joinpath(out,name*".csv"))[2:end]
            @test all(iszero,parse.(Float64,split(row,',')[9:14]))
        end
    end
    write(input,join([header;rows[1:5]],"\n"))
    @test_throws ErrorException replay_ir(input,IOBuffer())
    write(input,join([header;rows[4:6]],"\n"))
    @test_throws ErrorException replay_ir(input,IOBuffer())
    # The absolute clock repeats when the duration is below its spacing.
    # Only a consistent low component distinguishes a valid step.
    timed = ["$i,1e14,$dt,$k,$k,2,4,0,0,0,-0.01,0,0.01,0.005,0,$lo"
             for (i,dt,lo) in ((1,1e14,0.),(2,0.001,0.001)) for k in 1:3]
    write(input,join([header;timed],"\n"))
    io = IOBuffer()
    replay_ir(input,io)
    @test split(last(readlines(seekstart(io))),',')[3]=="0.001"
    for bad in (replace.(timed,r",0.001$"=>",0"),[timed[1:5];replace(timed[6],r",0.001$"=>",0")])
        write(input,join([header;bad],"\n"))
        @test_throws ErrorException replay_ir(input,IOBuffer())
    end
end
