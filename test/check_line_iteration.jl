using Test
include("../scripts/cloud_line_iteration.jl")

@testset "Offline H₂ iteration" begin
    @test secant_weight([0.25],[0.5]) == 1
    @test secant_weight([-0.25],[0.5]) ≈ -1/3
    @test secant_weight([1.,1.],[1.,1.]) == 0
    @test secant_weight([1.,1.],[2.,0.]) == 0
    tables = Experiment.H2Inputs.load(only(ARGS))
    field(β,J,rho,a) = H2MaterialField(tables,fill(β,1,1),fill(J,1,1),[0.75],[rho],[a])
    p = field(0.25,2.,2.,4.)
    f = field(0.5,1.,4.,2.)
    y = propose_field(f,p,1.)
    @test only(y.β) == 0.75 && only(y.J) == 0
    @test y.absorbed == [-4.] && y.ρ == [4.]
    @test p.absorbed == [4.] && f.absorbed == [2.] && f.J == ones(1,1)
    @test propose_field(f,p,2.) === f
    @test propose_field(p,f,2.) === p
    @test propose_field(f,p,Inf) === f
    @test propose_field(f,p,0.) === f

    mktempdir() do dir
        steps_file[] = joinpath(dir,"iterations.csv")
        sink = Dict(:h2_volume=>[1.],:h2_loss=>[0.],:dm=>[2.],:cs=>[2.])
        function update(h,k,r,x;relative=0.)
            line_update!(h,(;step=0),sink,(;luminosity=[0.,4r]),2.,1.,
                (;thermal=abs(r),relative,solves=k),x,1e-6,(;niters=1),2)
        end
        h = LineHistory()
        @test update(h,1,-0.5,p) == (p,false)
        @test update(h,2,-0.25,f) == (f,false)
        @test update(h,3,0.,f;relative=2e-6) == (f,false)
        @test update(h,4,1e-6,f) == (f,true)
        accelerate[] = true
        h = LineHistory()
        @test update(h,1,-0.5,p) == (p,false)
        z,ok = update(h,2,-0.25,f)
        @test z !== f && h.mixed && !ok
        @test update(h,3,0.,f) == (f,false)
        @test !h.mixed
        @test update(h,4,0.,f) == (f,true)
        @test length(readlines(steps_file[])) == 9
    end
end
