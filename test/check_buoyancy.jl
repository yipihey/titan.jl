# Compare the new operator with the field-pressure prediction computed
# on the original solver. Keep both runs' outputs separate.
include("../scripts/cloud_pressure.jl")
include("../scripts/verified_cloud.jl")
using Test

function check_stage(s,cfg,bc,L,prev)
    old = build_old_stage(prev,cfg)
    # Evaluate the same pre-transfer diagnostic as the endpoint test.
    sink = Titan.Trbdf2._line_snapshot(s,old,cfg,bc,L,s.dt_next,0.5,nothing)
    w = _resid_ws(Float64,s.nz,L.ng,L.ns,s.nnuc)
    @test all(isfinite,sink[:residual])
    @test w.En != old.E
    @test w.pn != old.p_gas
    for k in 1:s.nz
        P = (w.pn[k]+old.p_gas[k])/2
        stress = 0.
        for g in 1:L.ng
            stress += w.f_edd[g,k]*((w.En[g,k]+old.E[g,k])/2)
        end
        @test w.Pambient_z[k] == P + stress
    end
end

function compare(root,manifest,out,steps)
    for i in steps
        i > 1 || error("Need a noninitial predecessor")
        verify_cloud_inputs(root,manifest,i-1,i)
        dst = joinpath(out,"trial-$i")
        trial_replay(root,manifest,dst,i,i,6) do s,cfg,bc,L,sink
            w = _resid_ws(Float64,s.nz,L.ng,L.ns,s.nnuc)
            file = joinpath(dst,"pressure.csv")
            for k in 1:6
                row = pressure_probe(s,cfg,bc,w,k)
                @test row.flux_field == sink[:F_conv][k+1]
                Experiment.append_row(file,row)
            end
            @test read(file) == read(joinpath(out,"base-$i","pressure.csv"))
            # Exercise interpolation with two distinct physical states.
            # These endpoints are inputs to a residual test only.
            prev,c = load_checkpoint(joinpath(root,@sprintf("ck/ck_%09d.h5",i-1)))
            @test c == cfg && prev.step == i-1
            check_stage(s,cfg,bc,L,prev)
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)>3 || error("Expected RUN PREFIX_SHA256 OUT STEP [STEP ...]")
    @testset "Saved and mixed-stage buoyancy pressure" begin
        compare(ARGS[1:3]...,parse.(Int,ARGS[4:end]))
    end
end
