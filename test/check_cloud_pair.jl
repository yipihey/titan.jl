# Cross-check independent reconstructions against each solver's actual
# first face. Use analysis scripts from this tree with --project=SOLVER.
using Test
include("../scripts/cloud_pair.jl")
module PressureCheck
include("../scripts/cloud_pressure.jl")
end
module BalanceCheck
include("../scripts/cloud_eddy_balance.jl")
end
module PhaseCheck
include("../scripts/cloud_phase.jl")
end

function check_faces(root,manifest,out,steps,field)
    trial_replay(root,manifest,out,steps,2) do s,cfg,bc,L,sink
        ws = _resid_ws(Float64,s.nz,L.ng,L.ns,s.nnuc)
        p = PressureCheck.pressure_probe(s,cfg,bc,ws,1)
        b = BalanceCheck.balance_row(s,cfg,bc,ws,1)
        @test b.flux == sink[:F_conv][2] == (field ? p.flux_field : p.flux_eq)
        @test b.local_acc == (field ? p.acc_field : p.acc_eq)
        @test b.sup == (field ? p.sup_field : p.sup_eq)
        props = [PhaseCheck.parcel(ws,k,cfg,bc.ext_halo,L.ng,L.ns) for k in 1:2]
        f = PhaseCheck.face_response(ws,1,props[1].full,props[2].full,cfg,bc.ext_halo,
                                     PhaseCheck._tdc_par(cfg))
        @test f.flux == b.flux
        @test f.sup == b.sup
        @test PhaseCheck.phase_sample(s,cfg,bc,L).flux == b.flux
        Experiment.append_row(joinpath(out,"balance.csv"),b)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)>=5 || error("Expected RUN MANIFEST NEW_OUT eq|field STEP [STEP ...]")
    ARGS[4] in ("eq","field") || error("Unknown pressure convention")
    @testset "Consistent buoyancy, thermal and phase diagnostics" begin
        check_faces(ARGS[1:3]...,parse.(Int,ARGS[5:end]),ARGS[4]=="field")
    end
end
