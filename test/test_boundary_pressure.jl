module BoundaryPressure
using Test, Titan
include("../scripts/background_balance.jl")
using Titan.EnergyLedger: _radiation_pressure_work
using Titan.Trbdf2: _line_snapshot, combine_bdf2_old, GAMMA, C2

@testset "Angular radiation pressure on moving boundary faces" begin
    n = 8
    for v in (-1.e5,1.e5), transient_ir in (false,true)
        (;st,cfg,bc,radius,E) = bath_state(n,1.,v,true;source_ratio=2.,transient_ir)
        L = EqLayout(cfg)
        dt = radius/C_LIGHT
        mid = copy(st)
        mid.E[1,end] *= 1.2
        mid.u[end] *= 0.7
        # Independent boundary projection of the actual angular closure.
        for (before,after,h,θ,initial) in ((st,mid,GAMMA*dt,0.5,nothing),
                                           (mid,st,C2*dt,1.,st),(st,st,dt,1.,nothing))
            old = initial===nothing ? build_old_stage(before,cfg) :
                  combine_bdf2_old(initial,before,cfg;bc)
            sink = _line_snapshot(after,old,cfg,bc,L,h,θ,nothing)
            f = sink[:f_edd][1,end]
            u = θ*after.u[end]+(1-θ)*before.u[end]
            e = θ*after.E[1,end]+(1-θ)*before.E[1,end]
            expected = 4π*radius^2*u*(f*e)
            @test f != 1/3
            @test sign(expected)==sign(v)
            @test sink[:rad_pressure_erg_s] ≈ expected rtol=4eps()
            standalone = _radiation_pressure_work(before,after,cfg,bc,h,θ,initial,nothing)
            @test standalone == sink[:rad_pressure_erg_s]
            # Coupled steps already carry the signed scalar. Reading it must
            # not require residual scratch or change it in a later iteration.
            stage = (;rad_pressure_erg_s=standalone)
            @test _radiation_pressure_work(nothing,nothing,cfg,bc,h,θ,initial,stage)==standalone
        end
    end
end
end
