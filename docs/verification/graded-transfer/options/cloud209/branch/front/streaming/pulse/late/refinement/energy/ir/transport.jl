include("../stages.jl")
using Titan.Constants: C_LIGHT
using Titan.Residuals: _ir_storage, _force_work, _face_tie

function observe_ir(info,k,cfg,bc,L,out)
    function capture(s,prev,probe,w,h,θ,exchange)
        snap = probe.snapshot
        match = snap[:ir_match]
        @assert match.valid && snap[:ir_shift] !== nothing
        lab = snap[:ir_sweep].power_c
        flux(j) = w.Aθ[j]*w.Fθ[1,j]
        tie(j) = _face_tie(w,1,j,cfg.radiation)
        j = k+1
        work = _force_work(0.,k,s.nz,w.dmθ,w.uθ,w.chi_mom,w.Fθ,1,bc)
        storage = _ir_storage(s.E[1,k],w.E_lo[1,k],w.dVn[k],prev,k)
        residual = probe.rows[(k-1)*L.neqn+idx_E(L,1)]
        row = (;info.step,info.bins,info.bin,k,θ,h,storage,residual,work,
               exchange=exchange(1),lab_in=C_LIGHT*lab[k],lab_out=C_LIGHT*lab[k+1],
               flux_in=flux(k),flux_out=flux(k+1),tie_in=tie(k),tie_out=tie(k+1),
               ray_in=C_LIGHT*snap[:ir_power_c][k],ray_out=C_LIGHT*snap[:ir_power_c][k+1],
               shift=snap[:ir_shift][k],gain=match.gains[k],increment=C_LIGHT*match.increments[k],
               E=w.Eθ[1,k],J=snap[:ir_excess][k]+snap[:ir_bath],f=w.f_edd[1,k],
               tau=snap[:ir_chi][k]*(s.r[k+1]-s.r[k]),volume=w.dVn[k],T=w.Tθ[k],
               right_E=w.Eθ[1,j],right_J=snap[:ir_excess][j]+snap[:ir_bath],
               right_shift=snap[:ir_shift][j],right_chi=snap[:ir_chi][j],right_volume=w.dVn[j],
               right_increment=C_LIGHT*match.increments[j],next_tie=tie(j+1),
               next_ray=C_LIGHT*snap[:ir_power_c][j+1],next_lab=C_LIGHT*lab[j+1])
        Experiment.append_row(joinpath(out,"ir.csv"),row)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && run(ARGS...;observe_ir)
