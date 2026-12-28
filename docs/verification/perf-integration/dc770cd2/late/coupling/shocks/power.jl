# Evaluate both velocity reconstructions separately on identical saved states.
include(abspath("scripts/graded_line_interval.jl"))
include(abspath("scripts/graded_kinetic.jl"))
import Titan.Residuals as Hydro

function power(lit,root,out)
    input = Experiment.restore(root)
    replay_tables(lit,input.cfg)
    open(out,"w") do io
        println(io,"step,k,recon,flux,kinetic,compression,viscosity,gas_row,momentum_row")
        for step in (4463,4464,4476,4700)
            path = joinpath(root,"ck","ck_$(lpad(step,9,'0')).h5")
            st,cfg = load_checkpoint(path)
            @assert st.step==step && cfg==input.cfg
            L = Experiment.check_layout(st,cfg)
            old = Hydro.build_old_stage(st,cfg)
            dt = (2-sqrt(2.))*st.dt_next
            s = Titan.Trbdf2._line_snapshot(st,old,cfg,input.bc,L,dt,0.5,nothing)
            w = Hydro._resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
            @assert w.rθ==st.r && w.uθ==w.ur==st.u && w.dmθ==s[:dm]
            for k in 1:st.nz
                a = kinetic_power(w,k)
                @assert a.flux == -Hydro._kinetic_divergence(w.dmdt,w.uθ,k,st.nz)
                off = (k-1)*L.neqn
                println(io,join((step,k,a.recon,a.flux,a.kinetic,a.compression,-w.av_heat[k],
                                 s[:residual][off+L.it],s[:residual][off+L.iu]),","))
            end
        end
    end
end
power(ARGS...)
