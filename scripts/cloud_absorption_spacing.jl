# Fixed coefficient sensitivity at the final state. No perturbation of
# the saved state. The IR block has different storage and is excluded.
include("experiment.jl")
include("verified_cloud.jl")
include("replay_tables.jl")
using Titan
using Titan.Constants: C_LIGHT
using Titan.Trbdf2: C2, _line_snapshot
using Titan.Residuals: build_old_stage, _resid_ws

function inspect_spacing(tables,root,pin,out,first,last)
    latest,cfg,bc = verified_replay_context(root,pin,first:last)
    replay_tables(tables,cfg)
    L = Experiment.check_layout(latest,cfg)
    ispath(out) && error("Need a fresh output")
    for step in first:last
        st = archived_cloud_state(root,cfg,step)
        st.r==latest.r || error("Expected a fixed grid")
        old = build_old_stage(st,cfg;ir_snapshot=true)
        sink = _line_snapshot(st,old,cfg,bc,L,st.dt_next,1.,nothing)
        w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
        w.Eθ==st.E && w.dmθ==sink[:dm] || error("Unexpected snapshot")
        for k in 1:st.nz
            # The last stage energy weight in a TR-BDF2 step is C2 dt.
            # Compute adjacent *product* differences too. Multiplication
            # followed by rounding can send two energies to one product.
            scale = C2*st.dt*w.dmθ[k]
            storage = w.dVn[k]*sum(view(st.E,:,k))
            for g in 2:L.ng
                E = st.E[g,k]
                if !(0<E<Inf && storage>0)
                    continue
                end
                kap = w.kap_E[g,k]
                rate = C_LIGHT*kap
                absorption = rate*E
                emission = w.emiss[g,k]
                row = (;step,shell=k,group=g,E,kap,scale,storage,absorption,emission,
                       exchange=(absorption-emission)*scale,
                       linear=rate*eps(E)*scale,
                       up=(rate*nextfloat(E)-absorption)*scale,
                       down=(absorption-rate*prevfloat(E))*scale)
                all(isfinite,values(row)) || error("Nonfinite product")
                Experiment.append_row(out,row)
            end
        end
    end
    verify_cloud_inputs(root,pin,first,last)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==6 || error("Expected TABLES RUN PIN OUTPUT FIRST LAST")
    inspect_spacing(ARGS[1:4]...,parse.(Int,ARGS[5:6])...)
end
