# Frozen backgrounds only. Compare the response at the saved turnover
# frequency and the frozen-composition limit at the same ambient gradient.
# The original zero-speed benchmark remains the default.
include("cloud_energy.jl")
include("verified_cloud.jl")
include("replay_tables.jl")
include("parcel_response.jl")
using Titan.Residuals: EqLayout

# Exact map from 54c5d2d. Probe the buoyancy term only, at fixed state.
function trial_response(x)
    d = x.gam1 - 0.8
    merge(x,(;gam1=0.8 + 0.5*(d + sqrt(d*d + 1.0e-8))))
end

function parcel_limits(tables,root,pin,out,first,last; evolved=false)
    verify_cloud_inputs(root,pin,first,last)
    ref,cfg,bc = Experiment.restore(root)
    replay_tables(tables,cfg)
    L = Experiment.check_layout(ref,cfg)
    cfg.convection.fb_eps == 0 && bc.ext_halo !== nothing || error("Expected exact complementarity and a halo")
    mkdir(out)
    for step in first:last
        st = archived_cloud_state(root,cfg,step)
        evolved || all(iszero,st.w) || error("Use --evolved to evaluate the saved nonzero turnover frequency")
        (;w) = gas_endpoint(st,cfg,bc,L,st.nz-1)
        hasproperty(w,:Pambient_z) || error("Need an independent ambient gradient")
        props = [parcel(w,k,cfg,bc.ext_halo,L.ng,L.ns) for k in 1:st.nz]
        for radiation in (true,false), frozen in (false,true)
            th = [frozen ? lresp_frozen(p.d;include_rad=radiation) :
                  radiation ? p.full : p.gas for p in props]
            trial = trial_response.(th)
            rows = NamedTuple[]
            for k in 1:st.nz-1
                a,b = th[k],th[k+1]
                (;sup) = parcel_geometry(w,k,a,b,cfg,bc.ext_halo)
                if radiation && !frozen
                    sup == w.sup_if[k+1] || error("Changed production drive at $step, $k")
                end
                trial_sup = parcel_geometry(w,k,trial[k],trial[k+1],cfg,bc.ext_halo).sup
                row = (;step,zone=k,radiation,frozen,r_cm=st.r[k+1],sup,trial_sup,
                       cp=a.cp,outer_cp=b.cp,gamma=a.gam1,outer_gamma=b.gam1,
                       delta=a.del,outer_delta=b.del)
                all(isfinite,values(row)) || error("Nonfinite parcel response")
                Experiment.append_row(joinpath(out,"limits.csv"),row)
                push!(rows,row)
            end
            summary = (;step,radiation,frozen,faces=length(rows),
                min_gamma=minimum(x.gam1 for x in th),min_cp=minimum(x.cp for x in th),
                nonpositive_gamma=count(x->x.gam1<=0,th),nonpositive_cp=count(x->x.cp<=0,th),
                below_target=count(x->x.gam1<0.8,th),
                positive=count(r->r.sup>0,rows),trial_positive=count(r->r.trial_sup>0,rows),
                changed=count(r->(r.sup>0)!=(r.trial_sup>0),rows),
                positive_bad_cp=count(r->r.sup>0 && min(r.cp,r.outer_cp)<=0,rows),
                max_change=maximum(r->abs(r.sup-r.trial_sup),rows))
            Experiment.append_row(joinpath(out,"summary.csv"),summary)
        end
    end
    verify_cloud_inputs(root,pin,first,last)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    evolved = length(ARGS)==7 && ARGS[7]=="--evolved"
    length(ARGS)==6 || evolved || error("Expected TABLES RUN PIN NEW_OUT FIRST LAST [--evolved]")
    parcel_limits(ARGS[1:4]...,parse.(Int,ARGS[5:6])...;evolved)
end
