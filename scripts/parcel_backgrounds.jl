# Probe changes to the local thermodynamic response without advancing
# the equations. Keep velocity, opacity, column and radiation fixed.
include("cloud_shell.jl")

function contrasts(root,manifest,out,k,first,last)
    verify_cloud_inputs(root,manifest,first,last)
    ref,cfg,bc = Experiment.restore(root)
    L = Experiment.check_layout(ref,cfg)
    par = _tdc_par(cfg)
    cfg.hydro.gravity===:newtonian && cfg.convection.fb_eps==0 && bc.ext_halo!==nothing ||
        error("Expected the cloud gravity and convection configuration")
    mkdir(out)
    for step in first:last
        s,c = load_checkpoint(joinpath(root,@sprintf("ck/ck_%09d.h5",step)))
        s.step==step && c==cfg && s.r==ref.r || error("Unexpected endpoint")
        (;w) = gas_endpoint(s,cfg,bc,L,k+1)
        j = k+1
        x,y = [parcel(w,i,cfg,bc.ext_halo,L.ng,L.ns) for i in (k,j)]
        frozen(z) = lresp_frozen(z.d;include_rad=false)
        gas = (w.pθ[k],w.pθ[j])
        for (label,l,r,ambient) in (("original",x.full,y.full,nothing),
                                    ("pressure",x.full,y.full,gas),
                                    ("frozen",frozen(x),frozen(y),gas))
            f = face_response(w,k,l,r,cfg,bc.ext_halo,par;ambient)
            if label=="original"
                f.flux==w.F_conv[j] && f.sup==w.sup_if[j] && f.a==w.a_if[j] &&
                    f.U==w.U_if[j] || error("Failed reference at $step")
            end
            row = (;step,zone=k,time_s=s.time,r_cm=s.r[j],rho=(s.rho[k]+s.rho[j])/2,
                   T=(s.T[k]+s.T[j])/2,f.cp,f.delta,f.g,speed=s.w[j],f.ell,f.a,f.U,f.sup,
                   f.flux,power=4π*s.r[j]^2*f.flux,gas_inner=gas[1],gas_outer=gas[2],
                   theta=cfg.convection.alpha_mlt/2*(f.sup-f.loss))
            all(isfinite,values(row)) || error("Nonfinite $label at $step")
            Experiment.append_row(joinpath(out,label*".csv"),row)
        end
    end
    verify_cloud_inputs(root,manifest,first,last)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)%6==0 && !isempty(ARGS) || error("Expected RUN MANIFEST NEW_DIR FACE FIRST LAST ...")
    for group in Iterators.partition(ARGS,6)
        contrasts(group[1:3]...,parse.(Int,group[4:6])...)
    end
end
