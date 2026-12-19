# Fixed-state CIA contributions. Does not advance or modify any checkpoint.
include("experiment.jl")
include("verified_cloud.jl")
include("cia_inputs.jl")
using Titan
import Titan.CollisionInduced as CIA
using Titan.Constants: SIGMA_SB, C_LIGHT
using Titan.MultigroupRad: planck_group_fracs!
using Titan.Residuals: _line_colliders
using Titan.PrimordialNet: get_photo_table

function measure(s,cfg,pt,p,label,out)
    b = zeros(pt.ng)
    volume = [Titan.MeshMotion.zone_volume(k==1 ? 0. : s.r[k],s.r[k+1],true) for k in 1:s.nz]
    for k in 1:s.nz
        T = s.T[k]
        planck_group_fracs!(b,T,pt.ng,pt.edges_ev)
        x = _line_colliders(cfg,s.rho[k],view(s.x_chem,:,k),view(s.Y_nuc,:,k))
        n,he,h = x.nH2,x.nHe,x.nH
        br = CIA.brackets(p.spectrum,T)
        for g in 1:pt.ng
            isempty(p.groups[g]) && continue
            pair = CIA.mean(p,pt,g,T,br,n,0.,0.)
            helium = CIA.mean(p,pt,g,T,br,n,he,0.) - pair
            atomic = CIA.mean(p,pt,g,T,br,n,0.,h) - pair
            χ = CIA.mean(p,pt,g,T,br,n,he,h)
            thermal = 4SIGMA_SB*T^4*b[g]
            emission = χ*thermal
            absorbed = χ*C_LIGHT*s.E[g,k]
            row = (;label,s.step,zone=k,group=g,T,rho=s.rho[k],nH2=n,nH=h,
                   pair,helium,atomic,chi_cm_inv=χ,tau=χ*(s.r[k+1]-(k==1 ? 0. : s.r[k])),
                   emission_erg_s=volume[k]*emission,absorption_erg_s=volume[k]*absorbed,
                   net_erg_g_s=(emission-absorbed)/s.rho[k])
            Experiment.append_row(joinpath(out,"zones.csv"),row)
        end
    end
end

function audit(root,manifest,tables,out)
    steps=[0,84,147,221]
    verify_cloud_inputs(root,manifest,steps)
    cfg = Titan.load_config(joinpath(root,"config.toml"))
    pt = get_photo_table(cfg.radiation.ngroups,cfg.radiation.edges_ev)
    transitions = Experiment.H2Inputs.load(tables).model.transitions
    p = CIA.project(pt,transitions) do points
        CIAInputs.load(tables,points)
    end
    mkdir(out)
    println("Projected bytes ",Base.summarysize(p))
    for step in steps
        s,c = load_checkpoint(joinpath(root,@sprintf("ck/ck_%09d.h5",step)))
        c==cfg && s.step==step || error("Cloud mismatch")
        measure(s,c,pt,p,"fit",out)
    end
    for label in ("dense","bounce")
        s,c = Experiment.reference(label,-1.)
        c.radiation.edges_ev==pt.edges_ev || error("Fixture bands differ")
        measure(s,c,pt,p,label,out)
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    audit(ARGS...)
end
