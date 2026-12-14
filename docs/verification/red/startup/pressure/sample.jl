# Sample material pressures in the original solver, including the
# intermediate states saved by the five-step red momentum replay.
include("../../../../../scripts/experiment.jl")
include("../../../../../scripts/verified_cloud.jl")
using Titan
using Titan.Residuals: build_old_stage, _chem_comp_from_nuc
using Titan.PrimordialNet: species_densities, I_HP, I_H2, I_HEP, I_HEPP, I_DP, I_HD

function sample(io,s,cfg,k,point)
    old = build_old_stage(s,cfg)
    for i in 1:s.nz
        rho = s.rho[i]
        x = view(s.x_chem,:,i)
        X,Y,dh,nn = _chem_comp_from_nuc(Float64,rho,cfg,view(s.Y_nuc,:,i))
        d = species_densities(rho,X,Y,x[I_HP],x[I_H2],x[I_HEP],x[I_HEPP];
                              include_D=true,d_over_h=dh,xDp=x[I_DP],xHD=x[I_HD])
        n = d.nH2+d.nH+d.nHp+d.nHe+d.nHep+d.nHepp+d.nD+d.nDp+d.nHD+nn+d.ne
        println(io,join((k,point,i,s.time,s.time_lo,s.r[i+1],s.u[i+1],old.dm[i],
                         rho,s.T[i],n,d.nH2,d.ne,old.p_gas[i],old.P_turb[i]),','))
    end
end

function survey(parent,child,stages,out)
    pin = "docs/verification/continuum/angular"
    function verify()
        verify_cloud_inputs(parent,joinpath(pin,"transient/prefix.sha256"),0:27)
        verify_cloud_inputs(child,joinpath(pin,"continued/prefix.sha256"),27:41)
    end
    verify()
    cfg = Titan.load_config(joinpath(parent,"config.toml"))
    cfg.microphysics.include_deuterium && cfg.microphysics.kinetics==:primordial_coupled ||
        error("Expected the primordial network with deuterium")
    readstate(root,k) = archived_cloud_state(root,cfg,k)
    isequal(readstate(parent,27),readstate(child,27)) || error("Different continuation")
    first = readstate(parent,0)
    mkdir(out)
    open(joinpath(out,"zones.csv"),"w") do io
        println(io,"step,point,shell,time_s,time_lo_s,r_cm,u_cm_s,dm_g,rho,T,n,nH2,ne,pg,pt")
        for k in 0:41
            s = readstate(k<=27 ? parent : child,k)
            s.r==first.r || error("Moving grid at step $k")
            if k>=37
                root = joinpath(stages,string(k))
                g,c = load_checkpoint(joinpath(root,"tr-stage-only.h5"))
                b,d = load_checkpoint(joinpath(root,"bins-1.h5"))
                c==d==cfg && isequal(b,s) && g.r==s.r || error("Different replay at $k")
                sample(io,g,cfg,k,:gamma)
            end
            sample(io,s,cfg,k,:accepted)
        end
    end
    verify()
end
survey(ARGS...)
