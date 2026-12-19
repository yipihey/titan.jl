# Read-only HD source audit. Use the graded solver project for both sets of checkpoints.
using Titan
using Titan.Residuals: _chem_comp_from_nuc, _molecular_ir, planck_group_fracs!
using Titan.PrimordialNet: species_densities, I_HP, I_H2, I_HEP, I_HEPP, I_DP, I_HD
using Titan.MeshMotion: zone_volume
include(joinpath(dirname(Base.active_project()),"scripts","experiment.jl"))
include("../scripts/verified_cloud.jl")

function emit(io,s,cfg,i,b)
    T,d=s.T[i],s.rho[i]
    X,Y,doh,_=_chem_comp_from_nuc(Float64,d,cfg,view(s.Y_nuc,:,i))
    x=view(s.x_chem,:,i)
    sp=species_densities(d,X,Y,x[I_HP],x[I_H2],x[I_HEP],x[I_HEPP];
                         xDp=x[I_DP],xHD=x[I_HD],include_D=true,d_over_h=doh)
    planck_group_fracs!(b,T,length(b),cfg.radiation.edges_ev)
    # Explicit H₂ transfer makes HD the only molecular IR group source.
    net,(j,alpha)=_molecular_ir(T,sp,sp.ne,s.E[1,i],b[1],false,true)
    V=zone_volume(s.r[i],s.r[i+1],true)
    data=(s.step,s.time,s.time_lo,i,s.r[i+1],V,d,T,x[I_H2],x[I_HD],sp.nH,sp.nHD,
          s.E[1,i],b[1],j,alpha,net)
    all(isfinite,data) && V>0 && 10<=T<=6000 || error("Outside HD comparison domain")
    println(io,join(data,','))
end

function audit(io,root,pin,stop)
    cfg=Titan.load_config(joinpath(root,"config.toml"))
    cfg.microphysics.include_deuterium && cfg.microphysics.include_h2_ali &&
        cfg.radiation.enabled && cfg.radiation.edges_ev[1]==0.7551 &&
        cfg.mesh.geometry==:spherical && cfg.mesh.mode==:eulerian || error("Unexpected cloud")
    verify_cloud_inputs(root,pin,0,stop)
    b=zeros(cfg.radiation.ngroups)
    println(io,"step,time_s,time_lo_s,shell,r_cm,V,rho,T,xH2,xHD,nH,nHD,E,b,j,alpha,net")
    for k in 0:stop
        s=archived_cloud_state(root,cfg,k)
        s.nz==101 && s.nh2lev>0 && iszero(first(s.r)) || error("Expected 101-shell line run")
        for i in 1:84
            emit(io,s,cfg,i,b)
        end
    end
end

function main(args)
    stop=parse(Int,args[1])
    for (root,pin,path) in Iterators.partition(args[2:end],3)
        ispath(path) && error("Output exists")
        open(io->audit(io,root,pin,stop),path,"w")
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    main(ARGS)
end
