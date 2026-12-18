# Resolve the tiny escaping excess by impact parameter. Only applicable
# if no incident intensity can traverse the last segment in one stage.
include("hot_background.jl")
import Titan.TimeRays as Rays

function audit(lit,root,out,last="1083")
    step=parse(Int,last)
    mkdir(out)
    function annuli(row,sink,w,stage,bc,dt,cfg)
        bands=joinpath(out,"bands99.csv")
        theta=row.theta
        ng,edges=cfg.radiation.ngroups,cfg.radiation.edges_ev
        bath=Titan.MultigroupRad.planck_group_fracs!(zeros(ng),row.T,ng,edges)
        bath .*= A_RAD*row.T^4
        dip=planck_dB_group_fracs!(zeros(ng),row.T,ng,edges)
        dip .*= (4/3)*A_RAD*row.T^4
        for g in 1:ng
            energy=w.Eθ[g,end]
            pressure=w.f_edd[g,end]*energy
            comoving=w.Fθ[g,end]
            net=comoving+row.u*(dip[g]-(4/3)*bath[g])+row.u*bath[g]+row.u*pressure
            g==1 && @assert abs(net-row.net) <= 8eps(abs(comoving))
            Experiment.append_row(bands,(;step,theta,group=g,energy,pressure,comoving,
                incident=C_LIGHT*bath[g]/4,net))
        end
        g=stage.grid.disk
        old=Rays.field(g,stage.old)
        n=length(g.volume)
        chi,q=similar(w.dθ),similar(w.dθ)
        Titan.Residuals._ir_coefficients!(chi,q,w,bc,row.bath,true)
        @assert sink[:ir_match].valid && chi==sink[:ir_chi] && g.rings==1
        power=0.
        for j in eachindex(g.area)
            i=g.offset[j]+n
            len=g.length[i]
            depth=len/(C_LIGHT*row.theta*dt)
            trans,_,source,_,_=Rays.reconstructed_segment(0.,old.outward[i],old.out_lo[i],
                q[n]*len,chi[n]*len,depth,row.bath)
            # exp(-tau-L/h) also attenuates the corrections from the
            # inner face. Fail if a previous segment would be needed.
            @assert iszero(trans) && source>=-row.bath
            flux=C_LIGHT*g.area[j]*source/row.A
            power+=flux
            Experiment.append_row(joinpath(out,"annuli.csv"),(;row.theta,j,inner_cm=w.rθ[j],
                outer_cm=w.rθ[j+1],rho=w.dθ[j],depth,excess=source/row.bath,flux,cumulative=power))
        end
        @assert abs(power-row.angular)<=n*eps(abs(row.angular))
    end
    background(lit,root,joinpath(out,"flux99.csv");control=true,step,observe=annuli)
end

abspath(PROGRAM_FILE)==(@__FILE__) && audit(ARGS...)
