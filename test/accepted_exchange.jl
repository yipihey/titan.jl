# Offline probe of the accepted held-field equations. Retain only the
# stages whose residual vectors reach the step ledger, including retries.
using Titan.MeshMotion: zone_volume
import Titan.Trbdf2 as TRProbe
const captures = Dict{Float64,Tuple{Vector{Float64},Vector{NamedTuple}}}()

function capture_exchange(st,old,nk,cfg,bc,L,dt,theta,sink,status)
    @assert cfg.radiation.compensated_exchange && L.ng==6
    tol=cfg.solver.newton_tol
    @assert TRProbe._held_gas_closed(sink,L,dt,tol)
    trial=copy(st)
    room=tol-status.dmax
    delta=TRProbe._thermal_proposal!(trial,L,dt,theta,sink[:residual],sink[:dm],
        sink[:cs],sink[:kap_E],sink[:rad_therm],nk.floor_mask,tol,room)
    after=TRProbe._line_snapshot(trial,old,cfg,bc,L,dt,theta,nothing)
    @assert after[:rad_therm]==sink[:rad_therm]
    probe_material && capture_material(st,trial,old,cfg,bc,L,dt,theta,sink,after)
    data=NamedTuple[]
    for k in 1:st.nz
        dm=sink[:dm][k]
        cs=sink[:cs][k]
        volume=zone_volume(st.r[k],st.r[k+1],true)
        combined=sink[:rad_therm][k]
        offset=(k-1)*L.neqn
        temp=sink[:residual][offset+L.it]
        post_temp=after[:residual][offset+L.it]
        for g in 1:L.ng
            i=offset+idx_E(L,g)
            energy=st.E[g,k]
            kap=sink[:kap_E][g,k]
            power=sink[:residual][i]
            post=after[:residual][i]
            shift=(trial.E[g,k]-energy)+(trial.E_lo[g,k]-st.E_lo[g,k])
            push!(data,(;dt,theta,tol,room,delta,k,g,volume,dm,cs,combined,temp,post_temp,
                        masked=nk.floor_mask[i],energy,kap,power,shift,post))
        end
    end
    captures[theta]=(sink[:residual],data)
    nothing
end

function save_probe(dir,state,lines)
    for (theta,rows) in ((0.5,lines.midpoint_rows),(1.,lines.endpoint_rows))
        saved,table=pop!(captures,theta)
        @assert rows===saved
        for item in table
            Experiment.append_row(joinpath(dir,"exchange.csv"),(;step=state.step,item...))
        end
        if probe_material
            for row in pop!(responses,theta)
                Experiment.append_row(joinpath(dir,"material.csv"),(;step=state.step,row...))
            end
        end
    end
end

# Resolve the response in each combined gas + radiation shell. A zero
# index denotes the original stage, 1:6 update one band at a time, and
# 7 updates all six. The same held transfer is used throughout.
const responses=Dict{Float64,Vector{NamedTuple}}()

function capture_material(st,trial,old,cfg,bc,L,dt,theta,sink,after)
    terms=NamedTuple[]
    for band in 0:(L.ng+1)
        test=copy(st)
        for g in 1:L.ng
            band in (g,L.ng+1) || continue
            test.E[g,:].=trial.E[g,:]
            test.E_lo[g,:].=trial.E_lo[g,:]
        end
        diag=TRProbe._line_snapshot(test,old,cfg,bc,L,dt,theta,nothing)
        w=Titan.Residuals._resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
        @assert w.En==test.E && w.E_lo==test.E_lo && w.dVn==w.dVθ==old.dV
        @assert w.dmθ==sink[:dm] && w.kap_E==diag[:kap_E] && w.emiss==diag[:emiss]
        if band in (0,L.ng+1)
            ref=band==0 ? sink : after
            @assert diag[:residual]==ref[:residual]
        end
        for k in 1:st.nz
            sink[:rad_therm][k] || continue
            for g in 1:L.ng
                specific=Titan.Residuals._group_exchange(w,old,g,k,theta,true)
                power=diag[:residual][(k-1)*L.neqn+idx_E(L,g)]
                push!(terms,(;theta,k,g,band,hi=w.En[g,k],lo=w.E_lo[g,k],
                    prior=old.E[g,k],prior_lo=old.ir.energy_lo[g,k],mean=w.Eθ[g,k],
                    kap=w.kap_E[g,k],emiss=w.emiss[g,k],line=w.Λ_line[g,k],specific,power))
            end
        end
    end
    responses[theta]=terms
end
