"""Iterate H₂ excess luminosity with the simultaneous continuum and chemistry solve."""
module IonLineTransport
import ..IonTransport as RT
import ..IonExchange as X
import ..PrimordialCell as Cell
using Titan.Trbdf2: _line_continuum, H2Coupling
using Titan.H2Lines: solve_h2_ali!

function background(m,t,cia_sha)
    κ=zeros(size(t.div))
    emiss=similar(κ)
    for (k,s) in enumerate(t.states)
        c=t.c[k]
        x=merge(m.cells[k],(;E=s.E,interval=(0.,c[4],m.width[k])))
        # Sample the same opacity routine before the thermal CIA mean is
        # added. _line_continuum adds CIA evaluated at each line frequency.
        X.emissivity(Cell.at_temperature(x,s.T),c[1:3],s.d,s.ions,m.ot;
                     line_background=(view(κ,:,k),view(emiss,:,k)))
    end
    n=map(j->[getproperty(s.d,j) for s in t.states],(:nH,:nH2,:nHe,:nHp,:ne))
    (;κ,emiss,n,ρ=m.rho,T=getproperty.(t.states,:T),edges=m.rad.edges_ev,cia_sha)
end

# Measure both shell feedback and escaping power, even if individual
# shell cooling and heating almost cancel in the volume integral.
function balance(volume,gas,dt,held,ws)
    power=diff(ws.luminosity)
    change=power.-held
    material=volume.*(ws.Λ_net.-ws.Λ_cont)
    norm=sum(abs,power)
    relative=ratio(sum(abs,change),norm)
    closure=ratio(sum(abs,power.-material),norm)
    thermal=maximum(abs(dt*change[k]/volume[k])/(5/3*s.pressure) for (k,s) in enumerate(gas))
    (;power,relative,thermal,closure,L=last(ws.luminosity))
end
ratio(a,b)=iszero(a) ? 0. : a/b

# Reuse is local to one step with fixed tables and solver settings. Store
# a snapshot, since the next solve can return arrays with the same identity.
same_input(input,previous)=!isnothing(previous) && isequal(input,previous.input)

function transfer!(lines,input,previous)
    if same_input(input,previous)
        return previous.stats,true
    end
    (;r,u,x,T_cmb)=input
    continuum=_line_continuum(x,lines.tables.model.transitions)
    stats=solve_h2_ali!(lines.ws,r,x.T,x.n...,continuum;tables=lines.tables,u,T_cmb,tol=1e-12)
    stats,false
end

function step(m,old,dt,lines,cfg,held;allowance=0.,report=identity,observe=identity,solve=RT.step,
              reuse=false,reuse_lines=reuse)
    @assert length(held)==length(m.cells)==lines.ws.nz && all(isfinite,held)
    @assert cfg.microphysics.include_h2_ali && cfg.microphysics.h2_tables_sha256==lines.tables.source_sha256
    ws=lines.ws
    tol=cfg.solver.h2_coupling_tol
    guess=(;)
    previous=nothing
    for pass in 1:cfg.solver.newton_max_iter
        # Keep step history fixed. Only seed-aware solves can opt in.
        result=solve(merge(m,(linepower=held,)),old,dt;polish=true,allowance,
                       observer=row->observe((;pass,row...)),guess...)
        reuse && (guess=(seed=result.state,))
        mesh=get(result,:m,m)
        u=hasproperty(result.state,:u) ? result.state.u : zeros(length(mesh.r))
        x=background(mesh,result.t,cfg.microphysics.cia_tables_sha256)
        input=(;mesh.r,u,x,T_cmb=m.rad.t_cmb)
        stats,reused=transfer!(lines,input,previous)
        stats.converged || error("Unresolved H₂ populations at pass $pass")
        check=balance(mesh.volume,result.state.gas,dt,held,ws)
        # Report the statistics of the originating solve on a cache hit.
        # Observers receive the live workspace and must treat it as read-only.
        report((;pass,result,stats,check,held,ws,reused))
        check.closure<=tol || error("H₂ material and transport disagree by $(check.closure)")
        if max(check.relative,check.thermal)<=tol
            return (;result,power=check.power,pass)
        end
        held=check.power
        reuse_lines && (previous=(;input=deepcopy(input),stats))
    end
    error("Unresolved H₂ and continuum feedback")
end
end
