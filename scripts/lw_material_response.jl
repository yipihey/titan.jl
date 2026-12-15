# Load with -L before cloud_lw_partition.jl. Probe a brighter LW group on
# copies only. Never offer these inconsistent states to the step controller.
using Titan
using Titan.Constants: EV_ERG, H_PLANCK, C_LIGHT
using Titan.AtomicData: h2_lw_shield
using Titan.Residuals: idx_x, idx_E, idx_F
using Titan.PrimordialNet: I_H2

# A more specific observer for the original untyped incoming check.
function incoming_check(st::Titan.State.SimState,old,cfg,bc,L,dt,theta,grid,
                        scales,weights,dmax,trueres,admissible)
    ok=invoke(incoming_check,Tuple{Vararg{Any,13}},st,old,cfg,bc,L,dt,theta,grid,
              scales,weights,dmax,trueres,admissible)
    isnothing(ok) && return ok
    @assert !holding_lw[] && checking_lw[] && old.lines !== nothing
    @assert basename(PROGRAM_FILE)=="cloud_lw_partition.jl"
    edges=cfg.radiation.edges_ev
    @assert edges[2:3]==[11.2,13.58993546844375]
    width=(edges[3]-edges[2])*EV_ERG/H_PLANCK
    c=1.38e-12*C_LIGHT/(4π*1e-21*width)
    tol=cfg.solver.newton_tol
    n=st.nz
    function probe(candidate)
        sink=Titan.Trbdf2._line_snapshot(candidate,old,cfg,bc,L,dt,theta,grid)
        w=Titan.Residuals._resid_ws(Float64,n,L.ng,L.ns,st.nnuc)
        sh=[h2_lw_shield(w.N_H2_col[k],w.Tθ[k]) for k in 1:n]
        h2=0.5 .* sink[:nH_tot] .* w.xθ[I_H2,:]
        (;rows=sink[:residual],lw=getproperty.(sink[:h2_sources],:lw),
          h2,sh,E=copy(w.Eθ[3,:]),mass=copy(sink[:dm]),cs=copy(sink[:cs]))
    end
    base=probe(st)
    @assert all(>(0),base.h2) && all(x->0<x<=1,base.sh)
    at(k,i)=(k-1)*L.neqn+i
    function norm(rows,i)
        j=at.(1:(n+1),i)
        maximum(p->weights[p]*abs(scales[p]>0 ? rows[p]/scales[p] : rows[p]),j)
    end
    energy,flux=idx_E(L,3),idx_F(L,3)
    # Use the same frozen weights as the check. Normalize the added
    # stage energy to unshielded dissociation exposure over its dt.
    for exposure in (0.,tol/1000,tol,1000tol,1.)
        candidate=copy(st)
        candidate.E[3,:] .+= exposure/(theta*dt*c)
        a=probe(candidate)
        @assert a.h2==base.h2 && a.sh==base.sh
        norms=[norm(a.rows,i) for i in 1:L.neqn]
        rest=maximum(norms[i] for i in eachindex(norms) if i!=energy && i!=flux)
        direct=dt .* (base.lw.-a.lw) ./ a.h2
        # Compare the measured reaction difference with the analytic
        # energy derivative at this fixed temperature and shielding column.
        expected=(dt*c) .* a.sh .* (a.E.-base.E)
        for k in 1:n
            scale=dt*(abs(base.lw[k])+abs(a.lw[k]))/a.h2[k]+abs(expected[k])
            @assert abs(direct[k]-expected[k])<=32eps()*scale
        end
        gas=maximum(k->dt*abs(a.rows[at(k,L.it)]-base.rows[at(k,L.it)])/
                    (base.mass[k]*base.cs[k]^2),1:n)
        peak,zone=findmax(direct)
        Experiment.append_row(joinpath(folder,"response.csv"),
            (;step=st.step+1,solve=count_lw[],theta,dt,exposure,tol,
              delta_E=exposure/(dt*c),min_shield=minimum(a.sh),max_shield=maximum(a.sh),
              peak,zone,centre=direct[1],gas,hydrogen=norms[idx_x(L,I_H2)],
              thermal=norms[L.it],momentum=norms[L.iu],rest,
              radiation=max(norms[energy],norms[flux]),joint=maximum(norms)))
    end
    # Clear the perturbed residual scratch and prove restoration.
    @assert isequal(probe(st),base)
    ok
end
