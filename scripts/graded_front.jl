# Time refinement of the H₂ budget at interior shells of a fixed spherical grid.
include("refine_cloud_step.jl")

function front_stage(st,old,cfg,bc,L,dt,θ,shells;species=I_H2)
    s = _line_snapshot(st,old,cfg,bc,L,dt,θ,nothing)
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    w.dmθ == s[:dm] && w.xθ == s[:h2_x] && w.D_if == s[:D_if] ||
        error("Stale stage workspace")
    w.dx_dt[I_H2,:]==s[:dxH2_dt] || error("Chemical source workspace mismatch")
    tracer_terms(w,st,L,s[:residual],shells,species)
end

function tracer_terms(w,st,L,rows,shells,species)
    x = view(w.xθ,species,:)
    # The regular origin has zero area and no neighbouring shell.
    first(shells)==1 && !iszero(w.dmdt[1]) && error("Mass crosses the origin")
    adv(j) = j==1 ? 0.0 : w.dmdt[j]*graded_face(x,w.rθ,w.rcθ,w.ur[j],j,st.nz)
    mix(j) = j==1 ? 0.0 : -w.C_mix[j]*(x[j]-x[j-1])
    # Outward fluxes enter at face k and leave at k+1. Save scalars
    # before the next residual evaluation reuses the workspace.
    map(shells) do k
        (;g=w.dmn[k],dm=w.dmdt[k]-w.dmdt[k+1],adv=adv(k)-adv(k+1),
          mix=mix(k)-mix(k+1),chem=w.dmθ[k]*w.dx_dt[species,k],
          residual=rows[(k-1)*L.neqn+Titan.Residuals.idx_x(L,species)])
    end
end

function front_replay(lit,root,out,step,lo,hi,levels="3")
    shells = parse(Int,lo):parse(Int,hi)
    function observe(before,stage,st,cfg,bc,L,info,lines,res,ledger)
        cfg.mesh.geometry===:spherical && cfg.mesh.mode===:eulerian &&
            cfg.mesh.regular_centre && cfg.convection.enabled && L.iw>0 &&
            1<=first(shells)<=last(shells)<st.nz || error("Expected a fixed cloud excluding the outer boundary")
        dt = info.dt_used
        old = build_old_stage(before,cfg)
        bdf = combine_bdf2_old(before,stage,cfg;bc,old_n=old)
        tr = front_stage(stage,old,cfg,bc,L,GAMMA*dt,0.5,shells)
        last_stage = front_stage(st,bdf,cfg,bc,L,C2*dt,1.,shells)
        for (k,a,b) in zip(shells,tr,last_stage)
            integral(f) = dt*(GAMMA*(1+B_BDF)*getproperty(a,f)+C2*getproperty(b,f))
            row = (;info.step,info.bins,info.bin,k,dt,initial_g=old.dm[k],final_g=b.g,
                   initial_x=before.x_chem[I_H2,k],final_x=st.x_chem[I_H2,k],
                   final_T=st.T[k],outer_u=st.u[k+1],dm_g=integral(:dm),
                   adv_g=integral(:adv),mix_g=integral(:mix),chem_g=integral(:chem),
                   tr_chem_g_s=a.chem,end_chem_g_s=b.chem,
                   tracer_residual_g=integral(:residual))
            all(isfinite,values(row)) || error("Nonfinite budget")
            Experiment.append_row(joinpath(out,"front.csv"),row)
        end
    end
    depth = parse(Int,levels)
    3 <= depth < 8*sizeof(Int) || error("Expected at least three representable refinement levels")
    refine_cloud_step(replay_tables(lit,root),root,out,parse(Int,step),[1<<i for i in 0:depth-1];observe)
end

abspath(PROGRAM_FILE)==(@__FILE__) && front_replay(ARGS...)
