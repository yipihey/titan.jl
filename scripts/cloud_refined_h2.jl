# Re-evaluate the actual central continuity equations on the saved
# TR and BDF states. No chemical channel summation or Float32 export.
include("refine_cloud_step.jl")
include("verified_cloud.jl")
using Titan.Residuals: idx_x
using Titan.PrimordialNet: I_HP, I_HD
using Titan.StellarDiagnostics: surfaces

function central_rows(st,old,cfg,bc,L,dt,theta; profile=nothing)
    sink = _line_snapshot(st,old,cfg,bc,L,dt,theta,nothing)
    rows = sink[:residual]
    if profile !== nothing
        # Save the kinetic source and the actual residual independently
        # of the transport reconstruction in check_molecular_rows.py.
        w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
        cfg.mesh.mode===:eulerian && cfg.mesh.geometry===:spherical &&
            cfg.microphysics.include_deuterium && bc.inner_kind===:wall &&
            bc.x_outer===nothing && w.dmdt[1]==0 && w.dmθ==sink[:dm] &&
            w.xθ==sink[:h2_x] && w.dx_dt[I_H2,:]==sink[:dxH2_dt] ||
            error("Expected a fixed spherical H₂ and HD profile with interior boundary composition")
        for k in 1:st.nz
            off=(k-1)*L.neqn
            data=(;k,mass=w.dmn[k],stage_mass=w.dmθ[k],flow=w.dmdt[k+1],mix=w.C_mix[k+1],
                  mass_row=rows[off+L.id],h2=w.xθ[I_H2,k],hd=w.xθ[I_HD,k],
                  h2_rate=w.dx_dt[I_H2,k],hd_rate=w.dx_dt[I_HD,k],
                  h2_row=rows[off+idx_x(L,I_H2)],hd_row=rows[off+idx_x(L,I_HD)])
            all(isfinite,values(data)) || error("Invalid molecular row")
            Experiment.append_row(profile.file,(;profile.id...,theta,dt,data...))
        end
    end
    (;mass=rows[L.id],tracer=rows[idx_x(L,I_H2)],
      chemistry=sink[:dm][1]*sink[:dxH2_dt][1])
end

# Test resolution of the central row at fixed other coordinates. Move
# only a disposable copy. This is a scalar sign bracket, not a coupled
# solve. Roundoff can create more than one sign change near a root.
function bracket_h2(st,old,cfg,bc,L,h,theta,r)
    trial = copy(st)
    base = st.x_chem[I_H2,1]
    xmax = 1-st.x_chem[I_HP,1]
    function sample(n)
        x = nextfloat(base,n)
        0 < x < xmax || error("No local interior bracket")
        trial.x_chem[I_H2,1] = x
        rate = central_rows(trial,old,cfg,bc,L,h,theta).tracer
        isfinite(rate) || error("Nonfinite H2 row")
        rate
    end
    down,up = sample(-1),sample(1)
    lo = hi = 0
    flo = fhi = r.tracer
    while flo > 0
        hi,fhi = lo,flo
        lo = lo==0 ? -1 : 2*lo
        flo = sample(lo)
    end
    while fhi < 0
        lo,flo = hi,fhi
        hi = hi==0 ? 1 : 2*hi
        fhi = sample(hi)
    end
    while hi-lo > 1
        mid = lo + (hi-lo)÷2
        value = sample(mid)
        if value < 0
            lo,flo = mid,value
        else
            hi,fhi = mid,value
        end
    end
    sample(0)==r.tracer && st.x_chem[I_H2,1]==base || error("Changed reference")
    (;base,down,up,lo,hi,xlo=nextfloat(base,lo),xhi=nextfloat(base,hi),flo,fhi)
end

function audit_refined_h2(lit,root,pin,out,pairs; bracket=false,profiles=false)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    mkdir(out)
    for (step,dir) in pairs
        verify_cloud_inputs(root,pin,step-1,step)
        start = archived_cloud_state(root,cfg,step-1)
        target = archived_cloud_state(root,cfg,step)
        L = Experiment.check_layout(start,cfg)
        function saved(file)
            st,c = Titan.load_checkpoint(joinpath(dir,file*".h5"))
            c==cfg && st.r==start.r || error("Grid or model mismatch")
            st
        end
        for n in (1,2,4)
            before = start
            last = saved("bins-$n")
            n==1 && !isequal(last,target) && error("Unmatched reference")
            _clock(last)==_clock(target) || error("Wrong clock")
            for i in 1:(last.step-start.step)
                stem = "bins-$n-step-$i"
                mid,after = saved(stem*"-tr-only"),saved(stem*"-end")
                dt = after.dt
                after.step==before.step+1 && Titan.State.clock_after(_clock(before)...,dt)==_clock(after) ||
                    error("Unmatched substep")
                surf = surfaces(after,cfg)
                Experiment.append_row(joinpath(out,"$step-surface.csv"),
                    (;step,bins=n,i,dt,after.time,after.time_lo,surf.has_protostar,
                      surf.j_hydrostatic,surf.j_surface,surf.M_surface,surf.R_surface,
                      surf.R_accretion_shock,surf.Mdot_surface))
                old_n = build_old_stage(before,cfg)
                old_s = combine_bdf2_old(before,mid,cfg;bc,old_n)
                for (st,old,theta,h,weight) in ((mid,old_n,0.5,GAMMA*dt,1+B_BDF),(after,old_s,1.,C2*dt,1.))
                    profile=profiles ? (;file=joinpath(out,"$step-molecules.csv"),id=(;step,bins=n,i)) : nothing
                    r = central_rows(st,old,cfg,bc,L,h,theta;profile)
                    all(isfinite,values(r)) || error("Nonfinite stage residual")
                    Experiment.append_row(joinpath(out,"$step.csv"),(;step,bins=n,i,theta,h,weight,r...))
                    if bracket && n==1
                        b = bracket_h2(st,old,cfg,bc,L,h,theta,r)
                        Experiment.append_row(joinpath(out,"$step-bracket.csv"),
                            (;step,theta,h,weight,r.tracer,b...))
                    end
                end
                before = after
            end
            isequal(before,last) || error("Substep archive mismatch")
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    bracket,profiles="--bracket" in ARGS,"--profiles" in ARGS
    args = filter(x->x ∉ ("--bracket","--profiles"),ARGS)
    length(args)>=6 && iseven(length(args)) || error("Expected TABLES RUN PIN OUT STEP DIR [...] [--bracket] [--profiles]")
    audit_refined_h2(args[1:4]...,[(parse(Int,args[j]),args[j+1]) for j in 5:2:length(args)];bracket,profiles)
end
