# Local sensitivity of the existing six-species equations. Discard
# every trial after evaluation. No writes to states or solver files.
abspath(PROGRAM_FILE)==(@__FILE__) || error("Run this offline in a new process")
include("cloud_refined_h2.jl")
import Titan.PrimordialNet as Net
import Titan.Residuals as Res

# Extend only the scratch and linear solve dispatch for arbitrary precision.
# The reference uses generic LU with the original collisional-radiative
# matrix. No derivative workspace is needed for finite differences.
Titan.ModelAtom._ift_ws_type(::Type{BigFloat}) = Nothing
Titan.ModelAtom._solve_mmat_ift_ws(::Titan.ModelAtom._AtomWS{BigFloat,Nothing},A::Matrix{BigFloat},B::Matrix{BigFloat}) = A \ B

function stage_input(w,cfg,k,theta)
    ng = size(w.Eθ,1)
    edges = cfg.radiation.edges_ev
    pt = Res.get_opacity_table(ng,edges,cfg.microphysics.cia_tables_sha256).pt
    y = w.Yθ[:,k]
    ρ = w.dθ[k]
    _,_,doh,_ = Res._chem_comp_from_nuc(Float64,ρ,cfg,y)
    m=Res._coupled_metal_comp(ρ,cfg,y)
    sp=Net.species_densities(ρ,w.X_z[k],w.Y_z[k],w.xθ[1,k],w.xθ[2,k],w.xθ[3,k],w.xθ[4,k];
      xDp=w.xθ[5,k],xHD=w.xθ[6,k],include_D=true,d_over_h=doh)
    hi=Res.metal_ions_fixed_hhe(ρ,w.Tθ[k],sp.nH2,sp.nH,sp.nHp,sp.nHe,sp.nHep,sp.nHepp,sp.ne,m;
        par=Res.DEFAULT_HSPAR,mode=cfg.microphysics.metal_eos_mode)
    (;y,ρ,T=w.Tθ[k],x=w.xθ[:,k],X=w.X_z[k],Y=w.Y_z[k],doh,E=w.Eθ[:,k],
      # The next residual pass reuses the atom summary buffer.
      edges,pt,hi,N=w.N_H2_col[k],dr=w.rθ[k+1]-w.rθ[k],cr=deepcopy(w.cr_trips[k]),
      cols=theta==0.5 ? (w.N_col_H_θ[k],w.N_col_He1_θ[k],w.N_col_He2_θ[k]) : (w.N_col_H_n[k],w.N_col_He1_n[k],w.N_col_He2_n[k]))
end

function rates(d,x;atoms=false)
    S = eltype(x)
    T,ρ = S(d.T),S(d.ρ)
    b = similar(x,length(d.E))
    Res.planck_group_fracs!(b,T,length(d.E),d.edges)
    r = Net.primordial_rhs(ρ,T,x[1],x[2],x[3],x[4],S.(d.E),b,d.pt;
        hi=d.hi,X=S(d.X),Y=S(d.Y),d_over_h=S(d.doh),xDp=x[5],xHD=x[6],include_D=true,
        N_H2_col=S(d.N),dr=S(d.dr),cr_trip=atoms ? nothing : d.cr,
        N_col_H=S(d.cols[1]),N_col_He1=S(d.cols[2]),N_col_He2=S(d.cols[3]))
    [r.dx_Hp,r.dx_H2,r.dx_Hep,r.dx_Hepp,r.dx_Dp,r.dx_HD]
end

# Independent, arbitrary precision reference for a small set of chemical rows.
# Central differences balance the O(h^2) derivative error with O(eps/h)
# roundoff. Test convergence by repeating at double precision.
function local_root(f,x)
    y = copy(x)
    rel = cbrt(eps(BigFloat))
    tolerance = sqrt(eps(BigFloat))
    for iter in 1:8
        r = f(y)
        J = Matrix{BigFloat}(undef,length(x),length(x))
        for j in eachindex(x)
            h = abs(y[j])*rel
            h>0 || error("Need positive fractions")
            a,b = copy(y),copy(y)
            a[j] += h
            b[j] -= h
            J[:,j] = (f(a)-f(b))/(2*h)
        end
        dy = J \ r
        y -= dy
        all(v -> 0<v<1,y) || error("Root left physical domain")
        if maximum(abs,dy ./ y) <= tolerance
            return (;y,gap=f(y),iters=iter)
        end
    end
    error("Newton iteration did not converge")
end

function sample_stage(st,old,cfg,bc,L,h,theta)
    sink = _line_snapshot(st,old,cfg,bc,L,h,theta,nothing)
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    d = stage_input(w,cfg,1,theta)
    d.x==w.xθ[:,1] && rates(d,d.x)==w.dx_dt[:,1] || error("Different rates at stage")
    new,prev,mass = w.dmn[1],old.dm[1],w.dmθ[1]
    storage = (new*w.xn[:,1] - prev*old.x_chem[:,1])/h
    adv = [w.dmdt[2]*vanleer_face(view(w.xθ,s,:),w.rθ,w.rcθ,w.ur[2],2,st.nz) for s in 1:L.ns]
    mix = -w.C_mix[2]*(w.xθ[:,2]-w.xθ[:,1])
    lhs = storage+adv+mix
    row = [sink[:residual][idx_x(L,s)] for s in 1:L.ns]
    lhs - mass*w.dx_dt[:,1] == row || error("Stage residual mismatch")
    (;d,h,theta,new,prev,mass,row,storage,adv,mix,lhs)
end
function solve_local(a,ids)
    (;d,mass,h,new,theta,lhs)=a
    x = BigFloat.(d.x)
    function residual(y)
        trial = copy(x)
        trial[ids]=y
        rhs = rates(d,trial;atoms=true)
        BigFloat(h).*(BigFloat.(lhs[ids])./mass - rhs[ids]) + BigFloat(new)/mass/theta .* (y-x[ids])
    end
    y = copy(x)
    if 3 in ids
        r = d.cr.He1.S_eff/d.cr.He1.α_eff_ne
        s = d.cr.He2.S_eff/d.cr.He2.α_eff_ne
        y[3] = r/(1+r+r*s)
        y[4] = s*y[3]
    end
    result = local_root(residual,y[ids])
    y[ids] = result.y
    hi = BigFloat.(Float64.(result.y))
    lo = Float64.(result.y-hi)
    (;lo,split_gap=residual(hi+lo),initial=x,sol=y,gap=result.gap,iters=result.iters,basegap=residual(x[ids]),
      rounded=residual(hi))
end

function thermal_response(d,x,cfg)
    p,e,_ = Res.eval_eos(d.ρ,d.T,cfg;Y_nuc=d.y,x_chem=x,E_g=d.E,dr=d.dr,
                         N_col_H=d.cols[1],N_col_He1=d.cols[2],N_col_He2=d.cols[3])
    sp = Net.species_densities(d.ρ,d.X,d.Y,x[1],x[2],x[3],x[4];xDp=x[5],xHD=x[6],
                               include_D=true,d_over_h=d.doh)
    (;p,e,ne=sp.ne+d.hi.ne_I)
end

function local_rows(a,cfg,k,out)
    (;d,theta,h,mass,new,storage,adv,mix,row)=a
    original=thermal_response(d,d.x,cfg)
    # Confirm that recomputing atomic rates has exactly the same value at
    # the archived inputs before probing arbitrary precision.
    rates(d,d.x;atoms=true)==rates(d,d.x) || error("Different reconstructed atoms")
    for ids in ([2,6],collect(1:6)), bits in (128,256)
        setprecision(BigFloat,bits) do
            sol=solve_local(a,ids)
            x=Float64.(sol.sol)
            all(i->x[i]+x[i+1]<1,1:2:5) || error("No neutral complement")
            thermo=thermal_response(d,x,cfg)
            for (j,i) in enumerate(ids)
                rec=(;step=k,theta,count=length(ids),bits,iter=sol.iters,species=i,
                     T=d.T,rho=d.ρ,h,mass,new,
                     storage=storage[i],adv=adv[i],mix=mix[i],residual=row[i],
                     raw_gap=row[i]*h/mass,wide_gap=Float64(sol.basegap[j]),
                     x0=d.x[i],x=x[i],delta=Float64(sol.sol[i]-sol.initial[i]),
                     solved_gap=Float64(sol.gap[j]),rounded_gap=Float64(sol.rounded[j]),
                     low=sol.lo[j],split_gap=Float64(sol.split_gap[j]),
                     p0=original.p,p=thermo.p,e0=original.e,e=thermo.e,
                     ne0=original.ne,ne=thermo.ne)
                all(isfinite,values(rec)) || error("Nonfinite local test")
                Experiment.append_row(out,rec)
            end
        end
    end
end

function local_audit(lit,root,pin,folder,out,steps;sources=false)
    ispath(out) && error("Need new output")
    inputs=sort!(unique(vcat(steps.-1,steps)))
    verify_cloud_inputs(root,pin,inputs)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    sources && mkdir(out)
    for k in steps
        before=archived_cloud_state(root,cfg,k-1)
        after=archived_cloud_state(root,cfg,k)
        L=Experiment.check_layout(before,cfg)
        mid,c=Titan.load_checkpoint(joinpath(folder,string(k),"tr-stage-only.h5"))
        ref,b=Titan.load_checkpoint(joinpath(folder,string(k),"bins-1.h5"))
        c==b==cfg && isequal(ref,after) && mid.r==after.r==before.r || error("Unmatched stage")
        old_n=build_old_stage(before,cfg)
        old_s=combine_bdf2_old(before,mid,cfg;bc,old_n)
        stages = (sample_stage(mid,old_n,cfg,bc,L,GAMMA*after.dt,0.5),
                  sample_stage(after,old_s,cfg,bc,L,C2*after.dt,1.))
        if sources
            # Hot, dense stages can lose more than 75 bits in the net
            # source. Keep 128 bits for measuring the loss and test
            # convergence of rounded impulses at 256 and 512 bits.
            source_pair(out,"archive",k,k,before,cfg,stages;precisions=(128,256,512))
        else
            for a in stages
                local_rows(a,cfg,k,out)
            end
        end
    end
    verify_cloud_inputs(root,pin,inputs)
end

if !isempty(ARGS) && first(ARGS)=="--archive-sources"
    length(ARGS)>=7 || error("Expected --archive-sources TABLES RUN PIN TRACE NEW_DIR STEPS...")
    include("cloud_stage_sources.jl")
    local_audit(ARGS[2:6]...,parse.(Int,ARGS[7:end]);sources=true)
elseif !isempty(ARGS) && first(ARGS)=="--sources"
    length(ARGS)==7 || error("Expected --sources TABLES RUN PIN STAGES TRIALS OUTPUT")
    include("cloud_stage_sources.jl")
    audit_sources(ARGS[2:end]...)
else
    length(ARGS)>=6 || error("Expected TABLES RUN PIN TRACE CSV STEPS...")
    local_audit(ARGS[1:5]...,parse.(Int,ARGS[6:end]))
end
