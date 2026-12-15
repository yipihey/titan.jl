# Restricted LW Newton experiment. Work only on copies of a fully
# recorded material solve. No accepted state, cache or field is edited.
using LinearAlgebra, Serialization, SHA
if abspath(PROGRAM_FILE)==(@__FILE__)
    const lag_angles=!isempty(ARGS) && first(ARGS)=="--lagged"
    lag_angles && popfirst!(ARGS)
    length(ARGS)>=6 || error("Expected [--lagged] TABLES RUN PIN TRACE OUT STEPS...")
    driver=joinpath(@__DIR__,"cloud_ir_coupled.jl")
    src=read(driver,String)
    bytes2hex(sha256(src))=="d61fdbbc7f7b7c8731f935ab1b1f9ed2ce937812589f8fc92aada63504cfecde" ||
        error("Review streaming equations")
    body=first(split(src,"if ARGS==[\"--test\"]"))
    Base.include_string(Main,replace(body,
        "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use a fresh Julia process\")"=>""),driver)
end
abspath(PROGRAM_FILE)==(@__FILE__) && use_ray_rows!(ARGS[2])
using Titan.NewtonKrylov: jv_ad!
using Titan.Residuals: idx_F, compute_scales
using Titan.MultigroupRad: flux_tie_weight
import ForwardDiff

# Lag the angular response only in the derivative, as in the band
# preconditioner. All trial residuals still use the complete sweep.
function local_lw_jv!(w,d,st,x,sc,cfg,bc,L)
    D=Titan.NewtonKrylov._NKJvDual
    v=[D(0.,ForwardDiff.Partials((a,))) for a in d]
    r=similar(v)
    Titan.Residuals.residual!(r,v,st,x.old,sc,cfg,bc,L,x.dt,x.theta;
        u_grid_prescribed=x.grid,freeze_nonlocal=true,lresp_mode=3)
    for i in eachindex(w)
        w[i]=ForwardDiff.partials(r[i],1)
    end
end

function replay_rays(x)
    s=Stream(x.st.r,128)
    a=x.angular
    # Rebind the saved angular values to this process's geometry.
    g=s.geometry.disk
    @assert all(k->isequal(getfield(g,k),getfield(a.grid,k)),fieldnames(typeof(g)))
    f=CT.Field(g,a.spacing,a.pieces,a.ends,a.energy,a.average,a.power_c,
               a.incoming,a.difference,a.left,a.right)
    if x.theta==0.5
        s.old=f
    else
        @assert x.theta==1
        s.midpoint=f
        s.dt1=x.dt1
    end
    runtime[]=s
end

# Keep all material, line and other group variables fixed. Each evaluation
# still recomputes the angular moments from the current group energies.
function lw_rows(st,x,cfg,bc,L)
    sink=Titan.Trbdf2._line_snapshot(st,x.old,cfg,bc,L,x.dt,x.theta,x.grid)
    w=_resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    rows=sink[:residual]
    residual=Float64[]
    bound=Float64[]
    optical(k)=w.dθ[k]*w.chi_m[3,k]*(w.rθ[k+1]-w.rθ[k])
    for j in 2:st.nz
        tau=(optical(j-1)+optical(j))/2
        flux_tie_weight(tau,cfg.radiation.flux_tie_lo,cfg.radiation.flux_tie_hi)==1 || continue
        h=w.h_edd[3,j]
        F=w.Fθ[3,j]/C_LIGHT
        left,right=w.Eθ[3,j-1],w.Eθ[3,j]
        gap=F-h*(h>=0 ? left : right)
        # This cloud has a zero incident dipole in the LW bin.
        @assert w.Aθ[j]*gap==rows[(j-1)*L.neqn+idx_F(L,3)]
        push!(residual,abs(gap)/max(abs(F),left,right))
        push!(bound,abs(F)/max(left,right))
    end
    @assert !isempty(bound)
    gas=[rows[(i-1)*L.neqn+L.it] for i in 1:st.nz]
    acoustic=sink[:dm].*sink[:cs].^2
    (;rows,gas,acoustic,thin=length(bound),gap=maximum(residual),bound=maximum(bound),
      failures=count(>(1),bound))
end

function lw_system(st,x,cfg,bc,L,lagged)
    n=st.nz
    sc=compute_scales(st,cfg;dt=x.dt)
    ie=[(k-1)*L.neqn+idx_E(L,3) for k in 1:n]
    jf=[(j-1)*L.neqn+idx_F(L,3) for j in 1:n+1]
    indices=vcat(ie,jf)
    # E uses a fractional update. Normalize F by local c E or its own
    # magnitude, whichever is larger. Neither column uses other bins.
    energy=st.E[3,:]
    face=[max(abs(st.F[3,j]),C_LIGHT*max(energy[max(1,j-1)],energy[min(n,j)])) for j in 1:n+1]
    columns=vcat(ones(n),face./sc.s_F[3,:])
    @assert all(>(0),energy) && all(v->0<v<Inf,columns)
    J=zeros(2n+1,2n+1)
    d=zeros(L.neqn*(n+1))
    w=similar(d)
    if lagged
        # The limited advective and pressure terms reach two neighbours.
        for color in 1:5
            d[ie[color:5:n]].=1
            local_lw_jv!(w,d,st,x,sc,cfg,bc,L)
            for i in color:5:n
                for k in max(1,i-2):min(n+1,i+2)
                    k<=n && (J[k,i]=w[ie[k]])
                    J[n+k,i]=w[jf[k]]
                end
            end
            fill!(d,0)
        end
        probe=cos.(1:n)
        d[ie]=probe
        local_lw_jv!(w,d,st,x,sc,cfg,bc,L)
        A=view(J,:,1:n)
        # Compare in units of absolute row contributions. This is a
        # roundoff check of the colour unpacking, not solver accuracy.
        @assert all(abs.(A*probe-w[indices]).<=128eps().*(abs.(A)*abs.(probe)))
        fill!(d,0)
    else
        # The angular sweep depends on E, so its columns are nonlocal.
        for (i,k) in enumerate(ie)
            d[k]=1
            jv_ad!(w,d,st,x.old,sc,cfg,bc,L,x.dt,x.theta;u_grid_prescribed=x.grid,lresp_mode=3)
            J[:,i]=w[indices]
            d[k]=0
        end
    end
    # A flux contributes to its own momentum row and at most the two
    # neighbouring energies (divergence and force work). Alternate
    # faces have disjoint supports. Verify against an uncoloured Jv.
    for start in 1:2
        for j in start:2:n+1
            d[jf[j]]=columns[n+j]
        end
        jv_ad!(w,d,st,x.old,sc,cfg,bc,L,x.dt,x.theta;u_grid_prescribed=x.grid,lresp_mode=3)
        for j in start:2:n+1
            J[n+j,n+j]=w[jf[j]]
            for i in max(1,j-1):min(n,j)
                J[i,n+j]=w[ie[i]]
            end
        end
        fill!(d,0)
    end
    probe=sin.(1:n+1)
    d[jf]=columns[n+1:end].*probe
    jv_ad!(w,d,st,x.old,sc,cfg,bc,L,x.dt,x.theta;u_grid_prescribed=x.grid,lresp_mode=3)
    A=view(J,:,n+1:2n+1)
    # Each output combines at most two columns. Allow for the products
    # and summation in the force work, divergence or mixed flux row.
    @assert all(abs.(A*probe-w[indices]).<=32eps().*(abs.(A)*abs.(probe)))
    (;J,indices,energy,face)
end

function lw_probe(x,cfg,bc,solve,out,budget,lagged=false;mid=nothing)
    st=copy(x.st)
    L=Experiment.check_layout(st,cfg)
    n=st.nz
    step=st.step+1
    original=lw_rows(st,x,cfg,bc,L)
    hasproperty(x,:rows) && @assert isequal(original.rows,x.rows)
    start=isnothing(mid) ? :recorded : :midpoint
    if !isnothing(mid)
        @assert x.theta==1 && mid.r==st.r
        st.E[3,:]=mid.E[3,:]
        st.F[3,:]=mid.F[3,:]
    end
    for iter in 0:budget
        a=(iter==0 && isnothing(mid)) ? original : lw_rows(st,x,cfg,bc,L)
        b=lw_system(st,x,cfg,bc,L,lagged)
        r=a.rows[b.indices]
        scale=vec(sum(abs,b.J;dims=2))
        @assert all(s->0<s<Inf,scale)
        rel=abs.(r)./scale
        rhs=-r./scale
        M=b.J./scale
        d=M\rhs
        @assert all(isfinite,d)
        lin=maximum(abs,M*d-rhs)
        E=b.energy.+b.energy.*d[1:n]
        F=st.F[3,:].+b.face.*d[n+1:end]
        @assert all(isfinite,d) && all(isfinite,E) && all(isfinite,F)
        delta=maximum(abs,d)
        small=max(maximum(rel),delta,a.gap)<=cfg.solver.newton_tol && a.failures==0
        gas_change=maximum(abs,(a.gas.-original.gas).*x.dt./original.acoustic)
        gas=maximum(abs,a.gas.*x.dt./a.acoustic)
        negative=count(<=(0),E)
        status=small ? :resolved : negative>0 ? :infeasible_direction :
            iter==budget ? :budget : :update
        entry=(;step,solve,theta=x.theta,start,iter,lagged,a.thin,a.gap,a.bound,a.failures,
               energy=maximum(rel[1:n]),flux=maximum(rel[n+1:end]),lin,
               delta,negative,lowest=minimum(E),node=argmin(E),gas,gas_change,status)
        Experiment.append_row(joinpath(out,"block.csv"),entry)
        for k in 1:n
            Experiment.append_row(joinpath(out,"shells.csv"),
                (;step,solve,start,iter,k,E=b.energy[k],F=st.F[3,k+1],trial_E=E[k],trial_F=F[k+1],
                  energy=r[k],flux=r[n+k+1],scale_E=scale[k],scale_F=scale[n+k+1]))
        end
        println(entry)
        flush(stdout)
        status==:update || return (;st,entry)
        st.E[3,:]=E
        st.F[3,:]=F
    end
end

function block_audit(lit,root,pin,trace,out,steps;budget=8,lagged=false)
    BLAS.get_num_threads()==Threads.nthreads()==1 || error("Use one thread")
    verify_cloud_inputs(root,pin,0,23)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    @assert cfg.radiation.edges_ev[2:3]==[11.2,13.58993546844375]
    mkdir(out)
    for k in steps
        dir=joinpath(trace,string(k))
        lines=readlines(joinpath(dir,"angular.csv"))
        mid=nothing
        for (row,theta) in zip(lines[end-1:end],(0.5,1.0))
            solve=parse(Int,split(row,',')[2])
            x=deserialize(joinpath(dir,"stage-$solve.jls"))
            @assert x.st.step+1==k && x.theta==theta && last(split(row,','))=="true"
            replay_rays(x)
            lw_probe(x,cfg,bc,solve,out,budget,lagged)
            if theta==0.5
                mid=x.st
            else
                lw_probe(x,cfg,bc,solve,out,budget,lagged;mid)
            end
        end
    end
    verify_cloud_inputs(root,pin,0,23)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    block_audit(ARGS[1:5]...,parse.(Int,ARGS[6:end]);lagged=lag_angles)
end
