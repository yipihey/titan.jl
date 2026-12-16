# Load with -L in an isolated Run 66 native-LW process. Only the first
# prediction after the material solve may stop on the physical test.
# All verification calls, repeated passes and full solves are unchanged.
using SHA
using Titan.Constants: EV_ERG,H_PLANCK
const predicted_dose=Ref(0.0)

function read_reference(path::String,cfg,initial,contract::Dict)
    # Preserve any native window method between this and the base reader.
    data=invoke(read_reference,Tuple{String,Any,Any,Any},path,cfg,initial,contract)
    contract["methods"][basename(@__FILE__)]=Experiment.digest(@__FILE__)
    contract["trial"]["lw_prediction_dose"]=true
    data
end

function guard_exchange(w,rows,L,n)
    # Keep group terms separate before differencing. Cancellation in the
    # gas and velocity rows can otherwise hide a small radiation response.
    a=C_LIGHT .* w.kap_E .* w.Eθ
    b=copy(w.emiss)
    line=w.Λ_line ./ reshape(w.dθ,1,:)
    force=w.chi_mom[:,2:n] .* w.Fθ[:,2:n] ./ C_LIGHT
    dm=copy(w.dmθ)
    cs=copy(w.csθ)
    @assert all(>(0),dm) && all(>(0),cs)
    momentum=[rows[(j-1)*L.neqn+L.iu] for j in 2:n]
    (;a,b,line,force,dm,cs,momentum)
end

function guard_changes(a,b,gas,trial_gas,dt)
    @assert a.dm==b.dm
    cs=min.(a.cs,b.cs)
    cf=min.(cs[1:end-1],cs[2:end])
    mass=(a.dm[1:end-1].+a.dm[2:end])./2
    heat=abs.(b.a.-a.a).+abs.(b.b.-a.b).+abs.(b.line.-a.line)
    energy=dt .* vec(sum(heat;dims=1)) ./ cs.^2
    impulse=dt .* vec(sum(abs,b.force.-a.force;dims=1)) ./ cf
    matter=dt .* abs.(trial_gas.-gas) ./ (a.dm .* cs.^2)
    motion=dt .* abs.(b.momentum.-a.momentum) ./ (mass .* cf)
    (;energy,impulse,matter,motion)
end

function weak_prediction(st,x,cfg,bc,L,solve,out,iter,a,E,F,rel,delta)
    # Exclude initial-NK guesses, retries of an unresolved prediction
    # and post-Newton tests. The two physical boundary velocities here
    # are prescribed. Radiation enters the interior momentum equations.
    out==folder || return false
    @assert !cfg.hydro.hydrostatic && bc.inner_kind==:wall && bc.outer_kind==:inflow
    @assert bc.rad_inner==:reflect && bc.rad_outer==:cmb && cfg.radiation.t_cmb==54.5
    tol=cfg.solver.newton_tol
    delta>tol && max(maximum(rel),a.gap)<=tol && a.failures==0 && minimum(E)>0 || return false
    # Use the full physical interval even for an intermediate solve.
    @assert x.theta in (0.5,1.0)
    dt=x.dt/(x.theta==0.5 ? Titan.Trbdf2.GAMMA : Titan.Trbdf2.C2)
    low,high=cfg.radiation.edges_ev[2:3]
    factor=1.38e-12*C_LIGHT/(4π*1e-21*((high-low)*EV_ERG/H_PLANCK))
    start=view(st.E,3,:)
    exposure=dt*factor*max(maximum(start),maximum(E))
    dose=dt*factor*maximum(abs,E.-start)
    chem=cfg.solver.h2_coupling_tol
    n=st.nz
    w=_resid_ws(Float64,n,L.ng,L.ns,st.nnuc)
    # This trial is confined to the validated shielding temperature range.
    eligible=max(exposure,predicted_dose[]+dose)<=chem && all(t->10<=t<=1e4,w.Tθ)
    step=st.step+1
    accepted=false
    if eligible
        base=guard_exchange(w,a.rows,L,n)
        trial=copy(st)
        trial.E[3,:].=E
        trial.F[3,:].=F
        r=lw_rows(trial,x,cfg,bc,L)
        proposed=guard_exchange(w,r.rows,L,n)
        changes=guard_changes(base,proposed,a.gas,r.gas,dt)
        accepted=r.failures==0 && r.gap<=tol && all(z->maximum(z)<=tol,changes)
        for k in 1:n
            Experiment.append_row(joinpath(out,"sensitivity.csv"),
                (;step,solve,iter,k,energy=changes.energy[k],matter=changes.matter[k],
                  impulse=k==1 ? "" : changes.impulse[k-1],
                  motion=k==1 ? "" : changes.motion[k-1],r.gap,r.failures))
        end
        accepted && (predicted_dose[]+=dose)
    end
    Experiment.append_row(joinpath(out,"decisions.csv"),
        (;step,solve,iter,dt,delta,exposure,dose,eligible,accepted,running=predicted_dose[]))
    accepted
end

# Keep the archived implementation and its digests intact. Dispatch
# only on the exact angular Jacobian path of the predictor experiment.
let file=joinpath(@__DIR__,"stream_lw_block.jl"), src=read(file,String)
    @assert bytes2hex(sha256(src))=="4e6053da48654fdbd39bcdf4ee938335ac364856fc983282916191aa52752c40"
    code=src[first(findfirst("function lw_probe(",src)):first(findfirst("function block_audit(",src))-1]
    sign="lagged=false;mid=nothing"
    test="small=max(maximum(rel),delta,a.gap)<=cfg.solver.newton_tol && a.failures==0"
    @assert count(sign,code)==count(test,code)==1
    Base.include_string(Main,replace(code,sign=>"lagged::Val{:response};mid=nothing",
        test=>test*"\n        small = small || weak_prediction(st,x,cfg,bc,L,solve,out,iter,a,E,F,rel,delta)"),file)
end
