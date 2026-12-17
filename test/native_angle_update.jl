# Run the compact angular preconditioner inside an ordinary cloud step.
# Nothing is written into the solver project or the source checkpoints.
include("native_retry_trace.jl")
using Titan.Constants: C_LIGHT
using Titan.Residuals: idx_E, _resid_ws
using ForwardDiff: value
include("../scripts/stream_lw_block.jl")
include("../scripts/stream_lw_response.jl")

const linear = NamedTuple[]
const use_angles = Ref(false)
const reuse_angles = Ref(false)
const saved_factor = Ref{Any}(nothing)
const stages = NamedTuple[]
const baseline = first(ARGS)=="--baseline"
const matched = baseline || first(ARGS)=="--matched"
const audit = matched || first(ARGS)=="--audit"
audit && popfirst!(ARGS)
const angular_commit = "582a92fb1da5deefd104202c4cd74d8fb38f8413"

function pinned_solver(name,digest)
    path = angular_commit*":src/solver/"*name*".jl"
    src = read(`git -C $(@__DIR__) show $path`,String)
    @assert bytes2hex(sha256(src))==digest
    src
end

function response(nk,st,old,sc,cfg,bc,L,dt,theta,grid)
    n=st.nz
    @assert cfg.radiation.edges_ev[2:3]==[11.2,13.58993546844375]
    @assert st.r==old.r && L.ng==6
    d=zeros(nk.n)
    d[idx_E(L,3):L.neqn:(n*L.neqn)].=1
    x=(;old,dt,theta,grid)
    local_lw_jv!(similar(d),d,st,x,sc,cfg,bc,L)
    w=_resid_ws(NK._NKJvDual,n,L.ng,L.ns,st.nnuc)
    coeff=[_angular_coefficients(w.dθ[k],w.Tθ[k],w.Eθ[3,k],w.chi_m[3,k],
               w.kap_P[3,k],w.emiss[3,k],w.sig_s_m[3,k],nothing) for k in 1:n]
    D=zeros(2n+1,n)
    add_lw_angles!(D,st,cfg,bc,w,coeff)
    NK.AngularResponse(3,D)
end

function direction!(delta,nk,st,old,sc,cfg,bc,L,dt,theta,omega;
                    precond_scale=nothing,row_precond_scale=nothing,rtol_override,u_grid_prescribed,eos_nuc_pre,kwargs...)
    fresh = isnothing(precond_scale) && isnothing(row_precond_scale)
    angular_response = use_angles[] && fresh ?
        response(nk,st,old,sc,cfg,bc,L,dt,theta,u_grid_prescribed) : nothing
    args=(delta,nk,st,old,sc,cfg,bc,L,dt,theta,omega)
    options=(;precond_scale,row_precond_scale,rtol_override,u_grid_prescribed,eos_nuc_pre,kwargs...)
    if reuse_angles[]
        if fresh
            saved_factor[]=NK._angular_factor(nk,L,angular_response)
        end
        angular=saved_factor[]
        @assert angular!==nothing && !any(view(nk.floor_mask,angular.rows))
        result=NK._gmres_solve!(args...;angular,options...)
        if !result.ok
            extra=result.iters
            result=NK._gmres_solve!(args...;options...)
            result=(;result...,iters=extra+result.iters)
        end
    else
        result=NK.cloud_gmres!(args...;angular_response,options...)
    end
    w=similar(delta)
    jv_ad!(w,delta,st,old,sc,cfg,bc,L,dt,theta;u_grid_prescribed,eos_nuc_pre,lresp_mode=3,nk)
    beta=norm(nk.ωe.*nk.R0)
    direct=norm(nk.ωe.*(w.+nk.R0))/beta
    push!(linear,(;call=calls[],last(starts).it,fresh,dt,theta,rtol_override,result.iters,
                  result.relres,direct,beta,corrected=reuse_angles[] || !isnothing(angular_response)))
    result
end

function install_angles(root)
    a=pinned_solver("AngularPreconditioner","4dd7390d6f389382eafa1659ebef89bba878f1a6855ccd4f477bbad0a11a1f5c")
    g=pinned_solver("GMRES","9065a4593636af6389bfdafd4e88a705f20f1cdcbb10df2f55592b0df4cd386f")
    @assert Experiment.digest(joinpath(root,"source/src/solver/GMRES.jl"))==
        Experiment.digest(joinpath(pkgdir(Titan),"src/solver/GMRES.jl"))==
        "e57bea8c4a64eae64d7d915761609d9ce15819387f89326cc7ffa9d5466de3d2"
    if audit
        # The inverse correction belongs between the two existing scale
        # transformations. In particular the cross-stage RHS has already
        # been rescaled here. All matrix-vector products stay current.
        marker="solve!(view(Z, :, k), nk.penta, w)"
        @assert count(marker,g)==1
        g=replace(g,marker=>marker*"\n            angular === nothing || _correct_angular!(view(Z, :, k), nk, δ, angular)")
        file,body=stage_source(root)
        key="status = _finish_ir!("
        @assert count(key,body)==1
        Base.include_string(Titan.Trbdf2,replace(body,key=>"""
            push!(Main.stages,deepcopy((;st,old=coupled,cfg,bc,dt,theta=θ,grid=u_grid_prescribed)))
            """*key),file)
    end
    Base.include_string(NK,"using ..Residuals: idx_E, idx_F\n"*a*"\n"*
        replace(g,"function gmres_solve!("=>"function cloud_gmres!("))
    install_observer(root;transform=body->begin
        @assert count("gres = gmres_solve!(",body)==3
        replace(trace(body),"gres = gmres_solve!("=>"gres = Main.direction!(")
    end)
end

function interval(root,step)
    header,rows...=readlines(joinpath(root,"solver.csv"))
    fields=split(header,",")
    records=[Dict(zip(fields,split(row,","))) for row in rows]
    String(only(r["dt_s"] for r in records if r["step"]==step))
end

function run_comparison(root,lit,out,steps...)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    mkdir(out)
    modes=baseline ? ("control",) : matched ? ("reuse",) : audit ? ("reuse","angles","control") : ("control","angles")
    for (i,step) in enumerate(steps)
        # Repeat the first case after compilation in a separate directory.
        name=(matched && !baseline && i==1) ? "warmup" : step
        folder=mkdir(joinpath(out,name))
        for mode in modes
            use_angles[]=mode!="control"
            reuse_angles[]=mode=="reuse"
            saved_factor[]=nothing
            calls[]=0
            foreach(empty!,(history,corrections,starts,endings,linear,stages))
            dir=joinpath(folder,mode)
            execute(root,lit,dir,step,matched ? interval(root,step) : "Inf")
            for row in linear
                Experiment.append_row(joinpath(dir,"linear.csv"),row)
            end
            for (i,x) in enumerate(stages)
                lw_probe(x,x.cfg,x.bc,i,dir,0,Val(:response))
            end
        end
    end
end

install_angles(ARGS[1])
Base.invokelatest(run_comparison,ARGS...)
