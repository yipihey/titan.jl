# Offline replay of the external 300-shell Eulerian experiment only.
# Use one Julia and one BLAS thread. Supply upstream ErrorControl.jl for
# comparison on the *same* converged midpoint and final state.
using Titan, LinearAlgebra, Printf, SHA
using Titan.ABN02: load_abn02_csv, GEV_TO_G
using Titan.Constants: PC_CM
using Titan.Gravity: ExternalHalo
using Titan.Residuals: BoundarySpec, EqLayout
using Titan.NewtonKrylov: NKWorkspace
using Titan.Trbdf2: advance_step!, error_peak

module Reference
using Titan.Trbdf2: SimState,TitanConfig,NNUC_NS,GAMMA,M_SUN,A_RAD,is_spherical,
    _lte_tab_for,titan_pfor,eval_eos
# Read the specified revision from the local checkout, never from the run.
source=read(`git show 7c1b7424c7e0b739c693be6748d0ca753d3cbed9:src/solver/ErrorControl.jl`,String)
include_string(@__MODULE__,source,"upstream/ErrorControl.jl")
end

function run(root,first,count)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    path(k)=joinpath(root,"ck",@sprintf("ck_%07d.h5",k))
    zero,c0=Titan.load_checkpoint(path(0))
    s,cfg=Titan.load_checkpoint(path(first))
    @assert s.step==first && s.nz==300 && s.r==zero.r && s.nh2lev==0
    @assert cfg.mesh.mode==:eulerian && cfg.radiation.t_cmb==c0.radiation.t_cmb
    r,rho=load_abn02_csv()["dm_z19_r"]
    halo=ExternalHalo([10.0^x * PC_CM for x in r],[10.0^x * GEV_TO_G for x in rho])
    bc=BoundarySpec(inner_kind=:wall,outer_kind=:inflow,u_outer=zero.u[end],
        rho_outer=zero.rho[end],T_outer=zero.T[end],rad_inner=:reflect,
        rad_outer=:cmb,T_rad_outer=c0.radiation.t_cmb,ext_halo=halo)
    @show first count cfg.solver.nchunks cfg.solver.dterr_rtol s.dt_next
    for k in (0,first)
        println("Source ",k," ",bytes2hex(sha256(read(path(k)))))
    end
    flush(stdout)
    L=EqLayout(cfg)
    nk=NKWorkspace(L.neqn,s.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    for i in 1:count
        before,mid=copy(s),copy(s)
        log=NamedTuple[]
        errors=NamedTuple[]
        g0=nk.gmres_total
        t=@elapsed result=advance_step!(s,nk,cfg,bc,L;stage_log=log,error_log=errors,st_g_out=mid)
        @assert sum(row.gmres for row in log)==nk.gmres_total-g0
        println("Step ",first+i," wall_s=",t," result=",result)
        for row in log
            println("Stage ",row)
        end
        for row in errors
            println("Peak ",row)
        end
        flush(stdout)
        result.ok || break
        if result.mode==:trbdf2
            dt=result.dt_used
            p=error_peak(before,mid,s,cfg;dt)
            @assert p.value==result.err_est
            println("Same stages with original weights ",Reference.error_peak(before,mid,s,cfg;dt))
        end
        @show s.step s.time s.time_lo s.dt_next s.T[1] s.rho[1] maximum(s.T)
        flush(stdout)
    end
end
run(ARGS[1],parse(Int,ARGS[2]),parse(Int,ARGS[3]))
