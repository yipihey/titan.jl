# Fixed-time tests of the stellar contraction benchmarks on nested meshes.
# Keep the material, mesh convention and outer pressure prescription fixed.
using Titan
using Titan.Constants: G_NEWTON, M_SUN, C_LIGHT
using Titan.NucNet: co_core_composition
using Titan.EnergyLedger: check_trbdf2_energy
using LinearAlgebra: BLAS
include(joinpath(pkgdir(Titan),"benchmarks","stellar_onset.jl"))

function initial(problem,n)
    @assert problem in (:sms,:gr,:co)
    co=problem===:co
    solver=co ? SolverConfig(integrator=:be,theta_be=1.,dt_init=.1,dt_min=1e-8,
                             dt_max=5.,newton_tol=1e-6,max_retries=60) :
                SolverConfig(integrator=:trbdf2,dt_init=100.,dt_min=1e-4,
                             dt_max=1e5,dterr_rtol=.05)
    cfg=TitanConfig(mesh=MeshConfig(mode=:lagrangian),
        hydro=HydroConfig(gravity=problem===:gr ? :tov_1pn : :newtonian),
        radiation=RadiationConfig(enabled=true,ngroups=6,edges_ev=collect(DEFAULT_MG6_EDGES_EV)),
        microphysics=MicrophysicsConfig(eos=:free_energy,opacity=:high_t,kinetics=:lte,
            include_deuterium=false,include_h2_ali=false,include_nucnet=co,include_neutrinos=co),
        convection=ConvectionConfig(enabled=false),solver=solver)
    mass,radius=co ? (80M_SUN,3.5e10) : (1e5*M_SUN,2e13)
    y=co ? co_core_composition(X_c12=.2,X_o16=.8) : nothing
    st,p=_polytrope_100z(n,mass,radius,3.,cfg;Y_init=y)
    bc=BoundarySpec(inner_kind=:wall,outer_kind=:free,p_outer=p,rad_inner=:reflect,
                    rad_outer=:cmb,T_rad_outer=st.T[end])
    @assert all(iszero,st.F) && all(iszero,st.u) && st.r[1]==st.m[1]==0
    st,cfg,bc,co ? 3. : 15000.
end

function emit(io,r)
    position(io)==0 && println(io,join(keys(r),","))
    println(io,join(values(r),","))
end

# Compute the initial, optically thick pressure support separately from
# the literal radiation force, which is zero at t=0 when F=0.
function profile(io,s,cfg,bc)
    m=cfg.microphysics
    lte_tab=s.nnuc==0 ? get_lte_table(m.x_primordial,m.y_primordial,0.) : nothing
    for k in 1:s.nz
        Y_nuc=s.nnuc==0 ? nothing : view(s.Y_nuc,:,k)
        gas,e,cs=eval_eos(s.rho[k],s.T[k],cfg;Y_nuc,lte_tab)
        rad=sum(view(s.E,:,k))
        oxygen=s.nnuc==0 ? "" : 16s.Y_nuc[NucNet.IDX[:o16],k]
        emit(io,(;step=s.step,k,r=s.r[k+1],mass=s.m[k+1],rho=s.rho[k],T=s.T[k],
                 u=s.u[k+1],gas,e,cs,rad,oxygen,outer=bc.p_outer))
    end
end

function evolve(problem,n,bins,out)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1 && bins>=1
    st,cfg,bc,stop=initial(problem,n)
    mkdir(out)
    L=EqLayout(cfg)
    nk=NKWorkspace(L.neqn,n+1)
    mid=copy(st)
    open(joinpath(out,"profile.csv"),"w") do io
        profile(io,st,cfg,bc)
        open(joinpath(out,"steps.csv"),"w") do log
            while st.time<stop
                old=copy(st)
                cap=min(stop/bins,stop-st.time)
                result=advance_step!(st,nk,cfg,bc,L;dt_cap=cap,st_g_out=mid)
                @assert result.ok && st.time>old.time
                b=result.mode===:trbdf2 ? check_trbdf2_energy(old,mid,st,cfg,bc,st.dt) :
                    check_step_energy(old,st,cfg,bc,st.dt,1.)
                j=argmin(st.u)
                oxygen=st.nnuc==0 ? "" : 16st.Y_nuc[NucNet.IDX[:o16],1]
                emit(log,(;problem,n,bins,step=st.step,time=st.time,time_lo=st.time_lo,dt=st.dt,
                    result.mode,result.niters,gmres=nk.gmres_total,rho=st.rho[1],T=st.T[1],oxygen,
                    min_u=st.u[j],face=j,outer_u=st.u[end],inner_u=minimum(st.u[2:2n÷5]),
                    inner_face=1+argmin(view(st.u,2:2n÷5)),b.dE_tot,b.flux_work,b.src_net,
                    b.imbalance,b.rel_imbalance))
                flush(log)
            end
        end
        @assert st.time==stop
        profile(io,st,cfg,bc)
    end
    println((;problem,n,bins,step=st.step,time=st.time,rho=st.rho[1],T=st.T[1]))
end
evolve(Symbol(ARGS[1]),parse(Int,ARGS[2]),parse(Int,ARGS[3]),ARGS[4])
