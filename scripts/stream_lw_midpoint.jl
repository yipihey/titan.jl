# Offline TR coordinate test for the fixed mesh. Do not construct
# a restart from these data. Inputs are local scratch from --lw.
using SHA, Serialization, LinearAlgebra
if abspath(PROGRAM_FILE)==(@__FILE__)
    include("lw_diagnostic_setup.jl")
    include("lw_source_audit.jl")
    use_ray_rows!(ARGS[2])
end

# Substitute U = E_new + E_old in interior shells. The sweep sees
# U/2 and storage is U V - (E_old V + E_old V). Leave the last
# shell unchanged because the outer boundary uses E_new directly.
function shifted_stage(x,cfg)
    @assert x.theta==0.5 && cfg.mesh.mode==:eulerian && x.st.r==x.old.r
    st=copy(x.st)
    old=deepcopy(x.old)
    shift=copy(x.old.E[3,:])
    shift[end]=0.
    @assert old.E_vol[3,:]==x.old.E[3,:].*old.dV
    st.E[3,:].+=shift
    old.E[3,:].-=shift
    old.E_vol[3,:].+=shift.*old.dV
    @assert all(iszero,old.E[3,1:end-1])
    (;st,old,grid=x.grid,dt=x.dt,theta=x.theta),shift
end

function probe_midpoint(x,cfg,bc,solve,dir)
    replay_rays(x)
    L=Experiment.check_layout(x.st,cfg)
    y,shift=shifted_stage(x,cfg)
    initial=lw_rows(y.st,y,cfg,bc,L)
    # The storage products can round differently. All fluxes and all
    # non-LW rows must agree exactly, including the thermal equation.
    energy=[(k-1)*L.neqn+idx_E(L,3) for k in 1:x.st.nz]
    change=abs.(initial.rows.-x.rows)
    diff=change[energy]
    change[energy].=0
    @assert all(iszero,change)
    result=lw_probe(y,cfg,bc,solve,dir,8,Val(:response))
    result.entry.status==:resolved || error("No midpoint solution")
    st=result.st
    residual=lw_rows(st,y,cfg,bc,L)
    w=_resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    for k in 1:st.nz
        start=x.old.E[3,k]
        E=st.E[3,k]-shift[k]
        mean=w.Eθ[3,k]
        @assert mean>0 && abs(2mean-(start+E))<=eps(max(start,abs(E)))
        row=energy[k]
        Experiment.append_row(joinpath(dirname(dir),"endpoints.csv"),
            (;step=x.st.step+1,solve,k,dt=x.dt,start,recorded=x.st.E[3,k],mean,E,
              volume=w.dVn[k],change=diff[k],before=x.rows[row],after=residual.rows[row],
              flux=st.F[3,k+1],h=w.h_edd[3,k+1],line=w.Λ_line[3,k],
              emission=w.dθ[k]*w.emiss[3,k],scattering=w.dθ[k]*w.sig_s_m[3,k]*C_LIGHT*mean))
    end
end

function midpoint_audit(lit,root,pin,trace,out,steps)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    verify_cloud_inputs(root,pin,0,23)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    mkdir(out)
    for k in steps
        dir=joinpath(trace,string(k))
        row=split(readlines(joinpath(dir,"angular.csv"))[end-1],',')
        solve=parse(Int,row[2])
        x=deserialize(joinpath(dir,"stage-$solve.jls"))
        @assert x.st.step+1==k && last(row)=="true"
        probe_midpoint(x,cfg,bc,solve,mkdir(joinpath(out,string(k))))
    end
    verify_cloud_inputs(root,pin,0,23)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    steps=parse.(Int,ARGS[6:end])
    midpoint_audit(ARGS[1:5]...,steps)
    source_audit(ARGS[1:4]...,joinpath(ARGS[5],"balance.csv"),steps)
end
