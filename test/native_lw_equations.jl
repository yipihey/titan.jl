# Algebraic control with a positive original TR endpoint, from the first
# failed solve. Compare the actual coupled operator before and after the
# change of LW variable. This state is for residual evaluation only.
include("native_lw_collocation.jl")

function sample(x,initial,st)
    (;cfg,bc,dt,old,grid,theta)=x
    @assert theta==0.5 && initial.r==st.r==old.r
    L=Experiment.check_layout(st,cfg)
    a=lw_rows(st,x,cfg,bc,L)
    w=_resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    energy=copy(w.Eθ)
    rows=copy(a.rows)
    history=Titan.Trbdf2.combine_bdf2_old(initial,st,cfg;bc,old_n=old)
    @assert history !== nothing
    (;energy,rows,history,acoustic=a.acoustic,L)
end

function inspect_change(x,initial,reference,out)
    st=copy(x.st)
    n=st.nz
    st.E[3,1:end-1].=reference.energy[3,1:end-1]
    test=sample(x,initial,st)
    @assert reference.energy==test.energy
    L=test.L
    mkdir(out)
    for k in 1:n
        off=(k-1)*L.neqn
        i=off+idx_E(L,3)
        q=test.rows[i]-reference.rows[i]
        # Bound roundoff in the old and new storage differences before
        # normalization by the (possibly cancelling) complete equation.
        scale=max(x.old.E_vol[3,k],x.st.E[3,k]*x.old.dV[k])
        H=test.history.E_vol[3,k]
        H0=reference.history.E_vol[3,k]
        err=abs(q)*x.dt/scale
        herr=abs(H-H0)/scale
        other=[j+off for j in 1:L.neqn if off+j != i]
        changed=count(j->test.rows[j] != reference.rows[j],other)
        gas=abs(test.rows[off+L.it]-reference.rows[off+L.it])*x.dt/test.acoustic[k]
        Experiment.append_row(joinpath(out,"rows.csv"),(;k,scale,err,herr,gas,changed))
    end
    @assert test.rows[n*L.neqn+1:end]==reference.rows[n*L.neqn+1:end]
end

function control(root,lit,cache,out)
    x=deserialize(cache)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    verify_cloud_inputs(root,joinpath(dirname(root),"retry134.sha256"),133,134)
    replay_tables(lit,x.cfg)
    s=archived_cloud_state(root,x.cfg,133)
    a=sample(x,s,x.st)
    install_midpoint(root)
    Base.invokelatest(inspect_change,x,s,a,out)
end

control(ARGS...)
