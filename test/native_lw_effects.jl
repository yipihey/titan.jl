# Keep a local copy of both coupled stages, then measure the direct
# response to an LW correction without advancing or modifying either one.
include("native_lw_collocation.jl")
using Titan.Constants: EV_ERG, H_PLANCK
using Titan.Residuals: idx_x
using Titan.PrimordialNet: I_H2

function verify_endpoint(st,old,cfg,bc,dt,theta,grid,iteration::Int)
    ok=invoke(verify_endpoint,NTuple{8,Any},st,old,cfg,bc,dt,theta,grid,iteration)
    file=joinpath(destination[],"stage-$(solve_id[]).jls")
    serialize(file,(;st,old,cfg,bc,dt,theta,grid))
    ok
end

function sample_rows(st,x)
    (;cfg,bc,old,dt,grid,theta)=x
    L=Experiment.check_layout(st,cfg)
    @assert !cfg.hydro.hydrostatic && cfg.mesh.mode==:eulerian
    sink=Titan.Trbdf2._line_snapshot(st,old,cfg,bc,L,dt,theta,grid)
    therm=compute_scales(st,cfg;dt).rad_therm
    R=copy(sink[:residual])
    # Undo the thermalized row sum before comparing gas internal energy.
    for k in 1:st.nz
        off=(k-1)*L.neqn
        if therm[k]
            R[off+L.it]-=sum(R[off+idx_E(L,g)] for g in 1:L.ng)
        end
    end
    (;L,R,dm=copy(sink[:dm]),cs=copy(sink[:cs]),therm=copy(therm))
end

function effects(out,i)
    x=deserialize(joinpath(out,"stage-$i.jls"))
    (;st,cfg,dt,theta)=x
    ref=sample_rows(st,x)
    (;L,dm,cs)=ref
    # Physical weights of the two residuals in the full energy ledger.
    h=theta==0.5 ? dt*(1+Titan.Trbdf2.B_BDF) : dt
    width=(cfg.radiation.edges_ev[3]-cfg.radiation.edges_ev[2])*EV_ERG/H_PLANCK
    factor=1.38e-12*C_LIGHT/(4π*1.e-21*width)
    rows=readlines(joinpath(out,"end-$i","shells.csv"))
    @assert startswith(first(rows),"step,solve,start,iter,k,E,F,trial_E,trial_F,")
    @assert length(rows)==st.nz+1
    next=copy(st)
    for k in 1:st.nz
        v=split(rows[k+1],',')
        @assert parse(Int,v[5])==k && parse(Float64,v[6])==st.E[3,k] && parse(Float64,v[7])==st.F[3,k+1]
        next.E[3,k]=parse(Float64,v[8])
        next.F[3,k+1]=parse(Float64,v[9])
    end
    # Manufactured isotropic perturbation with unit unshielded
    # dissociation exposure. Used only as a sensitivity control.
    pulse=copy(st)
    pulse.E[3,:].+=1/(h*factor)
    pulse.E[3,end]=st.E[3,end]+1/(theta*h*factor)
    for (kind,trial) in ((:correction,next),(:pulse,pulse))
        test=sample_rows(trial,x)
        @assert ref.dm==test.dm && ref.therm==test.therm
        diff=test.R.-ref.R
        for k in 1:st.nz
            off=(k-1)*L.neqn
            exposure=(trial.E[3,k]-st.E[3,k])*(k==st.nz ? theta : 1)*h*factor
            thermal=h*diff[off+L.it]/(dm[k]*cs[k]^2)
            chemistry=[h*diff[off+idx_x(L,s)]/dm[k] for s in 1:L.ns]
            momentum=k==1 ? nothing : 2h*diff[off+L.iu]/((dm[k-1]+dm[k])*min(cs[k-1],cs[k]))
            Experiment.append_row(joinpath(out,"effects.csv"),
                (;stage=i,kind,k,h,exposure,thermal,momentum,h2=chemistry[I_H2],
                  species=maximum(abs,chemistry),index=argmax(abs.(chemistry))))
        end
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    install_midpoint(ARGS[1])
    Base.invokelatest(collocation_trial,ARGS...,"1")
    for i in 1:2
        Base.invokelatest(effects,ARGS[3],i)
    end
end
