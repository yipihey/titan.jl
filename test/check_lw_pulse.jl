# Verify the synthetic pulse separately from every reference restart.
include("check_lw_native.jl")
using Titan.Constants: H_PLANCK, EV_ERG

function pulse_seed(dir,seed,cfg,contract,mode,out)
    @assert TOML.parsefile(joinpath(dir,"input.toml"))==contract
    st,c=load_checkpoint(joinpath(dir,"initial.h5"))
    @assert c==cfg
    # Only the third group energy may differ, including in the controller.
    same=copy(st)
    same.E[3,:] .= seed.st.E[3,:]
    @assert isequal(same,seed.st)
    input=only(energy_rows(joinpath(dir,"input.csv")))
    @assert input.driver==contract["pulse"]["driver"] && parse(Float64,input.dt_next)==st.dt_next
    edges=cfg.radiation.edges_ev
    coefficient=1.38e-12*C_LIGHT/(4π*1e-21*((edges[3]-edges[2])*EV_ERG/H_PLANCK))
    @assert parse(Float64,input.coeff)==coefficient
    peak=0.1/(coefficient*st.dt_next)
    @assert parse(Float64,input.peak)==peak
    # Integrate the volume average in higher precision. The error allowance
    # covers cancellation in the Float64 antiderivative and the addition
    # of a small shell increment to an existing radiation field.
    r=BigFloat.(st.r)./last(st.r)
    f(x)=x^7/7-x^8/4+x^9/9
    bound(x)=x^7/7+x^8/4+x^9/9
    scale=(3*729/16)*peak
    for k in 1:st.nz
        a,b=r[k],r[k+1]
        expected=scale*(f(b)-f(a))/(b^3-a^3)
        added=BigFloat(st.E[3,k])-seed.st.E[3,k]
        rounding=scale*(bound(b)+bound(a))/(b^3-a^3)
        @assert abs(added-expected)<=32eps()*(rounding+st.E[3,k])
        @assert 0<=added<=peak
        Experiment.append_row(joinpath(out,"pulse.csv"),
            (;mode,k,r=st.r[k+1],initial=seed.st.E[3,k],injected=Float64(added),
              exposure=Float64(added)*coefficient*st.dt_next))
    end
    st
end

function pulse_end(dir,mode,input,contract,seed,cfg,bc,out)
    packet=native_trial(dir,171,contract;prefix="synthetic")
    @assert packet.cfg==cfg
    st=packet.st
    row=only(energy_rows(joinpath(dir,"steps.csv")))
    result=only(energy_rows(joinpath(dir,"result.csv")))
    @assert result.ok=="true" && result.mode=="trbdf2" && result.dt_used==row.dt
    @assert all(getproperty(row,k)==getproperty(result,k) for k in (:niters,:err_est,:gmres,:calls))
    @assert 0<=parse(Float64,row.balance)<=cfg.solver.h2_coupling_tol
    @assert 0<=parse(Float64,row.err_est)<=1
    @assert st.step==parse(Int,row.step)==171 && input.r==st.r
    @assert (st.time,st.time_lo,st.dt)==parse.(Float64,(row.time,row.time_lo,row.dt))
    @assert Titan.State.clock_after(input.time,input.time_lo,st.dt)==(st.time,st.time_lo)
    @assert 0<st.dt<=input.dt_next/get(contract["pulse"],"parts",1)
    geo=Rays.geometry(st.r)
    s=from_anchor(packet,geo)
    anchor=from_anchor(seed,geo)
    data=h5open(read,joinpath(dir,"step-171.h5"))
    @assert isequal(st.x_chem[I_H2,:],data["xH2"]) && isequal(st.F[1,:],data["flux"])
    @assert all(isequal(getproperty(st,k),data[string(k)]) for k in (:rho,:T,:r,:u,:w))
    z=angular_step!(data,anchor.old,anchor.new,geo,seed.data["bath"],128,171,st)
    @assert angular_digest(z.old)==angular_digest(s.old)
    @assert angular_digest(z.old)==only(energy_rows(joinpath(dir,"restart.csv"))).angular
    check_lw(out,171,mode,st,cfg,bc)
    @assert all(isfinite,st.E) && all(>=(0),st.E[3,:])
    for k in 1:st.nz
        Experiment.append_row(joinpath(out,"shells.csv"),
            (;mode,k,E0=input.E[3,k],E=st.E[3,k],F=st.F[3,k+1],T=st.T[k],
              x0=input.x_chem[I_H2,k],x=st.x_chem[I_H2,k]))
    end
    (;state=(;st,z.old),escaped=parse(Float64,row.escaped_erg))
end

function check_pulse(lit,root,pin,schedule,v,out,reference,angular,weak,quarter=nothing,
                     project=nothing,compact_quarter=nothing,compact_full=nothing)
    verify_cloud_inputs(root,pin,0,23)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    base=stream_contract(root,pin,schedule,128,true)
    seed=native_trial(v,170,base)
    @assert seed.cfg==cfg
    mkdir(out)
    normal=method_contract(lw_trial_contract(base,weak,cfg,:partition),
                           ("lw_angular_preconditioner.jl",))
    control=native_trial(weak,171,normal).st
    inputs=Dict()
    results=Dict()
    for (mode,dir) in ((:reference,reference),(:angular,angular),(:quarter,quarter))
        isnothing(dir) && continue
        driver=mode==:reference ? "cloud_ir_coupled.jl" : "cloud_lw_partition.jl"
        contract=method_contract(mode==:reference ? base : normal,("lw_pulse.jl",))
        contract["pulse"]=Dict("parent"=>seed.digest,"driver"=>driver,"exposure"=>0.1)
        if haskey(TOML.parsefile(joinpath(dir,"input.toml"))["pulse"],"parts")
            contract["pulse"]["parts"]=mode==:quarter ? 4 : 1
            # The first capped run used the two-driver version in 9c2b94ae.
            prev="710130238324fcd52439746c75d6ad02d9fd2198ce8d5dae0086731a078b7a12"
            if TOML.parsefile(joinpath(dir,"input.toml"))["methods"]["lw_pulse.jl"]==prev
                contract["methods"]["lw_pulse.jl"]=prev
            end
        else
            # Original pulse driver in f0d283f1 had no timestep cap.
            @assert mode!=:quarter
            contract["methods"]["lw_pulse.jl"]="9545034b23947126ec957c09e51c2ccd03ce17b6f04674644fd7378ba3050e2c"
        end
        inputs[mode]=pulse_seed(dir,seed,cfg,contract,mode,out)
        results[mode]=pulse_end(dir,mode,inputs[mode],contract,seed,cfg,bc,out)
    end
    for (mode,dir,n) in ((:native_quarter,compact_quarter,4),(:native_full,compact_full,1))
        isnothing(dir) && continue
        c=native_contract(base,project,joinpath(v,"checkpoint-170"))
        contract=method_contract(c,("lw_pulse.jl",))
        contract["pulse"]=Dict("parent"=>seed.digest,"driver"=>"cloud_lw_native.jl",
                               "exposure"=>0.1,"parts"=>n)
        inputs[mode]=pulse_seed(dir,seed,cfg,contract,mode,out)
        results[mode]=pulse_end(dir,mode,inputs[mode],contract,seed,cfg,bc,out)
        other=n==4 ? :reference : :angular
        @assert results[mode].state.st.dt==seed.st.dt_next/n
        matched(out,171,other,results[other],mode,results[mode])
    end
    @assert all(isequal(inputs[:reference]),values(inputs))
    test=results[:angular].state.st
    @assert (control.time,control.time_lo,control.dt)==(test.time,test.time_lo,test.dt)
    @assert control.r==test.r && all(>(0),control.x_chem[I_H2,:])
    for k in 1:test.nz
        a,b=control.x_chem[I_H2,k],test.x_chem[I_H2,k]
        Experiment.append_row(joinpath(out,"response.csv"),
            (;k,r=test.r[k+1],control=a,pulse=b,reduction=1-b/a,
              temperature_change=test.T[k]-control.T[k]))
    end
    if !isnothing(quarter)
        a,b=results[:reference],results[:quarter]
        @assert a.state.st.dt==b.state.st.dt==test.dt/4
        matched(out,171,:reference,a,:quarter,b)
        x,y=a.state.st,b.state.st
        @assert x.r==y.r && all(>(0),x.x_chem[I_H2,:])
        for k in 1:x.nz
            Experiment.append_row(joinpath(out,"differences.csv"),
                (;k,r=x.r[k+1],x_ref=x.x_chem[I_H2,k],x_trial=y.x_chem[I_H2,k],
                  x_rel=(y.x_chem[I_H2,k]-x.x_chem[I_H2,k])/x.x_chem[I_H2,k],
                  T_delta=y.T[k]-x.T[k],E_delta=y.E[3,k]-x.E[3,k],
                  F_delta=y.F[3,k+1]-x.F[3,k+1]))
        end
    end
    @info "Verified pulse inputs and available endpoints" endpoints=sort(collect(keys(results)))
    verify_cloud_inputs(root,pin,0,23)
end
if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS) in (9,10,12,13) || error("Expected TABLES RUN PIN SCHEDULE SEED OUT REFERENCE ANGULAR WEAK [QUARTER [PROJECT NATIVE_QUARTER [NATIVE_FULL]]]")
    check_pulse(ARGS...)
end
