# Test the previous field against the accepted field at identical gas states.
include("../scripts/stream_lw_exposure.jl")
using LinearAlgebra: BLAS

function hold(lit,out,cases...)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1 && !ispath(out)
    replay_tables(lit,first(cases))
    for (root,label,number) in Iterators.partition(cases,3)
        step = parse(Int,number)
        load(n) = Titan.load_checkpoint(joinpath(root,"ck","ck_"*lpad(string(n),9,'0')*".h5"))
        old,c = load(step-1)
        st,cfg = load(step)
        @assert old.step+1==st.step==step && old.r==st.r && cfg==c
        @assert cfg.microphysics==Titan.load_config(joinpath(first(cases),"config.toml")).microphysics
        @assert Titan.State.clock_after(old.time,old.time_lo,st.dt)==(st.time,st.time_lo)
        bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
        L = Experiment.check_layout(st,cfg)
        base = lw_probe(st,cfg,bc,L)
        edges = cfg.radiation.edges_ev
        @assert edges[2:3]==[11.2,13.58993546844375]
        factor = 1.38e-12*C_LIGHT/(4π*1e-21*((edges[3]-edges[2])*EV_ERG/H_PLANCK))
        for mode in (:held,:relative)
            trial = copy(st)
            if mode==:held
                trial.E[3,:] = old.E[3,:]
                trial.F[3,:] = old.F[3,:]
            else
                trial.E[3,:] .*= 1+cfg.solver.newton_tol
                trial.F[3,:] .*= 1+cfg.solver.newton_tol
            end
            other = lw_probe(trial,cfg,bc,L)
            response = exchange_response(st,base,other)
            defect = st.dt*factor .* base.shield .* (trial.E[3,:] .- st.E[3,:])
            measured = st.dt .* (base.rate.-other.rate) ./ base.n
            # R = reverse - forward. Near balance, abs(R) can miss
            # rounding in E*nH2. |R| + 2*forward bounds both operands.
            forward = st.dt*factor .* base.shield .* (st.E[3,:] .+ trial.E[3,:])
            scale = st.dt .* (abs.(base.rate).+abs.(other.rate)) ./ base.n .+ 2 .* forward
            discrepancy = abs.(measured.-defect)
            @assert all(isfinite,scale) && all(discrepancy .<= 32eps() .* scale)
            Experiment.append_row(out,(;label,step,mode,dt=st.dt,exposure=maximum(abs,defect),
                                        max_discrepancy=maximum(discrepancy),response...))
        end
    end
end

hold(ARGS...)
