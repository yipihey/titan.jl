# Offline pressure sensitivity only. No checkpoints or restarts are produced.
using Titan
using Titan.Constants: PC_CM, M_SUN
using Titan.Residuals: build_old_stage
using Titan.PrimordialNet: I_H2
using Titan.ABN02: _lininterp, load_abn02_csv

# Weighted decreasing isotonic regression. For fixed K=P/rho the weight
# V/K makes each merged block conserve mass. A flat block gives zero
# pressure support and does not impose a hydrostatic gradient.
function pool_pressure(p,weight)
    length(p)==length(weight)>0 && all(x->0<x<Inf,p) && all(x->0<x<Inf,weight) ||
        error("Expected positive pressure and weights")
    q,w,stop = Float64[],Float64[],Int[]
    for i in eachindex(p)
        push!(q,p[i]); push!(w,weight[i]); push!(stop,i)
        while length(q)>1 && q[end-1]<q[end]
            b,v = pop!(q),pop!(w)
            w[end] += v
            q[end] += (b-q[end])*(v/w[end])
            last_index = pop!(stop)
            stop[end] = last_index
        end
    end
    repeat_blocks = similar(p)
    first = 1
    for (value,last) in zip(q,stop)
        repeat_blocks[first:last] .= value
        first = last+1
    end
    repeat_blocks
end

# Refit the ORIGINAL shell masses at each new P/rho. Repeatedly projecting
# the last fit instead would accumulate changes from abandoned iterates.
function refit(rho,V,pressure)
    current = copy(rho)
    # Demand agreement to roundoff on this offline diagnostic. The cap
    # prevents a noncontracting remap from silently supplying a result.
    for iter in 1:precision(Float64)
        k = pressure(current) ./ current
        q = pool_pressure(k .* rho,V ./ k)
        next = q ./ k
        if maximum(abs.(next ./ current .- 1)) <= 32eps(Float64)
            p = pressure(next)
            return next,p,iter
        end
        current = next
    end
    error("Pressure projection did not converge")
end

function survey(io,root,file)
    st,cfg = load_checkpoint(joinpath(root,"ck","ck_000000000.h5"))
    st.step==0 && iszero(st.time) && iszero(st.r[1]) && all(iszero,st.w) || error("Expected initial cloud")
    profile = load_abn02_csv(joinpath(root,"source","data","abn02_z19_fig2.csv"))
    old = build_old_stage(st,cfg)
    p,V = old.p_gas,old.dV
    q = pool_pressure(p,old.dm ./ p)
    trial = st.rho .* (q ./ p)
    data = split.(readlines(file)[2:end],',')
    length(data)==st.nz || error("Grid mismatch")
    for (i,row) in enumerate(data)
        parse(Int,row[1])==i && parse(Float64,row[4])==st.rho[i] &&
            parse(Float64,row[3])==st.r[i+1]/PC_CM || error("Unexpected reference shell")
    end
    a = [parse(Float64,row[5]) for row in data]

    function pressure(rho,remap)
        s = copy(st)
        s.rho .= rho
        if remap
            s.m[2:end] .= cumsum(V .* rho)
            for k in 1:s.nz
                logm = log10((s.m[k]+s.m[k+1])/(2*M_SUN))
                s.T[k] = 10.0^_lininterp(profile["T_M"]...,logm)
                s.x_chem[I_H2,k] = 10.0^_lininterp(profile["fH2_M"]...,logm)/cfg.microphysics.x_primordial
            end
        end
        build_old_stage(s,cfg).p_gas
    end
    fixed = pressure(trial,false)
    remap = pressure(trial,true)
    panel = pressure(a,true)
    fit,actual,iters = refit(st.rho,V,r->pressure(r,true))
    # Return per-shell mass differences so no diagnostic subtracts two
    # cumulative sums containing the same large exterior mass.
    println(io,"shell,r_pc,dm_msun,delta_msun,rho,trial_rho,p,p_target,p_fixed,p_remap,p_panel_a,fit_delta_msun,fit_rho,p_fit,iters")
    for i in 1:st.nz
        println(io,join((i,st.r[i+1]/PC_CM,old.dm[i]/M_SUN,(trial[i]-st.rho[i])*V[i]/M_SUN,
                      st.rho[i],trial[i],p[i],q[i],fixed[i],remap[i],panel[i],
                      (fit[i]-st.rho[i])*V[i]/M_SUN,fit[i],actual[i],iters),','))
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==5 || error("Expected LOG_RUN LOG_PROFILE SMOOTH_RUN SMOOTH_PROFILE NEW_OUT")
    mkdir(ARGS[5])
    for i in (1,3)
        open(joinpath(ARGS[5],i==1 ? "log.csv" : "smooth.csv"),"w") do io
            survey(io,ARGS[i],ARGS[i+1])
        end
    end
end
