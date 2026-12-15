# Independent, fixed-pressure response of reacting gas to temperature
# forcing over the measured interval. No new equation in the integrator.
include("cloud_branch_faces.jl")
include("chemical_tangent.jl")
using Titan.PrimordialNet: I_HP, I_H2, I_HEP, I_HEPP, I_DP, I_HD

# Directly solve for (dT, dx) under dln(rho)=1 and the first law,
# avoiding a quotient of isobaric heat capacities.
function adiabat(d,omega,wt)
    rho,T,p = BigFloat.((d.ρ,d.T,d.p))
    E = BigFloat(wt)*BigFloat(A_RAD)*T^4
    P = p+E/3
    dp,du,dS = BigFloat.(d.dp),BigFloat.(d.du),BigFloat.(d.dS)
    dp[2] += 4E/(3T)
    du[1] -= E/rho^2
    du[2] += 4E/(rho*T)
    n = length(du)-1
    A = zeros(Complex{BigFloat},n,n)
    A[1,:] .= du[2:end]
    A[2:end,:] .= -dS[:,2:end]
    for j in 2:n
        A[j,j] += im*BigFloat(omega)
    end
    rhs = [P/rho-rho*du[1];rho*dS[:,1]]
    x = A \ rhs
    Float64((rho*dp[1]+dot(dp[2:end],real.(x)))/P)
end

function forced_history(tables,root,pin,out,zones,steps;replay=nothing,material=false)
    mkdir(out)
    prev,responses = Dict(),Dict()
    start = last_time = BigFloat(0)
    # Successive midpoint refinements test the interpolation of the
    # saved history, particularly the stiff rise in core temperature.
    counts = (1,2,4,8,16)
    pinned_snapshots(tables,root,pin,steps;replay) do st,cfg,bc,L
        (;w,sink) = cloud_snapshot(st,cfg,bc,L)
        st.x_chem==w.xθ && st.T==w.Tθ && st.rho==w.dθ && st.w==w.wθ ||
            error("Snapshot drift")
        now = BigFloat(st.time)+st.time_lo
        first = st.step==steps[1]
        if first
            start = now
        else
            now-last_time==BigFloat(st.dt) || error("Missing step")
        end
        for i in zones
            p = parcel(w,i,cfg,bc.ext_halo,L.ng,L.ns)
            t = if material
                # Match the gas-only periodic probe, including its scale height.
                cfg.convection.fb_eps==0 || error("Expected unsmoothed turnover")
                omega=turnover_frequency(w,i,cfg,bc.ext_halo,p.d,p.d.p)
                raw=lresp(p.d,omega;include_rad=false)
                (;omega,raw,law=raw,wt=0.0)
            else
                zone54(st,w,sink,i,cfg,bc.ext_halo,p)
            end
            gas = gas_tangent(p.d;rad_wt=t.wt)
            comp = compression_tangent(p.d;rad_wt=t.wt)
            forced = (im*BigFloat(t.omega)*I-gas.J) \ gas.b
            compressed = (im*BigFloat(t.omega)*I-comp.J) \ comp.b
            cp = gas.cp0+dot(gas.h,real.(forced))
            delta = gas.delta0+dot(gas.expansion,real.(forced))
            key = (;step=st.step,zone=i)
            row = (;key...,elapsed_s=Float64(now-start),omega=t.omega,wt=t.wt,
                   periodic=t.raw.cp,cp_check=Float64(cp),delta=t.raw.del,delta_check=Float64(delta),
                   gamma=t.law.gam1,gamma_check=adiabat(p.d,t.omega,t.wt),frozen=Float64(gas.cp0),
                   eliminated=Float64(comp.gamma0+dot(comp.pressure,real.(compressed))),
                   gamma0=Float64(comp.gamma0),delta0=Float64(gas.delta0))
            all(isfinite,values(row)) || error("Nonfinite response")
            Experiment.append_row(joinpath(out,"periodic.csv"),row)
            for n in counts
                if first
                    start_x = (constant=zeros(BigFloat,L.ns),ramp=zeros(BigFloat,L.ns))
                    responses[i,n] = (start_x,start_x)
                    continue
                end
                x0,y0 = responses[i,n]
                x = interval(prev[i].gas,gas,last_time-start,now-start,x0,n)
                y = interval(prev[i].comp,comp,last_time-start,now-start,y0,n)
                responses[i,n] = (x,y)
                for (forcing,v) in pairs(x)
                    part(j) = Float64(gas.h[j]*v[j])
                    data = (;key...,n,forcing,cp=Float64(gas.cp0+dot(gas.h,v)),
                            delta=Float64(gas.delta0+dot(gas.expansion,v)),
                            gamma=Float64(comp.gamma0+dot(comp.pressure,getproperty(y,forcing))),
                            hp=part(I_HP),h2=part(I_H2),hep=part(I_HEP),hepp=part(I_HEPP),
                            dp=part(I_DP),hd=part(I_HD))
                    all(isfinite(v) for (k,v) in pairs(data) if k!=:forcing) ||
                        error("Nonfinite forced response at $(st.step)")
                    Experiment.append_row(joinpath(out,"forcing.csv"),data)
                end
            end
            prev[i] = (;gas,comp)
        end
        last_time = now
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    replay = length(ARGS)==10 && ARGS[8]=="--replay" ? ARGS[9:10] : nothing
    length(ARGS)==7 || !isnothing(replay) || error("Expected TABLES RUN PIN NEW_OUT ZONES FIRST LAST [--replay DIR MANIFEST]")
    forced_history(ARGS[1:4]...,parse.(Int,split(ARGS[5],',')),parse(Int,ARGS[6]):parse(Int,ARGS[7]);replay)
end
