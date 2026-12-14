# Evaluate finite-time, local chemical perturbations on a verified history.
# The background remains the original Run 36 for either rate prescription.
include("cloud_shell.jl")
using Titan.PrimordialNet: I_HP, I_H2, I_HEP, I_HEPP, I_DP, I_HD
include("chemical_tangent.jl")

function finite_history(root,manifest,out,last,k)
    verify_cloud_inputs(root,manifest,0,last)
    st,cfg,bc = Experiment.restore(root)
    L = Experiment.check_layout(st,cfg)
    st.nspecies==6 && 1<=k<st.nz-1 && last<=st.step || error("Expected adjacent six-species shells")
    mkdir(out)
    counts = (1,2,4)
    responses = Dict()
    prev = Dict()
    t0 = 0.
    for step in 0:last
        s,c = load_checkpoint(joinpath(root,@sprintf("ck/ck_%09d.h5",step)))
        s.step==step && c==cfg && s.r==st.r || error("Incompatible state")
        (;w,sink) = gas_endpoint(s,cfg,bc,L,k+1)
        for i in k:k+1
            p = parcel(w,i,cfg,bc.ext_halo,s.ngroups,s.nspecies)
            gas = gas_tangent(p.d)
            if step==0
                s.time==0 || error("Expected initial state")
                for n in counts
                    responses[i,n] = (constant=zeros(BigFloat,s.nspecies),ramp=zeros(BigFloat,s.nspecies))
                end
            else
                forced = isobaric_response(p.d,p.ω;radiation=false)
                amp = (im*BigFloat(p.ω)*I-gas.J) \ gas.b
                cp = gas.cp0 + dot(gas.h,real.(amp))
                frozen = lresp_frozen(p.d;include_rad=false)
                row = (;step,zone=i,time_s=s.time,T=s.T[i],rho=s.rho[i],x2=s.x_chem[I_H2,i],
                       dx=sink[:dxH2_dt][i],omega=p.ω,forced.cp,cp_reduced=Float64(cp),
                       cp_frozen=frozen.cp,cp0=Float64(gas.cp0),delta0=Float64(gas.delta0))
                all(isfinite,values(row)) || error("Invalid material response")
                Experiment.append_row(joinpath(out,"material.csv"),row)
                for n in counts
                    state = interval(prev[i],gas,t0,s.time,responses[i,n],n)
                    responses[i,n] = state
                    for (forcing,x) in pairs(state)
                        cp = gas.cp0+dot(gas.h,x)
                        delta = gas.delta0+dot(gas.expansion,x)
                        part(j) = Float64(gas.h[j]*x[j])
                        result = (;step,zone=i,n,forcing,cp=Float64(cp),delta=Float64(delta),
                                  h2=Float64(x[I_H2]),latent=part(I_H2),hp=part(I_HP),
                                  hep=part(I_HEP),hepp=part(I_HEPP),dp=part(I_DP),hd=part(I_HD))
                        all(isfinite(v) for (key,v) in pairs(result) if key!=:forcing) ||
                            error("Invalid finite response at $step")
                        Experiment.append_row(joinpath(out,"response.csv"),result)
                    end
                end
            end
            prev[i] = gas
        end
        t0 = s.time
    end
    verify_cloud_inputs(root,manifest,0,last)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    finite_history(ARGS[1:3]...,parse.(Int,ARGS[4:5])...)
end
