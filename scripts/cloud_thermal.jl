# Linearize the endpoint gas powers in the inner shells of a verified
# checkpoint. The density, geometry, velocities, composition, radiation
# fields and H2 transfer solution stay fixed. This is a partial Jacobian.
include("cloud_energy.jl")
include("verified_cloud.jl")
using LinearAlgebra: eigvals

function thermal_sample(st,cfg,bc,L,n)
    # Line transfer is held fixed, so its contribution to the derivative is zero.
    endpoint = gas_endpoint(st,cfg,bc,L,n)
    old,ws,power = endpoint.old,endpoint.w,endpoint.power
    luminosity = face_area.(st.r[1:n+1],true) .* ws.F_conv[1:n+1]
    luminosity[1] == 0 || error("Expected a regular centre")
    pair(x) = (x[1]+x[2])/2
    C = pair(st.rho)*pair(ws.cp_z)*pair(st.T)*st.w[2]*cfg.convection.alpha_mlt/2
    drive = C*ws.sup_if[2]
    loss = C*(2ws.U_if[2]*st.w[2]/ws.a_if[2])
    flux = ws.F_conv[2]
    # Rearranging the two products and a nearly cancelling subtraction.
    abs(drive-loss-flux) <= 16eps()*(abs(drive)+abs(loss)) || error("Flux decomposition failed")
    (;power,conv=-diff(luminosity),flux,drive,loss,e=old.e_int[1:n],dm=old.dm[1:n],
      p=old.p_gas[1:n],vol=old.dV[1:n],area=face_area(st.r[2],true),
      crossing=st.r[2]/ws.csθ[1])
end

# Each column is a derivative with respect to the gas energy of one
# shell. Use differences of specific energies before multiplying by mass
# to avoid subtracting two large shell totals with a common binding offset.
function thermal_columns(sample,T,area,h)
    n = length(T)
    all(>(0),T) && n>=2 && 0<h<1 && area>0 || error("Invalid thermal probe")
    power,conv = zeros(n,n),zeros(n,n)
    flux,drive,loss = zeros(2),zeros(2),zeros(2)
    capacity = zeros(n)
    for k in 1:n
        lo,hi = sample(k,T[k]*(1-h)),sample(k,T[k]*(1+h))
        lo.dm == hi.dm || error("Mass changed in perturbation")
        de = hi.dm[k]*(hi.e[k]-lo.e[k])
        de > 0 || error("Nonpositive heat capacity in shell $k")
        capacity[k] = de/(2h*T[k])
        power[:,k] = (hi.power-lo.power) / de
        conv[:,k] = (hi.conv-lo.conv) / de
        if k<=2
            flux[k] = area*(hi.flux-lo.flux)/de
            drive[k] = area*(hi.drive-lo.drive)/de
            loss[k] = area*(hi.loss-lo.loss)/de
        end
    end
    # For dE1 = -dE2 the isolated face gives d(dE1)/dt = (F₂-F₁)dE1
    # where Fᵢ is the derivative of the outward luminosity with respect to Eᵢ.
    pair(v) = v[2]-v[1]
    largest(m) = maximum(real,eigvals(m))
    (;capacity_1=capacity[1],capacity_2=capacity[2],
      inner=-flux[1],outer=flux[2],drive_rate=pair(drive),loss_rate=-pair(loss),
      pair_rate=pair(flux),conv_rate=largest(conv),gas_rate=largest(power),
      other_rate=largest(power-conv))
end

function thermal_history(root,manifest,out,first,last,n)
    n >= 2 || error("Need a pair of shells")
    trial_replay(root,manifest,out,first,last,n) do st,cfg,bc,L,sink
        base = thermal_sample(st,cfg,bc,L,n)
        base.flux == sink[:F_conv][2] || error("Endpoint flux mismatch")
        # Only perturb a scratch copy, restoring it even if a sample fails.
        scratch = deepcopy(st)
        function sample(k,temp)
            scratch.T[k] = temp
            try
                thermal_sample(scratch,cfg,bc,L,n)
            finally
                scratch.T[k] = st.T[k]
            end
        end
        for h in (2.0^-12,2.0^-13)
            r = thermal_columns(sample,st.T[1:n],face_area(st.r[2],true),h)
            row = (;step=st.step,n,h,time_s=st.time,dt_s=st.dt,crossing_s=base.crossing,
                   T1_K=st.T[1],T2_K=st.T[2],flux=base.flux,r...)
            all(isfinite,values(row)) || error("Nonfinite perturbation at step $(st.step)")
            Experiment.append_row(joinpath(out,"thermal.csv"),row)
        end
        isequal(scratch,st) || error("Perturbation changed a second field")
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==6 || error("Expected RUN MANIFEST NEW_OUT FIRST LAST SHELL_COUNT")
    thermal_history(ARGS[1:3]...,parse.(Int,ARGS[4:end])...)
end
