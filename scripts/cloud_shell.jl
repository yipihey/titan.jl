# Replay both faces of a selected interior shell on a fixed cloud mesh.
# The gas response is a sensitivity at the original state and frequency.
# It never changes an accepted state or an input to the coupled solver.
include("cloud_contrast.jl")
include("parcel_response.jl")
using Titan.Constants: A_RAD

# Prescribe dlnT = 1 and dP = 0. Solve directly for dlnρ and the
# species amplitudes. This avoids Titan's two separate rate solves
# and the subsequent division by the complex pressure derivative.
function isobaric_response(d,omega; radiation)
    rho,T,p = BigFloat.((d.ρ,d.T,d.p))
    E = radiation ? BigFloat(A_RAD)*T^4 : zero(T)
    n = length(d.dp)
    A = zeros(Complex{BigFloat},n,n)
    A[1,:] .= d.dp
    A[2,2] = 1
    A[3:end,:] .= -d.dS
    A[:,1] .*= rho
    A[:,2] .*= T
    A[1,2] += 4E/3
    for j in 3:n
        A[j,j] += im*BigFloat(omega)
    end
    rhs = zeros(eltype(A),n)
    rhs[2] = T
    x = A \ rhs
    # dh = de - P dlnρ / ρ including equilibrium radiation when requested.
    species = [BigFloat(d.du[j])*x[j] for j in 3:n]
    dh = sum(species)
    dh += (BigFloat(d.du[1])*rho-(p+4E/3)/rho)*x[1]
    dh += (BigFloat(d.du[2])*T+4E/rho)*x[2]
    scale = abs.(A)*abs.(x) + abs.(rhs)
    err = maximum(map((r,b)->iszero(b) ? abs(r) : abs(r)/b,A*x-rhs,scale))
    (;cp=Float64(real(dh)/T),delta=Float64(-real(x[1])),backward=Float64(err),
      species_cp=Float64.(real.(species)./T),amplitude=Float64.(real.(x[3:end])))
end

function inspect_shell(root,manifest,out,first,last,k)
    verify_cloud_inputs(root,manifest,first,last)
    function observe(st,cfg,bc,w)
        1 < k < st.nz-1 || error("Expected two interior neighbours")
        cfg.hydro.gravity === :newtonian && bc.ext_halo !== nothing &&
            cfg.convection.fb_eps == 0 && hasproperty(w,:Pambient_z) ||
            error("Expected the dynamic cloud with evolved ambient stress")
        zones = k-1:k+1
        props = [parcel(w,i,cfg,bc.ext_halo,st.ngroups,st.nspecies) for i in zones]
        for (i,p) in zip(zones,props)
            energy = sum(view(st.E,:,i))
            equilibrium = A_RAD*st.T[i]^4
            pressure = sum(w.f_edd[g,i]*st.E[g,i] for g in 1:st.ngroups)
            w.pθ[i]+pressure == w.Pambient_z[i] || error("Ambient stress mismatch")
            exact = isobaric_response(p.d,p.ω;radiation=true)
            material = isobaric_response(p.d,p.ω;radiation=false)
            row = (;step=st.step,zone=i,time_s=st.time,T_K=st.T[i],rho=st.rho[i],
                   energy, equilibrium, pressure, gas_pressure=w.pθ[i],omega=p.ω,
                   cp=p.full.cp,gas_cp=p.gas.cp,delta=p.full.del,gas_delta=p.gas.del,
                   gamma=p.full.gam1,gas_gamma=p.gas.gam1,
                   check_cp=exact.cp,check_delta=exact.delta,
                   check_gas_cp=material.cp,check_gas_delta=material.delta,
                   backward=max(exact.backward,material.backward))
            all(isfinite,values(row)) || error("Nonfinite response in shell $i")
            Experiment.append_row(joinpath(out,"response.csv"),row)
        end
        par = _tdc_par(cfg)
        for (i,(a,b)) in zip(k-1:k,zip(props,Iterators.drop(props,1)))
            face(x,y) = face_response(w,i,x,y,cfg,bc.ext_halo,par)
            full = face(a.full,b.full)
            gas = face(a.gas,b.gas)
            c = contrast_row(st,cfg,bc,w,i)
            full.flux == c.flux && full.sup == c.sup || error("Flux mismatch at face $i")
            area = face_area(c.r_cm,true)
            # Isolate v1 buoy_blob's common frequency using the uncapped
            # pressure scale height. Keep the v2 geometry in face_response.
            hp = (w.Pambient_z[i]+w.Pambient_z[i+1])/(2*c.rho*c.g)
            delta = (lresp_frozen(a.d).del+lresp_frozen(b.d).del)/2
            omega = sqrt(c.g*delta/(8hp))
            common = face(lresp(a.d,omega),lresp(b.d,omega))
            row = (;c...,loss=full.loss,power=area*full.flux,gas_power=area*gas.flux,
                   gas_sup=gas.sup,gas_loss=gas.loss,gas_local_acc=gas.local_acc,
                   common_omega=omega,common_power=area*common.flux)
            all(isfinite,values(row)) || error("Nonfinite flux at face $i")
            Experiment.append_row(joinpath(out,"faces.csv"),row)
        end
    end
    energy_history(root,out,first,last,k+1;observe,first_shell=k-1)
    verify_cloud_inputs(root,manifest,first,last)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==6 || error("Expected RUN MANIFEST NEW_OUT FIRST LAST SHELL")
    inspect_shell(ARGS[1:3]...,parse.(Int,ARGS[4:6])...)
end
