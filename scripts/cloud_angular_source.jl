# Compare the angular closure with the group energy source on one
# unmodified checkpoint. All probes are stationary, at fixed populations.
include("cloud_ir_medium.jl")
include("steady_moments.jl")
using Titan.BezierVEF: bezier_eddfac!, _bezier_ws
using Titan.MultigroupOpacity: vef_source

function probe_angular(tables,root,prefix,step)
    verify_cloud_inputs(root,prefix,[step])
    replay_tables(tables,root)
    ref = Experiment.restore(root)
    st,cfg = load_checkpoint(joinpath(root,@sprintf("ck/ck_%09d.h5",step)))
    bc = ref.bc
    ref.cfg==cfg && st.step==step && st.r==ref.st.r && bc.rad_outer==:cmb &&
        bc.rad_inner==:reflect && cfg.microphysics.include_deuterium && uses_cia(cfg) ||
        error("Expected a verified regular cloud")
    L = Experiment.check_layout(st,cfg)
    w = gas_endpoint(st,cfg,bc,L,3).w
    n = st.nz
    frac(T) = planck_group_fracs!(zeros(L.ng),T,L.ng,cfg.radiation.edges_ev)[1]
    temp = bc.T_rad_outer>=0 ? bc.T_rad_outer : cfg.radiation.t_cmb
    B = A_RAD*temp^4*frac(temp)
    I = B*C_LIGHT/(4π)
    # HD is affine in group energy. Its emission and absorption
    # follow from the same expression as the residual's net rate.
    emit,absorb,atom = zeros(n),zeros(n),zeros(n)
    for k in 1:n
        sp = colliders(st,cfg,k)
        T = st.T[k]
        b = frac(T)
        hd(E) = hd_cooling(T,sp.nH,sp.nH2,sp.nHD,E,b)
        trip = w.cr_trips[k]
        atom[k] = trip.H.Λ_bb_g[1]+trip.He1.Λ_bb_g[1]+trip.He2.Λ_bb_g[1]
        atom[k]+hd(st.E[1,k])==w.Λ_line[1,k] || error("Unidentified line term")
        emit[k] = hd(0.)
        absorb[k] = emit[k]/(C_LIGHT*(A_RAD*T^4*b))
        if hasproperty(w,:mol_ir)
            w.mol_ir[k] == (emit[k],absorb[k]) || error("Expected HD alone in molecular group exchange")
        end
    end
    rho,E = st.rho,st.E[1,:]
    # Hold the level of scattered radiation fixed. Linearize the
    # optically thin emitted power around the incident background.
    expected = rho .* (w.emiss[1,:] .- C_LIGHT .* B .* w.kap_E[1,:]) .+
               atom .+ (emit .- C_LIGHT .* B .* absorb)
    target = expected[1]*st.r[2]/(3C_LIGHT*B)
    # The gas is static for this comparison. Retain the original
    # face drag, energy response and incident bath in every solve.
    mass = w.dmθ
    drag = [(mass[k]+mass[k+1])/2*w.avchi[1,k+1]/face_area(st.r[k+1],true) for k in 1:n-1]
    thermal = rho .* w.kap_E[1,:] .+ absorb
    source = expected ./ (C_LIGHT*B)
    rows = []
    for mode in (:original,:hd,:energy)
        chi,S = zeros(n),zeros(n)
        for k in 1:n
            sig = w.sig_s_m[1,k]
            kp = w.kap_P[1,k]
            j = w.emiss[1,k]
            chi[k] = rho[k]*w.chi_m[1,k]
            if mode===:energy
                kp = w.kap_E[1,k]
                chi[k] = rho[k]*(kp+sig)
                j += atom[k]/rho[k]
            end
            if mode!==:original
                j += emit[k]/rho[k]
                kp += absorb[k]/rho[k]
                chi[k] += absorb[k]
            end
            S[k] = vef_source(j,kp,sig,E[k],rho[k],st.T[k])
        end
        all(>(0),chi) && all(>(0),S) || error("Nonpositive angular coefficients")
        f,h = zeros(n),zeros(n+1)
        g = bezier_eddfac!(f,h,st.r,chi,S;I_out=I)
        if mode === (hasproperty(w,:mol_ir) ? :hd : :original)
            f==w.f_edd[1,:] && h==w.h_edd[1,:] && g.g_out==w.g_out[1] ||
                error("Did not reproduce solver moments")
        end
        # The radial ray is isotropic at r=0. The workspace stores
        # the intensity there after subtraction of the incoming bath.
        origin = _bezier_ws(Float64,n,4).Im_node[1,1]/I
        # Independently integrate a constant source in each shell.
        constant = 0.
        for k in n:-1:1
            p = -expm1(-chi[k]*(st.r[k+1]-st.r[k]))
            constant += p*((S[k]-I)/I-constant)
        end
        steady = steady_moments(st.r,f,g.g_out,drag,source,thermal)
        push!(rows,(;step,mode,tau=sum(chi.*diff(st.r)),constant,origin,
                     h1=h[2],target,h_ratio=h[2]/target,
                     f1_excess=f[1]-1/3,f2_excess=f[2]-1/3,g_excess=g.g_out-0.5,
                     steady2=steady.x[2],edge=steady.y[end],residual=steady.residual))
    end
    println(join(keys(first(rows)),','))
    for row in rows
        println(join(values(row),','))
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==4 || error("Expected TABLES CLOUD PREFIX STEP")
    probe_angular(ARGS[1:3]...,parse(Int,ARGS[4]))
end
