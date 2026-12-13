# Offline grid sensitivity of the initial z=19 pressure fit. No evolution.
# julia --project=. scripts/z19_support_grid.jl [--same-face] > grid.csv
using Titan
using Titan.Constants: PC_CM, M_SUN
using Titan.ABN02: load_abn02_csv, _figure, _lininterp, _supported_core!

function support_grid(io, counts; same_face=false)
    curves = load_abn02_csv(_figure(:z19))
    lm,v = curves["vr_M"]
    peak = lm[argmax(v)]
    request = 10.0^peak
    r,m = curves["M_r"]
    radius = 10.0^_lininterp(m,r,peak)
    println(io,"zones,requested_msun,requested_pc,face,actual_msun,actual_pc,fraction,initial_rho_c,fit_rho_c,moved_msun,max_fractional_density_change")
    coarse = nothing
    anchor = nothing
    for nz in counts
        # Only gas pressure and gravity enter the fitting routine. No
        # populations or radiation histories from this probe are reused.
        st,cfg,bc = Titan.ABN02.production(:z19; nz,cloud_msun=2e4,transient_ir=true)
        if coarse !== nothing
            st.r[2:2:end] == coarse[2:end] || error("Missing a coarse face")
        end
        coarse = st.r
        before = copy(st)
        if same_face && anchor === nothing
            # Fix the physical boundary of the coarsest fit, not just the
            # requested mass. Every refined grid contains this exact face.
            index = searchsortedfirst(st.m,request*M_SUN)
            anchor = (st.r[index],st.m[index])
            radius,request = anchor[1]/PC_CM,anchor[2]/M_SUN
        end
        fit = _supported_core!(st,cfg,bc.ext_halo,curves,request)
        j = fit.n+1
        same_face && (st.r[j],st.m[j]) != anchor && error("Fit boundary moved")
        before.m[j-1] < request*M_SUN <= before.m[j] || error("Incorrect join")
        st.m[j:end] == before.m[j:end] && st.rho[j:end] == before.rho[j:end] ||
            error("Changed exterior")
        moved = sum(abs,diff(st.m)-diff(before.m))/(2*M_SUN)
        change = maximum(abs,st.rho ./ before.rho .- 1)
        println(io,join((nz,request,radius,fit.n,st.m[j]/M_SUN,st.r[j]/PC_CM,
                         fit.fraction,before.rho[1],st.rho[1],moved,change),','))
        flush(io)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    isempty(ARGS) || ARGS == ["--same-face"] || error("Expected [--same-face]")
    support_grid(stdout,(100,199,397,793);same_face=!isempty(ARGS))
end
