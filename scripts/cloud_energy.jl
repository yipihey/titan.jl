# Endpoint gas energy rates on a fixed radial grid. Read the actual signed
# H2 loss from the matching frame. No evolution, line update or table import.
include("experiment.jl")
using Titan
using Titan.Constants: C_LIGHT
using Titan.Residuals: build_old_stage, compute_scales, residual!, _resid_ws
using Titan.MeshMotion: face_area
using Printf: @sprintf

function cloud_snapshot(st,cfg,bc,L)
    cfg.mesh.geometry===:spherical && cfg.mesh.mode===:eulerian && cfg.mesh.regular_centre &&
        st.r[1]==0 && cfg.convection.enabled && cfg.radiation.enabled && st.nh2lev>0 &&
        cfg.microphysics.include_h2_ali && !cfg.hydro.hydrostatic ||
        error("Expected regular, fixed, coupled cloud with interior shells")
    old = hasproperty(cfg.radiation,:transient_ir) && cfg.radiation.transient_ir ?
          build_old_stage(st,cfg;ir_snapshot=true) : build_old_stage(st,cfg)
    sc = compute_scales(st,cfg)
    sink = Dict{Symbol,Any}()
    delta = zeros((st.nz+1)*L.neqn)
    R = similar(delta)
    # Same diagnostic pass used to prepare the line transfer. For this
    # configuration the line field adds just loss * volume to the gas row.
    residual!(R,delta,st,old,sc,cfg,bc,L,st.dt_next,1.;prepare_h2=true,diag_out=sink)
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    (;old,w,sink,R,sc)
end

function gas_endpoint(st,cfg,bc,L,nshells)
    1<=nshells<st.nz || error("Expected interior shells")
    (;old,w,sink,R,sc) = cloud_snapshot(st,cfg,bc,L)
    any(sc.rad_therm[1:nshells]) && error("Combined radiation and gas rows cannot be interpreted as gas alone")
    w.dmn==old.dm && w.en==old.e_int && w.dmθ==sink[:dm] && w.F_conv==sink[:F_conv] &&
        w.dθ==st.rho && w.Tθ==st.T && w.wθ==st.w && !haskey(sink,:h2_loss) ||
        error("Nonzero time term or inconsistent residual snapshot")
    # d(me)/dt - e d(m)/dt. The H₂ loss is supplied separately.
    power = [w.en[k]*R[(k-1)*L.neqn+L.id]-R[(k-1)*L.neqn+L.it] for k in 1:nshells]
    (;old,w,sink,power)
end

function gas_rates(st,cfg,bc,frame,nshells; observe=nothing)
    L = Experiment.check_layout(st,cfg)
    (;old,w,sink,power) = gas_endpoint(st,cfg,bc,L,nshells)
    A = face_area.(st.r,true)
    conv = -diff(A .* w.F_conv) ./ old.dm
    cond = -diff(A .* w.F_cond) ./ old.dm
    mach = abs.((st.u[1:end-1].+st.u[2:end])./2) ./ w.csθ
    for (key,v) in (("cv_heat",conv),("cv_mach",mach),("cv_Q",w.Q_gas),
                    ("mom_pressure",sink[:momentum][:pressure]),("mom_net",sink[:momentum][:net]))
        isequal(Float32.(v),frame[key]) || error("Frame mismatch at step $(st.step) in $key")
    end
    observe === nothing || observe(st,cfg,bc,w)
    map(1:nshells) do k
        m = old.dm[k]
        # d(e)/dt = [d(me)/dt - e d(m)/dt]/m. H2 is the only field
        # read at Float32 precision in the resulting power estimate.
        line = -Float64(frame["h2_line_net"][k])/st.rho[k]
        total = power[k]/m + line
        adv(j) = w.dmdt[j]*(w.e_face[j]-w.en[k])
        advection = (adv(k)-adv(k+1))/m
        work = w.pθ[k]*(A[k]*st.u[k]-A[k+1]*st.u[k+1])/m
        exchange = sum(C_LIGHT*w.kap_E[g,k]*st.E[g,k]-w.emiss[g,k]-
                       w.Λ_line[g,k]/st.rho[k] for g in 1:L.ng)
        rates = (;conv=conv[k],line,work,advection,exchange,cond=cond[k],
                 turbulent=w.Q_gas[k]/m,viscous=-w.av_heat[k]/m)
        # Includes compatible energy corrections, nuclear terms and
        # neutrinos. This difference is not a conservation residual.
        other = total-sum(values(rates))
        row = (;step=st.step,time_s=st.time,zone=k,mass_g=m,rho=st.rho[k],T_K=st.T[k],
               u_outer=st.u[k+1],cs=w.csθ[k],e=w.en[k],pressure=w.pθ[k]+w.Ptθ[k],
               tau_blob=(w.kap_z[k]+w.kap_z[k+1])*(st.rho[k]+st.rho[k+1])*w.ell_if[k+1]/4,
               w_outer=st.w[k+1],sup=w.sup_if[k+1],loss=2*w.U_if[k+1]*st.w[k+1]/w.a_if[k+1],
               rates...,other,total)
        all(isfinite,values(row)) || error("Nonfinite endpoint rate")
        row
    end
end

function energy_history(root,out,first,last,nshells; observe=nothing,first_shell=1)
    latest,cfg,bc = Experiment.restore(root)
    1 <= first_shell <= nshells < latest.nz || error("Expected an interior shell range")
    1<=first<=last<=latest.step || error("Unpublished step interval")
    dir = joinpath(root,"export")
    names,_,scalars,frames = Titan.ExplorerFrame._read_index(joinpath(dir,"frames.json"))
    idx(key) = only(findall(==(key),scalars))
    i,t = idx("step"),idx("time_s")
    wanted = ("h2_line_net","cv_heat","cv_mach","cv_Q","mom_pressure","mom_net")
    mkdir(out)
    open(joinpath(dir,"frames.f32")) do io
        for step in first:last
            st,saved = load_checkpoint(joinpath(root,"ck",@sprintf("ck_%09d.h5",step)))
            f = only(f for f in frames if f.s[i]==step)
            saved==cfg && st.step==step && f.s[t]==st.time && f.n==st.nz && latest.r==st.r ||
                error("Mismatched saved state or frame")
            frame = Dict{String,Vector{Float32}}()
            for (j,key) in enumerate(names)
                key in wanted || continue
                seek(io,f.off+(j-1)*f.n*sizeof(Float32))
                frame[key] = read!(io,Vector{Float32}(undef,f.n))
            end
            for row in gas_rates(st,cfg,bc,frame,nshells; observe)
                row.zone < first_shell && continue
                Experiment.append_row(joinpath(out,"energy.csv"),row)
            end
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==5 || error("Expected RUN NEW_OUT FIRST LAST SHELL_COUNT")
    energy_history(ARGS[1:2]...,parse.(Int,ARGS[3:end])...)
end
