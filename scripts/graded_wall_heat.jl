# Evaluate the pinned graded cloud spatial operator at saved endpoints.
include("experiment.jl")
include("replay_tables.jl")
include("graded_kinetic.jl")
using Titan
using Titan.Trbdf2: _line_snapshot
using Titan.Residuals: build_old_stage, _resid_ws, _group_exchange, idx_E
using Titan.Gravity: add_gravity_work!
using Printf: @sprintf

function endpoint(st,cfg,bc,L,frame,sha,shells=1:6)
    old = build_old_stage(st,cfg;ir_snapshot=true)
    s = _line_snapshot(st,old,cfg,bc,L,st.dt_next,1.,nothing)
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    w.uθ==st.u==w.ur && w.dθ==st.rho && w.dmn==old.dm && st.r[1]==st.u[1]==0 &&
        cfg.hydro.compatible_gravity_work && !cfg.hydro.hydrostatic && cfg.convection.enabled ||
        error("Expected a fixed graded cloud")
    R = s[:residual]
    gravity = zeros(length(R))
    add_gravity_work!(gravity,L,w.rθ,w.mθ,w.uθ,w.dmθ,w.dmdt,bc.ext_halo)
    map(shells) do k
        frame["mom_advection"][k]==Float32(s[:momentum].advection[k]) &&
            frame["mom_pressure"][k]==Float32(s[:momentum].pressure[k]) ||
            error("Saved momentum mismatch")
        off = (k-1)*L.neqn
        # Sum signs are positive into the gas, in erg/s.
        v = st.u[k+1]
        (;recon,flux,kinetic,compression) = kinetic_power(w,k)
        gravity_work = -gravity[off+L.it]
        adv(j) = w.dmdt[j]*(w.e_face[j]-w.en[k])
        advection = adv(k)-adv(k+1)
        # The specific-energy budget subtracts e times the mass row.
        # Retain both oriented fluxes for independent volume integrals.
        energy_left = w.dmdt[k]*w.e_face[k]
        energy_right = w.dmdt[k+1]*w.e_face[k+1]
        convection = w.Aθ[k]*w.F_conv[k]-w.Aθ[k+1]*w.F_conv[k+1]
        exchange = sum(_group_exchange(w,old,g,k,1.,cfg.radiation.compensated_exchange)*w.dmθ[k] -
                       w.Λ_line[g,k]*w.dVθ[k] for g in 1:L.ng)
        line = -Float64(frame["h2_line_net"][k])*w.dVθ[k]
        thermal = R[off+L.it]
        if s[:rad_therm][k]
            thermal -= sum(R[off+idx_E(L,g)] for g in 1:L.ng)
        end
        total = w.en[k]*R[off+L.id]-thermal+line
        viscous = -w.av_heat[k]
        turbulent = w.Q_gas[k]
        conduction = w.Aθ[k]*w.F_cond[k]-w.Aθ[k+1]*w.F_cond[k+1]
        remainder = total-(kinetic+compression+gravity_work+advection+convection+exchange+
                           line+viscous+turbulent+conduction)
        row = (;step=st.step,k,time=st.time,time_lo=st.time_lo,mass=w.dmθ[k],T=st.T[k],
               rho=st.rho[k],v,recon,flux,kinetic,compression,gravity_work,advection,
               convection,exchange,line,viscous,turbulent,conduction,remainder,total,
               energy_left,energy_right)
        all(isfinite,values(row)) || error("Invalid rate")
        (;row...,sha)
    end
end

function audit(tables,root,out,lo,hi,first_shell=1,last_shell=6)
    Threads.nthreads()==1 && Experiment.BLAS.get_num_threads()==1 || error("One CPU")
    replay_tables(tables,root)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    1<=lo<=hi<=latest.step || error("Unpublished interval")
    1<=first_shell<=last_shell<latest.nz || error("Expected interior shells")
    L = Experiment.check_layout(latest,cfg)
    dir = joinpath(root,"export")
    names,_,scalars,frames = Titan.ExplorerFrame._read_index(joinpath(dir,"frames.json"))
    index(key) = only(findall(==(key),scalars))
    i,t = index("step"),index("time_s")
    mkdir(out)
    open(joinpath(dir,"frames.f32")) do io
        for step in lo:hi
            path = joinpath(root,"ck",@sprintf("ck_%09d.h5",step))
            sha = Experiment.digest(path)
            st,saved = load_checkpoint(path)
            f = only(f for f in frames if f.s[i]==step)
            saved==cfg && st.step==step && f.s[t]==st.time && f.n==st.nz==latest.nz &&
                latest.r==st.r && sha==Experiment.digest(path) || error("Different state")
            frame = Dict{String,Vector{Float32}}()
            for (j,key) in enumerate(names)
                key in ("mom_advection","mom_pressure","h2_line_net") || continue
                seek(io,f.off+(j-1)*f.n*sizeof(Float32))
                frame[key] = read!(io,Vector{Float32}(undef,f.n))
            end
            for row in endpoint(st,cfg,bc,L,frame,sha,first_shell:last_shell)
                Experiment.append_row(joinpath(out,"rates.csv"),row)
            end
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS) in (5,7) || error("Expected TABLES ROOT OUT FIRST LAST [INNER_SHELL OUTER_SHELL]")
    audit(ARGS[1:3]...,parse.(Int,ARGS[4:end])...)
end
