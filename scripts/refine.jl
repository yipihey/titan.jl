# Compare one, two and four equal TR-BDF2 steps from the same checked state.
# This measures sensitivity to time resolution over one interval only.
include("study.jl")

using Titan.Trbdf2: GAMMA, B_BDF, C2
using Titan.MeshMotion: zone_volume
using Titan.Gravity: grav_accel

# Isolate the change in gravitational potential energy from the Newtonian
# force term in the interior momentum rows. The fixed inflow face has no
# momentum equation. The difference includes open-boundary transport.
function gravity_power(a,b,bc,theta)
    mix(x,y) = (1-theta)*x + theta*y
    cell(s,k) = s.rho[k]*zone_volume(s.r[k],s.r[k+1],true)
    mass(k) = mix(cell(a,k),cell(b,k))
    power = 0.0
    for j in 2:b.nz
        r = mix(a.r[j],b.r[j])
        m = mix(a.m[j],b.m[j])
        bc.ext_halo === nothing || (m += halo_mass(bc.ext_halo,r))
        g = grav_accel(r,m,0.0,0.0,0.0,:newtonian,true)
        power -= 0.5*(mass(j-1)+mass(j))*mix(a.u[j],b.u[j])*g
    end
    power
end

function check_history(file, n, dt)
    lines = readlines(file)
    header = split(first(lines), ',')
    length(lines) == n + 1 || error("Expected $n accepted steps")
    for line in Iterators.drop(lines,1)
        row = Dict(zip(header,split(line,',')))
        row["mode"] == "trbdf2" || error("Integrator changed at step $(row["step"])")
        parse(Float64,row["dt_s"]) == dt || error("Controller reduced the step at $(row["step"])")
        all(k -> parse(Int,row[k]) == 0, ("rejected_newton","rejected_error")) ||
            error("Rejected trial at step $(row["step"])")
    end
end

# The total energy can dwarf all changes over a short interval. Sum the
# signed ledger terms before normalizing, using the same interval on each grid.
function interval_budget(file,n)
    lines = readlines(file)
    length(lines) == n+1 || error("Incomplete conservation history")
    header = split(first(lines),',')
    rows = [Dict(zip(header,split(line,','))) for line in lines[2:end]]
    total(key) = sum(row -> parse(Float64,row[key]),rows)
    dE,work,source = total("dE_tot"),total("flux_work"),total("src_net")
    imbalance = dE + work - source
    isfinite(imbalance) || error("Nonfinite interval energy budget")
    scale = max(abs(dE),abs(work),abs(source))
    (;dE,work,source,imbalance,relative_to_largest_term=scale==0 ? missing : abs(imbalance)/scale)
end

function profile_changes(a,b)
    a.time == b.time && a.nz == b.nz || error("Unmatched time or resolution")
    # The saved Eulerian grid has small residual drift even at the origin.
    all(abs.(a.r .- b.r) .<= 1e-8 .* max.(b.r,b.r[2])) || error("Grid moved")
    rel(x,y) = maximum(abs.((x .- y) ./ y))
    diffmax(x,y) = maximum(abs,x .- y)
    metrics = (;T_c_rel=rel(a.T[1:1],b.T[1:1]), rho_c_rel=rel(a.rho[1:1],b.rho[1:1]),
        T_rel=rel(a.T,b.T), rho_rel=rel(a.rho,b.rho),
        Erad_rel=rel(sum(a.E;dims=1),sum(b.E;dims=1)),
        u_cm_s=diffmax(a.u,b.u), w_cm_s=diffmax(a.w,b.w),
        chemistry_abs=diffmax(a.x_chem,b.x_chem), nuclear_Y_abs=diffmax(a.Y_nuc,b.Y_nuc))
    all(isfinite,metrics) || error("Nonfinite profile change")
    metrics
end

function refinement_table(path,coarse,medium,fine)
    a,b = profile_changes(coarse,medium),profile_changes(medium,fine)
    for k in keys(a)
        ratio = a[k] > 0 && b[k] > 0 ? log2(a[k]/b[k]) : missing
        Experiment.append_row(path,(;quantity=k,coarse_medium=a[k],medium_fine=b[k],log2_ratio=ratio))
    end
end

function refine(root, label, span, compatible=false)
    problem = Experiment.reference(label,-1.0)
    if compatible
        d = Titan.Config.config_to_dict(problem.cfg)
        d["hydro"]["compatible_gravity_work"] = true
        problem = (;problem...,cfg=Titan.Config.config_from_dict(d))
    end
    problem.cfg.mesh.mode == :eulerian && problem.cfg.mesh.geometry == :spherical &&
        problem.cfg.hydro.gravity == :newtonian && !problem.cfg.hydro.hydrostatic &&
        problem.bc.outer_kind == :inflow || error("Expected a Newtonian spherical inflow fixture")
    potential(s) = energy_snapshot(s,problem.cfg;ext_halo=problem.bc.ext_halo).E_grav
    E0 = potential(problem.st)
    t0 = problem.st.time
    target = t0 + span
    isfinite(target) && span/4 >= problem.cfg.solver.dt_min &&
        all(i -> (t0+i*span/4)-t0 == i*span/4,1:4) ||
        error("Use a positive interval divisible into four representable timesteps, e.g. a power of two seconds")
    mkdir(root)
    archive_inputs(root,target,4;extra=["scripts/refine.jl","test/fixtures/abn02/library.toml",
        "test/fixtures/abn02/cloud.h5","test/fixtures/abn02/$label.h5"])
    Experiment.toml(joinpath(root,"refinement.toml"),Dict("compatible_gravity_work"=>compatible,"fixture"=>label,"span_s"=>span,"start_s"=>t0))
    states = SimState[]
    for n in (1,2,4)
        dir = joinpath(root,"steps_$n")
        mkdir(dir)
        p = (;problem...,st=copy(problem.st))
        try
            Experiment.initialize(dir,p)
            work = Ref(0.0)
            function observe(a,g,b,dt)
                work[] += dt*((1+B_BDF)*GAMMA*gravity_power(a,g,p.bc,0.5) +
                              C2*gravity_power(g,b,p.bc,1.0))
            end
            Experiment.run(dir,p,n,28800,1,1,target;dt_cap=span/n,stage_observer=observe)
            saved = Experiment.restore(dir)
            check_history(joinpath(dir,"solver.csv"),n,span/n)
            saved.st.time == target || error("Missed requested time")
            push!(states,saved.st)
            s = surfaces(saved.st,saved.cfg)
            budget = interval_budget(joinpath(dir,"conservation.csv"),n)
            dU = potential(saved.st)-E0
            gap = dU + work[]
            Experiment.append_row(joinpath(root,"energy.csv"),(;n,budget...,dU,
                gravity_work=work[],gravity_gap=gap,remainder=budget.imbalance-gap))
            Experiment.append_row(joinpath(root,"endpoints.csv"),(;n,dt_s=span/n,time_s=target,
                T_c=saved.st.T[1],rho_c=saved.st.rho[1],s...))
        catch err
            Experiment.atomic(joinpath(dir,"error.txt"),sprint(showerror,err,catch_backtrace()))
            rethrow()
        end
    end
    refinement_table(joinpath(root,"changes.csv"),states...)
end

if abspath(PROGRAM_FILE) == @__FILE__
    refine(abspath(ARGS[1]),ARGS[2],parse(Float64,ARGS[3]),length(ARGS)>3 && parse(Bool,ARGS[4]))
end
