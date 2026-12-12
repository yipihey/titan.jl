# Run in a fresh process. Archived H2Lines resolves Main.H2Levels and writes
# LAST. Keep both modules and their scratch state out of the Titan v2 solver.
import Titan, TOML
include("experiment.jl")
using Titan.PrimordialNet: species_densities, I_HP, I_H2, I_HEP, I_HEPP, I_DP, I_HD
const V2 = Titan.H2Levels
const V1_SOURCE = joinpath(@__DIR__, "..", "archive", "julia")
include("h2_inputs.jl")
using .H2Inputs: TABLES

# Isolate the switches read at load time by the unmodified v1 source. These
# settings match the CPU transfer path in archive/julia/popiii_stack.jl.
withenv("LINESRC"=>"zone", "LINEQUAD"=>"p2", "LINEFAST"=>"1",
        "LINEXC2"=>"38", "LINESCHED"=>"zone") do
    include(joinpath(V1_SOURCE,"H2Lines.jl"))
    include(joinpath(V1_SOURCE,"H2Levels.jl"))
end

function load_reference(root)
    dir_lines,dir_coll = H2Inputs.verified_paths(root)
    lines = H2Lines.load(dir_lines)
    lv = H2Levels.load(;dir_lines,dir_coll)
    H2Lines.check_levels(lines,lv)
    lines,lv
end

# Match v1 energies and ordering exactly. v2's rate matrix takes the downward
# rates in its lower triangle and derives the reverse rates by detailed balance.
function v2_model(lv)
    issorted(lv.E) || error("Unsorted H₂ levels")
    levels = [V2.H2Level(i,lv.v[i],lv.J[i],lv.E[i]/(H2Lines.h*H2Lines.c),
                         lv.E[i],lv.g[i],lv.ortho[i]) for i in eachindex(lv.E)]
    lines = [V2.H2Transition(lv.iu[i],lv.il[i],lv.A[i],lv.ν[i],H2Lines.h*lv.ν[i],
                             lv.Bul[i],lv.Blu[i]) for i in eachindex(lv.A)]
    idx = zeros(Int, maximum(lv.v)+1, maximum(lv.J)+1)
    for l in levels
        idx[l.v+1,l.J+1] = l.idx
    end
    V2.H2Model(levels,lines,idx,findall(lv.ortho),findall(.!lv.ortho))
end

function colliders(st,cfg,k)
    x = view(st.x_chem,:,k)
    y = view(st.Y_nuc,:,k)
    X,Y,doh,_ = Titan.Residuals._chem_comp_from_nuc(Float64,st.rho[k],cfg,y)
    species_densities(st.rho[k], X,Y,x[I_HP],x[I_H2],x[I_HEP],x[I_HEPP];
                      xDp=x[I_DP],xHD=x[I_HD],include_D=true,d_over_h=doh)
end

# Compare statistical equilibrium at identical ALI coefficients, separately
# from differences in angular quadrature, transport or the v1 thin-line shortcut.
function compare_levels(lv,model,T,sp,β,J,ws,Q,p)
    ref = H2Levels.populations(lv,T,sp.nH,sp.nH2,sp.nHe,sp.nHp;β,Jbar=J)
    xo = sum(ref[lv.ortho])
    fill!(Q,0.0)
    H2Levels.collrates!(Q,lv,T,[:H=>sp.nH,:He=>sp.nHe,:Hp=>sp.nHp,
                                  :H2o=>xo*sp.nH2,:H2p=>(1-xo)*sp.nH2])
    result = V2.h2_populations!(p,ws,T,sp.nH,sp.nH2,sp.nHe,sp.nHp,sp.ne;
                                model,C_deexc=Q,β_esc=β,Jbar=J)
    (;population_l1=sum(abs,p-ref), v1=H2Levels.netrad(lv,ref,sp.nH2,β,J),
      v2=sp.nH2*result.Λ_rad, coll=sp.nH2*result.Λ_coll)
end

# Repeat the worst zone with the same tabulated rates but more precision in
# the solve and energy sums. Near LTE two very large collision terms cancel.
function precision_check(lv,Q,β,J,nH2)
    R = H2Levels.radrates!(zeros(size(Q)),lv,β,J)
    setprecision(256) do
        p = H2Levels.gth(BigFloat.(Q) + BigFloat.(R))
        E = BigFloat.(lv.E)
        exchange(A) = nH2 * sum(p[i]*A[i,j]*(E[j]-E[i]) for i in eachindex(E), j in eachindex(E))
        coll,rad = exchange(Q),-exchange(R)
        (;coll_256=Float64(coll), rad_256=Float64(rad), gap_256=Float64(coll-rad))
    end
end

function native_transfer(model,T,cfg,gas,C,dv,r,u,out,label;
                         tables=nothing,rays_per_shell=1,samples_per_width=2,tol=1e-8)
    ws = Titan.H2Lines.H2ALIWorkspace(length(T),model)
    fields = map(name->getproperty.(gas,name),(:nH,:nH2,:nHe,:nHp,:ne))
    # C holds frozen v1 rates, or tables supplies an independent collider
    # calculation. Both use the same CMB with zero continuum and no star.
    timed = @timed Titan.H2Lines.solve_h2_ali!(ws,r,T,fields...,zeros(length(T));
        u,T_cmb=cfg.radiation.t_cmb,model,tables,C_deexc_zones=C,tol,rays_per_shell,samples_per_width)
    stats = timed.value
    stats.converged || error("v2 ALI failed at $label, change $(stats.max_dp)")
    emitted = ws.Λ_net .* dv
    returned = ws.Λ_cont .* dv
    flux = diff(ws.luminosity)
    divergence = flux ./ dv
    scale = sum(abs,emitted)
    for k in eachindex(T)
        row = (;zone=k,r_outer_cm=r[k+1],net=ws.Λ_net[k],continuum=ws.Λ_cont[k],
               flux_divergence=divergence[k],L_outer=ws.luminosity[k+1],
               closure_erg_s=emitted[k]-returned[k]-flux[k])
        Experiment.append_row(joinpath(out,label*"-native.csv"),row)
    end
    trial = (;fixture=label,stats.niters,stats.max_dp,stats.bins,stats.rays,
             rays_per_shell,samples_per_width,tol,net_erg_s=sum(emitted),
             coll_erg_s=sum(ws.Λ_coll .* dv),continuum_erg_s=sum(returned),
             escaping_erg_s=ws.luminosity[end],closure=(sum(emitted)-sum(returned)-ws.luminosity[end])/scale,
             closure_l1=sum(abs,emitted-returned-flux)/scale)
    Experiment.append_row(joinpath(out,"native.csv"),trial)
    Experiment.append_row(joinpath(out,"cost.csv"),(;fixture=label,seconds=timed.time,
        allocated_bytes=timed.bytes,peak_rss_bytes=Sys.maxrss()))
    println(trial)
    (;ws,trial,divergence)
end

# Re-solve every shell with the archived population solver, holding only
# the final radiation coefficients fixed. This checks the spin iteration
# independently of the photon balance in the transport sweep.
function spin_check(tables,lv,T,cfg,gas,dv,r,u,out,label)
    solved = native_transfer(tables.model,T,cfg,gas,nothing,dv,r,u,out,label;tables,tol=1e-12)
    ws = solved.ws
    ortho = [sum(view(ws.pops,tables.model.ortho_idx,k)) for k in eachindex(T)]
    err = map(eachindex(T)) do k
        sp = gas[k]
        β,Jbar = view(ws.β_eff,:,k),view(ws.J_eff,:,k)
        p = H2Levels.populations(lv,T[k],sp.nH,sp.nH2,sp.nHe,sp.nHp;β,Jbar)
        pop = view(ws.pops,:,k)
        l1 = sum(abs,pop-p)
        row = (;zone=k,T_K=T[k],ortho=ortho[k],v1_ortho=sum(p[lv.ortho]),l1)
        Experiment.append_row(joinpath(out,label*"-spin.csv"),row)
        l1
    end
    outside = map(t->count(x -> !(first(t.logT) <= log(x) <= last(t.logT)),T),tables.collisions)
    row = (;fixture=label,max_l1=maximum(err),T_min_K=minimum(T),T_max_K=maximum(T),outside...)
    Experiment.append_row(joinpath(out,"spin.csv"),row)
    println(row)
    (;solved...,ortho)
end

# One independent frame per fixture. These diagnostics do not enter the
# hydrodynamic residual and the fixtures do not constitute a time series.
function export_lines(st,cfg,bc,solved,analytic,out,label)
    frames = Titan.ExplorerFrame
    frame = frames.explorer_frame(st,cfg;bc)
    (;ws,trial,divergence,ortho) = solved
    push!(frame.fields,
        ("h2_line_net","Standalone H₂ radiative loss [erg cm⁻³ s⁻¹], positive for cooling",ws.Λ_net),
        ("h2_ir","Analytic H₂ exchange with the saved IR field [erg cm⁻³ s⁻¹]",analytic),
        ("h2_div","Standalone H₂ luminosity difference divided by shell volume [erg cm⁻³ s⁻¹]",divergence),
        ("h2_ortho","Fraction of H₂ in odd J levels from line transfer",ortho),
        ("h2_L","Standalone net outward H₂ line luminosity at outer face [L☉]",ws.luminosity[2:end] ./ Titan.Constants.L_SUN))
    push!(frame.scal_names,"h2_escape","h2_closure")
    push!(frame.scalars,trial.escaping_erg_s,trial.closure_l1)
    rec = frames.recorder_open(mkdir(joinpath(out,"H2-"*label)))
    frames.record_frame!(rec,st,cfg;bc,frame)
end

# Subdivide each shell for the transfer integral only. Preserve piecewise
# constant temperature, composition and density and linear face velocities.
function split_faces(x,n)
    n == 1 && return copy(x)
    sub = Float64[]
    for k in 1:length(x)-1
        append!(sub,range(x[k],x[k+1];length=n+1)[1:n])
    end
    push!(sub,last(x))
end

function evaluate(label,lines,lv,out; thin_tol=0.01, ntol=1e-3, subdivisions=1, native=false, quadrature=(;), tables=nothing)
    st,cfg,bc = Experiment.reference(label,-1.0)
    cfg.microphysics.include_deuterium && st.nspecies == 6 || error("Expected ABN02 chemistry")
    subdivisions >= 1 || error("Invalid subdivision count")
    # A tangent ray needs nonnegative impact parameter. The original fixed
    # grid has a regular centre but old Newton solves left a signed residual
    # there. Use the specified centre on copies for both transfer solvers.
    cfg.mesh.regular_centre && cfg.mesh.mode == :eulerian || error("Expected a fixed regular centre")
    faces,velocity = copy(st.r),copy(st.u)
    faces[1] = velocity[1] = 0.0
    r,u = split_faces(faces,subdivisions),split_faces(velocity,subdivisions)
    T = repeat(st.T;inner=subdivisions)
    gas = repeat([colliders(st,cfg,k) for k in 1:st.nz];inner=subdivisions)
    nlte = (;LV=lv,nH=getproperty.(gas,:nH),nHe=getproperty.(gas,:nHe),nHp=getproperty.(gas,:nHp))
    nH2 = getproperty.(gas,:nH2)
    # The coupled solver uses the local IR field. This exchange is distinct
    # from the luminosity leaving the grid in the isolated line problem.
    weights = zeros(st.ngroups)
    analytic = map(1:st.nz) do k
        sp = gas[1+(k-1)*subdivisions]
        Titan.MultigroupRad.planck_group_fracs!(weights,st.T[k],st.ngroups,cfg.radiation.edges_ev)
        mc = Titan.Residuals._coupled_metal_comp(st.rho[k],cfg,view(st.Y_nuc,:,k))
        ne = sp.ne
        if mc !== nothing
            hi = Titan.Residuals.metal_ions_fixed_hhe(st.rho[k],st.T[k],sp.nH2,sp.nH,sp.nHp,sp.nHe,
                sp.nHep,sp.nHepp,sp.ne,mc;par=Titan.Residuals.DEFAULT_HSPAR,mode=cfg.microphysics.metal_eos_mode)
            ne += hi.ne_I
        end
        V2.h2_cooling_analytic(st.T[k],sp.nH,sp.nH2,sp.nHe,sp.nHp,ne,st.E[1,k],weights[1])
    end
    # Isolate the line problem. Same moving grid and CMB for each check.
    inc = (;Tbg=cfg.radiation.t_cmb,Tstar=0.0,Rph=0.0)
    flux,L,_ = H2Lines.cooling_nlte(lines,r,u,T,nH2,nlte;
                                     inc,ntol,tol=thin_tol)
    sol = H2Lines.LAST[]
    sol.converged || error("v1 ALI failed for $label after $(sol.iters) iterations, change $(last(sol.hist))")
    model = v2_model(lv)
    ws = V2.H2Workspace(model)
    p = zeros(length(lv.E))
    Q = zeros(length(p),length(p))
    C = Matrix{Float64}[]
    dv = [Titan.MeshMotion.zone_volume(r[k],r[k+1],true) for k in eachindex(T)]
    rows = map(eachindex(T)) do k
        β = view(sol.β,:,k)
        J = view(sol.Jeff,:,k)
        rates = compare_levels(lv,model,T[k],gas[k],β,J,ws,Q,p)
        native && push!(C,copy(Q))
        (;zone=k,r_outer_cm=r[k+1],T_K=T[k],nH2_cm3=nH2[k],dV_cm3=dv[k],
          analytic_ir=analytic[cld(k,subdivisions)],divergence=flux[k],formal_rate=sol.Λrate[k],rates...)
    end
    all(row->all(isfinite,values(row)),rows) || error("Nonfinite rates for $label")
    for row in rows
        Experiment.append_row(joinpath(out,label*".csv"),row)
    end
    power(f) = sum(r->r.dV_cm3*f(r),rows)
    scale = power(r->abs(r.v1))
    scale > 0 || error("No H₂ signal for $label")
    summary = (;fixture=label,step=st.step,stored_origin_cm=st.r[1],stored_u0_cm_s=st.u[1],subdivisions,thin_tol,ntol,iterations=sol.iters,solved_lines=sol.nthick,
        max_bins=sol.nbins, population_change=last(sol.hist),max_population_l1=maximum(r->r.population_l1,rows),
        analytic_ir_erg_s=power(r->r.analytic_ir),emergent_erg_s=L[end]-L[1],formal_erg_s=power(r->r.formal_rate),
        v1_erg_s=power(r->r.v1),v2_erg_s=power(r->r.v2),
        rates_l1=power(r->abs(r.v1-r.v2))/scale,
        balance_l1=power(r->abs(r.coll-r.v2))/scale,
        flux_gap=(power(r->r.formal_rate)-(L[end]-L[1]))/scale)
    Experiment.append_row(joinpath(out,"summary.csv"),summary)
    worst = argmax(r->r.dV_cm3*abs(r.coll-r.v2),rows)
    k = worst.zone
    β,J = view(sol.β,:,k),view(sol.Jeff,:,k)
    compare_levels(lv,model,T[k],gas[k],β,J,ws,Q,p)
    check = precision_check(lv,Q,β,J,nH2[k])
    Experiment.append_row(joinpath(out,"precision.csv"),(;fixture=label,zone=k,
        coll_64=worst.coll,rad_64=worst.v2,check...))
    if native
        native_transfer(model,T,cfg,gas,C,dv,r,u,out,label;quadrature...)
    end
    if tables !== nothing
        solved = spin_check(tables,lv,T,cfg,gas,dv,r,u,joinpath(out,"iterated"),label)
        export_lines(st,cfg,bc,solved,analytic,out,label)
    end
    println(summary)
    flush(stdout)
end

function main(args)
    length(args) >= 3 || error("Usage: h2_reference.jl LITERATURE_ROOT NEW_OUTPUT cloud [dense bounce] [--native] [--study]")
    root,out = args[1:2]
    native = "--native" in args
    study = "--study" in args
    labels = filter(x->x ∉ ("--native","--study"),args[3:end])
    isempty(labels) && error("Select a fixture")
    allunique(labels) && all(in(("cloud","dense","bounce")),labels) || error("Expected unique collapse fixtures")
    lines,lv = load_reference(root)
    tables = native ? H2Inputs.load(root) : nothing
    mkdir(out)
    native && mkdir(joinpath(out,"iterated"))
    cp(TABLES,joinpath(out,"tables.toml"))
    Experiment.toml(joinpath(out,"run.toml"),Dict("args"=>args,"julia"=>string(VERSION),
        "threads"=>Threads.nthreads(),"manifest"=>Experiment.digest(joinpath(@__DIR__,"..","Manifest.toml")),
        "sources"=>Dict(f=>Experiment.digest(joinpath(@__DIR__,"..",f)) for f in
            ("archive/julia/H2Lines.jl","archive/julia/H2Levels.jl","src/kinetics/H2Lines.jl",
             "src/kinetics/H2Formal.jl","scripts/h2_inputs.jl","src/kinetics/H2Rates.jl",
             "src/kinetics/H2Levels.jl","scripts/h2_reference.jl","test/fixtures/abn02/library.toml",
             "src/diagnostics/ExplorerFrame.jl","scripts/experiment.jl","scripts/references.jl"))))
    for label in labels
        evaluate(label,lines,lv,out;native,tables)
    end
    if study
        for (name,kw) in (("all_lines",(;thin_tol=0.0)), ("tight",(;ntol=1e-9)),
                          ("split2",(;subdivisions=2)), ("split4",(;subdivisions=4)))
            sub = mkdir(joinpath(out,name))
            evaluate("dense",lines,lv,sub;native=native && haskey(kw,:subdivisions),kw...)
        end
        if native
            for (name,q) in (("angle2",(;rays_per_shell=2)), ("angle4",(;rays_per_shell=4)),
                             ("frequency2",(;samples_per_width=4)), ("population",(;tol=1e-12)))
                evaluate("dense",lines,lv,mkdir(joinpath(out,name));native,quadrature=q)
            end
        end
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && main(ARGS)
