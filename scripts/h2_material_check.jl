# A standalone comparison with v1, never included from the solver.
include("h2_reference.jl")
import ForwardDiff
using Titan.H2Lines: H2ALIWorkspace, H2MaterialWorkspace, material_field!, material_cooling!

function compare_material(tables,lv,label,out,continuum)
    st,cfg,bc = Experiment.reference(label,-1.0)
    r,u = copy(st.r),copy(st.u)
    r[1] = u[1] = 0.0
    gas = [colliders(st,cfg,k) for k in 1:st.nz]
    n = map(name->getproperty.(gas,name),(:nH,:nH2,:nHe,:nHp,:ne))
    χ = zeros(st.nz)
    # Deliberately reproduce the thermal first-band v1 comparison here.
    # The coupled stage is checked separately in h2_stage_check.jl.
    if continuum
        sink = Dict{Symbol,Any}()
        Titan.ExplorerFrame.explorer_frame(st,cfg;bc,sink)
        pt = Titan.MultigroupOpacity.get_opacity_table(st.ngroups,cfg.radiation.edges_ev).pt
        χ .= sink[:kap_P][pt.g_ir,:] .* st.rho
    end
    ws = H2ALIWorkspace(st.nz,tables.model)
    mat = H2MaterialWorkspace(tables.model)
    field = material_field!(ws,tables,r,st.rho,st.T,n...,χ;u,T_cmb=cfg.radiation.t_cmb,tol=1e-12)
    dv = [Titan.MeshMotion.zone_volume(r[k],r[k+1],true) for k in 1:st.nz]
    rates = zeros(st.nz)
    grad = zeros(6,st.nz)
    samples = [[st.rho[k],st.T[k],n[1][k],n[2][k],n[3][k],n[4][k]] for k in 1:st.nz]
    for k in eachindex(gas)
        v = samples[k]
        local_rate(x) = material_cooling!(mat,field,k,x[1],x[2],x[3],x[4],x[5],x[6])
        rate = rates[k] = local_rate(v)
        ad = grad[:,k] = ForwardDiff.gradient(local_rate,v).*v
        # Directional derivatives wrt ln of each independent positive input.
        # Keep the perturbation inside a single log-linear table interval.
        knots = [x for t in values(tables.collisions) for x in t.logT]
        room = minimum(abs.(knots .- log(v[2])))
        fd = map(1:6) do j
            h = j == 2 ? min(1e-4,room/2) : 1e-4
            h > 0 || error("At a table knot, use one-sided differences")
            function diff_at(δ)
                x = copy(v)
                x[j] *= exp(δ)
                plus = local_rate(x)
                x[j] = v[j]*exp(-δ)
                (plus-local_rate(x))/(2δ)
            end
            (4diff_at(h/2)-diff_at(h))/3
        end
        p = H2Levels.populations(lv,v[2:end]...;β=field.β[:,k],Jbar=field.J[:,k])
        v1 = H2Levels.netrad(lv,p,v[4],field.β[:,k],field.J[:,k])-field.absorbed[k]
        scale = max(abs(rate),maximum(abs,ad))
        row = (;zone=k,T=v[2],χ=χ[k],rate,v1,formal=ws.Λ_net[k]-ws.Λ_cont[k],
               absorbed=ws.Λ_cont[k],scale,ad_fd=maximum(abs,ad-fd)/scale,
               dρ=ad[1],dT=ad[2],dH=ad[3],dH2=ad[4],dHe=ad[5],dHp=ad[6])
        Experiment.append_row(joinpath(out,label*".csv"),row)
    end
    cost = @timed for (k,v) in enumerate(samples)
        material_cooling!(mat,field,k,v[1],v[2],v[3],v[4],v[5],v[6])
    end
    L = sum(rates .* dv)
    row = (;fixture=label,continuum,τ=sum(χ .* diff(r)),L,escape=last(ws.luminosity),
        abs_gap=sum(abs,rates .* dv - diff(ws.luminosity))/sum(abs,ws.Λ_net .* dv),
        seconds=cost.time,bytes=cost.bytes,workspace=Base.summarysize(mat))
    println(row)
    flush(stdout)
    Experiment.append_row(joinpath(out,"summary.csv"),row)
end

function check_material(args)
    root,out = args[1:2]
    tables = H2Inputs.load(root)
    _,lv = load_reference(root)
    mkdir(out)
    for label in args[3:end]
        label == "--continuum" && continue
        label in ("cloud","dense","bounce") || error("Unknown reference")
        compare_material(tables,lv,label,out,"--continuum" in args)
    end
end
abspath(PROGRAM_FILE) == (@__FILE__) && check_material(ARGS)
