# Independent endpoint reduction for the fixed-grid Eulerian cloud.
# Usage: julia --project=. scripts/h2_interval.jl NEW_DIR RUN [RUN ...]
using Titan
using Titan.Constants: G_NEWTON
using Titan.Gravity: halo_potential
using Titan.Residuals: build_old_stage
include("experiment.jl")

function rows(path)
    data = readlines(path)
    headers = split(first(data),',')
    [Dict(zip(headers,split(row,','))) for row in data[2:end]]
end

# Pair each shell with half the mass on each adjoining node. This regrouping
# must include both half-mass endpoints. Keep solver volumes, local EOS and
# halo values. Promote the extensive products and sums before differencing.
function endpoint(st,cfg,bc)
    h = build_old_stage(st,cfg)
    U = K = W = gas = rad = zero(BigFloat)
    phi(j) = BigFloat(halo_potential(bc.ext_halo,st.r[j])) -
        (j == 1 ? 0 : BigFloat(G_NEWTON)*st.m[j]/st.r[j])
    for k in 1:st.nz
        dm = BigFloat(st.rho[k])*h.dV[k]
        gas += dm*h.e_int[k]
        rad += sum(BigFloat,view(st.E,:,k))*h.dV[k]
        for j in (k,k+1)
            U += dm/2*phi(j)
            K += dm/4*BigFloat(st.u[j])^2
            W += dm/2*BigFloat(st.w[j])^2
        end
    end
    total = U+K+W+gas+rad
    ledger = Titan.EnergyLedger.energy_snapshot(st,cfg;ext_halo=bc.ext_halo)
    # Check the independent decomposition component by component. A serial
    # reduction of N terms incurs O(N eps) relative summation error.
    for (a,b) in zip((U,K,W,gas,rad),(ledger.E_grav,ledger.E_kin,ledger.E_turb,ledger.E_int,ledger.E_rad))
        isapprox(a,b;rtol=(st.nz*max(st.ngroups,2)+8)*eps()) ||
            error("Endpoint component mismatch at step $(st.step): $a vs $b")
    end
    (;U,K,W,gas,rad,total)
end

function interval(dir,out)
    st,cfg,bc = Experiment.restore(dir)
    nz = st.nz
    cfg.mesh.mode == :eulerian && cfg.mesh.regular_centre && cfg.hydro.gravity == :newtonian &&
        cfg.convection.enabled && cfg.microphysics.include_h2_ali && st.nh2lev > 0 &&
        bc.ext_halo !== nothing || error("Expected the Eulerian coupled cloud")
    ck = sort(filter(f->occursin(r"^ck_\d+\.h5$",f),readdir(joinpath(dir,"ck"))))
    length(ck)==st.step+1 || error("Save each checkpoint starting at step zero")
    budget = rows(joinpath(dir,"conservation.csv"))
    diag = rows(joinpath(dir,"diagnostics.csv"))
    solver = rows(joinpath(dir,"solver.csv"))
    length(budget)==length(solver)==length(diag)-1==st.step || error("Incomplete histories")
    energies = map(enumerate(ck)) do (i,name)
        s,c = load_checkpoint(joinpath(dir,"ck",name))
        s.step == i-1 && c == cfg && s.r == st.r || error("History or fixed mesh differs")
        endpoint(s,c,bc)
    end
    drift = zero(BigFloat)
    for k in eachindex(budget)
        row = budget[k]
        k == parse(Int,row["step"]) || error("Out of order")
        val(key) = BigFloat(parse(Float64,row[key]))
        change = energies[k+1].total - energies[k].total
        imbalance = change + val("flux_work") - val("src_net")
        drift += imbalance
        Experiment.append_row(joinpath(out,"increments.csv"),(;run=basename(dir),nz,step=k,
            dE_erg=Float64(change),dE_rounding_erg=Float64(val("dE_tot")-change),
            imbalance_erg=Float64(imbalance),relative_to_lines=Float64(imbalance/val("h2_escaped_erg"))))
    end
    total(key) = sum(r->parse(Float64,r[key]),budget)
    escaped = total("h2_escaped_erg")
    a,b = first(energies),last(energies)
    summary = (;run=basename(dir),nz,steps=st.step,t_s=st.time,
        Tc_K=st.T[1],rho_c=st.rho[1],initial_L=parse(Float64,first(diag)["h2_escape"]),
        final_L=parse(Float64,last(diag)["h2_escape"]),escaped_erg=escaped,
        dU=Float64(b.U-a.U),dK=Float64(b.K-a.K),dW=Float64(b.W-a.W),
        dgas=Float64(b.gas-a.gas),drad=Float64(b.rad-a.rad),
        reported_erg=total("imbalance"),reduced_erg=Float64(drift),relative_to_lines=Float64(drift/escaped),
        warm_s=sum(r->parse(Float64,r["wall_s"]),solver[2:end];init=0.0))
    println(summary)
    Experiment.append_row(joinpath(out,"intervals.csv"),summary)
end

function profiles(dir)
    st,cfg,bc = Experiment.restore(dir)
    root = joinpath(dir,"export")
    fields,_,scalars,frames = Titan.ExplorerFrame._read_index(joinpath(root,"frames.json"))
    line = only(findall(==("h2_line_net"),fields))
    step = only(findall(==("step"),scalars))
    initial,initial_cfg = load_checkpoint(joinpath(dir,"ck","ck_000000000.h5"))
    initial_cfg == cfg || error("Configuration changed")
    function sample(s,frame)
        frame.n == s.nz && frame.s[step] == s.step || error("Profile step mismatch")
        gas_loss = open(joinpath(root,"frames.f32")) do io
            seek(io,frame.off+4*s.nz*(line-1))
            Float64.(read!(io,Vector{Float32}(undef,s.nz)))
        end
        (;s,gas_loss)
    end
    (;cfg,initial=sample(initial,first(frames)),final=sample(st,last(frames)))
end

# Compare piecewise constant fields on the union of shell edges. There
# is no interpolation through sharp gradients or reliance on matching nodes.
function distances(coarse,fine)
    a,b = coarse.s,fine.s
    a.time == b.time && a.r[1] == b.r[1] && a.r[end] == b.r[end] || error("Unmatched interval")
    edges = sort!(union(a.r,b.r))
    ia = [searchsortedfirst(a.r,r)-1 for r in edges[2:end]]
    ib = [searchsortedfirst(b.r,r)-1 for r in edges[2:end]]
    dv = [Titan.MeshMotion.zone_volume(edges[i-1],edges[i],true) for i in 2:length(edges)]
    rel(x,y,weight) = sum(abs,(x[ia]-y[ib]).*weight)/sum(abs,y[ib].*weight)
    # The running integral distinguishes a local mismatch from its
    # effect on enclosed mass and luminosity at any common radius.
    function enclosed(x,y)
        diff = cumsum((x[ia]-y[ib]).*dv)
        value,i = findmax(abs.(diff))
        value/sum(abs,y[ib].*dv),edges[i+1]
    end
    mass_error,mass_r_cm = enclosed(a.rho,b.rho)
    line_error,line_r_cm = enclosed(coarse.gas_loss,fine.gas_loss)
    (;nz=a.nz,ref=b.nz,time_s=a.time,mass_error,mass_r_cm,line_error,line_r_cm,
      rho_volume=rel(a.rho,b.rho,dv),
      T_mass=rel(a.T,b.T,dv.*b.rho[ib]),loss_volume=rel(coarse.gas_loss,fine.gas_loss,dv))
end

function audit(args)
    out = mkdir(first(args))
    previous = nothing
    for dir in args[2:end]
        interval(dir,out)
        current = profiles(dir)
        if previous !== nothing && previous.cfg == current.cfg
            # z19 and red share the same physical controls. In a fixed
            # domain both reconstruct M(r_outer) directly from their own table.
            previous.initial.s.m[end] == current.initial.s.m[end] ||
                error("Different initial enclosed masses. Audit these clouds separately.")
            for phase in (:initial,:final)
                diff = distances(getproperty(previous,phase),getproperty(current,phase))
                Experiment.append_row(joinpath(out,"profiles.csv"),diff)
            end
        end
        previous = current
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && audit(ARGS)
