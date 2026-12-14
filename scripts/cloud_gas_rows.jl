# Extract only the archived stage function for offline Run 60 experiments.
function stage_source(root)
    path = "src/solver/H2Coupling.jl"
    file = joinpath(pkgdir(Titan),path)
    Experiment.digest(file)==Experiment.digest(joinpath(root,"source",path))==
        "0eb9152229aecf09f533ebd62363d19008ee703e6fc193397be4b54ac3a3640b" ||
        error("Expected Run 60 H₂ stage solver")
    src = read(file,String)
    start = first(findfirst("function _solve_stage!(lines::H2Coupling",src))
    body = src[start:last(findnext("\nend\n",src,start))]
    file,body
end

# Split any combined material + continuum rows before comparing with
# the acoustic energy per cell used by the native H₂ refresh test.
function stage_gas(st,sink,L,cfg,dt)
    rows = sink[:residual]
    therm = Titan.Residuals.compute_scales(st,cfg;dt).rad_therm
    power = [rows[(k-1)*L.neqn+L.it] for k in 1:st.nz]
    combined = sum(power)
    for k in 1:st.nz
        if therm[k]
            power[k] -= sum(rows[(k-1)*L.neqn+Titan.Residuals.idx_E(L,g)] for g in 1:L.ng)
        end
    end
    mass_cs2 = sink[:dm] .* sink[:cs].^2
    ratio,node = findmax(abs.(dt .* power) ./ mass_cs2)
    peak = argmax(abs.(power))
    (;combined,thermalized=count(therm),gas_erg=dt*sum(power),peak,peak_erg=dt*power[peak],node,ratio)
end
