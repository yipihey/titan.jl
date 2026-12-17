# Read a single top-level method for process-local observation. Match
# the archived file before evaluating or modifying the method text.
function source_function(root,path,name;arguments="",supported=nothing)
    file = joinpath(pkgdir(Titan),"src",path)
    digest = Experiment.digest(file)
    digest == Experiment.digest(joinpath(root,"source","src",path)) ||
        error("Archived $path differs from active project")
    pinned_method(file,name;arguments,supported)
end

function pinned_method(file,name;arguments="",supported)
    path = basename(file)
    digest = Experiment.digest(file)
    isnothing(supported) || digest in supported || error("Unsupported $path")
    src = read(file,String)
    signature = "function "*name*"("*arguments
    count(signature,src)==1 || error("Expected a unique $signature in $path")
    start = first(findfirst(signature,src))
    body = src[start:last(findnext("\nend\n",src,start))]
    file,body
end

stage_source(root) = source_function(root,"solver/H2Coupling.jl","_solve_stage!";
    arguments="lines::H2Coupling",
    supported=("0eb9152229aecf09f533ebd62363d19008ee703e6fc193397be4b54ac3a3640b",
               "c41d0df58ea8d2d8d25b31ad9d1528ed627b749b4b416abbdc05819208de0730"))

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
