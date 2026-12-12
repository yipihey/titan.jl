# Compare fresh uniform-core initial conditions against the retained cold clouds.
# julia --project=. scripts/core_balance.jl TABLE_ROOT NEW_DIR Z19_RUN [...]
include("h2_interval.jl")
using Titan.Constants: PC_CM
using Titan.Trbdf2: initialize_h2!, H2Coupling
using Titan.ExplorerFrame: explorer_frame

function core_balance(dir,tables,out)
    original = profiles(dir)
    a = original.initial.s
    nz = a.nz
    b,cfg,bc = Titan.ABN02.production(:z19;nz,h2_tables=tables)
    d = Titan.Config.config_to_dict(cfg)
    d["hydro"]["compatible_gravity_work"] = true
    cfg = Titan.Config.config_from_dict(d)
    original.cfg == cfg || error("Different input controls")
    for key in fieldnames(typeof(a))
        key in (:rho,:h2_pops) && continue
        isequal(getfield(a,key),getfield(b,key)) || error("Initial $key differs")
    end
    # Check only interfaces where both cells lie in the common flat
    # part of panels B, C and D. No uniform temperature outside it.
    core = searchsortedlast(b.r,10.0^(-0.69968)*PC_CM)-1
    a.rho[core+1:end] == b.rho[core+1:end] || error("Non-core density changed")
    all(==(b.rho[1]),b.rho[1:core]) || error("Core density varies")
    flat = findfirst(k->b.T[k] != b.T[1] || b.x_chem[:,k] != b.x_chem[:,1],1:nz)
    faces = 1:min(core-1,flat-2)
    isempty(faces) && error("No uniform region")
    lines = H2Coupling(tables,nz)
    initialize_h2!(b,cfg,bc,lines)
    for (label,s) in (("control",a),("direct",b))
        sink = Dict{Symbol,Any}()
        # Re-solve the transfer independently. explorer_frame requires
        # bit-identical endpoint populations including for the old state.
        explorer_frame(s,cfg;bc,lines,sink)
        f = sink[:momentum]
        pressure = maximum(abs,f.pressure[faces])
        i = argmax(abs.(f.pressure[faces] ./ f.gravity[faces]))
        discrepancy = maximum(1:nz) do k
            dm = s.rho[k]*Titan.MeshMotion.zone_volume(s.r[k],s.r[k+1],true)
            abs(s.m[k+1]-s.m[k]-dm)/s.m[k+1]
        end
        row = (;run=basename(dir),label,nz,core,faces=length(faces),pressure,
            peak_ratio=abs(f.pressure[i]/f.gravity[i]),peak_radius_cm=s.r[i+1],
            density_spread=(maximum(s.rho[1:core])-minimum(s.rho[1:core]))/s.rho[1],
            discrepancy,L_erg_s=last(lines.ws.luminosity))
        println(row)
        Experiment.append_row(joinpath(out,"core.csv"),row)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    tables = Experiment.H2Inputs.load(ARGS[1])
    out = mkdir(ARGS[2])
    foreach(dir->core_balance(dir,tables,out),ARGS[3:end])
end
