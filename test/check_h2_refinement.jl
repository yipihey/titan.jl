# Replay the gas and the transfer at the same endpoint after a refinement
# check. Compare instantaneous powers separately from time-integrated escape.
include("check_stream_window.jl")
using Titan.Constants: D0_H2_ERG

function measure_binding(st,cfg,bc,tables; exported=nothing)
    lines = H2Coupling(tables,st.nz)
    sink = Dict{Symbol,Any}()
    explorer_frame(st,cfg;bc,lines,sink)
    # The explorer checks all level populations against the native
    # checkpoint. Here use the unrounded source and loss arrays.
    volume = sink[:h2_volume]
    release = D0_H2_ERG .* getproperty.(sink[:h2_sources],:neutral)
    loss = sink[:h2_loss]
    escape = last(lines.ws.luminosity)
    @assert all(isfinite,release) && all(isfinite,loss)
    @assert all(>(0),volume) && escape > 0 && first(loss) > 0
    shell_power = volume .* loss
    total = sum(shell_power)
    binding = sum(volume .* release)
    peak, zone = findmax(shell_power)
    centre = first(release)/first(st.rho)
    cooling = first(loss)/first(st.rho)
    if exported !== nothing
        # Match the two independent encodings in the binary frames.
        # The rate stores a Float32 fraction and a separate exponent.
        frac, exponent = frexp(first(sink[:h2_sources]).neutral)
        rounded = ldexp(Float64(Float32(frac)),exponent)
        @assert rounded*D0_H2_ERG/first(st.rho) == parse(Float64,exported.centre_binding_erg_g_s)
        @assert Float64(Float32(first(loss)))/first(st.rho) == parse(Float64,exported.centre_line_loss_erg_g_s)
    end
    @assert total > 0
    (;centre, cooling, centre_ratio=centre/cooling, binding, total,
      ratio=binding/total, escape, peak_zone=zone,
      peak_fraction=peak/sum(x->max(0.,x),shell_power))
end

function power_refinement(lit,root,pin,schedule,archive,trial,out,k)
    verify_cloud_inputs(root,pin,0,23)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    tables = replay_tables(lit,cfg)
    base = stream_contract(root,pin,schedule,128,true)
    anchor = native_trial(archive,k-1,base)
    control = native_trial(archive,k,base)
    @assert anchor.cfg == control.cfg == cfg
    initial = anchor.st
    duration = initial.dt_next
    goal = Titan.State.clock_after(initial.time,initial.time_lo,duration)
    @assert (control.st.time,control.st.time_lo)==goal && control.st.dt==duration
    row(dir,file) = only(filter(r->parse(Int,r.step)==k,energy_rows(joinpath(archive,dir,file))))
    cline = row("energy","line_work.csv")
    exported = row("chemistry","power.csv")
    mkdir(out)
    for parts in (0,1,2,4)
        if parts==0
            packet = control
        else
            directory = joinpath(trial,"split$parts")
            contract = lw_trial_contract(base,directory,cfg,:partition)
            contract = method_contract(contract,("partition_refinement.jl",))
            contract["trial"]["subdivisions"] = parts
            packet = native_trial(directory,k+parts-1,contract)
            @assert packet.st.dt == duration/parts
        end
        st = packet.st
        @assert packet.cfg==cfg && st.r==initial.r
        @assert (st.time,st.time_lo)==goal
        power = measure_binding(st,cfg,bc,tables;exported=parts==0 ? exported : nothing)
        if parts==0
            @assert power.escape == parse(Float64,cline.bdf_escape)
        end
        Experiment.append_row(joinpath(out,"power.csv"),
            (;reference=k,parts,step=st.step,st.time,st.time_lo,st.dt,power...))
    end
    verify_cloud_inputs(root,pin,0,23)
end

length(ARGS)==8 || error("Expected TABLES RUN PIN SCHEDULE ARCHIVE SERIES OUTPUT STEP")
power_refinement(ARGS[1:7]...,parse(Int,last(ARGS)))
