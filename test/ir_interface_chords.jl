# Two-sided matching on physical gas faces. Subsegments store history
# only. Pressure and the response matrix still use whole half chords.
include("install_ir_interface.jl")

function refined_sweep(w,stage,bath,dt,θ,χ::Vector{S},emit,sink,edge,cfg,layout) where S
    @assert iszero(value(edge)) && cfg.radiation.reconstruct_ir
    buf = get(stage_buffers,S,nothing)
    if isnothing(buf) || buf.stage!==stage || buf.layout!==layout
        buf = stage_buffers[S] = chord_buffers(stage,layout,S)
    end
    (;trial,old,fine,out,ext,src) = buf
    h = C_LIGHT*θ*dt
    g = layout.disk
    copyto!(ext,view(χ,layout.parent))
    copyto!(src,view(emit,layout.parent))
    IR.advance!(fine,old,g,ext,src,h,0.;profile_bath=bath)
    grid = stage.grid.disk
    collapse_chords(grid,trial,layout,out)
    out.power_c .= view(fine.power_c,layout.faces)
    raw = hcat(out.inward,out.outward,out.in_lo,out.out_lo)
    match = match_power(w,stage.grid,cfg,bath,χ,h,raw,out)
    if sink!==nothing
        # Only the accepted-history path needs corrected piece means.
        # Propagate both jumps from the appropriate physical faces.
        b = zeros(S,length(layout.parent)+1)
        b[layout.faces] .= match.b
        depth = [(ext[k]+inv(h))*g.length[g.offset[i]+k] for i in eachindex(g.turn)
                 for k in g.turn[i]:length(ext)]
        saved,_ = apply_jumps(g,trial,fine.power_c,exp.(-depth),-expm1.(-depth)./depth,b)
        check = similar(raw)
        state = collapse_chords(grid,saved,layout,IR.field(grid,check))
        for (i,span) in enumerate(layout.pieces), d in 1:2
            scale = max(bath,abs(check[i,d]),abs(match.trial[i,d]))
            # The piece path repeats attenuation and addition. At most
            # two passes through the complete path contribute roundoff.
            @assert abs(check[i,d]-match.trial[i,d])<=2length(layout.parent)*eps(scale)
        end
        copyto!(state.power_c,match.predicted)
        sink[:ir_match] = match
        sink[:ir_trial] = saved
        sink[:ir_bath] = bath
        sink[:ir_sweep] = state
        sink[:ir_chi] = χ
    end
    # A wholly transparent solve can return the scratch power vector.
    match.predicted===out.power_c ? copy(out.power_c) : match.predicted
end
