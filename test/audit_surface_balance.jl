# Compare paired Newtonian endpoints using the unrounded Explorer diagnostics.
include("audit_surface_inputs.jl")
using Titan.ExplorerFrame: explorer_frame
using Titan.StellarDiagnostics: core_MR, sound_speed
using LinearAlgebra

function balance(root,pair,k)
    bc,_ = audit_inputs(root)
    (a,c),(b,d) = [Titan.load_checkpoint(joinpath(pair,string(flag),"$k.h5"))
                   for flag in (false,true)]
    @assert a.step == b.step == k && (a.time,a.time_lo) == (b.time,b.time_lo)
    @assert a.r == b.r && c.hydro.gravity == :newtonian
    opts = Titan.Config.config_to_dict(c)
    @assert !opts["hydro"]["compatible_gravity_work"]
    opts["hydro"]["compatible_gravity_work"] = true
    @assert Titan.Config.config_from_dict(opts) == d
    function forces(s,cfg)
        sink = Dict{Symbol,Any}()
        explorer_frame(s,cfg;bc,sink)
        sink[:momentum]
    end
    # At fixed state the work correction may affect energy only.
    fa,fb = forces(a,c),forces(b,d)
    @assert isequal(fa,forces(a,d))
    old,new = core_MR(a,c),core_MR(b,d)
    @show old new
    faces = 2:min(old.j,new.j)
    change = [abs(b.u[j]-a.u[j])/sound_speed(a,c,j-1) for j in faces]
    @show maximum(change) faces[argmax(change)]
    for f in (fa,fb)
        # Each entry is the conservative momentum RHS per face mass.
        # Index j-1 corresponds to interior face j.
        ix = faces .- 1
        ratio = abs.(f.net[ix] ./ f.gravity[ix])
        @assert all(isfinite,ratio)
        @show maximum(ratio) faces[argmax(ratio)]
    end
end

@assert Threads.nthreads() == BLAS.get_num_threads() == 1
balance(ARGS[1],ARGS[2],parse(Int,ARGS[3]))
