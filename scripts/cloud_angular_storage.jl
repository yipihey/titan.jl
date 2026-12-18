# Compare two representations of IR storage in the same accepted state.
# A different transport calculation on saved matter is a separate check.
include("experiment.jl")
include("verified_cloud.jl")
include("cloud_ir_segments.jl")
using Titan
using Titan.Constants: A_RAD
using Titan.MultigroupRad: planck_group_fracs!
import Titan.TimeRays as Rays

function angular_storage(root,manifest,last,parent...)
    parts,prefix_sha256 = ir_segments(root,manifest,last,parent...)
    initial,c = load_checkpoint(joinpath(first(parts).path,"ck","ck_000000000.h5"))
    rad = c.radiation
    rad.transient_ir && initial.nz>=3 && iszero(initial.ir_history) ||
        error("Need transient IR from the initial bath")
    bath = A_RAD*rad.t_cmb^4*planck_group_fracs!(
        zeros(rad.ngroups),rad.t_cmb,rad.ngroups,rad.edges_ev)[1]
    grid = Rays.disk(initial.r,rad.ir_rings)
    for part in parts, step in (iszero(part.start) ? 0 : part.start+1):part.stop
        st,cfg = load_checkpoint(joinpath(part.path,@sprintf("ck/ck_%09d.h5",step)))
        cfg==c && st.r==initial.r && st.step==step || error("Changed trial")
        rays = Rays.field(grid,st.ir_history)
        excess = Rays.moments!(rays,grid)
        stored = st.E[1,:] .- bath
        hasproperty(st,:ir_lo) && (stored .+= st.ir_lo)
        gap = (stored .- excess) ./ bath
        peak,k = findmax(abs,gap)
        row = (;prefix_sha256,step,dt_s=st.dt,time_s=st.time,time_lo_s=st.time_lo,
            gas1_K=st.T[1],gas2_K=st.T[2],gas3_K=st.T[3],
            energy2_B=stored[2]/bath,angular2_B=excess[2]/bath,gap2_B=gap[2],
            peak_abs_gap_B=peak,peak_zone=k,
            minimum_I_B=1+min(minimum(rays.inward),minimum(rays.outward))/bath)
        step==0 && println(join(keys(row),","))
        println(join(values(row),","))
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && angular_storage(ARGS[1],ARGS[2],parse(Int,ARGS[3]),ARGS[4:end]...)
