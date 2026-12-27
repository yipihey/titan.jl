# Experimental nested-grid prolongation. Never alter the parent checkpoint.
import Titan.TimeRays as Rays
using Titan.MeshMotion: zone_volume

function refine_cloud(s,cfg,r)
    cfg.mesh.mode == :eulerian && cfg.mesh.geometry == :spherical &&
        cfg.mesh.regular_centre && cfg.radiation.transient_ir &&
        cfg.radiation.ir_rings == 1 || error("Expected a fixed sphere and one annulus per shell")
    old = Rays.disk(s.r)
    new = Rays.disk(r)
    idx = searchsortedfirst.(Ref(r),s.r)
    r[end]==s.r[end] && r[idx]==s.r || error("Every parent face must be retained")
    t = SimState(length(r)-1,cfg;nnuc=s.nnuc,nh2lev=s.nh2lev)
    t.step,t.time,t.time_lo,t.dt,t.dt_next = s.step,s.time,s.time_lo,s.dt,s.dt_next
    t.ctrl = copy(s.ctrl)
    t.r .= r
    parent = zeros(Int,t.nz)
    for k in 1:s.nz
        a,b = idx[k],idx[k+1]
        parent[a:b-1] .= k
        # A constant cell average preserves each species inventory. Keep
        # high and low storage parts together, including on unchanged cells.
        for j in a:b-1
            t.rho[j],t.rho_lo[j],t.T[j] = s.rho[k],s.rho_lo[k],s.T[k]
            for field in (:x_chem,:Y_nuc,:h2_pops,:E,:E_lo)
                getfield(t,field)[:,j] .= view(getfield(s,field),:,k)
            end
        end
        # The trapezoidal integral of linear velocity in mass equals
        # the parent dual-mass momentum. Copy original faces exactly.
        for j in a:b
            if j==a || j==b
                i = j==a ? k : k+1
                t.m[j],t.u[j],t.w[j] = s.m[i],s.u[i],s.w[i]
                t.F[:,j] .= view(s.F,:,i)
            else
                f = zone_volume(r[a],r[j],true)/old.volume[k]
                blend(x,y) = (1-f)*x+f*y
                t.m[j] = blend(s.m[k],s.m[k+1])
                t.u[j] = blend(s.u[k],s.u[k+1])
                t.w[j] = blend(s.w[k],s.w[k+1])
                t.F[:,j] .= blend.(view(s.F,:,k),view(s.F,:,k+1))
            end
        end
    end
    # Each refined half chord belongs to exactly one old annulus and
    # shell. This also partitions turning chords. Retain both directions
    # and their rounding remainders, without reconstructing from energy.
    for ray in 1:t.nz, k in ray:t.nz
        src = old.offset[parent[ray]] + parent[k]
        dst = new.offset[ray] + k
        t.ir_history[dst,:] .= view(s.ir_history,src,:)
    end
    return t,idx
end
