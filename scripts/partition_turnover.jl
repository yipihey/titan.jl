# Load with -L before cloud_lw_partition.jl, in place of
# partition_refinement.jl. Observe the converged residual workspace
# before the next transport sweep overwrites it. Never change its arrays.
using Titan, SHA
include("partition_refinement.jl")
const observed_parts=Ref(0)
const observer_digest=bytes2hex(sha256(read(@__FILE__)))

function proposal_duration(st,contract,n::Int)
    observed_parts[]=n
    invoke(proposal_duration,Tuple{Any,Any,Any},st,contract,n)
end

function Titan.Trbdf2._finish_ir!(result,st,old,sink,L::Titan.Residuals.EqLayout,dt,theta)
    final=invoke(Titan.Trbdf2._finish_ir!,NTuple{7,Any},result,st,old,sink,L,dt,theta)
    final.converged || return final
    @assert observed_parts[] in (1,2,4) && theta in (0.5,1.)
    @assert old.r==st.r && st.r[1]==0
    n=st.nz
    w=Titan.Residuals._resid_ws(Float64,n,L.ng,L.ns,st.nnuc)
    s=Titan.PrimordialNet.I_H2
    x=w.xθ[s,:]
    @assert w.rθ==st.r && w.dn==st.rho && w.Tn==st.T && w.dmdt[1]==0
    # Only interior outer faces. The first shell has no inner flux.
    adv=zeros(n)
    mix=zeros(n)
    for j in 2:n
        face=Titan.MeshMotion.vanleer_face(x,w.rθ,w.rcθ,w.ur[j],j,n)
        adv[j]=w.dmdt[j]*face
        mix[j]=-w.C_mix[j]*(x[j]-x[j-1])
    end
    for k in 1:n-1
        mass=w.dmn[k]
        fraction=w.xn[s,k]
        storage=(mass*fraction-old.dm[k]*old.x_chem[s,k])/dt
        advection=adv[k]-adv[k+1]
        mixing=mix[k]-mix[k+1]
        chemistry=w.dmθ[k]*w.dx_dt[s,k]
        residual=sink[:residual][(k-1)*L.neqn+Titan.Residuals.idx_x(L,s)]
        @assert isfinite(residual) && storage-advection-mixing-chemistry==residual
        Experiment.append_row(joinpath(refinement_output,"h2-stages.csv"),
            (;observer_digest,parts=observed_parts[],step=st.step+1,theta,dt,k,
              previous_mass=old.dm[k],previous_fraction=old.x_chem[s,k],mass,fraction,
              inflow=w.dmdt[k]-w.dmdt[k+1],advection,mixing,chemistry,residual))
    end
    final
end
