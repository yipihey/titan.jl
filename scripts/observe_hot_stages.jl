# Use -L after mixed_energy_observer.jl in a fresh diagnostic process.
# Read the actual converged TR and BDF rows, including rejected proposals.
# No constitutive call, additional residual evaluation or change to acceptance.
using Titan
import Titan.Trbdf2 as HotTR
const hot_calls=Ref(0)

function HotTR._finish_ir!(result,st,old,sink,L,dt::Float64,θ)
    status=invoke(HotTR._finish_ir!,NTuple{7,Any},result,st,old,sink,L,dt,θ)
    @assert old.ir!==nothing && L.ng==6 && θ in (0.5,1.0)
    hot_calls[]+=1
    open(joinpath(ARGS[7],"stages.csv"),"a") do io
        if hot_calls[]==1
            println(io,"call,theta,dt,shell,group,volume,mass,cs,temperature,opacity,emission,old_energy,energy,residual")
        end
        for k in 1:st.nz
            v=HotTR.zone_volume(st.r[k],st.r[k+1],true)
            for g in 2:L.ng
                row=sink[:residual][(k-1)*L.neqn+HotTR.idx_E(L,g)]
                println(io,join((hot_calls[],θ,dt,k,g,v,sink[:dm][k],sink[:cs][k],
                    st.T[k],sink[:kap_E][g,k],sink[:emiss][g,k],old.E[g,k],st.E[g,k],row),','))
            end
        end
    end
    status
end
