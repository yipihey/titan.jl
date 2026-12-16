# Optional -L observer after mixed_energy_observer.jl. Call the pinned
# estimator without modifying its inputs or output. Keep the coefficients
# for every shell, including those which did not determine the maximum.
using Titan
import Titan.Trbdf2 as TR
const midpoint_calls=Ref(0)
function TR._midpoint_defect(st,L,dt::Float64,rows,dm,cs,kap)
    result=invoke(TR._midpoint_defect,NTuple{7,Any},st,L,dt,rows,dm,cs,kap)
    midpoint_calls[]+=1
    @assert L.ng==6
    open(joinpath(ARGS[7],"groups.csv"),"a") do io
        if position(io)==0 && midpoint_calls[]==1
            println(io,"call,tr_dt,shell,group,volume,mass,cs,opacity,energy,residual")
        end
        for k in 1:st.nz
            v=TR.zone_volume(st.r[k],st.r[k+1],true)
            for g in 2:L.ng
                row=rows[(k-1)*L.neqn+TR.idx_E(L,g)]
                println(io,join((midpoint_calls[],dt,k,g,v,dm[k],cs[k],kap[g,k],st.E[g,k],row),','))
            end
        end
    end
    result
end
