# Integrated IR balance in shells where the temperature equation already
# contains the radiation equations. The original temperature row, force
# work and face powers are unchanged. Both gas and radiation use the same
# net exchange when the separate gas row is recovered by subtraction.
#
# At a fixed grid, with d = scalar increment - ray increment + scatter
# defect, the mixed energy equation is d + tau*(v/w)*d - F = 0.
# The equivalent d - w*F = 0 avoids multiplying a small lag in the mean
# by tau. A pure ray face contributes zero extra power. For a shell with
# two such faces, the unmodified equation already reduces to d = 0.
@inline function integrated_ir_power(storage,dt,tau,volume,interval,ray_change,defect,extra_divergence)
    w=first(ray_weights(tau))
    storage/dt + (volume/interval)*(defect-ray_change) + w*extra_divergence
end

function integral_balance(a,transport,storage,dt,k)
    extra(j)=transport[j]-a.power[j]
    tau=a.h*a.absorption[k]
    defect=a.h*a.scatter[k]*(a.seed[k]-a.out.average[k])
    ray_change=a.out.energy[k]-a.input.energy[k]
    integrated_ir_power(storage,dt,tau,a.out.grid.volume[k],a.h/C_LIGHT,
                        ray_change,defect,C_LIGHT*(extra(k+1)-extra(k)))
end
