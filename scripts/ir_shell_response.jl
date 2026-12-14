# Offline derivative of the time-dependent IR formal solution on a fixed
# sphere. The prescribed temperature perturbation enters the coefficients.
# Only coherent isotropic scattering feeds back on the angular perturbation.
import Titan.TimeRays as Rays
import ForwardDiff as FD
using LinearAlgebra: I, lu

function ir_kernel(r,chi,scatter,h)
    grid = Rays.geometry(r)
    g = grid.disk
    n = length(g.volume)
    n==length(chi)==length(scatter) && all(>=(0),scatter) || error("Invalid medium")
    # Column j maps a unit isotropic source per cm in shell j to all
    # shell means. The same factors apply to every perturbation.
    B = zeros(n,n)
    old = Rays.isotropic(g,zeros(n))
    out = Rays.isotropic(g,zeros(n))
    q = zeros(n)
    for j in 1:n
        q[j] = 1.
        Rays.advance!(out,old,g,chi,q,h,0.)
        B[:,j] .= out.energy
        q[j] = 0.
    end
    # No diagonal approximation to the scattering operator.
    A = I - B .* transpose(scatter)
    (;grid,h,chi,scatter,B,factor=lu(A),old,out)
end

function ir_return(kernel,direct)
    (;factor,B,scatter,grid,old,out,chi,h) = kernel
    energy = factor \ direct
    source = scatter .* energy
    Rays.advance!(out,old,grid.disk,chi,source,h,0.)
    scale = maximum(abs,energy)+maximum(abs,direct)+maximum(abs,out.energy)
    defect = maximum(abs,energy .- direct .- out.energy)
    (;energy,defect=scale==0 ? defect : defect/scale)
end

ir_stress(grid,field,j) =
    Rays.pressure_integral(grid.disk,field,grid.weight,j)/grid.disk.volume[j]

# Differentiate only the sweep. In particular the old history and
# incident radiation have zero derivative. Intensities are excesses
# above the same constant bath in both the history and the source.
function ir_direct(kernel,history,emit,dchi,demit,j)
    (;grid,h,chi) = kernel
    tagged = FD.Dual.(chi,dchi)
    trial = Rays.field(grid.disk,similar(history,eltype(tagged)))
    old = Rays.field(grid.disk,history)
    Rays.advance!(trial,old,grid.disk,tagged,FD.Dual.(emit,demit),h,0.)
    lane(x) = FD.partials(x)[1]
    (;energy=lane.(trial.energy),pressure=lane(ir_stress(grid,trial,j)))
end

function ir_material_response(kernel,history,emit,dchi,demit,j)
    direct = ir_direct(kernel,history,emit,dchi,demit,j)
    response = ir_return(kernel,direct.energy)
    pressure = direct.pressure+ir_stress(kernel.grid,kernel.out,j)
    (;energy=response.energy[j],pressure,direct=direct.energy[j],response.defect)
end

# Manufactured Kirchhoff source of unit dE_eq in shell j. This probes
# the geometry and trapping independently of the material source slope.
function ir_thermal_response(kernel,j)
    (;B,grid,chi,scatter,h,old,out) = kernel
    a = chi[j]-scatter[j]
    direct = B[:,j].*a
    response = ir_return(kernel,direct)
    q = zeros(length(chi))
    q[j] = a
    q .+= scatter .* response.energy
    g = grid.disk
    Rays.advance!(out,old,g,chi,q,h,0.)
    injected = a*g.volume[j]
    stored = sum(g.volume .* out.energy)/h
    escaped = last(out.power_c)
    absorbed = sum(g.volume .* (chi.-scatter) .* out.energy)
    scale = abs(injected)+abs(stored)+abs(escaped)+abs(absorbed)
    gap = injected-stored-escaped-absorbed
    (;energy=out.energy[j],pressure=ir_stress(grid,out,j),direct=direct[j],
      response.defect,balance=scale==0 ? gap : gap/scale)
end
