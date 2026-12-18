# Reconstruct the thermal ledger with the recorded escaping H2 energy.
# Re-evaluate radiation pressure work at both accepted stages.
using Titan.EnergyLedger: _radiation_pressure_work, check_trbdf2_energy

function observed_energy(a,mid,b,cfg,bc,escaped_erg)
    pressure(x,y,dt,θ,z) = (;rad_pressure_erg_s=_radiation_pressure_work(x,y,cfg,bc,dt,θ,z,nothing))
    h2 = (;escaped_erg,midpoint=pressure(a,mid,b.dt*GAMMA,0.5,nothing),
          endpoint=pressure(mid,b,b.dt*C2,1.,a))
    check_trbdf2_energy(a,mid,b,cfg,bc,b.dt;h2)
end
