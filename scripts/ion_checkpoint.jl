"""Checkpoint the converged moving gas, continuum and applied line iteration history."""
module IonCheckpoint
import ..Experiment
using StaticArrays: SVector
using TOML

const FORMAT="moving-ions-1"

function write_checkpoint(dir,contract,point)
    (;state,held,start,dt,mass)=point
    mkdir(dir)
    file=joinpath(dir,"state.toml")
    gas=[Dict("rho"=>s.rho,"T"=>s.T,"energy"=>s.energy,"pressure"=>s.pressure,
              "z"=>collect(s.z),"totals"=>collect(s.totals)) for s in state.gas]
    # Julia column order, group index fastest. No transient workspace is saved.
    Experiment.toml(file,Dict("gas"=>gas,"mass"=>mass,"step"=>start,"dt"=>dt,
        "r"=>state.r,"u"=>state.u,"E"=>vec(state.E),"F"=>vec(state.F),
        "ir_lo"=>state.ir_lo,"line_power"=>held))
    Experiment.toml(joinpath(dir,"latest.toml"),Dict("format"=>FORMAT,"contract"=>contract,
        "runtime"=>Experiment.runtime_signature(),"sha256"=>Experiment.digest(file)))
end

function read_checkpoint(dir,contract)
    file=joinpath(dir,"state.toml")
    meta=TOML.parsefile(joinpath(dir,"latest.toml"))
    Experiment.check_runtime(meta)
    meta["format"]==FORMAT && meta["contract"]==contract || error("Different experiment")
    meta["sha256"]==Experiment.digest(file) || error("Changed moving state")
    data=TOML.parsefile(file)
    gas=map(data["gas"]) do s
        (;rho=s["rho"],T=s["T"],energy=s["energy"],pressure=s["pressure"],
          z=SVector{12,Float64}(s["z"]),totals=SVector{4,Float64}(s["totals"]))
    end
    n=length(gas)
    mass=data["mass"]
    held=data["line_power"]
    r,u=data["r"],data["u"]
    ir_lo=data["ir_lo"]
    E=reshape(data["E"],6,n)
    F=reshape(data["F"],6,n+1)
    start,dt=data["step"],data["dt"]
    length(held)==length(mass)==length(ir_lo)==n && length(r)==length(u)==n+1 &&
        r[1]==u[1]==0 && all(>(0.),diff(r)) && all(>(0.),mass) &&
        start>0 && dt>0 || error("Invalid moving grid or clock")
    state=(;gas,r,u,E,F,ir_lo)
    (;state,held,start,dt,mass)
end
end
