# Read-only audit of complete streaming trials. Verify checkpoints
# against the original ordered stage records and the archived seed.
using Titan, HDF5
using Titan.Constants: C_LIGHT
using Titan.Trbdf2: H2Coupling, GAMMA, B_BDF, C2
using Titan.ExplorerFrame: explorer_frame,record_frame!,recorder_open
using Titan.PrimordialNet: I_H2
import Titan.TimeRays as Rays
include("experiment.jl")
include("verified_cloud.jl")
include("replay_tables.jl")
include("ir_characteristics.jl")
include("ir_stream_restart.jl")
const CT=Characteristics

# This reader checks the uninterrupted evolution in chronological
# order. The restart driver independently uses only its own bundle.
function native_trial(dir,k,contract;prefix="checkpoint")
    path=joinpath(dir,"$prefix-$k")
    file=joinpath(path,"stream.h5")
    digest=chomp(read(joinpath(path,"sha256"),String))
    Experiment.digest(file)==digest || error("Changed checkpoint $k")
    data=h5open(read,file)
    TOML.parse(data["contract"])==contract && data["step"]==k ||
        error("Unexpected checkpoint at $k")
    st,cfg=mktempdir() do tmp
        native=joinpath(tmp,"state.h5")
        write(native,data["native"])
        load_checkpoint(native)
    end
    Experiment.digest(file)==digest || error("Changed during audit")
    (;st,cfg,data,digest)
end

function compare_material(a,b)
    isequal(a.st,b.st) && a.cfg==b.cfg || error("Material states differ")
    for key in ("step","h","χ","q","bath","angular_sha256","contract")
        isequal(a.data[key],b.data[key]) || error("Checkpoint mismatch in $key")
    end
end

function angular_step!(data,old,new,geo,bath,capacity,k,st)
    g=geo.disk
    power=raw=0.
    for (i,d) in (("1",GAMMA*st.dt*(1+B_BDF)),("2",C2*st.dt))
        a=data[i]
        isequal(old.energy,a["stored"]) && a["h"]==d*C_LIGHT && a["bath"]==bath ||
            error("Discontinuous angular inputs")
        p=CT.Pressure(geo)
        CT.advance!(new,old,g,a["χ"],a["q"],a["h"],bath;pressure=p,projection=Val(:moment))
        for key in (:energy,:average,:power_c)
            isequal(getproperty(new,key),a[string(key)]) || error("Changed $key at $k $i")
        end
        isequal(p.average,a["pressure"]) || error("Pressure changed")
        capacity>0 && CT.reduce_history!(new,capacity)
        length(new.pieces)==a["pieces"] || error("Changed history size")
        power+=a["h"]*last(new.power_c)
        raw+=a["h"]*sum(g.volume.*a["q"])
        old,new=new,old
    end
    E=(st.E[1,:].-bath).+st.ir_lo
    isequal(E,data["2"]["scalar"]) || error("Scalar history mismatch")
    storage=sum(g.volume.*abs.(E.-old.energy))
    (;old,new,power,raw,storage)
end

function stream_frame!(rec,lines,st,cfg,bc,data,escaped,raw,storage)
    f=explorer_frame(st,cfg;bc,lines,sink=rec.sink)
    n=st.nz
    # Native radiation fields are snapshot quantities. The additional
    # powers and mean source refer to the entire preceding step.
    if !isnothing(data)
        a,b=data["1"],data["2"]
        h=a["h"]+b["h"]
        avg(x,y)=(a["h"].*x.+b["h"].*y)./h
        source(m)=m["q"].-m["χ"].*m["average"]
        face(key)=C_LIGHT.*avg(a[key][2:end],b[key][2:end])
    end
    function add(name,desc,fn)
        push!(f.fields,("stream_"*name,desc,isnothing(data) ? fill(NaN,n) : fn()))
    end
    add("energy","Group 1 angular excess over the initial bath at the endpoint, erg cm⁻³.",()->b["energy"])
    add("scalar","Group 1 scalar energy above the bath, including the low word, erg cm⁻³.",()->b["scalar"])
    add("difference","Scalar minus angular excess at the endpoint, erg cm⁻³. Subtracted before Float32 export.",()->b["scalar"].-b["energy"])
    add("ray","Group 1 step-mean ray luminosity through each outer face, erg s⁻¹. Positive outward.",()->face("power_c"))
    add("lab","Group 1 step-mean lab luminosity reconstructed from comoving flux and motion, erg s⁻¹. Subject to cancellation against the bath.",()->face("lab"))
    add("source","Mean signed group 1 emission less attenuation over this step, erg cm⁻³ s⁻¹. Includes scattering and force work.",()->C_LIGHT.*avg(source(a),source(b)))
    for (key,x) in (("stream_emission",raw),("stream_out",escaped),
                    ("stream_fraction",raw>0 ? escaped/raw : NaN),
                    ("stream_storage",raw>0 ? storage/raw : NaN))
        push!(f.scal_names,key)
        push!(f.scalars,x)
    end
    record_frame!(rec,st,cfg;bc,frame=f)
end

function audit_stream(lit,root,pin,schedule,dir,out,stop,reference,restart_step)
    verify_cloud_inputs(root,pin,0,23)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    initial=archived_cloud_state(root,cfg,0)
    rate=replay_tables(lit,cfg)
    contract=stream_contract(root,pin,schedule,128,true)
    geo=Rays.geometry(initial.r)
    g=geo.disk
    bath=initial.E[1,1]
    profile=isempty(reference)
    lines=profile ? H2Coupling(rate,initial.nz) : nothing
    mkdir(out)
    Experiment.toml(joinpath(out,"contract.toml"),contract)
    rec=profile ? recorder_open(out) : nothing
    profile && stream_frame!(rec,lines,initial,cfg,bc,nothing,0.,0.,0.)
    old,new=CT.Field(g),CT.Field(g)
    previous=initial
    escaped=raw=0.
    slabs=LightSlab[]
    restart_step>0 && !(restart_step<stop && !profile) && error("Bad restart step")
    for k in 1:stop
        packet=native_trial(dir,k,contract)
        st=packet.st
        Experiment.check_layout(st,cfg)
        st.step==k && packet.cfg==cfg && initial.r==st.r && packet.data["bath"]==bath &&
            Titan.State.clock_after(previous.time,previous.time_lo,st.dt)==(st.time,st.time_lo) ||
            error("State or clock mismatch at $k")
        data=h5open(read,joinpath(dir,"step-$k.h5"))
        all(key->isequal(getproperty(st,key),data[string(key)]),(:T,:rho,:u,:w,:r)) &&
            isequal(st.x_chem[I_H2,:],data["xH2"]) && isequal(st.F[1,:],data["flux"]) ||
            error("Trial profiles disagree with the checkpoint")
        z=angular_step!(data,old,new,geo,bath,128,k,st)
        old,new=z.old,z.new
        digest=angular_digest(old)
        digest==packet.data["angular_sha256"] || error("Changed angular field at $k")
        # Check the saved suffix against the uninterrupted chronological
        # sources, including the inputs on the slab that flushes old light.
        for i in ("1","2")
            a=data[i]
            a["h"]>2last(initial.r) && empty!(slabs)
            push!(slabs,LightSlab(a["h"],a["χ"],a["q"]))
        end
        length(slabs)==length(packet.data["h"]) || error("Changed history length")
        for (j,x) in enumerate(slabs)
            x.h==packet.data["h"][j] && isequal(x.χ,packet.data["χ"][:,j]) &&
                isequal(x.q,packet.data["q"][:,j]) || error("Different source suffix")
        end
        escaped+=z.power
        raw+=z.raw
        if profile
            stream_frame!(rec,lines,st,cfg,bc,data,escaped,raw,z.storage)
        elseif k>restart_step
            restarted=native_trial(reference,k,contract)
            compare_material(packet,restarted)
            isequal(h5open(read,joinpath(reference,"step-$k.h5")),data) ||
                error("Restart changed radiation or profiles at $k")
        end
        Experiment.append_row(joinpath(out,"checked.csv"),(;step=k,st.time,st.time_lo,st.dt,
            st.dt_next,st.ctrl.n_reject_newton,st.ctrl.n_reject_err,
            centre_T=st.T[1],centre_rho=st.rho[1],centre_xH2=st.x_chem[I_H2,1],
            max_depth=max(data["1"]["depth"],data["2"]["depth"]),escaped,raw,storage=z.storage,
            angular=digest,matched=k>restart_step && !profile))
        previous=st
    end
    verify_cloud_inputs(root,pin,0,23)
    println((;stop,profile,compared=profile ? 0 : stop-restart_step,escaped,raw))
end
if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS) in (7,9) || error("TABLES RUN PIN SCHEDULE TRIAL OUT LAST [CONTINUATION RESTART_STEP]")
    audit_stream(ARGS[1:6]...,parse(Int,ARGS[7]),length(ARGS)==9 ? ARGS[8] : "",
                 length(ARGS)==9 ? parse(Int,ARGS[9]) : 0)
end
