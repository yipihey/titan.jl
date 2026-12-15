# Prescribed cloud replay. Use the same stage sources and geometry as
# check_ir_bath.py, without reading old intensities or boundary fluxes.
include("experiment.jl")
include("ir_characteristics.jl")
import Titan.TimeRays as Rays
using HDF5
using SHA
using Titan.Trbdf2: B_BDF
using Titan.Constants: C_LIGHT
const CT=Characteristics

function columns(io)
    fields=split(readline(io),',')
    allunique(fields) || error("Duplicated CSV fields")
    Dict(Symbol(name)=>i for (i,name) in enumerate(fields))
end

# Scale each shell balance by the sum of the absolute terms before
# subtraction. Also report its absolute value on the cloud source scale.
function residuals(g,old,out,h,χ,q,power=out.power_c)
    peak=total=0.
    worst=0
    for k in eachindex(q)
        v=g.volume[k]
        a,b=v*out.energy[k],v*old.energy[k]
        l,r=h*power[k],h*power[k+1]
        gain,loss=v*h*q[k],v*h*χ[k]*out.average[k]
        scale=abs(a)+abs(b)+abs(l)+abs(r)+abs(gain)+abs(loss)
        defect=abs((a-b)+(r-l)-(gain-loss))
        total+=defect
        if scale>0 && defect>peak*scale
            peak=defect/scale
            worst=k
        end
    end
    (;peak,worst,total)
end

function archive(io,path,digest)
    fields=columns(io)
    n=100
    χ,q=Float64[],Float64[]
    lengths=Float64[]
    r=zeros(n+1)
    bath=0.
    stage=0
    while !eof(io)
        stage+=1
        h=0.
        for k in 1:n
            record=split(readline(io),',')
            f(key)=parse(Float64,record[fields[key]])
            f(:id)==stage && f(:step)==cld(stage,2) && f(:k)==k &&
                record[fields[:ok]]=="true" && record[fields[:bad]]=="false" &&
                f(:theta)==(isodd(stage) ? .5 : 1.) || error("Need uninterrupted TR and BDF stages")
            length_c=f(:dt)*(isodd(stage) ? 1+B_BDF : 1.)*C_LIGHT
            k==1 && (h=length_c)
            if stage==1
                r[k+1]=f(:r)
                k==1 && (bath=f(:bath))
            end
            h==length_c && bath==f(:bath) && r[k+1]==f(:r) || error("Changed medium geometry")
            push!(χ,f(:chi))
            push!(q,f(:emit))
        end
        push!(lengths,h)
    end
    h5open(path,"w") do f
        f["format"]="titan-prescribed-ir-v1"
        f["face_sha256"]=digest
        f["r_cm"]=r
        f["bath_erg_cm3"]=bath
        f["cdt_cm"]=lengths
        f["chi_cm_inv"]=reshape(χ,n,stage)
        f["emit_erg_cm4"]=reshape(q,n,stage)
    end
end

function fingerprint(arrays...)
    ctx=SHA2_256_CTX()
    for v in arrays
        SHA.update!(ctx,reinterpret(UInt8,v))
    end
    bytes2hex(SHA.digest!(ctx))
end
state_hash(f)=fingerprint(f.ends,f.pieces,f.energy)
transport_hash(f)=fingerprint(f.power_c,f.average)

function cloud(file,out,bins,targets)
    read(file,"format")=="titan-prescribed-ir-v1" || error("Unexpected record")
    r=read(file,"r_cm")
    bath=read(file,"bath_erg_cm3")
    grid=Rays.disk(r)
    old,current=CT.Field(grid),CT.Field(grid)
    trial=CT.Trial(grid)
    prepared=CT.Exposure(grid)
    direct=zeros(length(r))
    raw=net=escaped=0.
    for (stage,h) in enumerate(read(file,"cdt_cm"))
        χ=file["chi_cm_inv"][:,stage]
        q=file["emit_erg_cm4"][:,stage]
        timing=@timed CT.advance!(current,old,grid,χ,q,h,bath;direct_c=direct)
        setup=@timed CT.prepare!(prepared,old,h)
        prediction=@timed CT.evaluate!(trial,prepared,χ,q,bath)
        reduced=prediction.value
        current.power_c==reduced.power_c || error("Trial flux changed")
        if stage in targets || stage-1 in targets
            Experiment.append_row(joinpath(out,"hashes.csv"),(;bins,stage,
                state=state_hash(current),transport=transport_hash(current)))
        end
        relative(a,b)=maximum(abs.(a.-b)./abs.(a))
        Experiment.append_row(joinpath(out,"trial.csv"),(;bins,stage,original=length(old.pieces),
            prepared=length(prepared.input.pieces),terminal=relative(current.energy,reduced.energy),
            average=relative(current.average,reduced.average)))
        raw+=h*sum(grid.volume.*q)
        net+=h*sum(grid.volume.*(q.-χ.*current.average))
        escaped+=h*current.power_c[end]
        stored=sum(grid.volume.*current.energy)
        check=residuals(grid,old,current,h,χ,q)
        unpaired=residuals(grid,old,current,h,χ,q,direct)
        low=minimum(p->p.mean-abs(p.half),current.pieces)
        high=maximum(p->p.mean+abs(p.half),current.pieces)
        Experiment.append_row(joinpath(out,"cloud.csv"),(;bins,stage,h,raw,net,escaped,stored,
            gap=(stored+escaped-net)/raw,shell=check.peak,worst=check.worst,
            direct=unpaired.peak,direct_worst=unpaired.worst,
            absolute=check.total/raw,low,high,bath,pieces=length(current.pieces)))
        Experiment.append_row(joinpath(out,"cost.csv"),(;bins,stage,time_s=timing.time,
            allocated=timing.bytes,field_bytes=Base.summarysize(current),rss=Sys.maxrss(),
            setup_s=setup.time,setup_bytes=setup.bytes,trial_s=prediction.time,
            trial_bytes=prediction.bytes))
        old,current=current,old
    end
    r
end

# Compare to closed integrals on the identical annuli. Include a source
# reaching the outer boundary and one separated from it by a dark region.
function transparent(out,reference,r)
    grid=Rays.disk(r./r[end])
    for source in (90,100), bins in (1,8)
        n=length(grid.volume)
        q=Float64.(collect(1:n).<=source)
        χ=zeros(n)
        scale=sum(grid.volume.*q)
        old,current=CT.Field(grid),CT.Field(grid)
        t=energy=0.
        count=0
        open(reference) do io
            fields=columns(io)
            for line in eachline(io)
                record=split(line,',')
                record[fields[:kind]]=="constant" || continue
                f(key)=parse(Float64,record[fields[key]])
                f(:parts)==1 && f(:bins)==bins && f(:source)==source || continue
                count+=1
                f(:i)==count && f(:radius)==r[source+1]/r[end] || error("Switch geometry")
                dt=(f(:t)-t)/bins
                for _ in 1:bins
                    CT.advance!(current,old,grid,χ,q,dt,1.)
                    energy+=dt*last(current.power_c)
                    old,current=current,old
                end
                t=f(:t)
                escaped=energy/(t*scale)
                exact=f(:exact)
                native=f(:native)
                defect=(energy+sum(grid.volume.*old.energy))/(t*scale)-1
                Experiment.append_row(joinpath(out,"switch.csv"),(;source,bins,i=count,t,escaped,
                    native,exact,transport=escaped-native,geometry=native-exact,defect,pieces=length(old.pieces)))
            end
        end
        count==23 || error("Expected 23 test clocks")
    end
end

function restart_stages(reference,bins)
    targets=Int[]
    open(joinpath(reference,"escape.csv")) do io
        fields=columns(io)
        for line in eachline(io)
            row=split(line,',')
            row[fields[:method]]=="constant" && parse(Int,row[fields[:bins]])==bins &&
                row[fields[:parts]]=="1" && row[fields[:goal]] in ("19","22") || continue
            push!(targets,2*parse(Int,row[fields[:step]]))
        end
    end
    length(targets)==2 || error("Missing test clocks")
    targets
end

function main(trial,reference,out)
    mkdir(out)
    local r
    for bins in (1,2)
        name="sources-$bins.h5"
        replay=startswith(trial,"--packed=")
        packed=replay ? joinpath(chopprefix(trial,"--packed="),name) : joinpath(out,name)
        if !replay
            file=joinpath(trial,"constant","bins-$bins","faces.csv")
            digest=Experiment.digest(file)
            open(io->archive(io,packed,digest),file)
            digest==Experiment.digest(file) || error("Changed face data")
        end
        radii=h5open(packed,"r") do io
            digest=read(io,"face_sha256")
            Experiment.append_row(joinpath(out,"sources.csv"),(;bins,digest))
            cloud(io,out,bins,restart_stages(reference,bins))
        end
        if bins==1
            r=radii
            transparent(out,joinpath(reference,"switch.csv"),r)
        end
        r==radii || error("Different initial grids")
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && main(ARGS...)
