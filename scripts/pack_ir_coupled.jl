# Store the measured time series and radial profiles without solver
# scratch or HDF5 object overhead for each short shell series. No state
# in this file can be used for restart.
using HDF5, SHA

const FORMAT="titan-coupled-ir-v1"
const CELLS=("T","rho","u","w","xH2","flux")
const STAGE_DATA=("χ","q","first","scatter","lab","energy","average","power_c",
                  "pressure","stored","residual","scalar","pieces","bath","h","depth")
const STAGE_SCALARS=("pieces","bath","h","depth")

function read_frames(dir,count)
    frames=[h5open(read,joinpath(dir,"step-$i.h5")) for i in 1:count]
    for f in frames
        Set(keys(f))==Set(("r",CELLS...,"1","2")) || error("Unexpected endpoint")
        all(i->Set(keys(f[i]))==Set(STAGE_DATA),("1","2")) || error("Unexpected stage")
        f["r"]==frames[1]["r"] && length(f["r"])==101 || error("Grid changed")
    end
    frames
end

function pack(dir,path,method,pin,expected=nothing)
    method in ("lab","ray") || error("Select lab or ray energy rows")
    ispath(path) && error("Expected fresh output file")
    csv=read(joinpath(dir,"steps.csv"),String)
    names,records=split(csv,'\n';limit=2)
    table=split.(split(chomp(records),'\n'),',')
    n=length(table)
    complete=isnothing(expected) ? n in (23,90) : n==parse(Int,expected)
    complete && n>0 && all(i->parse(Int,table[i][1])==i,1:n) || error("Incomplete run")
    frames=read_frames(dir,n)
    h5open(path,"w") do f
        f["format"]=FORMAT
        f["manifest_sha256"]=bytes2hex(sha256(read(pin)))
        f["energy_rows"]=method
        f["r"]=frames[1]["r"]
        f["steps_csv"]=csv
        times=create_group(f,"steps")
        for (j,name) in enumerate(split(names,','))
            times[name]=[parse(Float64,row[j]) for row in table]
        end
        for (key,group) in (("endpoint",CELLS),("1",STAGE_DATA),("2",STAGE_DATA))
            dst=create_group(f,key)
            for field in group
                series=[(key=="endpoint" ? frame : frame[key])[field] for frame in frames]
                if field in STAGE_SCALARS
                    dst[field]=series
                else
                    matrix=reduce(hcat,series)
                    dst[field,chunk=size(matrix),shuffle=(),deflate=6]=matrix
                end
            end
        end
    end
    # Reopen the on-disk datasets before comparing every frame.
    file=h5open(read,path)
    file["steps_csv"]==csv || error("Step history changed")
    for i in 1:n
        isequal(frame(file,i),frames[i]) || error("Frame $i changed")
    end
    println("Verified $n exact frames")
end

function frame(file,i)
    result=Dict{String,Any}("r"=>file["r"])
    for field in CELLS
        result[field]=file["endpoint"][field][:,i]
    end
    for key in ("1","2")
        data=file[key]
        result[key]=Dict(field=>(field in STAGE_SCALARS ? data[field][i] : data[field][:,i])
                         for field in STAGE_DATA)
    end
    result
end

function unpack(path,dir)
    f=h5open(read,path)
    f["format"]==FORMAT || error("Wrong profile archive")
    mkdir(dir)
    write(joinpath(dir,"steps.csv"),f["steps_csv"])
    for i in eachindex(f["steps"]["step"])
        h5open(joinpath(dir,"step-$i.h5"),"w") do dst
            data=frame(f,i)
            for (key,x) in data
                if x isa AbstractDict
                    g=create_group(dst,key)
                    for (field,v) in x
                        g[field]=v
                    end
                else
                    dst[key]=x
                end
            end
        end
    end
end

if length(ARGS) in (5,6) && ARGS[1]=="pack"
    pack(ARGS[2:end]...)
elseif length(ARGS)==3 && ARGS[1]=="unpack"
    unpack(ARGS[2:end]...)
else
    error("Use pack TRIAL OUTPUT.h5 lab|ray PIN [COUNT] or unpack PROFILES.h5 NEW_DIR")
end
