# One optical history from the initial bath, optionally crossing one
# verified continuation. Read the original run directories in place.
import SHA, TOML

function ir_segments(root,pin,last,parent...)
    function segment(path,manifest,start,stop)
        hashes = verify_cloud_inputs(path,manifest,start,stop)
        for file in ("Manifest.toml","provenance.json")
            Experiment.digest(joinpath(path,file))==hashes[file] || error("Unpinned $file")
        end
        (;path,start,stop)
    end
    if isempty(parent)
        return (segment(root,pin,0,last),),Experiment.digest(pin)
    end
    length(parent)==2 || error("Expected PARENT PARENT_PREFIX after LAST")
    origin,firstpin = parent
    record = TOML.parsefile(joinpath(root,"parent","latest.toml"))
    joinstep = record["step"]
    0<joinstep<last || error("Expected a nonempty parent and continuation")
    a = segment(origin,firstpin,0,joinstep)
    b = segment(root,pin,joinstep,last)
    name = @sprintf("ck_%09d.h5",joinstep)
    for file in ("config.toml","boundary.toml","Manifest.toml","changes.patch")
        Experiment.digest(joinpath(origin,file))==Experiment.digest(joinpath(root,file)) ||
            error("Changed continuation input $file")
    end
    left = joinpath(origin,"ck",name)
    record["file"]==name && record["sha256"]==Experiment.digest(left)==
        Experiment.digest(joinpath(root,"parent","ck",name)) || error("Wrong parent checkpoint")
    old,c = load_checkpoint(left)
    new,d = load_checkpoint(joinpath(root,"ck",name))
    c==d && old.step==joinstep && isequal(old,new) || error("Changed state at restart")
    (a,b),bytes2hex(SHA.sha256(vcat(read(firstpin),read(pin))))
end
