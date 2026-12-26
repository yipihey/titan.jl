# Run with the opt-in solver project and the original offline core replay.
using SHA, Titan

function verify(managed, replay, stop)
    958 <= stop <= 1053 || error("Expected at least four steps within the core interval")
    parent = joinpath(managed,"parent","ck","ck_000000954.h5")
    expected = split(readlines(joinpath(@__DIR__,"core","inputs.csv"))[2],',')[2]
    open(io -> bytes2hex(sha256(io)),parent) == expected || error("Different step 954")
    for i in 955:stop
        name = "ck_" * lpad(string(i),9,"0") * ".h5"
        state,cfg = load_checkpoint(joinpath(managed,"ck",name))
        ref,orig = load_checkpoint(joinpath(replay,"step-$i.h5"))
        isequal(state,ref) || error("State differs at step $i")
        d = Titan.Config.config_to_dict(cfg)
        pop!(d["solver"],"chemistry_rtol_factor") == 4 || error("Lost chemistry setting at step $i")
        d == Titan.Config.config_to_dict(orig) || error("Other settings differ at step $i")
    end
    println("Verified step 954 and ",stop-954," subsequent states through step ",stop)
end

verify(ARGS[1],ARGS[2],parse(Int,ARGS[3]))
