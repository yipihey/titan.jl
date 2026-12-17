# Compare the dilute EOS partition function with all tabulated H₂ levels.
# julia --project=SOLVER scripts/h2_partition.jl TABLE_ROOT NEW_DIRECTORY
using Titan.Constants: H_PLANCK, C_LIGHT, K_BOLTZ
using Titan.FreeEnergyEOS: lnZ_H2, H2_BOUND_LEVELS
using SHA, TOML

function racppk_states(root)
    name = "H2lines/1H2__RACPPK.states"
    hashes = TOML.parsefile(joinpath(@__DIR__,"..","docs","verification","h2","tables.toml"))
    bytes = read(joinpath(root,name))
    bytes2hex(sha256(bytes)) == hashes[name] || error("H₂ level table digest mismatch")
    [parse.(Float64,split(line)[2:3]) for line in eachline(IOBuffer(bytes))]
end

function check_partition(root,out)
    levels = racppk_states(root)
    mkdir(out)
    open(joinpath(out,"dunham.csv"),"w") do io
        println(io,"energy_erg,g")
        for (e,g) in zip(H2_BOUND_LEVELS.E,H2_BOUND_LEVELS.g)
            println(io,e,",",g)
        end
    end
    open(joinpath(out,"partition.csv"),"w") do io
        println(io,"T_K,Z_eos,Z_full,eos_over_full")
        for T in (300.,1000.,2000.,3000.,4000.,6000.,10000.)
            eos = exp(lnZ_H2(T,0.0))
            full = sum(g * exp(-H_PLANCK*C_LIGHT*ν/(K_BOLTZ*T)) for (ν,g) in levels)
            println(io,join((T,eos,full,eos/full),','))
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    check_partition(ARGS...)
end
