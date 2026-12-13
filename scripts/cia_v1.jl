# Independent values from the unchanged v1 loaders and interpolation.
# Read one species at a time. Trim the He file to bounding temperature
# blocks for the requested probes before the v1 whole-file read.
include("cia_inputs.jl")
include(joinpath(@__DIR__,"..","archive","julia","ContinuumOpacity.jl"))
using Titan.CollisionInduced: coefficient, bracket
const V1CIA = ContinuumOpacity

function subset(file,temperatures)
    mktemp() do path,out
        offsets,temps = Int[],Float64[]
        open(file) do io
            while !eof(io)
                push!(offsets,position(io))
                h = split(readline(io))
                push!(temps,parse(Float64,h[5]))
                skip(io,22*parse(Int,h[4]))
            end
            push!(offsets,position(io))
            indices = Set{Int}()
            for T in temperatures
                j = searchsortedlast(temps,T)
                union!(indices,filter(i->1<=i<=length(temps),(j,j+1)))
            end
            for i in sort!(collect(indices))
                seek(io,offsets[i])
                write(out,read(io,offsets[i+1]-offsets[i]))
            end
        end
        close(out)
        V1CIA.read_cia(path)
    end
end

function check(root)
    points = [0.,19.99,20.,20.5,99.,100.,113.92,799.99,800.,1390.2,4200.,6077.5,9421.9,
              10000.,10001.,14030.6,20000.,20001.]
    temperatures = [54.5,200.,270.3,818.75,1000.,1349.,2250.,2500.,3000.,3500.,6107.,7000.,9300.,1e4]
    data = CIAInputs.load(root,points)
    bor = V1CIA.read_borysow(joinpath(root,"CIA","borysow","cia_h2h2.dat"))
    println("partner,comparisons,max_relative_error")
    for (label,p) in zip(("H2","He","H"),(data.molecular,data.helium,data.atomic))
        ref = subset(joinpath(root,"CIA","H2-"*label*"_2011.cia"),temperatures)
        worst = 0.
        for (q,s) in enumerate(points), T in temperatures
            old = label == "H2" ? V1CIA.k_h2h2((H2H2=ref,BOR=bor),s,T) : V1CIA.kcia(ref,s,T)
            new = coefficient(p,q,bracket(p,T))
            if old == 0
                iszero(new) || error("Out-of-band absorption at $s, $T")
            else
                worst = max(worst,abs(new/old-1))
            end
        end
        println(join((label,length(points)*length(temperatures),worst),','))
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    check(only(ARGS))
end
