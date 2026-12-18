# For the chord-only test the entries inside an original shell are
# path segments, not spherical shells. Do not form pressure factors or
# use their intermediate face powers. Their lengths and volumes sum
# to the original chord lengths and volume by construction.
function chord_disk(r,counts,parent)
    g=Titan.TimeRays.disk(r)
    n=length(parent)
    starts=cumsum(counts) .- counts .+ 1
    turn=starts[g.turn]
    paths=[g.length[g.offset[i]+parent[j]]/counts[parent[j]]
           for i in eachindex(turn) for j in turn[i]:n]
    volume=g.volume[parent] ./ counts[parent]
    Titan.TimeRays.Disk(g.area,volume,paths,g.rings,turn,cumsum(n+1 .- turn) .- n)
end
