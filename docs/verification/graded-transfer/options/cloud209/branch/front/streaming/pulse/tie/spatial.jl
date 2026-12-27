# Reintegrate a fixed continuous source on progressively finer radial
# grids. Separate source resampling from angular and chord integration.
include("formal.jl")

function refine(grid,zone,n,width)
    (;rp,chi,sl,cl,sr) = grid
    radii = [0.]
    opacity, left, control, right = (Float64[] for _ in 1:4)
    refined_zone = 0
    for k in eachindex(chi)
        m = zone-width < k <= zone+width ? n : 1
        for l in (2k-1):2k
            # Exact restriction of a quadratic Bézier segment to [u,v].
            blend(u,v) = (1-u)*((1-v)*sl[l]+v*cl[l])+u*((1-v)*cl[l]+v*sr[l])
            for i in 1:m
                u,v = (i-1)/m, i/m
                push!(radii,i==m ? rp[l+1] : rp[l]+v*(rp[l+1]-rp[l]))
                push!(left,blend(u,u))
                push!(control,blend(u,v))
                push!(right,blend(v,v))
            end
        end
        append!(opacity,fill(chi[k],m))
        k==zone && (refined_zone=length(opacity))
    end
    @assert radii[2refined_zone+1] == rp[2zone+1] && all(>(0),diff(radii))
    return (;rp=radii,chi=opacity,sl=left,cl=control,sr=right),refined_zone
end

function study(root)
    println("step,zone,width,subcells,tau_hot,tau_outer,h_fixed,L_fixed,h_resampled,L_resampled")
    snapshots(root) do step,zone,bath,shells,original
        grid = layers(shells,true)
        depth(k) = grid.chi[k]*(grid.rp[2k+1]-grid.rp[2k-1])
        for (width,counts) in ((3,2 .^ (0:8)),(6,(64,128)))
            for n in counts
                fine,z = refine(grid,zone,n,width)
                h,L = integrate(fine,z,bath)
                # Native source construction receives cell centre samples.
                sample = collect(zip(fine.rp[3:2:end],fine.chi,fine.sr[1:2:end]))
                hs,Ls = formal(sample,z,bath,true)
                if n==1
                    @assert isapprox(h,original;rtol=1e-12) && (hs,Ls)==(h,L)
                end
                println(join((step,zone,width,n,depth(zone-1),depth(zone),h,L,hs,Ls),","))
            end
        end
    end
end
abspath(PROGRAM_FILE) == (@__FILE__) && study(ARGS[1])
