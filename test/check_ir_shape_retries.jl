# Evaluate every accepted stage at one fixed end time. Split failed
# output intervals in two. This is a time refinement experiment and
# does not attempt to reproduce the coupled Newton controller.
using Test
include("../scripts/ir_history_fit.jl")

least(h) = minimum(h[i,d]+h[i,d+2] for d in 1:2,i in axes(h,1))
function checked_step(grid,h,χ,q,dt,sweep)
    mid,tr,bdf,last = similar(h),similar(h),similar(h),similar(h)
    origin = Rays.field(grid,h)
    Rays.moments!(origin,grid)
    a = Rays.field(grid,mid)
    sweep(a,origin,grid,χ,q,GAMMA*dt/2,0.)
    Rays.extrapolate!(tr,h,mid,1.)
    m = least(tr)
    isfinite(m) || error("Nonfinite TR endpoint")
    m<0 && return :tr,m,nothing,NaN
    Rays.extrapolate!(bdf,h,tr,B_BDF)
    b = Rays.field(grid,last)
    sweep(b,Rays.field(grid,bdf),grid,χ,q,C2*dt,0.)
    p = least(last)
    isfinite(p) || error("Nonfinite BDF endpoint")
    p<0 && return :bdf,p,nothing,NaN

    # Angular quadrature uses unit c. Check each shell before summing.
    function rhs(f)
        grid.volume .* (q .- χ .* f.energy) .- diff(f.power_c)
    end
    stored = grid.volume .* (b.energy .- origin.energy)
    total = dt .* (GAMMA*(1+B_BDF).*rhs(a) .+ C2.*rhs(b))
    scale = sum(grid.volume .* (origin.energy .+ b.energy .+ dt.*q))
    defect = sum(abs,stored .- total)/scale
    :accepted,min(m,p),b,defect
end

function refine(file,n,steps,method,sweep,trial,g,χ,source,eq)
    h = trial==:on ? zero(eq.history) : eq.history
    q = trial==:off ? zero(source) : source
    duration = 0.25
    todo = fill(duration/steps,steps)
    ntr = nbdf = accepted = 0
    defect = elapsed = 0.
    lowest = smallest = Inf
    flux = NaN
    while !isempty(todo)
        dt = pop!(todo)
        result,minimum_I,f,gap = checked_step(g,h,χ,q,dt,sweep)
        if result==:accepted
            lowest = min(lowest,minimum_I)
            smallest = min(smallest,dt)
            defect = max(defect,gap)
            accepted += 1
            elapsed += dt
            h = hcat(f.inward,f.outward,f.in_lo,f.out_lo)
            flux = f.power_c[end]
        else
            ntr += result==:tr
            nbdf += result==:bdf
            # This bound is a test work limit, never a success condition.
            ntr+nbdf<=1024 && elapsed+dt/2>elapsed || error("Refinement failed")
            push!(todo,dt/2,dt/2)
        end
    end
    @test elapsed==duration && accepted==steps+ntr+nbdf
    @test lowest>=0 && isfinite(flux)
    @test defect<=32*n*eps()
    E = Rays.moments!(Rays.field(g,h),g)
    exact = sum(g.volume .* source)*(-expm1(-duration))
    delta = trial==:on ? E : E-eq.energy
    outer = 3n÷4+1:n
    outer_L1 = sum(g.volume[outer].*abs.(delta[outer]))/exact
    total_err = sum(g.volume.*delta)/exact - (trial==:on ? 1. : -1.)
    edge = flux - (trial==:on ? 0. : eq.power[end])
    Experiment.append_row(file,(;n,steps,method,trial,accepted,ntr,nbdf,smallest,lowest,defect,
                                 outer_L1,total_err,edge))
end

@testset "Reject negative endpoints on prescribed sources" begin
    file = only(ARGS)
    ispath(file) && error("Need new output")
    for n in (8,16,32,64,128)
        g = Rays.disk(collect(0:n)./n)
        χ = ones(n)
        q = Float64.(collect(1:n) .<= n÷2)
        eq = steady_disk(g,χ,q)
        for steps in (4,16), trial in (:on,:off),
            (method,sweep) in comparison_sweeps()
            refine(file,n,steps,method,sweep,trial,g,χ,q,eq)
        end
    end
end
