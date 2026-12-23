# Offline CPU predictor. Never load this dispatch in a production worker.
include("compare_h2_sweeps.jl")
const HL = Titan.H2Lines
import Titan.H2Lines: _formal!

# _leg! enumerates transitions using the original row in the workspace.
struct SelectedLines{T}
    table::T
    rows::Vector{Int}
end
Base.enumerate(s::SelectedLines) = ((i,s.table[i]) for i in s.rows)

function predict!(ws,coeff,model,rays,grid,spectrum,volume,scratch,cut)
    (;I,D,Ic,profile) = scratch
    n = ws.nz
    spans = Vector{UnitRange{Int}}(undef,n)
    peak = 1 ./ (sqrt(π).*grid.widths)
    extinction = abs.(coeff.α).*transpose(peak) .+ abs.(spectrum.χ)
    depth = zeros(ws.ntrans)
    keep = Int[]
    selected = (;transitions=SelectedLines(model.transitions,keep))
    fill!(ws.β_eff,0.)
    fill!(ws.J_eff,0.)
    skipped = 0
    for ray in rays
        fill!(depth,0.)
        for k in ray.first:n
            ds = 2*ray.path[k]
            @inbounds for i in eachindex(depth)
                depth[i] += ds*extinction[i,k]
            end
        end
        empty!(keep)
        for i in eachindex(depth)
            if depth[i]>=cut
                push!(keep,i)
                continue
            end
            skipped += 1
            # With line extinction and emission omitted, continuum radiation
            # is constant in frequency within the line. Retain both legs.
            bg = coeff.bg[i]
            for leg in (-1,1)
                for k in (leg<0 ? (n:-1:ray.first) : (ray.first:n))
                    ds = ray.path[k]
                    fraction = ray.area*ds/volume[k]
                    e,q,w = HL._weights(ds*spectrum.χ[i,k])
                    source = ds*spectrum.jν[i,k]
                    ws.β_eff[i,k] += fraction
                    ws.J_eff[i,k] += fraction*(bg*q+source*w)
                    bg = bg*e+source*q
                end
            end
        end
        isempty(keep) && continue
        HL._ray_bins(ray,grid,spans)
        copyto!(Ic,coeff.bg)
        for leg in (-1,1)
            HL._leg!(ws,ray,grid,coeff,spectrum,volume,selected,profile,I,D,Ic,leg,Val(false),spans)
        end
    end
    all(isfinite,ws.β_eff) && all(isfinite,ws.J_eff) || error("Nonfinite prediction")
    skipped
end

const threshold = Ref(0.)
const skipped = Ref(0)
const full = Ref(0)
const elapsed = Ref(0.)
struct Unchecked <: Exception end

function _formal!(ws::HL.H2ALIWorkspace,coeff,model,rays,grid,spectrum::HL.SpectralContinuum,
                  volume,scratch,diagnostics::Bool)
    if !diagnostics && threshold[]>0
        cut = threshold[]
        threshold[] = 0.
        elapsed[] = @elapsed skipped[] = predict!(ws,coeff,model,rays,grid,spectrum,volume,scratch,cut)
        return
    end
    diagnostics && full[]==0 && throw(Unchecked())
    full[] += !diagnostics
    invoke(_formal!,Tuple{Vararg{Any,9}},ws,coeff,model,rays,grid,spectrum,volume,scratch,diagnostics)
end

function sample_column(run,cut)
    threshold[] = cut
    full[] = skipped[] = 0
    elapsed[] = 0.
    fallback = false
    stats = try
        run()
    catch e
        e isa Unchecked || rethrow()
        fallback = true
        run()
    end
    stats.converged && full[]>0 || error("Unverified transfer")
    (;cut,full=full[],skipped=skipped[],predict_s=elapsed[],fallback,stats.max_dp)
end

function column_trials(lit,root,out,steps...)
    tables = Experiment.H2Inputs.load(lit)
    mkdir(out)
    for arg in steps
        step = parse(Int,arg)
        input = inputs(root,step,tables,lit)
        ref = runner(HL,tables,input)
        trial = runner(HL,tables,input)
        for (i,cut) in enumerate((0.,1e-4,0.,1e-4,1e-4,0.))
            obj = cut==0 ? ref : trial
            t = @timed sample_column(obj.run,cut)
            a,b = ref.ws,obj.ws
            bits(a.pops)==bits(input.st.h2_pops) || error("Archived population mismatch")
            row = (;step,input.sha,i,t.value...,wall=t.time,compile=t.compile_time,bytes=t.bytes,
                   population=maximum(abs,a.pops.-b.pops),escaped=last(b.luminosity),
                   net=maximum(abs,a.Λ_net.-b.Λ_net),continuum=maximum(abs,a.Λ_cont.-b.Λ_cont))
            println(row)
            flush(stdout)
            Experiment.append_row(joinpath(out,"work.csv"),row)
        end
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && column_trials(ARGS...)
