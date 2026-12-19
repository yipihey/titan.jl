# Prescribed endpoint gas, no gas evolution. All angular intensities are
# deviations from the initial lab-frame bath, in energy density units.
include("cloud_time_rays.jl")
import .CloudTimeRays as Rays
using Titan.Constants: C_LIGHT
using Titan.State: clock_after, step_clock

function scattering_bound(grid,scatter)
    # A change in the isotropic source by σ δE changes every ray by
    # at most max|δE| times its total scattering depth (attenuation ≤ 1).
    q = 0.
    idx = 0
    n = length(scatter)
    for j in 1:n
        τ = 0.
        for k in j:n
            idx += 1
            τ += grid.length[idx]*scatter[k]
        end
        q = max(q,2τ)
    end
    q
end

function scatter_step!(out,old,grid,absorb,scatter,emission,h;direct_c=nothing)
    length(absorb)==length(scatter)==length(emission)==length(grid.volume) || throw(DimensionMismatch())
    # Net absorption includes stimulated emission. The scattering bound
    # requires nonnegative total extinction, not separate positivity of
    # the signed energy exchange. Keep the signed term in the source.
    all(x->0<=x<Inf,scatter) || error("Invalid scattering coefficient")
    χ = absorb+scatter
    all(x->0<=x<Inf,χ) || error("Negative or nonfinite total extinction")
    q = scattering_bound(grid,scatter)
    q<1 || error("The optically thin iteration bound does not apply")
    # Start with the exact zero-excess scattering source. The norm of
    # the first update gives an absolute error scale for this solve.
    estimate = zeros(length(absorb))
    source = similar(estimate)
    limit = iszero(q) ? 1 : ceil(Int,log(eps()*(1-q))/log(q))+1
    scale = 0.
    for iter in 1:limit
        @. source = emission+scatter*estimate
        Rays.advance!(out,old,grid,χ,source,h,0.;direct_c)
        difference = 0.
        for k in eachindex(estimate)
            difference = max(difference,abs(out.energy[k]-estimate[k]))
        end
        iter==1 && (scale=difference)
        remainder = q*difference/(1-q)
        remainder<=eps(scale) && return (;iter,q,bound=remainder,χ,source)
        copyto!(estimate,out.energy)
    end
    throw(ErrorException("Unresolved scattering iteration"))
end

function replay_ir(path,io;split=1,substeps=1,mode=:responsive,compare=nothing)
    mode in (:responsive,:fixed,:hd) || error("Expected responsive, fixed or hd")
    split>0 && substeps>0 || error("Invalid refinement")
    # Stream one endpoint at a time. The positional columns are checked
    # against the archive schema before reading any rows.
    open(path) do stream
        readline(stream)=="step,time_s,dt_s,shell,r,B,evolved,absorb,scatter,continuum,group_lines,v,hd_emit,hd_absorb,atomic,time_lo_s" ||
            error("Unknown medium schema")
        line = readline(stream)
        step = 0
        previous = (0.,0.)
        local grid,old,out,r,bath,weights,direct_c
        while !isempty(line)
            step += 1
            rows = NTuple{16,Float64}[]
            while !isempty(line)
                row = Tuple(parse.(Float64,Base.split(line,',')))
                row[1]==step || break
                row[4]==length(rows)+1 && all(isfinite,row) || error("Invalid record")
                push!(rows,row)
                line = readline(stream)
            end
            length(rows)>=3 || error("Missing shells or steps")
            time,dt = rows[1][2:3]
            time_lo_s = rows[1][16]
            now = (time,time_lo_s)
            # A run may have landed exactly on a requested output time.
            # Otherwise require the same compensated addition as the solver.
            dt>0 && previous<now && (now==clock_after(previous...,dt) ||
                now==step_clock(previous...,dt,time)) || error("Inconsistent step clock")
            previous = now
            if step==1
                bath = rows[1][6]
                bath>0 || error("Expected the illuminated cloud")
                r = [0.;getindex.(rows,5)]
                edges = [r[k]+(r[k+1]-r[k])*(i/split)
                         for k in 1:length(rows) for i in 0:split-1]
                push!(edges,r[end])
                grid = Rays.disk(edges)
                weights = Rays.pressure_weights(edges,3split)
                old = Rays.isotropic(grid,zeros(length(grid.volume)))
                out = deepcopy(old)
                direct_c = compare===nothing ? nothing : similar(out.power_c)
            end
            length(r)==length(rows)+1 && all(rows[k][5]==r[k+1] && rows[k][6]==bath &&
                rows[k][2:3]==(time,dt) && rows[k][16]==time_lo_s for k in eachindex(rows)) ||
                error("Changed grid or clock")
            field(j) = repeat(getindex.(rows,j);inner=split)
            absorb,scatter = field(8),field(9)
            # Scattering cancels in the energy budget. Isolate the thermal
            # source and the atom/HD group terms from the advected bath.
            if mode==:fixed
                # Diagnostic control with the deposited line term held at
                # its value for the original evolved infrared field.
                source = field(10)+field(11)-bath*absorb
            else
                # At fixed gas state the exact HD term is j_HD - χ_HD E.
                # Use the same total extinction for additive components.
                hd = field(13)-bath*field(14)
                source = mode==:hd ? hd : (field(10)-bath*absorb)+field(15)+hd
                absorb .+= field(14)
            end
            h = C_LIGHT*dt/substeps
            gap = scale = 0.
            iters = 0
            local stats
            for _ in 1:substeps
                stats = scatter_step!(out,old,grid,absorb,scatter,source,h;direct_c)
                iters += stats.iter
                if compare!==nothing
                    compare(step,dt/substeps,now,grid,old,out,absorb,source,h,direct_c,stats)
                end
                for i in eachindex(absorb)
                    gap += abs(Rays.balance(grid,out,absorb,source,h,i))
                    scale += grid.volume[i]*(abs(out.change[i])+
                             h*(abs(source[i])+abs(absorb[i]*out.energy[i])))
                end
                old,out = out,old
            end
            if mode!=:hd
                min(minimum(old.inward),minimum(old.outward)) >= -bath ||
                    error("Negative IR intensity at step $step")
            end
            mean(k) = begin
                cells = (k-1)*split+1:k*split
                sum(i->grid.volume[i]*old.energy[i],cells)/sum(view(grid.volume,cells))
            end
            pressure(k) = begin
                cells = (k-1)*split+1:k*split
                sum(i->Rays.pressure_integral(grid,old,weights,i),cells)/sum(view(grid.volume,cells))
            end
            col = (;step,time,time_lo_s,dt,split,substeps,bath,evolved2=rows[2][7],
                   pressure1=pressure(1),pressure2=pressure(2),pressure3=pressure(3),
                   excess1=mean(1),excess2=mean(2),excess3=mean(3),
                   min_ratio=1+minimum(old.energy)/bath,outer_power=C_LIGHT*old.power_c[end],
                   scatter_depth=stats.q,iters,bound=stats.bound,gap,scale)
            all(isfinite,values(col)) || error("Invalid replay")
            step==1 && println(io,join(keys(col),","))
            println(io,join(values(col),","))
        end
        step>0 && eof(stream) || error("Incomplete input")
    end
end

# Keep all variants on identical gas endpoints. The analyst can compare
# compact summaries and retain the raw sweeps independently.
function replay_family(path,out)
    mkdir(out)
    for (name,n,t,mode) in (("base",1,1,:responsive),("spatial",2,1,:responsive),
                             ("temporal",1,2,:responsive),("both",2,2,:responsive),
                             ("fixed",1,1,:fixed),("hd",1,1,:hd))
        open(joinpath(out,name*".csv"),"w") do io
            replay_ir(path,io;split=n,substeps=t,mode)
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==2 || error("Expected MEDIUM NEW_DIRECTORY")
    replay_family(ARGS...)
end
