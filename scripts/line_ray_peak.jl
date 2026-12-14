# Maximum absolute line depth on the H2 formal solver's own velocity
# grid. Reconstruct the signed optical depth of both legs, with the
# same Doppler shifts, mean path lengths and six-width profile cutoff.
include("line_depths.jl")
using Titan.H2Lines: _grid, _rays

function ray_peak(α,rays,grid)
    candidates = @NamedTuple{bound::Float64,i::Int,line::Int}[]
    for (i,ray) in enumerate(rays), line in axes(α,1)
        # Both legs have equal path and peak Gaussian. The sum of the
        # magnitudes bounds every frequency, including population inversions.
        bound = 2sum(abs(α[line,k])*ray.path[k]/(sqrt(π)*grid.widths[k])
                     for k in ray.first:length(ray.path))
        isfinite(bound) || error("Invalid line bound")
        push!(candidates,(;bound,i,line))
    end
    sort!(candidates;by=x->x.bound,rev=true)
    best = nothing
    examined = 0
    above = Set{Int}()
    for (;bound,i,line) in candidates
        # Also count all lines possibly reaching unity, even after
        # determining which bin is the largest.
        if best!==nothing && bound<min(1.,abs(best.tau))
            break
        end
        examined += 1
        ray = rays[i]
        for v in grid.v
            tau = 0.
            for leg in (-1,1), k in ray.first:length(ray.path)
                x = (v-leg*ray.shift[k])/grid.widths[k]
                if abs(x)<6
                    tau += α[line,k]*ray.path[k]*exp(-x*x)/(sqrt(π)*grid.widths[k])
                end
            end
            isfinite(tau) || error("Nonfinite optical depth")
            tau>=1 && push!(above,line)
            if best===nothing || abs(tau)>abs(best.tau)
                best = (;line,ray=i,first_shell=ray.first,velocity_cm_s=v,tau)
            end
        end
    end
    (;best...,above_one=length(above),examined,rays=length(rays),bins=length(grid.v))
end

function peak_series(root,out,dir,first_step,last_step,orders)
    final,cfg,_ = Experiment.restore(dir)
    0<=first_step<=last_step<=final.step || error("Expected saved interval")
    tables = Experiment.H2Inputs.load(root)
    mkdir(out)
    for step in first_step:last_step
        path = joinpath(dir,"ck","ck_"*lpad(step,9,'0')*".h5")
        digest = Experiment.digest(path)
        st,c = load_checkpoint(path)
        c==cfg && st.step==step && Experiment.digest(path)==digest || error("Changed checkpoint")
        (;r,u,coeff) = line_inputs(st,cfg,tables)
        for order in orders
            order>0 || error("Invalid angular order")
            samples = 2order
            result = ray_peak(coeff.α,_rays(r,u,order),_grid(st.T,u,samples))
            Experiment.append_row(joinpath(out,"peaks.csv"),(;step,order,samples,result...,sha256=digest))
        end
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)>=6 || error("Expected TABLES OUTPUT RUN FIRST LAST ORDER...")
    peak_series(ARGS[1:3]...,parse.(Int,ARGS[4:5])...,parse.(Int,ARGS[6:end]))
end
