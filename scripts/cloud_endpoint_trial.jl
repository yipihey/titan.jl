# Process-local experiment for cloud_retry_trace.jl. One solver, one
# thread. Retain a cold fallback whenever the shared band changed the
# state or the choice of combined material and radiation equations.
const accepted_cross = Ref(false)
const changed_rows = Ref(false)
const cross_lift = Ref(false)
const lowest_ir = Ref{Union{Nothing,NamedTuple}}(nothing)

function endpoint_newton(body)
    saved = "cross_stage_band = true"
    update = "nk.n_band_reuse += 1"
    lift = "did_wake_lift = true"
    count(saved,body)==count(update,body)==1 && count(lift,body)==2 || error("Changed solver")
    replace(exit_hooks(body),
        saved=>saved*"\n        Main.changed_rows[] = rad_therm_solve != compute_scales(st,cfg;dt).rad_therm",
        update=>update*"\n                        cross_stage_band && (Main.accepted_cross[] = true)",
        lift=>lift*"\n                    cross_stage_band && (Main.cross_lift[] = true)")
end

function fresh_endpoint()
    accepted_cross[] = changed_rows[] = cross_lift[] = false
end

function fallback_needed(step)
    retry = accepted_cross[] || changed_rows[] || cross_lift[]
    Experiment.append_row(joinpath(dirname(tracefile[]),"fallback.csv"),
        (;step,solve=solve_number[],accepted_cross=accepted_cross[],changed_rows=changed_rows[],
          cross_lift=cross_lift[],retry))
    retry
end

function source_function(root,path,name)
    file = joinpath(pkgdir(Titan),"src",path)
    Experiment.digest(file)==Experiment.digest(joinpath(root,"source","src",path)) ||
        error("Source differs from archived solver")
    src = read(file,String)
    pos = first(findfirst("function "*name*"(",src))
    file,src[pos:last(findnext("\nend\n",src,pos))]
end

function observe_mean(k,J,shift)
    row = (;k,J,shift,mean=J+shift)
    if k==1 || row.mean < lowest_ir[].mean || !isfinite(row.mean) || !(0<J<Inf)
        lowest_ir[] = row
    end
end

function observe_ir(st,sink,dt,theta,status)
    row = lowest_ir[]
    row===nothing && error("Missing angular evaluation")
    bad = isnothing(sink[:ir_shift])
    bad == !(0<row.J<Inf && 0<row.mean<Inf) || error("Inconsistent angular shift")
    Experiment.append_row(joinpath(dirname(tracefile[]),"infrared.csv"),
        (;step=st.step+1,solve=solve_number[],dt,theta,row...,bad,converged=status.converged,
          energy=st.E[1,row.k],low=st.ir_lo[row.k]))
end

function endpoint_stage(body)
    finish = "status = _finish_ir!(status,st,old,sink,L,dt,θ)"
    count(finish,body)==1 || error("Changed IR finish")
    replace(body,finish=>finish*"\n            Main.observe_ir(st,sink,dt,θ,status)")
end

function install_endpoint_trial(root)
    @assert Threads.nthreads()==1
    file,body = source_function(root,"radiation/TimeRays.jl","split_streaming!")
    guard = "0 < J < Inf && 0 < J+shift[k] < Inf || return nothing"
    count(guard,body)==1 || error("Changed angular test")
    Base.include_string(Titan.TimeRays,replace(body,
        guard=>"Main.observe_mean(k,J,shift[k])\n        "*guard),file)
    file,body = source_function(root,"solver/Trbdf2.jl","advance_step!")
    start = "allow_csr = (res1.niters <= 10 && res1.ncauchy == 0)"
    guard = "if !res2.converged && allow_csr"
    count(start,body)==count(guard,body)==1 || error("Changed fallback")
    Base.include_string(Titan.Trbdf2,replace(body,
        start=>"Main.fresh_endpoint()\n                        "*start,
        guard=>guard*" && Main.fallback_needed(st_n.step+1)"),file)
end
