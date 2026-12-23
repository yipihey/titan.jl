# Instantaneous H₂ inventory terms at checkpoint endpoints, without a step solve.
include("graded_increment.jl")

function peak_rows(root)
    header,rows... = readlines(joinpath(root,"step_errors.csv"))
    keys = split(header,',')
    peaks = Dict{Int,Dict{String,String}}()
    for line in rows
        r = Dict(zip(keys,split(line,',')))
        get(r,"accepted","")=="true" && r["family"]=="x" && r["component"]==string(I_H2) || continue
        peaks[parse(Int,r["step"])] = r
    end
    peaks
end

function check_increment(r,old,peak)
    x0,xg,x1 = (parse(Float64,peak[k]) for k in ("before","mid","after"))
    old.x==x0 && r.x==x1 || error("Peak does not match checkpoints")
    # Subtract xg times the mass equation from the tracer equation.
    # The unknown gamma-stage shell mass cancels exactly.
    history = (r.g-r.h*r.dm)*xg+B_BDF*old.mass*(xg-x0)
    linear = linear_stage(r,history,1.)
    half = linear_stage(r,history,0.5)
    function solve(bits)
        setprecision(BigFloat,bits) do
            mx = (BigFloat(r.g)-BigFloat(r.h)*r.dm)*xg +
                 BigFloat(B_BDF)*old.mass*(BigFloat(xg)-x0)
            advance_fraction(r,mx,BigFloat(x0))
        end
    end
    a,b = solve(128),solve(256)
    Float64(a.q)==Float64(b.q) || error("Unresolved increment")
    (;x0,xg,h=r.h,raw=linear.raw,q=Float64(b.q),linear=linear.q,half=half.q,
      shift_ulp=Float64(b.shift),slope=Float64(b.derivative),residual=Float64(b.error_q))
end

function endpoints(lit,root,out,start,stop,lo,hi)
    replay_tables(lit,root)
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    shells = parse(Int,lo):parse(Int,hi)
    peaks = peak_rows(root)
    previous = Dict{Int,NamedTuple}()
    mkdir(out)
    for step in parse(Int,start):parse(Int,stop)
        path = joinpath(root,"ck",@sprintf("ck_%09d.h5",step))
        sha = Experiment.digest(path)
        st,cfg = load_checkpoint(path)
        st.step==step && cfg.mesh.mode===:eulerian && cfg.mesh.geometry===:spherical &&
            1<first(shells)<=last(shells)<st.nz || error("Expected fixed interior shells")
        L = Experiment.check_layout(st,cfg)
        # θ=1 gives the stored endpoint for all instantaneous fluxes and
        # sources. No storage residual from this artificial old state is used.
        empty!(inputs)
        sink = _line_snapshot(st,build_old_stage(st,cfg),cfg,bc,L,C2*st.dt,1.,nothing)
        w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
        w.dmθ==sink[:dm] && w.xθ==sink[:h2_x] && w.D_if==sink[:D_if] &&
            w.dx_dt[I_H2,:]==sink[:dxH2_dt] || error("Stale workspace")
        terms = tracer_terms(w,st,L,sink[:residual],shells,I_H2)
        for (k,t) in zip(shells,terms)
            x = st.x_chem[I_H2,k]
            t.g==w.dmθ[k] && x==w.xθ[I_H2,k] || error("Wrong evaluation point")
            row = (;step,k,dt=st.dt,rho=st.rho[k],T=st.T[k],x,mass=t.g,
                    mass_rate=t.dm,adv=t.adv,mix=t.mix,chem=t.chem,
                    nH=sink[:nH_tot][k],sink[:h2_sources][k]...)
            all(isfinite,values(row)) || error("Nonfinite rate")
            Experiment.append_row(joinpath(out,"endpoint.csv"),(;row...,sha))
            if haskey(previous,k) && haskey(peaks,step) && parse(Int,peaks[step]["k"])==k
                peak = peaks[step]
                parse(Float64,peak["dt_s"])==st.dt || error("Different step duration")
                a = inputs[(st.rho[k],st.T[k])]
                a.h2==x && channels(a,Float64).rates==sink[:h2_sources][k] || error("Source mismatch")
                r = (;t...,a,x,h=C2*st.dt,θ=1.,eval_mass=t.g)
                values_q = check_increment(r,previous[k],peak)
                Experiment.append_row(joinpath(out,"increments.csv"),(;step,k,values_q...))
            end
            previous[k] = row
        end
        sha==Experiment.digest(path) || error("Checkpoint changed")
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && endpoints(ARGS...)
