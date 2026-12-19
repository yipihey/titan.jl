# Sensitivity of the accepted solution to the existing local thermal
# proposal. Every stage starts independently from its saved endpoint.
include("central_energy.jl")
using Titan.Trbdf2: _thermal_proposal!, _group_slope

# Probe the two closest normalized representations across the boundary
# between adjacent high words. Each evaluation changes only one energy.
function boundary(path,measure,st,proposal,id,L)
    x = copy(st)
    for k in 19:26, g in 1:2
        a,b = minmax(st.E[g,k],proposal.E[g,k])
        nextfloat(a)==b || continue
        for (high,tail) in ((a,(b-a)/2),(b,(a-b)/2))
            low = high+tail==high ? tail : sign(tail)*prevfloat(abs(tail))
            @assert high+low==high
            x.E[g,k],x.E_lo[g,k] = high,low
            s = measure(x)
            w = _resid_ws(Float64,x.nz,L.ng,L.ns,x.nnuc)
            Experiment.append_row(path,(;id...,k,g,high,low,gain=s[:gain][g,k],
                transport=s[:transport][g,k],line_gain=-w.Λ_line[g,k]*w.dVn[k]))
        end
        x.E[g,k],x.E_lo[g,k] = st.E[g,k],st.E_lo[g,k]
    end
    @assert isequal(x,st)
end

function exchange(io,summary,mode,n,i,j,st,old,cfg,bc,L,h,θ,weight,anchor,lines,idx;
                  pairs=boundary)
    measure(x) = _line_snapshot(x,old,cfg,bc,L,h,θ,nothing)
    base = measure(st)
    tol = cfg.solver.newton_tol
    combined = base[:rad_therm]
    mask = trues(length(base[:residual]))
    row(k,g) = (k-1)*L.neqn+idx_E(L,g)
    for k in 1:st.nz, g in 1:2
        mask[row(k,g)] = !combined[k]
    end
    @assert size(st.E_lo,1)>=2 && all(combined[19:24])
    for (method,count) in (("continuum",1),("lines",2))
        trial = copy(st)
        s = base
        change = 0.
        for pass in (method=="lines" ? 1 : 0):count
            if pass>0
                step = _thermal_proposal!(trial,L,h,θ,s[:residual],s[:dm],s[:cs],s[:kap_E],
                    combined,mask,tol,(tol-change)/(1+change);
                    line_slope=method=="lines" ? s[:line_slope] : nothing)
                change += (1+change)*step
                s = measure(trial)
            end
            w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
            @assert combined==s[:rad_therm] && change<=tol && w.En==trial.E && w.E_lo==trial.E_lo
            @assert w.dmθ==s[:dm] && w.dVn==w.dVθ && trial.r==st.r && trial.T==st.T
            id = (;n,i,j,method=pass==0 ? "accepted" : method,pass)
            gas_error = total_error = total_shift = 0.
            for k in 1:st.nz
                off = (k-1)*L.neqn
                power = sum(s[:residual][row(k,g)] for g in 1:L.ng)
                line,actual = lines[(idx,j,k)]
                temperature = s[:residual][off+L.it]+line
                total = combined[k] ? temperature : temperature+power
                scale = h/(s[:dm][k]*s[:cs][k]^2)
                gas_error = max(gas_error,abs(total-power)*scale)
                total_error = max(total_error,abs(total)*scale)
                if combined[k]
                    total_shift = max(total_shift,abs(temperature-actual)*scale)
                end
                k in 19:26 || continue
                for g in 1:L.ng
                    volume = w.dVn[k]
                    gain = s[:gain][g,k]
                    transport = s[:transport][g,k]
                    residual = s[:residual][row(k,g)]
                    @assert gain-transport==residual
                    continuum = _group_slope(volume/h,θ,s[:dm][k],s[:kap_E][g,k])
                    atomic = -θ*volume*s[:line_slope][g,k]
                    data = (;id...,k,g,combined=Int(combined[k]),gain,transport,residual,
                        high=trial.E[g,k],low=trial.E_lo[g,k],ulp=eps(trial.E[g,k]),
                        continuum,atomic,line_gain=-w.Λ_line[g,k]*volume)
                    position(io)==0 && println(io,join(keys(data),','))
                    println(io,join(values(data),','))
                end
            end
            gross(gs) = sum(abs(s[:residual][row(k,g)]) for k in 1:st.nz, g in gs)
            Experiment.append_row(summary,(;id...,h,weight,change,gas_error,total_error,total_shift,
                ir=gross(1:1),optical=gross(2:2),other=gross(3:L.ng)))
            if method=="continuum" && pass==1
                pairs(joinpath(dirname(summary),"boundary.csv"),measure,st,trial,(;n,i,j),L)
            end
        end
    end
end

function probe(lit,root,trial,out;pairs=boundary)
    pin = joinpath(root,"pin","prefix.sha256")
    b,cfg,bc = verified_replay_context(root,pin,1651:1652)
    a = archived_cloud_state(root,cfg,1651)
    replay_tables(lit,cfg)
    @assert cfg.solver.correct_thermal_groups && cfg.radiation.compensated_exchange
    mkdir(out)
    open(joinpath(out,"response.csv"),"w") do io
        for n in (1,2,4)
            dir = joinpath(trial,"n$n")
            s = series(io,trial,"cloud",n,a,cfg,bc;dir,flux=joinpath(out,"summary.csv"),observe=exchange,pairs)
            @assert _clock(s)==_clock(b) && (n!=1 || isequal(s,b))
        end
    end
    verify_cloud_inputs(root,pin,1651:1652)
end

if abspath(PROGRAM_FILE)==@__FILE__
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    observe_energy()
    Base.invokelatest(probe,ARGS...)
end
