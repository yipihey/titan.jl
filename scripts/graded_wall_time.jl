# Use TR stage states recovered by graded_wall_stages.jl, never as restart inputs.
include("graded_wall_stages.jl")
include("graded_kinetic.jl")
using Titan.Gravity: binding_quadratic
using Titan.Trbdf2: _cb

function powers(st,old,cfg,bc,L,h,theta)
    _line_snapshot(st,old,cfg,bc,L,h,theta,nothing)
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    w.rθ==st.r && w.ur==w.uθ || error("Fixed mesh required")
    return [kinetic_power(w,k) for k in 1:6],copy(w.dmn)
end

function temporal(out,a,s,b,cfg,bc)
    a.step+1==b.step && a.r==s.r==b.r && a.u[1]==s.u[1]==b.u[1]==0 ||
        error("Invalid regular centre")
    L = Experiment.check_layout(a,cfg)
    old = build_old_stage(a,cfg)
    mid = combine_bdf2_old(a,s,cfg;bc,old_n=old)
    t,mg = powers(s,old,cfg,bc,L,GAMMA*b.dt,0.5)
    e,mb = powers(b,mid,cfg,bc,L,C2*b.dt,1.)
    wt = 1+B_BDF
    for k in 1:6
        # Minus the gas residual's time term, integrated over each stage.
        faces = max(2,k):k+1
        tr = -wt*(mg[k]-old.dm[k])/16 * sum((s.u[j]-a.u[j])^2 for j in faces)
        bdf = mid.dm[k]/4 * sum((b.u[j]-mid.u[j])^2 for j in faces)
        history = stable = turbulent = 0.
        for j in faces
            dual(m) = (m[j-1]+m[j])/2
            Mn,Mg,Ms = dual(old.dm),dual(mg),dual(mid.dm)
            history += (_cb(Mg*s.u[j]^2,Mn*a.u[j]^2)-Ms*mid.u[j]^2)/4
            stable -= B_BDF*wt*(Mn*Mg/Ms)*(s.u[j]-a.u[j])^2/4
            turbulent += (_cb(Mg*s.w[j]^2,Mn*a.w[j]^2)-Ms*mid.w[j]^2)/2
        end
        binding = -B_BDF*wt*binding_quadratic(k,a.r,s.m,a.m,(s.rho[k]-a.rho[k])*old.dV[k])
        # kstar combines kinetic, turbulent and binding history corrections.
        discrepancy = -mid.kstar[k]-(history+turbulent+binding)
        quadrature(key) = b.dt*(wt*GAMMA*t[k][key]+C2*e[k][key])
        row = (;step=b.step,k,dt=b.dt,tr,bdf,history,stable,turbulent,binding,discrepancy,
               temporal=tr+bdf+history,spatial=quadrature(:kinetic),
               compression=quadrature(:compression),mass=mb[k])
        all(isfinite,values(row)) || error("Nonfinite diagnostic")
        Experiment.append_row(joinpath(out,"budget.csv"),row)
    end
end

function analyze(lit,root,stages,out)
    replay_tables(lit,root)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    cfg.hydro.compatible_gravity_work && cfg.convection.enabled || error("Missing controls")
    mkdir(out)
    for row in readlines(joinpath(stages,"inputs.csv"))[2:end]
        key,ha,hb,hs = split(row,',')
        step = parse(Int,key)
        function load(file,hash)
            st,c = load_checkpoint(file)
            Experiment.digest(file)==hash && c==cfg || error("Different input")
            st
        end
        a,b = (load(joinpath(root,"ck",@sprintf("ck_%09d.h5",i)),hash)
               for (i,hash) in ((step-1,ha),(step,hb)))
        s = load(joinpath(stages,"tr-$step.h5"),hs)
        b.step==step || error("Wrong endpoint")
        temporal(out,a,s,b,cfg,bc)
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && analyze(ARGS...)
