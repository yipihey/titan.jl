# Diagnose convection coverage in the production restart test with its exact fixture.
# Set TITAN_GATES_ONLY=probe to load the helpers without running the test sets.
get(ENV,"TITAN_GATES_ONLY","") == "probe" || error("Set TITAN_GATES_ONLY=probe")
include(joinpath(dirname(Base.active_project()), "test", "test_production_gates.jl"))

function probe(path,nz,steps)
    st,cfg,bc = _state_abn02(;nz)
    L = EqLayout(cfg)
    nk = NKWorkspace(L.neqn, nz+1; max_gmres=cfg.solver.gmres_max_iter)
    open(path,"w") do io
        println(io,"nz,step,time_s,face,r_cm,w_cm_s,sup,drive_cm_s2,flux")
        for step in 0:steps
            if step > 0
                advance_step!(st,nk,cfg,bc,L).ok || error("Step $step failed")
            end
            d = Titan.Trbdf2._line_snapshot(st,build_old_stage(st,cfg),cfg,bc,L,st.dt_next,1.,nothing)
            ws = Titan.Residuals._resid_ws(Float64,nz,L.ng,L.ns,st.nnuc)
            ws.wθ == st.w && ws.F_conv == d[:F_conv] || error("Invalid snapshot")
            for j in 2:nz
                sup = ws.sup_if[j]
                drive = ws.a_if[j]^2 * sup / ws.ell_if[j]
                println(io,join((nz,step,st.time,j-1,st.r[j],st.w[j],sup,drive,ws.F_conv[j]),','))
            end
            step in (0,1,25,50) && println((;nz,step,time=st.time,mw=maximum(abs,st.w),maxS=maximum(ws.sup_if[2:nz])))
            flush(stdout)
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    out = mkdir(only(ARGS))
    for nz in (6,24)
        probe(joinpath(out,"$nz.csv"),nz,50)
    end
end
