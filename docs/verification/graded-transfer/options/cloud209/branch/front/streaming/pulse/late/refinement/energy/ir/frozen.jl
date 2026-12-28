# Reevaluate the IR flux equation on a fixed checkpoint, without advancing it.
include(abspath("scripts/graded_front.jl"))
using Titan.Constants: C_LIGHT
using Titan.Residuals: idx_F, _face_tie, vefq

function probe(lit,root,out)
    replay_tables(lit,root)
    (;cfg,bc) = Experiment.restore(root)
    mkdir(out)
    for step in (4915,4916,5085,5087,5089,5091,5093,5095,5100,5110)
        st,c = load_checkpoint(joinpath(root,"ck",@sprintf("ck_%09d.h5",step)))
        @assert c==cfg && st.step==step
        L = Experiment.check_layout(st,cfg)
        old = build_old_stage(st,cfg)
        k = step>=5085 ? 121 : 120
        j = k+1
        duration = 55773.48577779244
        for n in (1,2,4,8,16,32,64,128,256,512,1024)
            h = C2*duration/n
            snap = _line_snapshot(st,old,cfg,bc,L,h,1.,nothing)
            w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
            @assert snap[:ir_match].valid && snap[:ir_shift] !== nothing
            tie = _face_tie(w,1,j,cfg.radiation)
            fl,fr = w.f_edd[1,k],w.f_edd[1,j]
            q = vefq(fl,fr,w.rθ[k],w.rθ[j],w.rθ[j+1],true)
            A = w.Aθ[j]
            pl = A*C_LIGHT*fl*w.Eθ[1,k]/q
            pr = A*C_LIGHT*q*fr*w.Eθ[1,j]
            drag = (w.dmθ[k]+w.dmθ[j])/2*w.avchi[1,j]*w.Fθ[1,j]
            flux = A*w.Fθ[1,j]
            ray = snap[:ir_power_c][j]*C_LIGHT
            lab = snap[:ir_sweep].power_c[j]*C_LIGHT
            eq = snap[:residual][k*L.neqn+idx_F(L,1)]*C_LIGHT
            terms = (1-tie)*(pr-pl+drag)+tie*(lab-ray)
            gap = eq-terms
            @assert abs(gap)<=32eps()*maximum(abs,(pr,pl,drag,lab,ray))
            row = (;step,k,n,h,tie,fl,fr,pl,pr,drag,flux,lab,ray,eq,gap,
                light=(st.r[j]-st.r[k])/C_LIGHT,
                shift_l=snap[:ir_shift][k],shift_r=snap[:ir_shift][j],
                gain_l=snap[:ir_match].gains[k],gain_r=snap[:ir_match].gains[j])
            Experiment.append_row(joinpath(out,"frozen.csv"),row)
        end
    end
end
probe(ARGS...)
