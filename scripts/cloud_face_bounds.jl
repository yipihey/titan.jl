# Compare the centre-spacing slope with the bounded face used by the trial.
# Each input is one accepted state. These are not Newton or stage samples.
using Titan
using Titan.MeshMotion: vanleer_slope, vanleer_face
using Titan.Residuals: build_old_stage

function check_faces(st, name, rows)
    n, r = st.nz, st.r
    rc = [(r[k]+r[k+1])/2 for k in 1:n]
    outside = negative = 0
    worst = 0.
    for q in rows, j in 2:n
        u = st.u[j]
        k = u >= 0 ? j-1 : j
        raw = q[k] + vanleer_slope(q,rc,k,n)*(r[j]-rc[k])
        bounded = vanleer_face(q,r,rc,u,j,n)
        lo, hi = minmax(q[j-1],q[j])
        isfinite(raw) && bounded == clamp(raw,lo,hi) || error("Face mismatch at $j")
        outside += raw != bounded
        negative += raw < 0 && lo >= 0
        if raw != bounded
            worst = max(worst,abs(raw-bounded)/max(abs(lo),abs(hi)))
        end
    end
    println(join((st.step,name,length(rows)*(n-1),outside,negative,worst),','))
end

function audit(paths)
    println("step,field,faces,outside,new_negative,max_correction_over_pair_peak")
    for path in paths
        st,cfg = load_checkpoint(path)
        cfg.mesh.mode === :eulerian || error("Fixed grid required")
        check_faces(st,"rho",(st.rho,))
        check_faces(st,"specific_energy",(build_old_stage(st,cfg).e_int,))
        check_faces(st,"chemistry",eachrow(st.x_chem))
        check_faces(st,"nuclides",eachrow(st.Y_nuc))
        check_faces(st,"radiation",eachrow(st.E))
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && audit(ARGS)
