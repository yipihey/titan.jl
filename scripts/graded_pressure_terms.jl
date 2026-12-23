# Resolve the gas and turbulent pressure drops in the original solver.
include("experiment.jl")
include("replay_tables.jl")
using Titan
using Titan.Residuals: build_old_stage, eval_eos, state_lyman_cols, NNUC_NS
using Titan.MeshMotion: face_area
using Printf: @sprintf

# Average the pressure changes over all 24 orders of replacing outer
# shell inputs with inner shell inputs. Each mixed state is evaluated once.
function split_drop(p,bit)
    sum((p[mask|bit]-p[mask]) / (4*binomial(3,count_ones(mask)))
        for mask in 0:15 if mask & bit == 0)
end

function pressure_terms(st,cfg,cols,old,k)
    i = k+1
    p,t = old.p_gas,old.P_turb
    scale = face_area(st.r[i],true)/((old.dm[k]+old.dm[i])/2)
    total = scale*((p[k]+t[k])-(p[i]+t[i]))
    turbulent = scale*(t[k]-t[i])
    gas = scale*(p[k]-p[i])
    function mixed(mask)
        side(bit) = mask & bit == 0 ? i : k
        c,g = side(4),side(8)
        H,He1,He2 = map(col->isnothing(col) ? nothing : col[g],cols)
        first(eval_eos(st.rho[side(1)],st.T[side(2)],cfg;
            Y_nuc=view(st.Y_nuc,:,c),x_chem=view(st.x_chem,:,c),
            E_g=view(st.E,:,g),dr=st.r[g+1]-st.r[g],
            N_col_H=H,N_col_He1=He1,N_col_He2=He2))
    end
    values = Dict(mask=>mixed(mask) for mask in 0:15)
    values[0]==p[i] && values[15]==p[k] || error("Native pressure mismatch")
    density,temperature,composition,field = map(bit->scale*split_drop(values,bit),(1,2,4,8))
    (;radius=st.r[i],total,turbulent,gas,density,temperature,composition,field)
end

function analyze(lit,root,out)
    replay_tables(lit,root)
    cfg = Titan.load_config(joinpath(root,"config.toml"))
    ispath(out) && error("Choose a new output file")
    initial,_ = load_checkpoint(joinpath(root,"ck","ck_000000000.h5"))
    n,steps = Dict(137=>(2,(635,636,642,643,651,652)),209=>(4,(643,644,653,654,666,667)))[initial.nz]
    for step in steps
        path = joinpath(root,"ck",@sprintf("ck_%09d.h5",step))
        st,c = load_checkpoint(path)
        c==cfg && st.step==step && st.nz==65+36*n || error("Unexpected checkpoint")
        sha = Experiment.digest(path)
        old = build_old_stage(st,cfg)
        st.nnuc==NNUC_NS || error("Expected full nuclear composition")
        cols = state_lyman_cols(st,cfg)
        for face in 1:8
            terms = pressure_terms(st,cfg,cols,old,n*face)
            all(isfinite,values(terms)) || error("Nonfinite pressure")
            Experiment.append_row(out,(;nz=st.nz,step,face,sha,terms...))
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && analyze(ARGS...)
