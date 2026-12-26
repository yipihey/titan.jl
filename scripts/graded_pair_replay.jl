# Reuse a checked field archive for independent, local H₂ and HD tests.
include("graded_molecules.jl")
include("graded_held.jl")
using HDF5: h5open
using Titan.H2Lines: H2MaterialField
using TOML

function checked_step(lit,root,dir)
    meta = TOML.parsefile(joinpath(dir,"archive.toml"))
    step = meta["step"]
    function verified(name,path)
        Experiment.digest(path)==meta[name] || error("Changed $name file")
        path
    end
    path(i) = joinpath(root,"ck",@sprintf("ck_%09d.h5",i))
    before,cfg = load_checkpoint(verified("initial",path(step-1)))
    st,c = load_checkpoint(verified("endpoint",path(step)))
    stage,d = load_checkpoint(verified("stage",joinpath(dir,"stage.h5")))
    st.step==step==before.step+1 && c==cfg==d && before.r==stage.r==st.r ||
        error("Inconsistent step")
    tables = replay_tables(lit,cfg)
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    L = Experiment.check_layout(st,cfg)
    old = build_old_stage(before,cfg)
    bdf = combine_bdf2_old(before,stage,cfg;bc,old_n=old)
    fields = h5open(verified("held",joinpath(dir,"held.h5")),"r") do io
        map((("mid",0.5,stage,old,GAMMA),("end",1.,st,bdf,C2))) do (label,θ,state,history,weight)
            getdata(k) = read(io,label*"_"*k)
            rows = getdata("rows")
            arrays = map(getdata,("β","J","ortho","ρ","absorbed"))
            size(arrays[1])==size(arrays[2])==(length(tables.model.transitions),st.nz) &&
                all(x->length(x)==st.nz,arrays[3:end]) || error("Wrong field shape")
            field = H2MaterialField(tables,arrays...)
            check = inspect_stage(state,history,cfg,bc,L,weight*st.dt,θ,field)
            check.rows==rows && check.closed || error("Original $label equations differ")
            field
        end
    end
    (;before,stage,st,cfg,bc,L,old,bdf,fields)
end

# Isolate rounding of the two trial abundances. Evaluate the same frozen
# kinetic problem in high precision after rounding, with no changes to
# opacities, transport, shielding or neighbouring states. Scale as in
# inspect_stage so the raw and conditional equations share units.
function rounded_defect(a,b,x0,m0,mid,trial,θ)
    setprecision(BigFloat,256) do
        start = BigFloat.(x0)
        history = m0*start
        r = θ==0.5 ? a : b
        if θ==1.
            mg = a.g*BigFloat.(mid)
            history = mg+B_BDF*(mg-history)
        end
        x = BigFloat.(trial)
        y = θ*x+(1-θ)*start
        rate = channels(merge(r.a,(;h2=y[1],xHD=y[2])),BigFloat;with_hd=true)
        storage = (r.g*x-history-BigFloat(r.h)*r.transport)/r.eval_mass
        terms = storage-r.h*rate
        # Separate evaluation-point rounding from rate arithmetic. Use
        # identical storage throughout and promote the rounded inputs for
        # the middle calculation without recovering any lost bits.
        point = merge(r.a,(;h2=Float64(y[1]),xHD=Float64(y[2])))
        input_only = storage-r.h*channels(point,BigFloat;with_hd=true)
        binary = storage-BigFloat(r.h)*channels(point,Float64;with_hd=true)
        (;rounded_H2=Float64(terms[1]),rounded_HD=Float64(terms[2]),
          point_H2=Float64(input_only[1]),point_HD=Float64(input_only[2]),
          binary_H2=Float64(binary[1]),binary_HD=Float64(binary[2]))
    end
end

function probe_step(saved,out,k)
    (;before,stage,st,cfg,bc,L,old,bdf,fields) = saved
    ids = [I_H2,P.I_HD]
    x0 = before.x_chem[ids,k]
    a = only(paired_stage(stage,old,cfg,bc,L,GAMMA*st.dt,0.5,k:k))
    b = only(paired_stage(st,bdf,cfg,bc,L,C2*st.dt,1.,k:k))
    reference = joint_stages(a,b,old.dm[k],x0,256,1.)
    low = joint_stages(a,b,old.dm[k],x0,128,1.)
    reference.reaction==low.reaction && reference.mid==low.mid && reference.last==low.last ||
        error("Unresolved increments")
    for bits in (256,53)
        solution = bits==256 ? reference : joint_stages(a,b,old.dm[k],x0,bits,1.)
        for (i,species) in enumerate(("H2","HD"))
            flux = st.dt*((1+B_BDF)*GAMMA*a.transport[i]+C2*b.transport[i])/b.g
            row = (;st.step,k,bits,species,x0=x0[i],m0=old.dm[k],m1=b.g,
                    xg=solution.mid[i],x1=solution.last[i],flux,chem=solution.reaction[i],
                    mid_cross=solution.result.tr_cross,end_cross=solution.result.end_cross)
            Experiment.append_row(joinpath(out,"pair.csv"),row)
        end
        mid,final = copy(stage),copy(st)
        mid.x_chem[ids,k] .= solution.mid
        final.x_chem[ids,k] .= solution.last
        combined = combine_bdf2_old(before,mid,cfg;bc,old_n=old)
        for (θ,h,trial,history,field) in ((0.5,GAMMA*st.dt,mid,old,fields[1]),
                                          (1.,C2*st.dt,final,combined,fields[2]))
            # Change only the current stage. Never propagate a neighbour
            # into the next stage or select the smallest residual as a fix.
            offsets = bits==256 ? (-1:1) : (0:0)
            for i in offsets, j in offsets
                test = copy(trial)
                test.x_chem[I_H2,k] = nextfloat(test.x_chem[I_H2,k],i)
                test.x_chem[P.I_HD,k] = nextfloat(test.x_chem[P.I_HD,k],j)
                rounding = rounded_defect(a,b,x0,old.dm[k],solution.mid,test.x_chem[ids,k],θ)
                s = inspect_stage(test,history,cfg,bc,L,h,θ,field)
                peak = maximum(r->abs(r.gas_erg)/r.scale,s.data)
                row = (;st.step,bits,theta=θ,i,j,peak,s.closed,tol=cfg.solver.newton_tol,
                        xH2=test.x_chem[I_H2,k],xHD=test.x_chem[P.I_HD,k],rounding...,s.data[k]...)
                all(isfinite,values(row)) || error("Nonfinite trial")
                Experiment.append_row(joinpath(out,"neighbours.csv"),row)
            end
        end
    end
end

function pair_replay(lit,root,dir,out,shells...)
    saved = checked_step(lit,root,dir)
    indices = parse.(Int,shells)
    !isempty(indices) && allunique(indices) && all(k->1<k<saved.st.nz,indices) ||
        error("Provide distinct interior shell indices")
    mkdir(out)
    for k in indices
        probe_step(saved,out,k)
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && pair_replay(ARGS...)
