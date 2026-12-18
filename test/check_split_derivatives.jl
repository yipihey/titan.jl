# Verify the fixed-reference EOS at every archived shell, including
# independent derivatives of chemical and nuclear abundances.
include("check_hot_thermo.jl")
using ForwardDiff
using Titan.Residuals: I_P, I_D

function derivatives(st,cfg,k,cols,solver)
    H,He,ion = cols
    y = view(st.Y_nuc,:,k)
    x = view(st.x_chem,:,k)
    function evaluate(scale)
        S = eltype(scale)
        Y,X = S.(y),S.(x)
        Y[I_P] *= scale[3]
        Y[I_D] *= scale[4]
        for (j,i) in enumerate((I_HP,I_H2,I_DP,I_HD))
            X[i] *= scale[4+j]
        end
        p,e,cs,_ = solver(st.rho[k]*scale[1],st.T[k]*scale[2],cfg;
            Y_nuc=Y,x_chem=X,E_g=S.(view(st.E,:,k)),dr=st.r[k+1]-st.r[k],
            N_col_H=S(H[k]),N_col_He1=S(He[k]),N_col_He2=S(ion[k]))
        [p,e,cs]
    end
    x0 = ones(8)
    evaluate(x0),ForwardDiff.jacobian(evaluate,x0)
end

function reference_test(lit,root,out)
    pin = joinpath(root,"pin","prefix.sha256")
    _,cfg,_ = verified_replay_context(root,pin,623:627)
    replay_tables(lit,root)
    ref = BigFloat(E0_H)*cfg.microphysics.x_primordial/M_H
    for step in 623:627
        st = archived_cloud_state(root,cfg,step)
        cols = state_lyman_cols(st,cfg)
        errors = zeros(st.nz,9)
        for k in 1:st.nz
            x,A = derivatives(st,cfg,k,cols,_eval_eos_cr)
            y,B = derivatives(st,cfg,k,cols,Titan.Residuals._fixed_zero_probe)
            @assert x[[1,3]]==y[[1,3]] && A[[1,3],:]==B[[1,3],:]
            errors[k,1] = abs(y[2]+ref-x[2])
            errors[k,2:end] .= abs.(A[2,:].-B[2,:])
        end
        @assert all(isfinite,errors)
        for (j,field) in enumerate(("energy","rho","T","Yp","Yd","Hp","H2","Dp","HD"))
            peak,k = findmax(view(errors,:,j))
            Experiment.append_row(out,(;step,field,k,peak,relative_to_offset=peak/Float64(abs(ref))))
        end
    end
    verify_cloud_inputs(root,pin,623:627)
end

@assert Threads.nthreads()==BLAS.get_num_threads()==1
define_reference()
Base.invokelatest(reference_test,ARGS...)
