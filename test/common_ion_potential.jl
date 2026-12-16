# Sensitivity to replacing the trace screening convention by the
# reaction derivatives of the existing full Helmholtz EOS. Local only.
include("finite_ion_stage.jl")

function common_constants(x,y,ref,model)
    h,e,m,p,D,dp,hd,he,i,j,T,hm,mp=y
    # f_total eliminates electrons. Evaluate log activities with the
    # same charge-neutral ne off the constraint surface as well.
    ne=p+i+2j+mp+dp-hm
    ne>0 || error("Nonpositive electron density")
    d=(;nH=h,ne,nH2=m,nHp=p,nHe=he,nHep=i,nHepp=j,nD=D,nDp=dp,nHD=hd,x.d.nH_tot)
    test=(;T,d,ions=(nHm=hm,nH2p=mp))
    eq=adjusted_constants(model,T,m,h,p,he,i,j,ne)
    mu=ForwardDiff.gradient(reaction_potential(test,ref,model),zero(SVector{6,eltype(y)}))
    # Signs follow the definitions of K: molecule dissociation and
    # atomic ionization. The atomic solver uses differences in dμ.
    a,b,c,l,f,g=mu-kinetic_affinity(test,eq)
    u=eq.dμ
    shifted=(u[1],u[2]-b,u[3],u[4]-f-g,u[5]-g,u[6],u[7])
    corrected=merge(eq,(lnK_H2=eq.lnK_H2+a,lnK_H2_noexp=eq.lnK_H2_noexp+a,
        lnK_H=eq.lnK_H-b,lnK_H_noexp=eq.lnK_H_noexp-b,lnK_H1_noexp=eq.lnK_H1_noexp-b,
        lnK_Hm=eq.lnK_Hm+c,lnK_Hm_noexp=eq.lnK_Hm_noexp+c,lnK_Hm1_noexp=eq.lnK_Hm1_noexp+c,
        lnK_H2p=eq.lnK_H2p+l,lnK_H2p_noexp=eq.lnK_H2p_noexp+l,
        lnK_He1=eq.lnK_He1-f,lnK_He1_noexp=eq.lnK_He1_noexp-f,lnK_He1_1_noexp=eq.lnK_He1_1_noexp-f,
        lnK_He2=eq.lnK_He2-g,lnK_He2_noexp=eq.lnK_He2_noexp-g,lnK_He2_1_noexp=eq.lnK_He2_1_noexp-g,
        dμ=shifted))
    corrected
end

function material(x,cols,prior,ref,model,y,eq=common_constants(x,y,ref,model))
    r=thermal_stage(x,cols,prior,ref,y,t->excitation(t,model),(_...)->eq)
    # Bring the ion densities used by the EOS derivatives into the
    # same solve as the ion densities returned by the rate equations.
    a=log(y[12]/r.ions.nHm)
    b=log(y[13]/r.ions.nH2p)
    (;r...,raw=SVector(r.raw...,a,b),defects=SVector(r.defects...,a,b),eq,
      trial_hm=y[12],trial_mp=y[13])
end

function consistency(series,levels,thermal,out;response=material,coordinates=identity,
                     potential=reaction_potential,diagnostics=(_->NamedTuple()))
    mkdir(out)
    models=spectra(levels)
    targets=readlines(joinpath(IONS,"equilibrium/targets.csv"))[2:end]
    eqrows=readlines(joinpath(IONS,"equilibrium/equilibrium.csv"))[2:end]
    data=readlines(thermal)[2:end]
    @assert length(data)==910
    prior=(nHm=0.,nH2p=0.)
    cols=zeros(3)
    replay(series) do n,k,x,trace
        n>=279 || return
        k==100 && fill!(cols,0.)
        d=x.d
        columns=Tuple(cols)
        cols .+= x.interval[3] .* (d.nH,d.nHe,d.nHep)
        k<=13 || return
        values=split(targets[100*(n-279)+k],',')
        @assert (n,k)==Tuple(parse.(Int,values[1:2]))
        u,p,nn=parse.(Float64,values[[6,7,19]])
        ref=(;u,nn)
        Cell.validate(x,columns,prior,64eps())
        for j in 2:5
            model=models[j]
            cells=split(data[65*(n-279)+5*(13-k)+j],',')
            @assert (n,k,model.name)==(parse(Int,cells[1]),parse(Int,cells[2]),Symbol(cells[3]))
            y=SVector{13}(parse.(Float64,cells[[10,11,12,13,16,17,18,19,20,21,7,14,15]]))
            f(z)=response(x,columns,prior,ref,model,z)
            try
                r=MI.invert(f,coordinates(y),64eps())
                z=r.d
                err=flux_error(merge(x,(;r.T)),prior,r,(_...)->r.eq)
                mu=ForwardDiff.gradient(potential(r,ref,model),zero(SVector{6,Float64}))
                delta=maximum(abs,mu-kinetic_affinity(r,r.eq))
                row=(;step=n,k,case=model.name,T0=x.T,p0=p,u0=u,r.T,r.pressure,r.energy,
                     h=z.nH,e=z.ne,m=z.nH2,p=z.nHp,hm=r.ions.nHm,mp=r.ions.nH2p,
                     z.nD,z.nDp,z.nHD,z.nHe,z.nHep,z.nHepp,r.extra,r.iter,
                     err=maximum(abs,r.defects),err...,delta,r.trial_hm,r.trial_mp,diagnostics(r)...)
                Experiment.append_row(joinpath(out,"results.csv"),row)
                # Independent initialization from the thermal equilibrium
                # calculation, with all H and He species in units per H
                # nucleus. D starts at the checkpoint concentrations.
                line=split(eqrows[130*(n-279)+10*(k-1)+5+j],',')
                @assert line[1:4]==[string(n),string(k),string(model.name),"true"]
                h,p0,m,hm,mp,he,i,j2,e=d.nH_tot .* parse.(Float64,line[11:19])
                alt=SVector(h,e,m,p0,d.nD,d.nDp,d.nHD,he,i,j2,1.02*parse(Float64,line[8]),hm,mp)
                second=MI.invert(f,coordinates(alt),64eps())
                function state(q)
                    SVector(Cell.densities(q.d)...,q.T,q.ions.nHm,q.ions.nH2p,q.pressure)
                end
                difference=maximum(abs,state(second)./state(r).-1)
                Experiment.append_row(joinpath(out,"repeat.csv"),(;step=n,k,case=model.name,
                    iterations=second.iter,difference))
            catch ex
                ex isa MI.NoConvergence || rethrow()
                Experiment.append_row(joinpath(out,"failures.csv"),(;step=n,k,case=model.name,ex.reason,ex.error))
            end
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    consistency(ARGS...)
end
