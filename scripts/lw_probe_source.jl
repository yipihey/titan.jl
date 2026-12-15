function install_source(mode,root)
    if mode=="original"
        use_ray_rows!(root)
    elseif mode=="matched"
        install_moment_test(root)
        path=joinpath(@__DIR__,"stream_lw_response.jl")
        @assert Experiment.digest(path)=="ebd464b3748fbe6e6bc189108e784e45c2beac27497b893cfa5e29d1c2ed2c90"
        src=read(path,String)
        a=first(findfirst("function lw_system",src))
        b=first(findfirst("coeff=[_angular_coefficients",src))
        c=first(findfirst(" for k in 1:n]",src))
        d=first(findfirst("function add_lw_angles!",src))
        Base.include_string(Main,src[a:b-1]*"coeff=[moment_coeff(w,k)"*src[c:d-1],path)
    else
        error("Expected original or matched")
    end
end
