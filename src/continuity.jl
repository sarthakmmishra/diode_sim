# Bernoulli function z/(exp(z)-1); series near 0 avoids 0/0
B(z) = abs(z) < 1e-5 ? 1.0 - z/2 : z/expm1(z)

# Backward Euler (L-stable, so large dt approaches steady state without ringing)
function jacobi_n(params::Parameters,s::State,vnorm::Vector{Float64},dt::Float64)
    con=k_B*T*mu_n/(q*params.dx^2)
    jl=zeros(params.n)
    jm=ones(params.n)
    ju=zeros(params.n)
    for i = 2:params.n-1
        jl[i]= -con*B(vnorm[i-1]-vnorm[i])
        jm[i]= dsrh_dn(s.n[i],s.p[i],params.tau)+con*B(vnorm[i]-vnorm[i-1])+con*B(vnorm[i]-vnorm[i+1])+1/dt
        ju[i]= -con*B(vnorm[i+1]-vnorm[i])
    end
    return Tridiagonal(jl[2:end], jm, ju[1:(end-1)])
end

function jacobi_p(params::Parameters,s::State,vnorm::Vector{Float64},dt::Float64)
    con=k_B*T*mu_p/(q*params.dx^2)
    jl=zeros(params.n)
    jm=ones(params.n)
    ju=zeros(params.n)
    for i = 2:params.n-1
        jl[i]= -con*B(vnorm[i]-vnorm[i-1])
        jm[i]= dsrh_dp(s.n[i],s.p[i],params.tau)+con*B(vnorm[i-1]-vnorm[i])+con*B(vnorm[i+1]-vnorm[i])+1/dt
        ju[i]= -con*B(vnorm[i]-vnorm[i+1])
    end
    return Tridiagonal(jl[2:end], jm, ju[1:(end-1)])
end

function residual_n(params::Parameters,s::State,sprev::State,vnorm::Vector{Float64},dt::Float64)
    R=Vector{Float64}(undef, params.n)
    cur=current_den_n(params,s,vnorm)
    for i = 1:params.n
        if i==1
            R[i]=s.n[i]-n_eq(net_doping(params,1))
        elseif i==params.n
            R[i]=s.n[i]-n_eq(net_doping(params,params.n))
        else
            R[i]=(s.n[i]-sprev.n[i])/dt - (cur[i] - cur[i-1])/(q*params.dx) - (params.Gr - srh(s.n[i],s.p[i],params.tau))
        end
    end
    return R
end

function residual_p(params::Parameters,s::State,sprev::State,vnorm::Vector{Float64},dt::Float64)
    R=Vector{Float64}(undef, params.n)
    cur=current_den_p(params,s,vnorm)
    for i = 1:params.n
        if i==1
            R[i]=s.p[i]-p_eq(net_doping(params,1))
        elseif i==params.n
            R[i]=s.p[i]-p_eq(net_doping(params,params.n))
        else
            R[i]=(s.p[i]-sprev.p[i])/dt + (cur[i] - cur[i-1])/(q*params.dx) - (params.Gr - srh(s.n[i],s.p[i],params.tau))
        end
    end
    return R
end

# Newton on each carrier with the other held fixed; returns max relative change of the last step
function continuity!(params::Parameters,s::State,sprev::State,dt::Float64)
    vnorm=s.v ./ Vt
    rel=Inf
    for i in 1:30
        update=jacobi_p(params,s,vnorm,dt)\(-residual_p(params,s,sprev,vnorm,dt))
        update[1]=0.0
        update[end]=0.0
        # shortcut: floor at 1/10 of old value keeps p>0; a real line search would be cleaner
        s.p = max.(s.p .+ update, s.p ./ 10)
        rel=maximum(abs.(update) ./ s.p)
        rel < 1e-10 && break
    end
    for i in 1:30
        update=jacobi_n(params,s,vnorm,dt)\(-residual_n(params,s,sprev,vnorm,dt))
        update[1]=0.0
        update[end]=0.0
        s.n = max.(s.n .+ update, s.n ./ 10)
        rel=maximum(abs.(update) ./ s.n)
        rel < 1e-10 && break
    end
    return rel
end
