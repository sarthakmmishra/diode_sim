
# Stencil coefficients of ∇·(ε∇v) at interior node i: lo*v[i-1] - (lo+hi)*v[i] + hi*v[i+1]
function lap_coeffs(params::Parameters,i::Int64)
    lo=(permittivity(i)+permittivity(i-1))/(2.0*params.dx^2)
    hi=(permittivity(i)+permittivity(i+1))/(2.0*params.dx^2)
    return lo,hi
end

# ∇·(ε∇v) + ρ at interior nodes, Dirichlet rows at contacts
function poisson_residual(params::Parameters,s::State, bound1::Float64, boundn::Float64)
    R=Vector{Float64}(undef, params.n)
    R[1]=s.v[1]-bound1
    R[end]=s.v[end]-boundn
    for i = 2:params.n-1
        lo,hi=lap_coeffs(params,i)
        R[i]=lo*s.v[i-1]-(lo+hi)*s.v[i]+hi*s.v[i+1]+charge_den(params,s,i)
    end
    return R
end

# Nonlinear Poisson (Gummel step): quasi-Fermi levels held fixed, so n,p follow v
# as n = n0*exp((v-v0)/Vt), p = p0*exp(-(v-v0)/Vt). Returns max |v - v0|.
function poisson!(params::Parameters,s::State, bound1::Float64, boundn::Float64)
    s.v[1] = bound1
    s.v[end] = boundn
    v0=copy(s.v); n0=copy(s.n); p0=copy(s.p)
    jl=zeros(params.n)
    jm=ones(params.n)
    ju=zeros(params.n)
    for iter = 1:100
        for i = 2:params.n-1
            lo,hi=lap_coeffs(params,i)
            jl[i]=lo
            jm[i]=-(lo+hi)-q^2*(s.p[i]+s.n[i])/k_B/T
            ju[i]=hi
        end
        update=Tridiagonal(jl[2:end], jm, ju[1:(end-1)])\(-poisson_residual(params,s,bound1,boundn))
        update[1]=0.0
        update[end]=0.0
        # log damping: ~full step when |dv|<<Vt, keeps exp() from blowing up on big steps
        update .= sign.(update) .* Vt .* log1p.(abs.(update) ./ Vt)
        s.v .+= update
        s.n .= n0 .* exp.((s.v .- v0) ./ Vt)
        s.p .= p0 .* exp.(-(s.v .- v0) ./ Vt)
        maximum(abs, update) < 1e-12 && break
    end
    return maximum(abs, s.v .- v0)
end
