
const q = 1.602176634e-19
const k_B = 1.380649e-23
const T = 300.0
const ep_0 = 8.854187817e-12
const ep_r_Si = 11.7
#const n = 128
#const dx = 1e-6
#const dt = 1e-20
const mu_n = 0.135
const mu_p = 0.045
#const N_A_ptype = 2.1e18
#const N_D_ntype = 2.1e18
const n_i=1.1e16
const Vt = k_B*T/q
#const Gr=1e16
mutable struct State
    v::Vector{Float64}
    n::Vector{Float64}
    p::Vector{Float64}
end
@kwdef mutable struct Parameters
    dx::Float64 = 1e-6
    dt::Float64 = 1e-6         # first time step; grows by dt_growth up to dt_max. Gummel stalls for dt << ~1e-7 (dielectric relaxation)
    dt_max::Float64 = 1e-3
    dt_growth::Float64 = 1.5
    n::Int64 = 128
    N_A::Float64 = 2.1e18
    N_D::Float64 = 2.1e18
    tau::Float64 = 1e-6        # SRH lifetime (s)
    Gr::Float64 = 1e16
    t_steps::Int64 = 30
    v_start::Float64 = -2
    v_end::Float64 = 2
    v_steps::Int64 = 20

end
function Na(params::Parameters,index::Int64)
    if index < params.n/2
        return params.N_A
    else
        return 0.0
    end
end

function Nd(params::Parameters,index::Int64)
    if index >= params.n/2
        return params.N_D
    else
        return 0.0
    end
end

# Equilibrium contact potentials, referenced to the intrinsic level (n = n_i exp(v/Vt))
psi_p(params::Parameters) = -Vt*log(params.N_A/n_i)
psi_n(params::Parameters) = Vt*log(params.N_D/n_i)

# Step profile: charge-neutral, consistent with the abrupt n_init/p_init
function v_init(params::Parameters,vbound1::Float64,vboundn::Float64)
    return [i<params.n/2 ? vbound1 : vboundn for i = 1:params.n]
end
function n_init(params::Parameters)
    [i<params.n/2 ? n_i^2/params.N_A : params.N_D for i = 1:params.n]
end

function p_init(params::Parameters)
    [i<params.n/2 ? params.N_A : n_i^2/params.N_D for i = 1:params.n]
end

function permittivity(index)
    return ep_r_Si*ep_0
end

# SRH recombination with midgap trap, and its partial derivatives
srh(n,p,tau) = (n*p - n_i^2)/(tau*(n+p+2n_i))
dsrh_dn(n,p,tau) = (p*(n+p+2n_i) - (n*p-n_i^2))/(tau*(n+p+2n_i)^2)
dsrh_dp(n,p,tau) = dsrh_dn(p,n,tau)

function charge_den(params,s::State,i)
    return q*(Nd(params,i)-Na(params,i)-s.n[i]+s.p[i])
end

function current_den_n(params::Parameters,s::State,v::Vector{Float64})
    c=k_B*T*mu_n/params.dx   # q*D_n/dx, D_n = k_B*T*mu_n/q
    Jn=Vector{Float64}(undef, params.n-1)
    for i = 1:params.n-1
            Jn[i]=c*(s.n[i+1]*B(v[i+1]-v[i])-s.n[i]*B(v[i]-v[i+1]))
    end
    return Jn
end

function current_den_p(params::Parameters,s::State,v::Vector{Float64})
    c=k_B*T*mu_p/params.dx   # q*D_p/dx
    Jp=Vector{Float64}(undef, params.n-1)
    for i = 1:params.n-1
            Jp[i]=-c*(s.p[i+1]*B(-v[i+1]+v[i])-s.p[i]*B(-v[i]+v[i+1]))
    end
    return Jp
end

