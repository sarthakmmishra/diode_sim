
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
    # Net doping N_D - N_A (m^-3) at position x (m) from the left contact; nodes sit at x=(i-1)*dx.
    # Default: abrupt p-n junction at mid-device. Captures n, dx, N_A, N_D at construction.
    doping::Function = x -> x < (n/2-1)*dx ? -N_A : N_D
    tau::Float64 = 1e-6        # SRH lifetime (s)
    Gr::Float64 = 1e16
    t_steps::Int64 = 30
    v_start::Float64 = -2
    v_end::Float64 = 2
    v_steps::Int64 = 20

end
net_doping(params::Parameters,i::Int64) = params.doping((i-1)*params.dx)

# Equilibrium densities and potential for net doping C (charge neutral, n*p = n_i^2).
# Minority density via n_i^2/majority to avoid cancellation.
n_eq(C) = C >= 0 ? C/2 + sqrt(C^2/4 + n_i^2) : n_i^2/p_eq(C)
p_eq(C) = C < 0 ? -C/2 + sqrt(C^2/4 + n_i^2) : n_i^2/n_eq(C)
psi_eq(C) = Vt*asinh(C/(2n_i))   # referenced to the intrinsic level (n = n_i exp(v/Vt))

# Ohmic contact potential at node i (1 or n) with applied voltage va
contact_v(params::Parameters,i::Int64,va::Float64) = psi_eq(net_doping(params,i)) + va

# Equilibrium potential plus applied voltages graded linearly between contacts
function v_init(params::Parameters,va1::Float64,van::Float64)
    return [psi_eq(net_doping(params,i)) + va1 + (van-va1)*(i-1)/(params.n-1) for i = 1:params.n]
end
n_init(params::Parameters) = [n_eq(net_doping(params,i)) for i = 1:params.n]
p_init(params::Parameters) = [p_eq(net_doping(params,i)) for i = 1:params.n]

function permittivity(index)
    return ep_r_Si*ep_0
end

# SRH recombination with midgap trap, and its partial derivatives
srh(n,p,tau) = (n*p - n_i^2)/(tau*(n+p+2n_i))
dsrh_dn(n,p,tau) = (p*(n+p+2n_i) - (n*p-n_i^2))/(tau*(n+p+2n_i)^2)
dsrh_dp(n,p,tau) = dsrh_dn(p,n,tau)

function charge_den(params,s::State,i)
    return q*(net_doping(params,i)-s.n[i]+s.p[i])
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

