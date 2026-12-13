module diode_sim
using Plots
using LinearAlgebra
using UnicodePlots
using SparseArrays
include("definations.jl")
include("io.jl")
include("poisson.jl")
include("continuity.jl")
include("coupled.jl")
println("Load zyada hora")

# Decoupled Gummel iteration for one backward-Euler step. Stalls for dt << ~1e-7 s.
function gummel_step!(params::Parameters,s::State,sprev::State,b1::Float64,bn::Float64,dt::Float64)
    for it=1:200
        dv=poisson!(params,s, b1, bn)
        continuity!(params,s,sprev,dt)
        dv < 1e-9 && return true
    end
    return false
end

# vbound1/vboundn are applied voltages; equilibrium contact potentials are added here.
# coupled=true: fully coupled Newton (coupled.jl), works for any dt; else Gummel.
function run_sim(params::Parameters,vbound1::Float64,vboundn::Float64; coupled::Bool=false)
    b1=contact_v(params,1,vbound1)
    bn=contact_v(params,params.n,vboundn)
    s=State(v_init(params,vbound1,vboundn), n_init(params), p_init(params));
    poisson!(params,s,b1,bn)   # smooth v + Boltzmann-consistent carriers: good Newton start
    step! = coupled ? coupled_step! : gummel_step!
    dt=params.dt
    for step = 1:params.t_steps
       sprev=deepcopy(s)
       step!(params,s,sprev,b1,bn,dt) || @warn "Not converged" coupled step dt
       dt=min(dt*params.dt_growth, params.dt_max)
    end
    return s
end

function iv_curve(params::Parameters; coupled::Bool=false)
    v=[params.v_start + (i-1)*(params.v_end - params.v_start)/(params.v_steps - 1) for i = 1:params.v_steps]
    currents=Vector{Float64}(undef,params.v_steps)
    Threads.@threads for i in 1:params.v_steps
        vapp=v[i]
        s=run_sim(params,vapp,0.0; coupled=coupled)
        jn=current_den_n(params,s,s.v./(k_B*T/q))
        jp=current_den_p(params,s,s.v./(k_B*T/q))
        jsum=jn .+ jp
        currents[i]=jsum[end]
        println("Applied Voltage: ", vapp, " V, Current Density: ", jsum[end], " A/m^2")
    end
    plot(v, currents, title="IV Curve", xlabel="Applied Voltage (V)", ylabel="Current Density (A/m^2)", legend=false)
    gui()
    readline()
    return v,currents
end
end # module
