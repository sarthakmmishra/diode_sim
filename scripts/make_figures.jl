# Regenerates every figure in docs/ and prints the result tables used in README.md.
# Run: julia -t auto --project=. scripts/make_figures.jl
ENV["GKSwstype"] = "100"   # headless GR
using diode_sim, Plots, Printf
const D = diode_sim
const OUT = joinpath(@__DIR__, "..", "docs")
mkpath(OUT)
gr(); default(titlefontsize=10, guidefontsize=9, tickfontsize=8, legendfontsize=7, linewidth=2, dpi=110,
        left_margin=5Plots.mm, bottom_margin=5Plots.mm)

current(p, s) = D.current_den_n(p, s, s.v ./ D.Vt) .+ D.current_den_p(p, s, s.v ./ D.Vt)
xum(p) = [(i-1)*p.dx*1e6 for i in 1:p.n]
xmid(p) = [(i-0.5)*p.dx*1e6 for i in 1:p.n-1]
debye(N) = sqrt(D.ep_r_Si*D.ep_0*D.Vt/(D.q*N))

# Bias the p-type contact; flip sign so forward current is positive for either orientation
function forward_J(p, va; coupled=true)
    pright = D.net_doping(p, p.n) < 0
    s = pright ? D.run_sim(p, 0.0, va; coupled=coupled) : D.run_sim(p, va, 0.0; coupled=coupled)
    J = current(p, s)[end]
    return pright ? -J : J
end
function sweep(p, vs; coupled=true)
    J = zeros(length(vs))
    Threads.@threads for k in eachindex(vs)
        J[k] = forward_J(p, vs[k]; coupled=coupled)
    end
    return J
end
table(header, rows) = (println("| ", join(header, " | "), " |"); println("|", repeat("---|", length(header)));
                       foreach(r -> println("| ", join(r, " | "), " |"), rows); println())

base = (t_steps=60, dt=1e-12, Gr=0.0, tau=1e-6)   # coupled: small first step, needed at heavy doping
pdef = D.Parameters(; base..., n=256, dx=1e-6, N_A=2.1e18, N_D=2.1e18)

# 1. Internal state of the default diode at several biases
println("## Default diode (N_A = N_D = 2.1e18 m^-3, 256 um, n=256)\n")
biases = (-1.0, 0.0, 0.4)
states = [D.run_sim(pdef, va, 0.0; coupled=true) for va in biases]
lab = permutedims(["$(va) V" for va in biases])
p1 = plot(xum(pdef), hcat([s.v for s in states]...), label=lab, title="Potential", xlabel="x (µm)", ylabel="v (V)")
p2 = plot(xmid(pdef), hcat([(s.v[1:end-1] .- s.v[2:end]) ./ pdef.dx ./ 1e3 for s in states]...), label=lab,
          title="Electric field", xlabel="x (µm)", ylabel="E (kV/m)")
p3 = plot(xum(pdef), hcat(states[2].n, states[2].p, states[3].n, states[3].p), yscale=:log10,
          label=["n, 0 V" "p, 0 V" "n, 0.4 V" "p, 0.4 V"], linestyle=[:solid :solid :dash :dash],
          color=[1 2 1 2], title="Carrier densities", xlabel="x (µm)", ylabel="m⁻³", legend=:right)
s4 = states[3]
Jn = D.current_den_n(pdef, s4, s4.v ./ D.Vt); Jp = D.current_den_p(pdef, s4, s4.v ./ D.Vt)
p4 = plot(xmid(pdef), hcat(Jn, Jp, Jn .+ Jp), label=["Jn" "Jp" "J total"], title="Current density at 0.4 V",
          xlabel="x (µm)", ylabel="A/m²")
plot(p1, p2, p3, p4, layout=(2, 2), size=(950, 650))
savefig(joinpath(OUT, "bias_states.png"))
@printf("Built-in voltage Vbi = %.4f V\n\n", D.psi_eq(2.1e18) - D.psi_eq(-2.1e18))

# 2. I-V curve, both solvers
vs = collect(-2.0:0.1:2.0)
pg = D.Parameters(; base..., n=256, dx=1e-6, N_A=2.1e18, N_D=2.1e18, dt=1e-6, t_steps=30)   # Gummel needs dt >~ 1e-7
Jc = sweep(pdef, vs); Jg = sweep(pg, vs; coupled=false)
q1 = plot(vs, abs.(Jc) .+ 1e-12, yscale=:log10, label="coupled", marker=:circle, ms=3, title="|J| vs V",
          xlabel="V (V)", ylabel="|J| (A/m²)", legend=:bottomright)
scatter!(q1, vs, abs.(Jg) .+ 1e-12, label="Gummel", marker=:x, ms=4)
q2 = plot(vs, Jc, label="coupled", title="J vs V (linear)", xlabel="V (V)", ylabel="J (A/m²)", legend=:topleft)
plot(q1, q2, layout=(1, 2), size=(950, 380))
savefig(joinpath(OUT, "iv_curve.png"))
println("I-V, default diode (coupled; Gummel max relative difference ",
        @sprintf("%.1e", maximum(abs.(Jc .- Jg)[abs.(Jc) .> 1e-9] ./ abs.(Jc)[abs.(Jc) .> 1e-9])), "):\n")
table(["V (V)", "J (A/m²)"], [[@sprintf("%.1f", v), @sprintf("%.4g", J)] for (v, J) in zip(vs, Jc) if isapprox(10v, round(10v)) && round(10v) % 5 == 0])

# 3. Grid convergence (device length fixed)
L = 256e-6
ns = [128, 256, 512, 1024, 2048, 4096]
gvs = [-1.0, 0.2, 0.6, 1.0]
Jgrid = [[forward_J(D.Parameters(; base..., n=n, dx=L/n, N_A=2.1e18, N_D=2.1e18), va) for va in gvs] for n in ns]
ref = Jgrid[end]
err = [abs.(J .- ref) ./ abs.(ref) for J in Jgrid[1:end-1]]
dxs = [L/n*1e6 for n in ns[1:end-1]]
plot(dxs, hcat(err...)', xscale=:log10, yscale=:log10, marker=:circle, label=permutedims(["$(v) V" for v in gvs]),
     title="Grid convergence (reference n=4096)", xlabel="dx (µm)", ylabel="relative error in J", legend=:bottomright, size=(600, 420))
plot!(dxs, 0.01 .* dxs ./ dxs[2], label="∝ dx", linestyle=:dot, color=:black)
savefig(joinpath(OUT, "grid_convergence.png"))
println("Grid convergence, relative error in J vs n=4096:\n")
table(["n", "dx (µm)", ["$(v) V" for v in gvs]...],
      [[string(n), @sprintf("%.3g", L/n*1e6), [@sprintf("%.2g%%", 100e) for e in e_]...] for (n, e_) in zip(ns[1:end-1], err)])

# 4. Doping sweep, symmetric abrupt junctions, dx = Debye length / 4
println("Doping sweep (symmetric abrupt junction, n=512, dx = L_D/4):\n")
dops = [1e21, 1e22, 1e23, 1e24]
fv = collect(0.0:0.05:1.2)
r1 = plot(title="Forward I-V vs doping", xlabel="V (V)", ylabel="J (A/m²)", yscale=:log10, legend=:bottomright)
rows = []
for N in dops
    p = D.Parameters(; base..., n=512, dx=debye(N)/4, N_A=N, N_D=N)
    J = sweep(p, fv)
    plot!(r1, fv[2:end], J[2:end], label=@sprintf("N = %.0e m⁻³", N))
    push!(rows, [@sprintf("%.0e", N), @sprintf("%.3g", 511*p.dx*1e6), @sprintf("%.3f", 2D.psi_eq(N)),
                 @sprintf("%.4g", J[findfirst(==(0.5), fv)]), @sprintf("%.4g", J[end])])
end
plot(r1, size=(600, 420))
savefig(joinpath(OUT, "doping_sweep.png"))
table(["N_A = N_D (m⁻³)", "length (µm)", "Vbi (V)", "J(0.5 V) (A/m²)", "J(1.2 V) (A/m²)"], rows)

# 5. Custom devices from doping profiles
println("Custom doping profiles (n=256, dx=1 µm):\n")
devs = [
    ("abrupt p-n",    x -> x < 127.5e-6 ? -2.1e18 : 2.1e18),
    ("one-sided p⁺n", x -> x < 80.5e-6 ? -1e21 : 1e20),
    ("p-i-n",         x -> x < 100.5e-6 ? -1e21 : x > 155.5e-6 ? 1e21 : 0.0),
    ("linear graded", x -> 1e22 * (x - 127.5e-6) / 127.5e-6),
    ("n⁺-n-p",        x -> x < 60.5e-6 ? 1e22 : x < 127.5e-6 ? 1e20 : -1e21),
]
eqplots = []
d2 = plot(title="Forward I-V by device", xlabel="V (V)", ylabel="J (A/m²)", yscale=:log10, legend=:bottomright)
rows = []
for (name, f) in devs
    p = D.Parameters(; base..., n=256, dx=1e-6, doping=f)
    s = D.run_sim(p, 0.0, 0.0; coupled=true)
    pp = plot(xum(p), hcat(s.n, s.p), yscale=:log10, label=["n" "p"], title=name, xlabel="x (µm)", ylabel="m⁻³",
              legend=:right, ylims=(1e8, 1e23))
    push!(eqplots, pp)
    J = sweep(p, fv)
    plot!(d2, fv[2:end], J[2:end], label=name)
    push!(rows, [name, @sprintf("%.4g", -forward_J(p, -1.0)), @sprintf("%.4g", J[findfirst(==(0.5), fv)]), @sprintf("%.4g", J[end])])
end
plot(eqplots..., plot(d2, legend=:bottomright, title="Forward I-V"), layout=(2, 3), size=(1100, 620))
savefig(joinpath(OUT, "devices.png"))
table(["device", "reverse J at −1 V (A/m²)", "J(0.5 V) (A/m²)", "J(1.2 V) (A/m²)"], rows)

# 6. Cost per bias point
println("Cost per bias point (0.4 V, after warm-up, $(Threads.nthreads()) threads available but one used):\n")
rows = []
for n in (256, 1024, 4096)
    pc = D.Parameters(; base..., n=n, dx=L/n, N_A=2.1e18, N_D=2.1e18)
    pg = D.Parameters(; base..., n=n, dx=L/n, N_A=2.1e18, N_D=2.1e18, dt=1e-6, t_steps=30)
    D.run_sim(pc, 0.4, 0.0; coupled=true); D.run_sim(pg, 0.4, 0.0)
    tc = @elapsed D.run_sim(pc, 0.4, 0.0; coupled=true)
    tg = @elapsed D.run_sim(pg, 0.4, 0.0)
    push!(rows, [string(n), @sprintf("%.2f", tg), @sprintf("%.2f", tc)])
end
table(["n", "Gummel (s)", "coupled (s)"], rows)
