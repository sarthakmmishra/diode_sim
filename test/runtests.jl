using diode_sim, Test, Logging
const D = diode_sim

@testset "coupled Jacobian matches finite differences" begin
    p = D.Parameters(n=16, dx=1e-6, tau=1e-6, Gr=0.0)
    b1 = D.contact_v(p, 1, 0.3); bn = D.contact_v(p, p.n, 0.0)
    s = D.State(D.v_init(p,0.3,0.0), D.n_init(p), D.p_init(p))
    D.gummel_step!(p, s, deepcopy(s), b1, bn, 1e-9)    # non-trivial, non-equilibrium state
    sprev = deepcopy(s); sprev.n .*= 1.1                # make time term matter
    dt = 1e-9
    x0 = vec(permutedims([s.v s.n s.p]))
    function F(x)
        t = D.State(x[1:3:end], x[2:3:end], x[3:3:end])
        D.coupled_residual(p, t, sprev, b1, bn, dt)
    end
    Ja = Matrix(D.coupled_jacobian(p, s, dt))
    for c in 1:length(x0)
        h = 1e-6 * max(abs(x0[c]), c % 3 == 1 ? D.Vt : 1.0)
        xp = copy(x0); xp[c] += h; xm = copy(x0); xm[c] -= h
        col = (F(xp) .- F(xm)) ./ (2h)
        @test isapprox(Ja[:, c], col; rtol=1e-5, atol=1e-8 * maximum(abs, col) + 1e-30)
    end
end

current(p, s) = D.current_den_n(p, s, s.v ./ D.Vt) .+ D.current_den_p(p, s, s.v ./ D.Vt)

@testset "coupled steady state matches Gummel" begin
    p = D.Parameters(t_steps=30, dt=1e-6, n=256, Gr=0.0, dx=1e-6, N_A=2.1e18, N_D=2.1e18, tau=1e-6)
    for va in (0.0, -1.0, 0.2, 0.4)
        sg = D.run_sim(p, va, 0.0)
        sc = D.run_sim(p, va, 0.0; coupled=true)
        Jg = current(p, sg); Jc = current(p, sc)
        @test isapprox(sc.v, sg.v; atol=1e-6)
        @test isapprox(Jc[end], Jg[end]; rtol=1e-4, atol=1e-10)
        @test maximum(Jc) - minimum(Jc) <= 1e-6 * max(abs(Jc[end]), 1.0)   # uniform current
    end
end

@testset "coupled converges from dt=1e-12 (Gummel cannot)" begin
    p = D.Parameters(t_steps=100, dt=1e-12, n=256, Gr=0.0, dx=1e-6, N_A=2.1e18, N_D=2.1e18, tau=1e-6)
    s = @test_logs min_level=Logging.Warn D.run_sim(p, 0.4, 0.0; coupled=true)
    @test current(p, s)[end] ≈ 23.7295 rtol=1e-3
    for va in (-2.0, 2.0)   # sweep ends: used to hit SingularException before per-node log clamp
        s = @test_logs min_level=Logging.Warn D.run_sim(p, va, 0.0; coupled=true)
        J = current(p, s)
        @test maximum(J) - minimum(J) <= 1e-6 * abs(J[end])
    end
end

@testset "custom doping profile: mirrored device gives mirrored current" begin
    L = 255e-6   # (n-1)*dx, so x -> L-x maps nodes onto nodes
    base = (t_steps=40, dt=1e-9, n=256, Gr=0.0, dx=1e-6, tau=1e-6)
    p  = D.Parameters(; base..., doping = x -> x < 80.5e-6 ? -1e21 : 1e20)   # junction between nodes: no float ties
    pm = D.Parameters(; base..., doping = x -> p.doping(L - x))
    for va in (-1.0, 0.5)
        J  = current(p,  D.run_sim(p,  va, 0.0; coupled=true))[end]
        Jm = current(pm, D.run_sim(pm, 0.0, va; coupled=true))[end]   # bias on the (now right) p contact
        @test Jm ≈ -J rtol=1e-6
    end
end
