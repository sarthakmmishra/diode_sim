# Fully coupled Newton: unknowns interleaved per node as [v1,n1,p1, v2,n2,p2, ...]
# so the Jacobian is block tridiagonal (bandwidth 5). Reuses the Gummel residuals.

# dB/dz, written to stay finite for large |z|
dB(z) = abs(z) < 1e-5 ? -0.5 + z/6 : B(z)*(1/z + 1/expm1(-z))

idx(i,k) = 3*(i-1)+k   # k: 1=v, 2=n, 3=p

function coupled_residual(params::Parameters,s::State,sprev::State,b1::Float64,bn::Float64,dt::Float64)
    u=s.v ./ Vt
    Fv=poisson_residual(params,s,b1,bn)
    Fn=residual_n(params,s,sprev,u,dt)
    Fp=residual_p(params,s,sprev,u,dt)
    return vec(permutedims([Fv Fn Fp]))
end

function coupled_jacobian(params::Parameters,s::State,dt::Float64)
    N=params.n
    u=s.v ./ Vt
    I=Int[]; J=Int[]; V=Float64[]
    add!(r,c,x) = (push!(I,r); push!(J,c); push!(V,x))
    Jnn=jacobi_n(params,s,u,dt)
    Jpp=jacobi_p(params,s,u,dt)
    cn=k_B*T*mu_n/params.dx
    cp=k_B*T*mu_p/params.dx
    # g[i], h[i]: d(Jn), d(Jp) on edge i..i+1 w.r.t. u[i+1]; w.r.t. u[i] it is the negative
    g=[cn*(s.n[i+1]*dB(u[i+1]-u[i]) + s.n[i]*dB(u[i]-u[i+1])) for i=1:N-1]
    h=[cp*(s.p[i]*dB(u[i+1]-u[i]) + s.p[i+1]*dB(u[i]-u[i+1])) for i=1:N-1]
    sv=1/(q*params.dx*Vt)   # divergence 1/(q dx), chain rule du/dv = 1/Vt
    for i in (1,N), k in 1:3
        add!(idx(i,k),idx(i,k),1.0)   # Dirichlet contacts
    end
    for i = 2:N-1
        lo,hi=lap_coeffs(params,i)
        r=idx(i,1)
        add!(r,idx(i-1,1),lo); add!(r,idx(i,1),-(lo+hi)); add!(r,idx(i+1,1),hi)
        add!(r,idx(i,2),-q);   add!(r,idx(i,3),q)

        r=idx(i,2)
        add!(r,idx(i-1,2),Jnn.dl[i-1]); add!(r,idx(i,2),Jnn.d[i]); add!(r,idx(i+1,2),Jnn.du[i])
        add!(r,idx(i,3),dsrh_dp(s.n[i],s.p[i],params.tau))
        add!(r,idx(i-1,1),-g[i-1]*sv); add!(r,idx(i,1),(g[i]+g[i-1])*sv); add!(r,idx(i+1,1),-g[i]*sv)

        r=idx(i,3)
        add!(r,idx(i-1,3),Jpp.dl[i-1]); add!(r,idx(i,3),Jpp.d[i]); add!(r,idx(i+1,3),Jpp.du[i])
        add!(r,idx(i,2),dsrh_dn(s.n[i],s.p[i],params.tau))
        add!(r,idx(i-1,1),h[i-1]*sv); add!(r,idx(i,1),-(h[i]+h[i-1])*sv); add!(r,idx(i+1,1),h[i]*sv)
    end
    return sparse(I,J,V,3N,3N)
end

# One backward-Euler time step by damped Newton. Returns true if converged.
function coupled_step!(params::Parameters,s::State,sprev::State,b1::Float64,bn::Float64,dt::Float64)
    N=params.n
    s.v[1]=b1; s.v[end]=bn
    for it = 1:100
        F=coupled_residual(params,s,sprev,b1,bn,dt)
        # Newton in (v/Vt, ln n, ln p): scale Jacobian columns by Vt, n, p.
        # n,p updated multiplicatively, so they stay positive without global damping.
        colscale=vec(permutedims([fill(Vt,N) s.n s.p]))
        y=(coupled_jacobian(params,s,dt)*Diagonal(colscale))\(-F)
        yv=y[1:3:end]; yn=y[2:3:end]; yp=y[3:3:end]
        # damping: global cap on potential step (10 Vt); per-node clamp on log-density steps,
        # so one bad node cannot freeze the whole update (global cap there collapsed lam to ~0)
        lam=min(1.0, 10/maximum(abs,yv))
        s.v .+= lam .* Vt .* yv
        s.n .*= exp.(clamp.(lam .* yn, -2.0, 2.0))
        s.p .*= exp.(clamp.(lam .* yp, -2.0, 2.0))
        lam == 1.0 && maximum(abs,y) < 1e-10 && return true
    end
    return false
end
