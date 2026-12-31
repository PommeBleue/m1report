#= Langevin dynamics on SO(n) with splitting integrators =#

include("Noise.jl")
include("Isomorphisms.jl")

using LinearAlgebra, GLMakie, Random, ProgressMeter, ExponentialUtilities, NLsolve

# === Define state ===
struct State
    m::Matrix{Float64}
    g::Matrix{Float64}
end

# === Potential & Gradient ===
function V(g::Matrix{Float64})
    return -250*g[1,1]^2
end

function gradV(g::Matrix{Float64})::Matrix{Float64}
    ∇V = zeros(Float64, size(g))  # n × n matrix
    ∇V[1, 1] = -500*g[1,1]
    return ∇V
end

function Hamiltonian(state::State, V)
    T = 0.5 * tr(state.m' * state.m)
    return T + V(state.g)
end


# === Embedding of left translated gradient into matrices ===
function dLgradV(g::Matrix{Float64}, gradV::Function)::Matrix{Float64}
    return g' * gradV(g) - gradV(g)' * g
end

function logm_SO(R::AbstractMatrix)
    A = log(R)
    # Enforce skew-symmetry: (A - Aᵀ)/2
    return 0.5 * (A - A')
end

# === Safe factors ===
safe_fac(β, γ, h) = β*γ == 0 ? h : (1 - exp(-β*γ*h)) / (β*γ)
safe_fac_half(β, γ, h) = β*γ == 0 ? h/2 : (1 - exp(-β*γ*h/2)) / (β*γ)
safe_sqrt_fac(β, γ, h) = β*γ == 0 ? 0.0 : sqrt((1 - exp(-β*γ*h)) / (2 * β * γ))

# === Integrators ===
function step_EulerMaruyama(state::State, gradV::Function, β, γ, h, d, n, ExpMethod)
    m, g = state.m, state.g

    ou_noise = if γ == 0
        zero(m)
    elseif β == 0
        rd_iso_son(gaussian_noise( (d,), h ), n)
    else
        rd_iso_son(ornsteinuhlenbeck_noise(d, β, γ, h), n)
    end
    fac = safe_fac(β, γ, h)

    mnew = exp(-β * γ * h) .* m - fac .* dLgradV(g, gradV) + ou_noise
    gnew = g * exponential!(h * m, ExpMethod)

    return State(mnew, gnew)
end


function step_MomentumSymplecticEulerMaruyama(state::State, gradV, β, γ, h, d, n, ExpMethod)
    m, g = state.m, state.g

    ou_noise = if γ == 0
        zero(m)
    elseif β == 0
        rd_iso_son(gaussian_noise( (d,), h ), n)
    else
        rd_iso_son(ornsteinuhlenbeck_noise(d, β, γ, h), n)
    end
    fac = safe_fac(β, γ, h)

    mnew = exp(-β * γ * h) .* m - fac .* dLgradV(g, gradV) + ou_noise
    gnew = g * exponential!(h * mnew, ExpMethod)

    return State(mnew, gnew)
end


function step_PositionSymplecticEulerMaruyama(state::State, gradV, β, γ, h, d, n, ExpMethod)
    m, g = state.m, state.g

    ou_noise = if γ == 0
        zero(m)
    elseif β == 0
        rd_iso_son(gaussian_noise( (d,), h ), n)
    else
        rd_iso_son(ornsteinuhlenbeck_noise(d, β, γ, h), n)
    end
    fac = safe_fac(β, γ, h)

    gnew = g * exponential!(h * m, ExpMethod)
    mnew = exp(-β * γ * h) .* m - fac .* dLgradV(gnew, gradV) + ou_noise

    return State(mnew, gnew)
end


function step_MomentumStormerVerlet(state::State, gradV, β, γ, h, d, n, ExpMethod)
    m, g = state.m, state.g

    exp_half = exp(-β * γ * h / 2)
    fac_half = safe_fac_half(β, γ, h)
    sqrtC_half = safe_sqrt_fac(β, γ, h)
    sqrt_one_minus_exp = β*γ == 0 ? 0.0 : sqrt(1 - exp(-β * γ * h))

    if β*γ == 0
        ou_1 = zero(m)
        ou_2 = zero(m)
    else
        z1 = randn(d)
        z2 = randn(d)
        ou_1 = rd_iso_son(sqrtC_half * z1, n)
        ou_2 = rd_iso_son(sqrtC_half * (exp_half * z1 + sqrt_one_minus_exp * z2), n)
    end

    mhalf = exp_half .* m - fac_half .* dLgradV(g, gradV) + ou_1
    gnew = g * exponential!(h * mhalf, ExpMethod)
    mnew = exp_half .* mhalf - fac_half .* dLgradV(gnew, gradV) + ou_2

    return State(mnew, gnew)
end


function step_PositionStormerVerlet(state::State, gradV, β, γ, h, d, n, ExpMethod)
    m, g = state.m, state.g

    ou_noise = if γ == 0
        zero(m)
    elseif β == 0
        rd_iso_son(gaussian_noise( (d,), h ), n)
    else
        rd_iso_son(ornsteinuhlenbeck_noise(d, β, γ, h), n)
    end
    fac = safe_fac(β, γ, h)

    ghalf = g * exponential!(h / 2 * m, ExpMethod)
    mnew = exp(-β * γ * h) .* m - fac .* dLgradV(ghalf, gradV) + ou_noise
    gnew = ghalf * exponential!(h / 2 * mnew, ExpMethod)

    return State(mnew, gnew)
end

function step_ImplicitMidpointNL(state::State, gradV, β, γ, h, d, n, ExpMethod)
    m0, g0 = state.m, state.g

    ou_noise = if γ == 0
        zero(m)
    elseif β == 0
        rd_iso_son(gaussian_noise( (d,), h ), n)
    else
        rd_iso_son(ornsteinuhlenbeck_noise(d, β, γ, h), n)
    end
    m_ou = exp(-β * γ * h) .* m0 + ou_noise

    m0_vec = vec(m0)

    function F!(Fvec, m_new_vec)
        m_new = reshape(m_new_vec, size(m0))
        m_half = 0.5 .* (m0 + m_new)
        g_half = g0 * exponential!(0.5 * h * m_half, ExpMethod)
        force = dLgradV(g_half, gradV)
        Fvec .= vec(m_new - (m_ou - h .* force))
    end

    sol = nlsolve(F!, m0_vec; ftol=1e-10, xtol=1e-10, iterations=50)
    m_new = reshape(sol.zero, size(m0))
    m_half = 0.5 .* (m0 + m_new)
    g_new = g0 * exponential!(h * m_half, ExpMethod)

    return State(m_new, g_new)
end

function step_DiscreteGradientNL(state::State, gradV, V, β, γ, h, d, n, ExpMethod)
    m0, g0 = state.m, state.g

    ou_noise = if γ == 0
        zero(m)
    elseif β == 0
        rd_iso_son(gaussian_noise( (d,), h ), n)
    else
        rd_iso_son(ornsteinuhlenbeck_noise(d, β, γ, h), n)
    end
    m_ou = exp(-β * γ * h) .* m0 + ou_noise

    m0_vec = vec(m0)

    function F!(Fvec, m_new_vec)
        m_new = reshape(m_new_vec, size(m0))
        g_new = g0 * exponential!(h * m_new, ExpMethod)
        Δ = logm_SO(g_new * inv(g0))

        ΔV = V(g_new) - V(g0)
        normΔ2 = tr(Δ' * Δ) + 1e-14
        discrete_grad = (ΔV / normΔ2) * Δ

        Fvec .= vec(m_new - (m_ou - h .* discrete_grad))
    end

    sol = nlsolve(F!, m0_vec; ftol=1e-10, xtol=1e-10, iterations=50)
    m_new = reshape(sol.zero, size(m0))
    g_new = g0 * exponential!(h * m_new, ExpMethod)

    return State(m_new, g_new)
end



# === Simulation ===
function simulate_langevin(
    n, d, Nt, h, β, γ, gradV, V; 
    method = :EM, 
    ExpMethod = ExpMethodHigham2005(),
)
    state = State(rd_iso_son(ones(d), n), Matrix{Float64}(I, n, n)) # Initial condition
    trajectory = Vector{State}(undef, Nt)
    trajectory[1] = state

    # Define step methods dictionary
    step_fn = Dict(
        :EM  => step_EulerMaruyama,
        :MSE => step_MomentumSymplecticEulerMaruyama,
        :PSE => step_PositionSymplecticEulerMaruyama,
        :MSV => step_MomentumStormerVerlet,
        :PSV => step_PositionStormerVerlet,
        :IMP => step_ImplicitMidpointNL,
        :DG  => step_DiscreteGradientNL
    )[method]

    @showprogress 1 "Simulating Langevin dynamics " for t in 1:Nt-1
        if method == :DG
            state = step_fn(state, gradV, V, β, γ, h, d, n, ExpMethod)
        else
            state = step_fn(state, gradV, β, γ, h, d, n, ExpMethod)
        end
        trajectory[t+1] = state
    end

    return trajectory
end

function plot_trajectories_errors_hamiltonians(trajectories, hamiltonians, methods; colors=colors)
    ϵ = 1e-16
    fig = Figure(size = (1800, 1000))

    ax1 = Axis(fig[1, 1], title = "Orthogonality error (log scale)",
               xlabel = "Time", ylabel = "‖gᵀg - I‖",
               yscale = log10)
    ax2 = Axis(fig[1, 2], title = "Hamiltonian evolution",
               xlabel = "Time", ylabel = "Hamiltonian H")
    for method in methods
        orthogonality_error = [norm(state.g' * state.g - I, Inf) for state in trajectories[method]]
        orthogonality_error_log = [max(err, ϵ) for err in orthogonality_error]
        lines!(ax1, 0:h:Tf-h, orthogonality_error_log; color= colors[string(method)], label = string(method))
        lines!(ax2, 0:h:Tf-h, abs.(hamiltonians[method]); color = colors[string(method)], label = string(method))
    end

    ax3 = Axis3(fig[1, 3],
               title = "SO(3) Langevin Dynamics",
               xlabel = "x", ylabel = "y", zlabel = "z")
    ax3.limits[] = ((-1.2,1.2), (-1.2,1.2), (-1.2,1.2))
    ax3.azimuth[] = 24.51  # degrees
    ax3.elevation[] = 0.22  # degrees

    sphere = Sphere(Point3(0, 0, 0), 1.0)
    mesh!(ax3, sphere; color = (:gray, 0.1), transparency = true)

    v = [1.0, 1.0, 0.0]
    v /= norm(v)

    for method in methods
        Rs_ = [state.g for state in trajectories[method]]
        rotated_vs_ = [R * v for R in Rs_]
        xs_ = [p[1] for p in rotated_vs_]
        ys_ = [p[2] for p in rotated_vs_]
        zs_ = [p[3] for p in rotated_vs_]

        lines!(ax3, xs_, ys_, zs_;
               color = colors[string(method)],
               label = string(method),
               transparency = true)
    end

    axislegend(ax3)
    display(fig)
    return fig
end



n = 3
d = n*(n-1) ÷ 2
h = 0.01
Tf = 50.0
Nt = Int(Tf / h)
β = 0.5
γ = 1.0
seed = 10
animation = false
methods = [:MSE,:PSE,:PSV]
colors = Dict(
        "EM"  => :blue,
        "MSE" => :red,
        "PSE" => :purple,
        "MSV" => :green,
        "PSV" => :black,
        "IMP" => :orange,
        "DG"  => :brown
)
hamiltonians = Dict()
trajectories = Dict()
for method in methods
    Random.seed!(seed)
    trajectories[method] = simulate_langevin(n, d, Nt, h, β, γ, gradV, V; method = method,)
    hamiltonians[method] = [Hamiltonian(state, V) for state in trajectories[method]]
end

fig = plot_trajectories_errors_hamiltonians(trajectories, hamiltonians, methods; colors=colors)
#save("plotb05.png", fig)

#= Create animation 
if animation 
    function plot_vector!(origin, vector, color)
        scatter!([origin[1]], [origin[2]], [origin[3]], color=color, marker=:circle, markersize=3)
        Plots.plot!([origin[1], origin[1] + vector[1]], 
        [origin[2], origin[2] + vector[2]], 
        [origin[3], origin[3] + vector[3]], 
        color=color, lw=2)
    end
    
    gr()
    method = :MSE
    progress = Progress(Nt-1, 1)
    Rs_ = [state.g for state in trajectories[method]]
    vb1 = [1.0, 0.0, 0.0]
    vb1 = vb1/norm(vb1)
    vb2 = [1.0, -0.2, 0.0]
    vb2 = vb2/norm(vb2)
    vb3 = [1.0, 0.2, 0.0]
    vb3 = vb3/norm(vb3)

    rotated_vs_1 = [R * vb1 for R in Rs_]
    rotated_vs_2 = [R * vb2 for R in Rs_]
    rotated_vs_3 = [R * vb3 for R in Rs_]
    anim = @animate for i in 2:Nt
        i_= max(1,i-1000)
        u1 = [v[1] for v in rotated_vs_1[i_:i]]
        u2 = [v[2] for v in rotated_vs_1[i_:i]]
        u3 = [v[3] for v in rotated_vs_1[i_:i]]
    
        v1 = [v[1] for v in rotated_vs_2[i_:i]]
        v2 = [v[2] for v in rotated_vs_2[i_:i]]
        v3 = [v[3] for v in rotated_vs_2[i_:i]]
    
        w1 = [v[1] for v in rotated_vs_3[i_:i]]
        w2 = [v[2] for v in rotated_vs_3[i_:i]]
        w3 = [v[3] for v in rotated_vs_3[i_:i]]
    
        len = length(v1)
    
        a = range(0.0, 1.0, length=len)
        p0 = Plots.plot(u1, u2, u3, xlim=[-1.2,1.2], ylim=[-1.2,1.2], zlim=[-1.2,1.2], seriestype=:line3d, color=:red, alpha=a, lw=1)
        p0 = Plots.plot!(v1, v2, v3, xlim=[-1.2,1.2], ylim=[-1.2,1.2], zlim=[-1.2,1.2], seriestype=:line3d, color=:green, alpha=a, lw=1)
        p0 = Plots.plot!(w1, w2, w3, xlim=[-1.2,1.2], ylim=[-1.2,1.2], zlim=[-1.2,1.2], seriestype=:line3d, color=:blue, alpha=a, lw=1, legend=false)
            
        # Plot the dreibein at the current position
        plot_vector!([0, 0, 0], rotated_vs_1[i], :red)
        plot_vector!([0, 0, 0], rotated_vs_2[i], :green)
        plot_vector!([0, 0, 0], rotated_vs_3[i], :blue)
    
        p1 = deepcopy(p0)
        Plots.plot(p1)
        next!(progress)
    end every 5
    
    # Save the animation as a gif
    gif(anim, "Langevin_SO3_2.gif", fps=10)
end
=#

