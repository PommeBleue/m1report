module MatrixSchemes
using LinearAlgebra, Random
include("original/Noise.jl")
include("original/Isomorphisms.jl")
matrixexp(X,unused)=exp(X)
const legacy=Ref(false)
function kicknoise(d,b,g,h)
    legacy[] && return ornsteinuhlenbeck_noise(d,b,g,h)
    b==0 && return sqrt(2g*h).*randn(d)
    return sqrt(-expm1(-2b*g*h)/b).*randn(d)
end

struct State
    m::Matrix{Float64}
    g::Matrix{Float64}
end

function V(g::Matrix{Float64})
    return -250*g[1,1]^2
end

function gradV(g::Matrix{Float64})::Matrix{Float64}
    ∇V = zeros(Float64, size(g))  # n × n matrix
    ∇V[1, 1] = -500*g[1,1]
    return ∇V
end

function Hamiltonian(state::State, V)
    T = 0.25 * tr(state.m' * state.m)
    return T + V(state.g)
end


function dLgradV(g::Matrix{Float64}, gradV::Function)::Matrix{Float64}
    return g' * gradV(g) - gradV(g)' * g
end


safe_fac(β, γ, h) = β*γ == 0 ? h : (-expm1(-β*γ*h)) / (β*γ)
safe_fac_half(β, γ, h) = β*γ == 0 ? h/2 : (-expm1(-β*γ*h/2)) / (β*γ)

function step_EulerMaruyama(state::State, gradV::Function, β, γ, h, d, n, ExpMethod)
    m, g = state.m, state.g

    ou_noise = if γ == 0
        zero(m)
    elseif β == 0
        rd_iso_son(sqrt(2γ) .* gaussian_noise((d,), h), n)
    else
        rd_iso_son(kicknoise(d, β, γ, h), n)
    end
    fac = safe_fac(β, γ, h)

    mnew = exp(-β * γ * h) .* m - fac .* dLgradV(g, gradV) + ou_noise
    gnew = g * matrixexp(h * m, ExpMethod)

    return State(mnew, gnew)
end


function step_MomentumSymplecticEulerMaruyama(state::State, gradV, β, γ, h, d, n, ExpMethod)
    m, g = state.m, state.g

    ou_noise = if γ == 0
        zero(m)
    elseif β == 0
        rd_iso_son(sqrt(2γ) .* gaussian_noise((d,), h), n)
    else
        rd_iso_son(kicknoise(d, β, γ, h), n)
    end
    fac = safe_fac(β, γ, h)

    mnew = exp(-β * γ * h) .* m - fac .* dLgradV(g, gradV) + ou_noise
    gnew = g * matrixexp(h * mnew, ExpMethod)

    return State(mnew, gnew)
end


function step_PositionSymplecticEulerMaruyama(state::State, gradV, β, γ, h, d, n, ExpMethod)
    m, g = state.m, state.g

    ou_noise = if γ == 0
        zero(m)
    elseif β == 0
        rd_iso_son(sqrt(2γ) .* gaussian_noise((d,), h), n)
    else
        rd_iso_son(kicknoise(d, β, γ, h), n)
    end
    fac = safe_fac(β, γ, h)

    gnew = g * matrixexp(h * m, ExpMethod)
    mnew = exp(-β * γ * h) .* m - fac .* dLgradV(gnew, gradV) + ou_noise

    return State(mnew, gnew)
end


function step_MomentumStormerVerlet(state::State, gradV, β, γ, h, d, n, ExpMethod)
    m, g = state.m, state.g

    exp_half = exp(-β * γ * h / 2)
    fac_half = safe_fac_half(β, γ, h)
    if γ == 0
        ou_1 = zero(m)
        ou_2 = zero(m)
    else
        ou_1 = rd_iso_son(kicknoise(d, β, γ, h/2), n)
        ou_2 = rd_iso_son(kicknoise(d, β, γ, h/2), n)
    end

    mhalf = exp_half .* m - fac_half .* dLgradV(g, gradV) + ou_1
    gnew = g * matrixexp(h * mhalf, ExpMethod)
    mnew = exp_half .* mhalf - fac_half .* dLgradV(gnew, gradV) + ou_2

    return State(mnew, gnew)
end


function step_PositionStormerVerlet(state::State, gradV, β, γ, h, d, n, ExpMethod)
    m, g = state.m, state.g

    ou_noise = if γ == 0
        zero(m)
    elseif β == 0
        rd_iso_son(sqrt(2γ) .* gaussian_noise((d,), h), n)
    else
        rd_iso_son(kicknoise(d, β, γ, h), n)
    end
    fac = safe_fac(β, γ, h)

    ghalf = g * matrixexp(h / 2 * m, ExpMethod)
    mnew = exp(-β * γ * h) .* m - fac .* dLgradV(ghalf, gradV) + ou_noise
    gnew = ghalf * matrixexp(h / 2 * mnew, ExpMethod)

    return State(mnew, gnew)
end


steps=Dict(:MSE=>step_MomentumSymplecticEulerMaruyama,:PSE=>step_PositionSymplecticEulerMaruyama,
    :PSV=>step_PositionStormerVerlet,:MSV=>step_MomentumStormerVerlet,:EM=>step_EulerMaruyama)
end
