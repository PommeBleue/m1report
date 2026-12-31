#=
    In this file we introduce the functions that generate appropriate noise for simulation
=#

using Random

function gaussian_noise(shape::Tuple, h::Float64)
    noise = randn(shape...) * sqrt(h)
    return noise
end
function ornsteinuhlenbeck_noise(d::Int, β::Float64, γ::Float64, h::Float64)
    noise = randn(d) * sqrt((1 - exp(-2 * β * γ * h)) / (2 * β * γ))
    #noise = zeros(Float64, d)
    return noise
end

function truncate_noise(noise, dt::Float64, k)
    # Truncate noise to ensure no issues occur in implicit stochastic integration
    @assert k >= 1 "The parameter k must be greater or equal to 1"
    A = sqrt(2 * k * abs(log(dt))) * sqrt(dt)
    indp = findall(x -> x > A, noise)
    indm = findall(x -> x < -A, noise)
    noise[indp] .= A
    noise[indm] .= -A
    return noise
end