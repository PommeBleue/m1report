#=
    In this file we introduce the isomorphisms required for Lie group integrators
=#

function r3_iso_so3(ξ::Vector{T}) where T
    # Isomorphism sending an R(3) vector to an so(3) matrix
    return [0 -ξ[3] ξ[2]; ξ[3] 0 -ξ[1]; -ξ[2] ξ[1] 0]
end

function so3_iso_r3(Ξ::Matrix{T}) where T
    # Isomorphism sending an so(3) matrix to an R(3) vector
    return [Ξ[3,2], Ξ[1,3], Ξ[2,1]]
end

function rd_iso_son(ξ::Vector{T}, n::Int64) where T
    # Isomorphism sending an R(d) vector to an so(n) element
    # where d = n * (n - 1) ÷ 2
    d = n * (n-1) ÷ 2
    @assert length(ξ) == d "specified dimension not compatible with length of vector"
    Ξ = zeros(T, n, n)
    is_ = 1
    ie_ = n - 1
    for i ∈ 1:n-1
        ie_ = is_ + (n - i) - 1
        Ξ[i, i+1:end] .= ξ[is_:ie_]
        Ξ[i+1:end, i] .= -ξ[is_:ie_]
        is_ = ie_ + 1
    end
    return Ξ
end

function son_iso_rd(Ξ::Matrix{T}, n::Int64) where T
    # Isomorphism sending an so(n) element to an R(d) vector
    # where d = n * (n - 1) ÷ 2
    d = n * (n - 1) ÷ 2
    ξ = zeros(T, d)
    is_ = 1
    ie_ = n
    for i ∈ 1:n-1
        ie_ = is_ + (n - i) - 1
        ξ[is_:ie_] .= Ξ[i, i+1:end]
        is_ = ie_ + 1
    end
    return ξ
end    

function r3_iso_su2(ξ::Vector{T}) where T
    # Isomorphism sending an R(3) vector to an su(2) matrix
    [im*ξ[3] ξ[2]+im*ξ[1]; -ξ[2]+im*ξ[1] -im*ξ[3]]
end

function su2_iso_r3(Ξ::Matrix{T}) where T
    # Isomorphism sending an su(2) matrix to an R(3) vector
    [Ξ[1,2].imag Ξ[1,2].real Ξ[1,1].imag]
end

function r3n_iso_su2n(ξ::Vector{T}, n::Int64) where T
    # Isomorphism sending an R(3n) vector to an su(2n) matrix
    @assert n * 3 == length(ξ) "length of vector not compatible with specified dimension"
    Ξ = zeros(T, 2n, 2n)
    for i in 1:n
        Ξ[(i-1)*2+1:i*2, (i-1)*2+1:i*2] = r3_iso_su2(ξ[(i-1)*3+1:i*3])
    end
    return Ξ
end

function su2n_iso_r3n(Ξ::Matrix{T}, n::Int64) where T
    # Isomorphism sending an su(2n) matrix to an R(3n) vector
    @assert 2 * n == size(Ξ, 1) "size of array not compatible with specified dimension"
    ξ = zeros(T, 3 * n)
    for i in 1:n
        ξ[(i-1)*3+1:i*3] = su2_iso_r3(Ξ[(i-1)*2+1:i*2, (i-1)*2+1:i*2])
    end
    return ξ
end

function r3n_iso_nsu2(ξ::Vector{T}) where T
    # Isomorphism sending an R(3n) vector to n su(2) matrices
    n = length(ξ) ÷ 3
    Ξ = zeros(T, 2, 2, n)
    for i in 1:n
        Ξ[:, :, i] = r3_iso_su2(ξ[(i-1)*3+1:i*3])
    end
    return Ξ
end

function nsu2_iso_r3n(Ξ::Matrix{T}) where T
    # Isomorphism sending n su(2) matrices to an R(3n) vector
    n = size(Ξ, 3)
    ξ = zeros(T, 3 * n)
    for i in 1:n
        ξ[(i-1)*3+1:i*3] = su2_iso_r3(Ξ[:, :, i])
    end
    return ξ
end

function nsu2_iso_su2n(Ψ::Matrix{T}) where T
    # Isomorphism sending n su(2) matrices to an su(2n) matrix
    n = size(Ξ, 3)
    Ξ = zeros(T, 2*n, 2*n)
    for i in 1:n
        Ξ[2*i-1:2*i, 2*i-1:2*i] = Ψ[:, :, i]
    end
    return Ξ
end

function su2n_iso_nsu2(Ξ::Matrix{T}) where T
    # Isomorphism sending an su(2n) matrix to n su(2) matrices
    n = size(Ξ, 1) ÷ 2
    Ψ = zeros(T, 2, 2, n)
    for i in 1:n
        Ψ[:, :, i] = Ξ[2*i-1:2*i, 2*i-1:2*i]
    end
    return Ψ
end

function nsu2_casimirs(Ξ::Matrix{T}, g::Vector{T}) where T
    # Compute the weighted sum of vortices/spins when Xi is a stacked array
    n = size(Ξ, 3)
    M = zeros(T, 3)
    for i in 1:n
        ξ = su2_iso_r3(Ξ[:, :, i])
        M .+= g[i] * ξ
    end
    return M
end

function su2n_casimir(Ξ::Matrix{T}, g::Vector{T}) where T
    # Compute the weighted sum of vortices/spins when Xi is a (2n x 2n) skew-Hermitian matrix
    n = size(Ξ, 1) ÷ 2
    M = zeros(T, 3)
    for i in 1:n
        ξ = su2_iso_r3(Ξ[2*i-1:2*i, 2*i-1:2*i])
        M .+= g[i] * ξ
    end
    return M
end

function su2_from_su2n(Ξ::Matrix{T}, i::Int64) where T
    # Retrieve an su(2)-submatrix from an su(2n)-matrix
    return Ξ[2*i-1:2*i, 2*i-1:2*i]
end

function su2_into_su2n(ξ::Matrix{T}, i::Int64, Ξ::Matrix{T}) where T
    # Place an su(2)-submatrix into an su(2n)-matrix
    Ξ[2*i-1:2*i, 2*i-1:2*i] .= ξ
    return Ξ
end