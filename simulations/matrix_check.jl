using LinearAlgebra, Test
include("axial.jl")
include("MatrixSchemes.jl")
const MS=MatrixSchemes
hat(m)=[0. -m[3] m[2]; m[3] 0. -m[1]; -m[2] m[1] 0.]
rot(q)=I+2*q[1]*hat(q[2:4])+2*hat(q[2:4])^2
function replay(method,legacy,io)
    h=0.01; MS.legacy[]=legacy
    q=(1.,0.,0.,0.); m=(-1.,1.,-1.)
    state=MS.State(MS.rd_iso_son(ones(3),3),Matrix{Float64}(I,3,3))
    r=exp(-A*h); f=-expm1(-A*h)/A; s=sqrt(-expm1(-2A*h)/(legacy ? 2A : BA))
    Random.seed!(10)
    draws=[randn(3) for j=1:4999]
    Random.seed!(10)
    err=0.; orth=0.
    for j=0:4999
        if j>0
            state=MS.steps[method](state,MS.gradV,BA,GA,h,3,3,nothing)
            x,y,z=draws[j]
            q,m=axialstep(q,m,h,r,f,s,(-z,y,-x),Val(method))
        end
        err=max(err,norm(rot(q)-state.g,Inf),norm(hat(m)-state.m,Inf))
        orth=max(orth,norm(state.g'*state.g-I,Inf))
        @assert det(state.g)>0
        if j%5==0 || j==4999
            W=250+MS.V(state.g)
            println(io,join((method,Int(!legacy),j*h,state.g[1,1],W,MS.Hamiltonian(state,MS.V)-MS.V(state.g),orth),","))
        end
    end
    println(method," legacy=",legacy," agreement ",err," orthogonality ",orth)
    @test err<1e-8
    @test orth<1e-10
end
open(joinpath(@__DIR__,"seed10.csv"),"w") do io
    println(io,"method,corrected,time,R11,W,K,max_orth")
    for mode in (true,false), method in axial_methods
        replay(method,mode,io)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__) && ("--plot" in ARGS || "--show" in ARGS)
    include("plots.jl")
    plot_results(["seed10"])
end
