using Test, LinearAlgebra
include("simulate.jl")
flip4(q)=ntuple(i->-q[i],4)
hat(m)=[0. -m[3] m[2]; m[3] 0. -m[1]; -m[2] m[1] 0.]
rot(q)=I+2*q[1]*hat(q[2:4])+2*hat(q[2:4])^2
@testset "Lie group updates and control kernel" begin
    rng=Xoshiro(261225)
    for k=1:100
        q=Tuple(normalize(randn(rng,4)))
        m=Tuple(randn(rng,3))
        eta=Tuple(randn(rng,3))
        y=drift(q,m,0.2)
        @test norm(collect(y))≈1
        @test rot(y)≈rot(q)*exp(0.2*hat(m))
        @test det(rot(y))≈1
        @test potential(y)≈kappa*(3-tr(rot(y)))/2
        @test force(y)==force(flip4(y))  # antipodal representatives
        for g in (q,Float64(pi)*(2rand(rng)-1))
            eps=1e-6
            fd=(potential(drift(g,eta,eps))-potential(drift(g,eta,-eps)))/(2eps)
            @test isapprox(fd,dot3(force(g),eta);atol=5e-9)
            x,p=proposal(g,m,0.2)
            x2,p2=proposal(x,flip(p),0.2)
            @test isapprox(collect(p2),collect(flip(m));atol=1e-12)
            @test isapprox(potential(x2),potential(g);atol=1e-12)
            if g isa Quaternion
                @test rot(x2)≈rot(g)
            else
                @test abs(rem2pi(x2-g,RoundNearest))<1e-12
            end
        end
        # Both realizations agree on the one-axis subgroup.
        angle=2rand(rng)-1
        qz=(cos(angle/2),0.,0.,sin(angle/2))
        for method in methods
            u,v,a=step(angle,(m[1],0.,0.),0.125,force(angle),Val(method))
            x,y,b=step(qz,(0.,0.,m[1]),0.125,force(qz),Val(method))
            @test isapprox(a,b;atol=2e-14)
            @test isapprox(v[1],y[3];atol=2e-14)
            @test isapprox(u,2atan(x[4],x[1]);atol=2e-14)
        end
    end
    for h in grid
        r=exp(-friction*h)
        @test r^2/beta+(-expm1(-2friction*h)/beta)≈1/beta
    end
end
