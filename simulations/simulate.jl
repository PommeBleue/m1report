using Random, Printf
include("diagnostics.jl")
const beta=2.0
const friction=4.0                # gamma in AVZ, beta * gamma in the report
const kappa=2.0
const methods=(:Euler,:SE,:Midpoint,:ScaledSE,:Verlet)
const grid=[0.2,0.1,0.05,0.025,0.0125]
const rootseed=14072025
const R3=NTuple{3,Float64}
const Quaternion=NTuple{4,Float64}
@inline dot3(a,b)=a[1]*b[1]+a[2]*b[2]+a[3]*b[3]
@inline axpy3(a,x,y)=(a*x[1]+y[1],a*x[2]+y[2],a*x[3]+y[3])
@inline potential(q::Float64)=kappa*(1-cos(q))
@inline force(q::Float64)=(kappa*sin(q),0.,0.) # left gradient, force is minus this
@inline function drift(q::Float64,m,h)
    x=q+h*m[1]
    return -pi<=x<=pi ? x : rem2pi(x,RoundNearest)
end
@inline potential(q::Quaternion)=2kappa*(1-q[1]^2)
@inline force(q::Quaternion)=(2kappa*q[1]*q[2],2kappa*q[1]*q[3],2kappa*q[1]*q[4])
@inline function drift(q::Quaternion,m,h)
    # Right multiplication by the unit quaternion for exp(h * hat(m)).
    w,x,y,z=q
    t=sqrt(dot3(m,m))
    si,c=sincos(0.5*h*t)
    b=t==0.0 ? 0.5*h : si/t
    u=b*m[1]; v=b*m[2]; l=b*m[3]
    a0=w*c-x*u-y*v-z*l
    a1=w*u+x*c+y*l-z*v
    a2=w*v+y*c+z*u-x*l
    a3=w*l+z*c+x*v-y*u
    r=inv(sqrt(a0*a0+a1*a1+a2*a2+a3*a3))
    return (a0*r,a1*r,a2*r,a3*r)
end
@inline function step(q,m,h,F,::Val{method}) where method
    if method===:Euler
        return drift(q,m,h), axpy3(-h,F,m), 1.0
    elseif method===:Midpoint
        half=drift(q,m,h/2)
        return drift(q,axpy3(-h/2,F,m),h), axpy3(-h,force(half),m), 1.0
    elseif method===:Verlet
        p=axpy3(-h/2,F,m)
        y=drift(q,p,h)
        return y,axpy3(-h/2,force(y),p),1.0
    elseif method===:SE || method===:ScaledSE
        alpha=method===:SE ? 1.0 : 1+0.5*beta*h*dot3(m,F)
        s=h*alpha
        p=axpy3(-s,F,m)
        return drift(q,p,s),p,alpha
    else
        error("Unknown method: $method")
    end
end
@inline noise(rng,::Float64)=(randn(rng),0.,0.)
@inline noise(rng,::Quaternion)=(randn(rng),randn(rng),randn(rng))
const c1=1/(2-cbrt(2.0))
const c0=1-2c1
@inline function proposal(q,m,h)
    # Symmetric Yoshida composition of three kick-drift-kick steps.
    p=axpy3(-0.5*c1*h,force(q),m)
    y=drift(q,p,c1*h)
    p=axpy3(-0.5*(c1+c0)*h,force(y),p)
    y=drift(y,p,c0*h)
    p=axpy3(-0.5*(c1+c0)*h,force(y),p)
    y=drift(y,p,c1*h)
    return y,axpy3(-0.5*c1*h,force(y),p)
end
@inline kinetic(m)=0.5*dot3(m,m)
@inline flip(m)=(-m[1],-m[2],-m[3])
@inline refresh(p,r,s,xi)=axpy3(s,xi,(r*p[1],r*p[2],r*p[3]))
function gibbs(rng,example)
    # Rejection sampling from Haar measure weighted by exp(-beta*V).
    while true
        if example isa Float64
            y=(2rand(rng)-1)*pi
        else
            a=ntuple(i->randn(rng),4)
            y=a ./ sqrt(sum(abs2,a))
        end
        rand(rng)<exp(-beta*potential(y)) && return y,noise(rng,y)./sqrt(beta)
    end
end
function runpath(q,m,method,h,n,burn,seed)
    rng=Xoshiro(seed)
    q0,m0=gibbs(rng,q)
    r=exp(-friction*h)
    s=sqrt(-expm1(-2friction*h)/beta)
    sumV=sumRef=sumZ=sumK=sumPaired=sumEarly=sumF=0.
    neg=reject=0
    for i in 1:(burn+n)
        F=force(q)
        y,p,alpha=step(q,m,h,F,method)
        y0,p0=proposal(q0,m0,h)
        V=potential(q); VR=potential(q0)
        delta=potential(y0)-VR+kinetic(p0)-kinetic(m0)
        rejected=rand(rng)>exp(-beta*delta)
        if rejected
            y0=q0; p0=flip(m0)
        end
        if i>burn
            sumV+=V; sumRef+=VR; sumZ+=dot3(m,F); sumK+=kinetic(m)
            sumPaired+=V-VR
            if i-burn<=n÷2
                sumEarly+=V-VR
            end
            sumF+=dot3(F,F); neg+=alpha<=0; reject+=rejected
        end
        xi=noise(rng,q)
        q=y; m=refresh(p,r,s,xi)
        q0=y0; m0=refresh(p0,r,s,xi)
    end
    stats=(sumV/n,sumRef/n,sumPaired/n,sumEarly/(n÷2),(sumPaired-sumEarly)/(n-n÷2),
           sumZ/n,sumK/n,sumF/n,neg,reject)
    @assert all(isfinite,stats)
    return stats
end
function experiment(name,replicates,T,burn)
    jobs=[(d,j,i,k) for k in 1:replicates for j in eachindex(methods) for i in eachindex(grid) for d in (1,3)]
    result=Vector{String}(undef,length(jobs))
    Threads.@threads :dynamic for idx in eachindex(jobs)
        d,j,i,k=jobs[idx]
        h=grid[i]; n=round(Int,T/h); b=round(Int,burn/h)
        seed=rootseed+1000000*d+100000*j+1000*i+k
        # Half of the test paths start aligned, half at a half-turn, all at zero momentum.
        q=d==1 ? (isodd(k) ? 0.0 : Float64(pi)) : (isodd(k) ? (1.,0.,0.,0.) : (0.,1.,0.,0.))
        x=runpath(q,(0.,0.,0.),Val(methods[j]),h,n,b,seed)
        result[idx]=join((d,methods[j],h,k,n,b,seed,x...),",")
    end
    open(joinpath(@__DIR__,name),"w") do io
        println(io,"d,method,h,rep,n,burn_steps,seed,V,Vref,paired,first,second,Z,K,F2,nonpositive,rejected")
        foreach(x->println(io,x), result)
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    if "--pilot" in ARGS
        @time experiment("pilot.csv",8,5000.,100.)
    else
        @time experiment("chains.csv",32,50000.,100.)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__) && ("--plot" in ARGS || "--show" in ARGS)
    include("plots.jl")
    plot_results(["--pilot" in ARGS ? "pilot" : "chains"])
end
