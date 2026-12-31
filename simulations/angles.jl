# Independent coarse-step check, without the coupled reference.
include("simulate.jl")
function angles(method::Val{M},rep) where M
    rng=Xoshiro(91370000+1000*findfirst(==(M),methods)+rep)
    h=first(grid)
    r=exp(-friction*h); s=sqrt((1-r^2)/beta)
    q=(1.,0.,0.,0.); m=(0.,0.,0.)
    counts=zeros(Int,36)
    for i in 1:100500
        y,p,_=step(q,m,h,force(q),method)
        m=refresh(p,r,s,noise(rng,q))
        q=y
        if i>500
            theta=2acos(min(1.,abs(q[1])))
            counts[min(36,1+floor(Int,theta*36/pi))]+=1
        end
    end
    return counts
end
open(joinpath(@__DIR__,"angles.csv"),"w") do io
    println(io,"method,rep,bin,lo,hi,count")
    for meth in (:Euler,:SE,:ScaledSE,:Midpoint,:Verlet), rep in 1:16
        c=angles(Val(meth),rep)
        @assert sum(c)==100000
        for i in eachindex(c)
            println(io,join((meth,rep,i,(i-1)*pi/36,i*pi/36,c[i]),","))
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__) && ("--plot" in ARGS || "--show" in ARGS)
    include("plots.jl")
    plot_results(["angles"])
end
