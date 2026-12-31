include("simulate.jl")
const BA=0.5
const GA=1.0
const A=BA*GA
const axial_methods=(:MSE,:PSE,:PSV)
@inline function row1(q)
    w,x,y,z=q
    (1-2*(y*y+z*z), 2*(x*y-w*z),2*(x*z+w*y))
end
@inline function axialF(q)
    a,b,c=row1(q)
    (0.,500a*c,-500a*b)
end
@inline function axialstep(q,m,h,r,f,s,xi,::Val{M}) where M
    @assert M in axial_methods
    y=M===:MSE ? q : drift(q,m,M===:PSE ? h : h/2)
    p=axpy3(-f,axialF(y),refresh(m,r,s,xi))
    return M===:PSE ? (y,p) : (drift(y,p,M===:MSE ? h : h/2),p)
end
function axialrun(method,h,rep,corrected)
    rng=Xoshiro(881000+rep+1000*round(Int,1/h))
    # Original rd_iso_son(ones(3),3) in hat coordinates.
    q=(1.,0.,0.,0.); m=(-1.,1.,-1.)
    r=exp(-A*h); f=-expm1(-A*h)/A
    s=sqrt(-expm1(-2A*h)/(corrected ? BA : 2A))
    burn=round(Int,100/h); n=round(Int,2500/h)
    w=k=0.; cross=0; lo=1.
    for j in 1:(n+burn)
        x,y,z=randn(rng),randn(rng),randn(rng)
        q,m=axialstep(q,m,h,r,f,s,(-z,y,-x),method)
        if j>burn
            a=row1(q)[1]
            w+=250*(1-a*a); k+=kinetic(m)
            cross+=a<0; lo=min(lo,a)
        end
    end
    return (w/n,k/n,cross,lo,n)
end
if abspath(PROGRAM_FILE)==@__FILE__
    jobs=[(m,h,k,c) for k in 1:32 for m in axial_methods for (h,c) in ((0.01,false),(0.02,true),(0.01,true),(0.005,true))]
    out=Vector{String}(undef,length(jobs))
    @time Threads.@threads for i in eachindex(jobs)
        m,h,k,c=jobs[i]
        res=axialrun(Val(m),h,k,c)
        out[i]=join((m,h,k,Int(c),res...),",")
    end
    open(joinpath(@__DIR__,"axial.csv"),"w") do io
        println(io,"method,h,rep,corrected,W,K,negative,minR11,n")
        foreach(x->println(io,x),out)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__) && ("--plot" in ARGS || "--show" in ARGS)
    include("plots.jl")
    plot_results(["axial"])
end
