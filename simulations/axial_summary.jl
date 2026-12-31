using Statistics, Printf
include("axial.jl")
function axial_summary()
    target=targetW(2^22)
    @assert abs(target-targetW(2^21))<1e-8
    rows=map(readlines(joinpath(@__DIR__,"axial.csv"))[2:end]) do l
        f=split(l,",")
        (method=Symbol(f[1]), h=parse(Float64,f[2]),rep=parse(Int,f[3]),corrected=parse(Int,f[4]),
            W=parse(Float64,f[5]),K=parse(Float64,f[6]),negative=parse(Int,f[7]),
            minimum=parse(Float64,f[8]),n=parse(Int,f[9]))
    end
    @assert length(rows)==384
    @printf("Gibbs target W %.8f, K %.3f\n",target,3/(2BA))
    open(joinpath(@__DIR__,"axial_summary.csv"),"w") do io
        println(io,"method,h,corrected,paths,W_target,K_target,W,W_se,K,K_se,negative,minR11,retained")
        for (h,c) in ((0.01,0),(0.02,1),(0.01,1),(0.005,1)), method in axial_methods
            g=filter(r->r.method==method && r.h==h && r.corrected==c,rows)
            @assert sort(getproperty.(g,:rep))==collect(1:32)
            @assert all(r->r.n==round(Int,2500/h),g)
            W=getproperty.(g,:W)
            K=getproperty.(g,:K)
            val=(method,h,c,length(g),target,3/(2BA),mean(W),se(W),mean(K),se(K),
                 sum(r.negative for r in g),minimum(r.minimum for r in g),sum(r.n for r in g))
            println(io,join(val,","))
            @printf("%s h=%.3f corrected=%d W=%.6f (%.6f) K=%.6f (%.6f) negative=%d\n",
                    method,h,c,mean(W),se(W),mean(K),se(K),val[11])
        end
    end
end
axial_summary()
