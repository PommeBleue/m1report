# Shared quadrature and CSV helpers for the analysis and the standalone charts.
# The drivers supply potential, beta, kappa and (for the double well) BA.
using Statistics
function reference(d,n=131072)
    # Midpoint quadrature on the folded angle interval.
    x=((1:n).-0.5).*(pi/n)
    v=potential.(x)
    w=exp.(-beta.*v)
    if d==3
        w.*=1 .- cos.(x)
    end
    return (sum(w.*v)/sum(w),sum(w.*(kappa.*sin.(x)).^2)/sum(w),pi*sum(w)/n)
end
se(v)=std(v)/sqrt(length(v))
function readrows(file)
    lines=readlines(file)
    keys=Tuple(Symbol.(split(first(lines),",")))
    [NamedTuple{keys}(Tuple(k=="method" ? Symbol(x) : parse(Float64,x) for (k,x) in zip(string.(keys),split(l,",")))) for l in lines[2:end]]
end

function targetW(n)
    num=den=0.0
    for i in 1:n
        x=(i-0.5)/n
        w=250*(1-x*x)
        weight=exp(-BA*w)
        num+=weight*w
        den+=weight
    end
    num/den
end

function angle_target(l,u,normaliser)
    x=range(l,u,length=1025)
    v=(1 .-cos.(x)).*exp.(-beta.*potential.(x))
    (sum(v)-(v[1]+v[end])/2)/1024/normaliser
end
