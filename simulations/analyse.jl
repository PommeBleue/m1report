using Statistics
include("simulate.jl")
cd(@__DIR__)
function analyse()
    rows=readrows("chains.csv")
    @assert length(rows)==length(unique([r.seed for r in rows]))==1600
    @assert all(r->isapprox(r.V-r.Vref,r.paired;atol=5e-10),rows)
    summary=NamedTuple[]
    slopes=NamedTuple[]
    for d in (1,3)
        v,f,z=reference(d)
        @assert maximum(abs.(reference(d,32768).-reference(d)))<1e-12
        println("dimension ",d,"   V, F², normaliser = ",(v,f,z))
        for method in methods
            for h in grid
                s=filter(r->r.method==method && r.d==d && r.h==h,rows)
                @assert length(s)==32
                m(k)=getproperty.(s,k)
                b=m(:paired); zvals=m(:Z); half=m(:first)-m(:second)
                groups=m(:rep) .% 2 .== 1
                gap=mean(b[groups])-mean(b[.!groups])
                gap_se=hypot(se(b[groups]),se(b[.!groups]))
                vals=(d=d,method=method,h=h,replicates=length(s),Vtarget=v,F2target=f,Ktarget=d/(2beta),raw_bias=mean(m(:V))-v,
                      raw_se=se(m(:V)),control_bias=mean(m(:Vref))-v,control_se=se(m(:Vref)),
                      bias=mean(b),stderr=se(b),low=mean(b)-2.039513*se(b),high=mean(b)+2.039513*se(b),
                      meanZ=mean(zvals),seZ=se(zvals),meanK=mean(m(:K)),seK=se(m(:K)),
                      start_gap=gap,start_se=gap_se,half_gap=mean(half),half_se=se(half),
                      negative=Int(sum(m(:nonpositive))),reject=Int(sum(m(:rejected))),steps=Int(sum(m(:n))))
                push!(summary,vals)
            end
            for window in (grid[1:5],grid[2:4],grid[3:5])
                s=filter(r->r.method==method && r.d==d && r.h in window,summary)
                x=log.(getproperty.(s,:h)); x.-=mean(x)
                w=x./sum(abs2,x)
                b=getproperty.(s,:bias); err=getproperty.(s,:stderr)
                slope=sum(w.*log.(abs.(b)))
                sd=sqrt(sum((w.*err./b).^2))
                push!(slopes,(d=d,method=method,hmin=minimum(window),hmax=maximum(window),points=length(x),
                      slope=slope,delta_se=sd,resolved=all(abs.(b).>2.039513.*err)))
            end
        end
    end
    bins=readrows("angles.csv")
    density=NamedTuple[]
    for meth in methods
        A=zeros(36,16)
        for t in bins
            t.method==meth && (A[Int(t.bin),Int(t.rep)]=t.count)
        end
        @assert all(sum(A,dims=1).==100000)
        A./=100000*(pi/36)
        expected=only(r for r in summary if r.d==3 && r.method==meth && r.h==0.2)
        means=vec(sum(A.*potential.(((1:36).-0.5).*(pi/36)),dims=1)).*(pi/36)
        @assert abs(mean(means)-expected.Vtarget-expected.bias)<5*hypot(se(means),expected.stderr)+0.002
        for i in 1:36
            l=(i-1)*pi/36; u=i*pi/36
            exact=angle_target(l,u,reference(3)[3])
            push!(density,(method=meth,bin=i,theta=(l+u)/2,target=exact,density=mean(A[i,:]),se=se(A[i,:])))
        end
    end
    for (name,data) in [("summary",summary),("slopes",slopes),("density",density)]
        open(name*".csv","w") do io
            println(io,join(keys(first(data)),","))
            foreach(r->println(io,join(values(r),",")),data)
        end
    end
end
analyse()
