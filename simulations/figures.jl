include("analyse.jl")
srows=readrows("summary.csv")
drows=readrows("density.csv")
labels=Dict(:Euler=>"Explicit Euler",:SE=>"SE",:Midpoint=>"Midpoint",:ScaledSE=>"Scaled SE",:Verlet=>"Verlet")
styles=Dict(:Euler=>"solid,mark=triangle*", :SE=>"densely dashed,mark=square*",
    :Midpoint=>"dashdotted,mark=diamond*,mark size=2pt",
    :ScaledSE=>"dashed,mark=o",:Verlet=>"solid,mark=x")
function command(io,name,body)
    println(io,"\\newcommand{\\",name,"}{%")
    body(io)
    println(io,"}")
end
function panel(io,d)
    for k in (:Euler,:SE,:ScaledSE,:Verlet,:Midpoint)
        println(io,"\\addplot[black,semithick,mark size=1.6pt,",styles[k],",mark options={solid},error bars/.cd,y dir=both,y explicit,error bar style={black,thin,solid},error mark options={black,mark size=1.5pt}] coordinates {")
        for r in reverse(srows)
            if r.d==d && r.method==k
                @assert abs(r.bias)>2.039513*r.stderr
                @printf(io,"(%.5f,%.10g) +- (0,%.9g)\n",r.h,abs(r.bias),2.039513*r.stderr)
            end
        end
        println(io,"};")
    end
end
function anglepanel(io)
    for k in (:Gibbs,:Euler,:SE,:ScaledSE)
        style=k==:Gibbs ? "solid,very thick,mark=none" : "semithick,mark size=1.4pt,"*styles[k]*",mark options={solid}"
        println(io,"\\addplot[black,",style,"] coordinates {")
        for r in drows
            r.method==(k==:Gibbs ? :SE : k) || continue
            @printf(io,"(%.6g,%.8g)\n",r.theta,k==:Gibbs ? r.target : r.density)
        end
        println(io,"};\\addlegendentry{",k==:Gibbs ? "Gibbs" : labels[k],"}")
    end
end
open("plot-data.tex","w") do io
    println(io,"% BEGIN GENERATED PLOTS")
    command(io,"CircleErrors",v->panel(v,1))
    command(io,"RotationErrors",v->panel(v,3))
    command(io,"RotationAngles",anglepanel)
    println(io,"% END GENERATED PLOTS")
end
