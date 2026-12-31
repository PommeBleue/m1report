module Charts
using Printf
export chart, axes!, curve!, guide!, label!, nice, col, num

const ink = "#152e42"
const muted = "#4a6173"
const palette = ["#045bb0", "#ca4f12", "#008474", "#8144a8", "#a02758", "#182430"]
col(i) = palette[i]
num(x) = @sprintf("%.4g",x)
px(x) = round(x; digits=2)
esc(x) = replace(string(x), "&"=>"&amp;", "<"=>"&lt;", ">"=>"&gt;", "\""=>"&quot;")

function label!(io,x,y,s; size=15, color=ink, weight=400, align="start")
    println(io,"""<text x="$(px(x))" y="$(px(y))" text-anchor="$align" fill="$color" font-size="$size" font-weight="$weight">$(esc(s))</text>""")
end
function line!(io,x,y,u,v; color="#dce4eb", width=1, dash="none")
    println(io,"""<line x1="$(px(x))" y1="$(px(y))" x2="$(px(u))" y2="$(px(v))" stroke="$color" stroke-width="$width" stroke-dasharray="$dash"/>""")
end
function dot!(io,x,y,i; radius=4.2)
    c=col(i)
    shape = ("circle","square","diamond","triangle","cross","circle")[i]
    r=radius
    print(io,"""<g transform="translate($(px(x)) $(px(y)))" fill="$c" stroke="$c" stroke-width="1.5">""")
    if shape=="circle"
        print(io,"""<circle r="$r"/>""")
    elseif shape=="square"
        print(io,"""<rect x="$(-r)" y="$(-r)" width="$(2r)" height="$(2r)"/>""")
    elseif shape=="diamond"
        print(io,"""<path d="M0 -6L6 0 0 6 -6 0Z"/>""")
    elseif shape=="triangle"
        print(io,"""<path d="M0 -6L5 4 -5 4Z"/>""")
    else
        print(io,"""<path d="M-5 -5L5 5M-5 5L5 -5" stroke-width="2.8"/>""")
    end
    println(io,"</g>")
end
function chart(draw,title,subtitle,legend,height,note)
    io=IOBuffer()
    println(io,"""<svg xmlns="http://www.w3.org/2000/svg" width="1100" height="$height" viewBox="0 0 1100 $height" font-family="DejaVu Sans,Arial,sans-serif">
    <title>$(esc(title))</title><rect width="1100" height="$height" fill="white"/>""")
    label!(io,36,43,title;size=27,weight=700)
    label!(io,36,73,subtitle;color=muted,size=16)
    x=39
    for (i,key) in legend
        println(io,"""<g data-key="$i" aria-label="$(esc(key))">""")
        line!(io,x,109,x+29,109;color=col(i),width=2.7,dash=i==6 ? "6 4" : "none")
        i!=6 && dot!(io,x+14,109,i)
        label!(io,x+39,114,key;weight=600)
        println(io,"</g>")
        x+=72+10*length(key)
    end
    line!(io,36,134,1064,134)
    draw(io)
    line!(io,36,height-54,1064,height-54)
    label!(io,36,height-21,note;color=muted,size=14)
    println(io,"</svg>")
    String(take!(io))
end

# Expand the range outwards to simple labelled grid lines.
function nice(lo,hi)
    hi>lo || return [lo-1,lo,lo+1]
    unit=10.0^floor(log10((hi-lo)/4))
    step=unit*first(v for v in (1,1.5,2,2.5,3,4,5,6,8,10) if v*unit>=(hi-lo)/5)
    collect(floor(lo/step):ceil(hi/step)).*step
end
function axes!(io,left,top,w,h,title,xt,yt,xlabel;
               xl=num.(xt),yl=num.(yt),fx=identity,fy=identity,xpad=0.0)
    X(x)=left+xpad+(w-2xpad)*(fx(x)-fx(first(xt)))/(fx(last(xt))-fx(first(xt)))
    Y(y)=top+h-5-(h-10)*(fy(y)-fy(first(yt)))/(fy(last(yt))-fy(first(yt)))
    label!(io,left-6,top-16,title;size=17,weight=700)
    for (x,tick) in zip(xt,xl)
        line!(io,X(x),top,X(x),top+h;color="#eef2f6")
        label!(io,X(x),top+h+22,tick;align="middle",color=muted,size=13)
    end
    for (y,tick) in zip(yt,yl)
        line!(io,left,Y(y),left+w,Y(y);color=y==0 ? "#93a9b9" : "#dae2ea")
        label!(io,left-11,Y(y)+5,tick;align="end",color=muted,size=13)
    end
    label!(io,left+w/2,top+h+45,xlabel;align="middle",color=muted,size=14)
    (;io,X,Y,left,w)
end
function guide!(a,y)
    println(a.io,"""<g data-series="6">""")
    line!(a.io,a.left,a.Y(y),a.left+a.w,a.Y(y);color=col(6),width=1.6,dash="6 4")
    println(a.io,"</g>")
end

function curve!(a,x,y,i; bars=nothing, tips=nothing, points=true, connect=true,
                dx=0, width=2.4, dashed=false)
    io=a.io
    xx=a.X.(x).+dx
    yy=a.Y.(y)
    @assert length(xx)==length(yy) && all(isfinite,xx) && all(isfinite,yy)
    println(io,"""<g data-series="$i">""")
    if connect
        coords=join(("$(px(u)),$(px(v))" for (u,v) in zip(xx,yy))," ")
        dash=dashed ? "7 5" : "none"
        println(io,"""<polyline points="$coords" fill="none" stroke="$(col(i))" stroke-width="$width" stroke-linejoin="round" stroke-dasharray="$dash"/>""")
    end
    if points
        for k in eachindex(xx)
            u=xx[k]
            print(io,"<g>")
            isnothing(tips) || print(io,"<title>$(esc(tips[k]))</title>")
            if !isnothing(bars)
                l,r=a.Y(bars[1][k]),a.Y(bars[2][k])
                line!(io,u,l,u,r;color=col(i),width=1.7)
                for v in (l,r)
                    line!(io,u-5,v,u+5,v;color=col(i),width=1.7)
                end
            end
            dot!(io,u,yy[k],i)
            print(io,"</g>")
        end
    end
    println(io,"</g>")
end
end
