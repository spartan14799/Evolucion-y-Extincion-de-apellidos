# Figura del ejercicio aplicado. Los puntos corresponden a los valores de alpha ensayados.
import Plots

function grafico_sensibilidad(filas, archivo)
    alfas = sort(unique(f.alpha for f in filas))
    cortes = sort(unique(f.H for f in filas))
    etiquetas = replace.(string.(alfas), "." => ",")
    paneles = Plots.Plot[]
    colores = ["#245487", "#168278", "#C07812", "#853D6D"]
    marcas = [:circle, :diamond, :utriangle, :square]
    for (r, campo) in enumerate((:p_todos,:p_coex)), (c, caso) in enumerate(("K4","Colombia10"))
        titulo = r==2 ? "" : (caso=="K4" ? "Cuatro apellidos · N = 1 000" : "Diez apellidos · N = 6 276 781")
        eje_y = c==2 ? "" : (r==1 ? "Conservan todos (%)" : "Coexisten dos o más (%)")
        p = Plots.plot(; title=titulo, ylabel=eje_y, xlabel=r==2 ? "Exponente α" : "",
            xticks=(eachindex(alfas),etiquetas), yticks=0:25:100, ylims=(-5,105), xlims=(0.8,length(alfas)+0.2),
            legend=r==1 && c==1 ? :bottomleft : false, foreground_color_legend=nothing,
            framestyle=:box, gridalpha=0.15)
        for (k,h) in pairs(cortes)
            serie = sort([f for f in filas if f.H==h && f.caso==caso]; by=f->f.alpha)
            Plots.plot!(p, eachindex(alfas), [100*getproperty(f,campo) for f in serie];
                label="H = $h", lw=2, marker=marcas[k], markersize=3.5,
                markerstrokewidth=0, color=colores[k])
        end
        push!(paneles,p)
    end
    withenv("GKSwstype"=>"100", "GKS_WSTYPE"=>"100") do
        figura = Plots.plot(paneles...; layout=(2,2), size=(1000,620), dpi=145,
                            margin=4Plots.mm, titlefontsize=11, guidefontsize=10)
        Plots.savefig(figura,archivo)
    end
end
