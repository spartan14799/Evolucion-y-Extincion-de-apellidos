# Mediciones compartidas por el script y el cuaderno Pluto del contraste reducido.
using Printf: @sprintf
import Plots

function inicio_en_soporte(t,s)
    # Cualquier composición con este soporte y población induce la misma ley reducida.
    inicio = zeros(Int,t.K)
    inicio[s] .= div(t.N,length(s))
    inicio[first(s)] += rem(t.N,length(s))
    return inicio
end

# Primera permanencia y primer destino del salto, por réplica independiente.
function primer_salto(lote, i)
    B = length(lote.eventos)
    m = length(lote.destinos)
    saltos = zeros(Int,m)
    total = big(0)
    for b in 1:B
        espera = lote.eventos[b].primera_extincion
        total += espera
        j = only(j for j in 1:m if j != i && isequal(lote.T_positivo[b,j], espera))
        saltos[j] += 1
    end
    delta_mc = big(B)//total
    P_mc = [big(n)//total for n in saltos]
    P_mc[i] = 1-delta_mc
    return (; total, saltos, delta_mc, P_mc)
end

function error_media_visitas(t, i, j, replicas)
    f, delta = t.F[i,j], t.delta[j]
    return iszero(delta) ? missing : sqrt(BigFloat(f*(2-delta-f)/replicas))/BigFloat(delta)
end

"""Contraste de un par de soportes usando las observaciones de vida completa de un lote."""
function medidas_par_reducido(t, lote, v, i, j, reloj)
    B = length(lote.eventos)
    tiempos = view(lote.T_positivo,:,j)
    visitas = view(lote.R,:,j)
    f_mc = big(v.observados)//B
    p1 = big(count(isequal(1),tiempos))//B
    p_reloj = isnothing(reloj) ? p1 : reloj.P_mc[j]
    infinitas = count(isinf,visitas)
    g_mc = infinitas > 0 ? big(1)//0 : sum(BigInt,visitas)//B
    g = t.G[i,j]
    dif_g = isfinite(g) && isfinite(g_mc) ? g_mc-g : missing
    rel_g = isfinite(g) && g>0 ? 100*dif_g/g : missing
    ee_g = error_media_visitas(t,i,j,B)
    z_g = !ismissing(ee_g) && ee_g>0 ? BigFloat(dif_g)/ee_g : missing
    transitorios = i in t.transitorios && j in t.transitorios
    n_mc = transitorios ? g_mc+(i==j) : missing

    ley = ley_visitas_reducida(t,i,j)
    if iszero(ley.delta)
        umbral, cola, excedencias = Inf, BigFloat(ley.p_infinito), infinitas
    else
        umbral = ceil(BigInt,inv(ley.delta))
        cola = cola_visitas_reducida(ley,umbral)
        excedencias = count(>=(umbral),visitas)
    end
    return (; f_mc, p1, p_reloj, g_mc, n_mc, dif_g, rel_g, ee_g, z_g,
            p_cero_mc=big(count(iszero,visitas))//B, p_inf_mc=big(infinitas)//B,
            umbral, cola, excedencias, ic_cola=intervalo_mc_wf(excedencias,B))
end

function grafico_discrepancias(ids, discrepancias)
    valores = filter(isfinite,vec(discrepancias))
    escala = max(3.0, maximum(abs,valores))
    eje = (collect(eachindex(ids)),ids)
    withenv("GKSwstype"=>"100", "GKS_WSTYPE"=>"100") do
        p = Plots.heatmap(discrepancias; xticks=eje, yticks=eje, yflip=true,
            xlabel="Soporte visitado", ylabel="Soporte inicial",
            title="Visitas medias por soporte · Monte Carlo frente al cálculo exacto",
            color=Plots.cgrad(["#215B94","#F9F7F1","#AA4827"]), clims=(-escala,escala),
            colorbar_title="Errores estándar", background_color_inside="#E3E8EB",
            xlims=(0.5,length(ids)+0.5), ylims=(0.5,length(ids)+0.5), grid=false, xrotation=40, tickfontsize=9,
            size=(850,640), dpi=135, margin=5Plots.mm, framestyle=:box, widen=false)
        for i in axes(discrepancias,1), j in axes(discrepancias,2)
            x = discrepancias[i,j]
            isfinite(x) || continue
            color = abs(x)>0.65escala ? :white : :black
            Plots.annotate!(p,j,i,Plots.text(@sprintf("%.2f",x),8,color))
        end
        p
    end
end

"""Nueva semilla y ocho veces más réplicas para las entradas con |z| > 1,96."""
function confirmar_discrepancias(t, discrepancias, B, semilla_base)
    replicas = 8B
    resultados = NamedTuple[]
    for i in t.transitorios
        indices = findall(z -> isfinite(z) && abs(z)>1.96, view(discrepancias,i,:))
        isempty(indices) && continue
        semilla = semilla_base + 1_000_000 + i
        lote = clasificar_wright_fisher(inicio_en_soporte(t,t.estados[i]),0,t.estados[indices],
            replicas; metodo=:saltos, horizonte=nothing, semilla)
        for (col,j) in pairs(indices)
            g = t.G[i,j]
            mc = sum(BigInt,view(lote.R,:,col))//replicas
            ee = error_media_visitas(t,i,j,replicas)
            push!(resultados, (; i,j,replicas,semilla,mc,ee,relativo=100*(mc-g)/g,z=BigFloat(mc-g)/ee))
        end
    end
    return resultados
end
