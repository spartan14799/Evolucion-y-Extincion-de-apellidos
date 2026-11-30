# julia --project=. --threads=auto scripts/teoria_modelo_reducido.jl
using Printf: @sprintf
import Plots
include(joinpath(@__DIR__, "..", "src", "wrightFisherModel.jl"))
include(joinpath(@__DIR__, "..", "src", "wrightFisherTeoriaReducida.jl"))
include(joinpath(@__DIR__, "..", "src", "experiments", "wrightFisherContraste.jl"))

const SALIDA_TEORIA_REDUCIDA = joinpath(dirname(@__DIR__), "docs", "generalizacion_wright_fisher",
                                        "resultados", "teoria_reducida")

exacto(x) = string(x)
exacto(::Missing) = "NA"
function exacto(x::Rational)
    isinf(x) && return "Inf"
    isone(denominator(x)) && return string(numerator(x))
    return string(numerator(x), '/', denominator(x))
end
decimal(x) = @sprintf("%.15g", BigFloat(x))
decimal(::Missing) = "NA"
# Preserva la diferencia cuando un decimal ordinario se imprimiría como uno.
probabilidad(x::Rational) = 0 < 1-x < 1//big(10)^12 ? "1-" * decimal(1-x) : decimal(x)
fila_csv(io, xs) = println(io, join(xs, ','))

function matriz_csv(carpeta, nombre, etiquetas, matriz)
    open(joinpath(carpeta, nombre), "w") do io
        fila_csv(io, ["origen"; etiquetas])
        for (i,id) in pairs(etiquetas)
            fila_csv(io, (id, exacto.(matriz[i,:])...))
        end
    end
end

function escribir_teoria(carpeta, t, ids)
    matriz_csv(carpeta, "P.csv", ids, t.P)
    matriz_csv(carpeta, "F.csv", ids, t.F)
    matriz_csv(carpeta, "G.csv", ids, t.G)
    matriz_csv(carpeta, "N_fundamental.csv", ids[t.transitorios], t.fundamental)
    open(joinpath(carpeta, "R_ley.csv"), "w") do io
        println(io, "origen,destino,P_R_0,P_R_positivo,delta_destino,P_R_infinito")
        for i in eachindex(ids), j in eachindex(ids)
            ley = ley_visitas_reducida(t,i,j)
            fila_csv(io, (ids[i],ids[j],exacto.(values(ley))...))
        end
    end
    open(joinpath(carpeta,"primeros_pasos_exactos.csv"), "w") do io
        println(io,"origen,destino,P_T_1,P_T_infinito,media_si_llega,M_ij")
        for i in eachindex(ids), j in eachindex(ids)
            fila_csv(io, (ids[i],ids[j],exacto(t.P[i,j]),exacto(1-t.F[i,j]),
                         exacto(t.media_condicional[i,j]),exacto(t.M[i,j])))
        end
    end
end

function comparar_retorno(io, t, lote, i, id, semilla, reloj)
    v = view(lote.T_positivo,:,i)
    B = length(v)
    unos = count(isequal(1),v)
    nunca = count(isinf,v)
    finitos = B-nunca
    suma = sum((big(tiempo) for tiempo in v if isfinite(tiempo)); init=big(0))
    media_finita = finitos > 0 ? suma//finitos : missing
    media_total = nunca > 0 ? Inf : suma//B
    delta = t.delta[i]
    delta_mc = isnothing(reloj) ? 0 : reloj.delta_mc
    espera = iszero(delta) ? Inf : inv(delta)
    espera_mc = isnothing(reloj) ? Inf : reloj.total//B
    z = if isnothing(reloj)
        missing
    else
        # Varianza de G geométrica en {1,2,...}: (1-delta)/delta^2.
        BigFloat((espera_mc-espera)*delta) / sqrt(BigFloat((1-delta)/B))
    end
    fila_csv(io, (id,length(t.estados[i]),B,semilla,probabilidad(t.F[i,i]),0,decimal(delta),
        exacto(t.M[i,i]),unos,finitos-unos,nunca,decimal(big(finitos)//B),decimal(media_finita),
        decimal(media_total),decimal(delta_mc),decimal(espera),decimal(espera_mc),decimal(z)))
end

function comparar_par(archivos, t, lote, resumen, ids, i, j, semilla, reloj)
    B = length(lote.eventos)
    v = resumen[j]
    m = medidas_par_reducido(t,lote,v,i,j,reloj)
    f = t.F[i,j]
    n = ismissing(m.n_mc) ? missing : t.fundamental[i,j]
    fila_csv(archivos.pares, (ids[i],ids[j],B,semilla,probabilidad(t.P[i,j]),decimal(m.p1),
        probabilidad(m.p_reloj),decimal(m.p_reloj-t.P[i,j]),probabilidad(f),decimal(m.f_mc),
        decimal(m.f_mc-f),decimal(v.ic_inf),decimal(v.ic_sup),decimal(t.G[i,j]),decimal(m.g_mc),
        decimal(m.dif_g),decimal(m.rel_g),decimal(m.ee_g),decimal(m.z_g),decimal(n),decimal(m.n_mc),
        decimal(m.n_mc-n),decimal(t.media_condicional[i,j]),decimal(v.media_condicional)))

    ley = ley_visitas_reducida(t,i,j)
    fila_csv(archivos.ley, (ids[i],ids[j],B,semilla,decimal(ley.p_cero),decimal(m.p_cero_mc),
        decimal(ley.p_infinito),decimal(m.p_inf_mc),m.umbral,decimal(m.cola),m.excedencias,
        decimal(big(m.excedencias)//B),decimal(BigFloat(m.excedencias)/B-m.cola),decimal.(m.ic_cola)...))
    return m.z_g
end

function figura_discrepancias(archivo, ids, discrepancias)
    withenv("GKSwstype"=>"100", "GKS_WSTYPE"=>"100") do
        Plots.savefig(grafico_discrepancias(ids,discrepancias),archivo)
    end
end

function repetir_discrepancias(carpeta, t, ids, discrepancias, B, semilla_base)
    open(joinpath(carpeta,"repeticion_independiente.csv"), "w") do io
        println(io,"origen,destino,replicas_iniciales,z_inicial,replicas_nuevas,semilla_nueva,G_teoria,G_MC_nuevo,dif_G_pct_nueva,EE_nuevo,z_nuevo")
        for r in confirmar_discrepancias(t,discrepancias,B,semilla_base)
            fila_csv(io, (ids[r.i],ids[r.j],B,decimal(discrepancias[r.i,r.j]),r.replicas,r.semilla,
                decimal(t.G[r.i,r.j]),decimal(r.mc),decimal(r.relativo),decimal(r.ee),decimal(r.z)))
        end
    end
end

function contrastar_acelerador(carpeta, t, ids, B, semilla_base)
    nombres = (pares="comparacion_por_par.csv", ley="comparacion_ley_R.csv", retorno="retornos_y_reloj.csv")
    archivos = map(n -> open(joinpath(carpeta,n), "w"), nombres)
    ntrans = length(t.transitorios)
    discrepancias = fill(NaN, ntrans,ntrans)
    ejemplo_R = Matrix{Union{BigInt,Float64}}(undef,length(ids),length(ids))
    try
        println(archivos.pares, "origen,destino,replicas,semilla,P_teoria,P_MC_paso1,P_MC_reloj,dif_P_reloj,F_teoria,F_MC,dif_F,IC_F_inf,IC_F_sup,G_teoria,G_MC,dif_G,dif_G_pct,EE_G_teorico,z_G,N_teoria,N_MC,dif_N,T_cond_teoria,T_cond_MC")
        println(archivos.ley, "origen,destino,replicas,semilla,P_R0,P_R0_MC,P_Rinf,P_Rinf_MC,umbral,P_cola,excedencias,P_cola_MC,dif_cola,IC_inf,IC_sup")
        println(archivos.retorno, "origen,k,replicas,semilla,P_T1,P_2_hasta_finito,P_Tinf,M_ii,MC_T1,MC_2_hasta_finito,MC_Tinf,f_MC,media_cond_MC,media_bruta_T_MC,delta_MC_reloj,espera_salida,espera_salida_MC,z_espera")
        for (i,s) in pairs(t.estados)
            semilla = semilla_base+i
            lote = clasificar_wright_fisher(inicio_en_soporte(t,s),0,t.estados,B; metodo=:saltos,
                                             horizonte=nothing, semilla)
            resumen = resumir_clasificacion_wf(lote)
            reloj = length(s)>1 ? primer_salto(lote,i) : nothing
            ejemplo_R[i,:] = lote.R[1,:]
            comparar_retorno(archivos.retorno,t,lote,i,ids[i],semilla,reloj)
            for j in eachindex(ids)
                z = comparar_par(archivos,t,lote,resumen,ids,i,j,semilla,reloj)
                if i <= ntrans && j <= ntrans && !ismissing(z)
                    discrepancias[i,j] = Float64(z)
                end
            end
        end
    finally
        foreach(close, archivos)
    end
    matriz_csv(carpeta, "R_una_trayectoria_por_origen.csv", ids, ejemplo_R)
    repetir_discrepancias(carpeta,t,ids,discrepancias,B,semilla_base)
    ntrans>0 && figura_discrepancias(joinpath(carpeta,"discrepancias_G.png"),ids[t.transitorios],discrepancias)
end

function ejecutar_teoria_reducida(; N=1000, K=4, replicas=2048, semilla_base=400100,
                                  directorio=SALIDA_TEORIA_REDUCIDA)
    replicas > 0 || throw(ArgumentError("Se requiere al menos una réplica."))
    t = teoria_soportes_wf(N,K)
    ids = ["S"*join(s, K<10 ? "" : "_") for s in t.estados]
    mkpath(directorio)
    mktempdir(directorio) do tmp
        escribir_teoria(tmp,t,ids)
        contrastar_acelerador(tmp,t,ids,replicas,semilla_base)
        for nombre in readdir(tmp)
            mv(joinpath(tmp,nombre),joinpath(directorio,nombre); force=true)
        end
    end
    println("N = $N, K = $K, $(length(ids)) soportes, $replicas réplicas por origen. Resultados en $directorio")
end

if abspath(PROGRAM_FILE) == @__FILE__
    ejecutar_teoria_reducida()
end
