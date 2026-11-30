# Desde la raíz: julia --project=. --threads=auto scripts/sensibilidad_wright_fisher.jl
using Printf
using Statistics: mean
include(joinpath(@__DIR__, "..", "src", "wrightFisherModel.jl"))

const RAIZ_WF = dirname(@__DIR__)
const ALFAS_WF = [0.0, 0.5, 0.99, 1.0, 1.01, 1.1, 1.5]
const CORTES_WF = [25, 100, 500, 2000]

function leer_forebears()
    filas = split.(readlines(joinpath(RAIZ_WF, "data", "forebears_colombia_2014.csv"))[2:end], ',')
    return String[first(f) for f in filas], [parse(Int, last(f)) for f in filas]
end

function por_restos_mayores(conteos, N)
    total = sum(conteos)
    bases = div.(N .* conteos, total)
    orden = sortperm(rem.(N .* conteos, total); rev=true)
    bases[orden[1:(N-sum(bases))]] .+= 1
    return bases
end

function escenarios_aplicados()
    apellidos, reales = leer_forebears()
    inicial = por_restos_mayores(reales[1:4], 1000)
    conteos = [inicial, fill(250,4), [999,1,0,0], [998,2,0,0], [1000,0,0,0]]
    codigos = ["I","U","B","C","A"]
    k4 = (; caso="K4", apellidos=apellidos[1:4], origenes=conteos, destinos=conteos, codigos,
           metodo=:multinomial, alfas=ALFAS_WF, horizonte=last(CORTES_WF), cortes=CORTES_WF,
           replicas=2000, base=100_000)
    vertice = zeros(Int, length(reales))
    vertice[1] = sum(reales)
    colombia = merge(k4, (; caso="Colombia10", apellidos, origenes=[reales, vertice],
                           destinos=[reales, vertice], codigos=["I","A"], base=200_000))
    neutral = merge(k4, (; caso="K4_neutral_vida", alfas=[1.0], horizonte=nothing,
                         cortes=Int[], replicas=4096, base=300_000))
    soportes = [[i for i in 1:4 if !iszero(mask & (1 << (i-1)))] for mask in 1:15]
    sort!(soportes; by=s -> (-length(s), join(s)))
    representantes = map(soportes) do s
        z = zeros(Int, 4)
        z[s] = por_restos_mayores(inicial[s], 1000)
        z
    end
    reducido = merge(neutral, (; caso="K4_soportes_vida", origenes=representantes, destinos=soportes,
                              codigos=["S"*join(s) for s in soportes], metodo=:saltos,
                              alfas=[0.0], replicas=2048, base=400_000))
    return (k4, colombia, neutral, reducido)
end

_csv_wf(x) = string(x)
_csv_wf(::Missing) = "NA"
_csv_wf(x::Union{Rational,BigFloat}) = @sprintf("%.15g", BigFloat(x))
_csv_wf(::Nothing) = "infinito"
_fila_csv_wf(io, xs) = println(io, join((_csv_wf(x) for x in xs), ','))

function escribir_replicas(io, c, i, semilla, lote)
    for b in eachindex(lote.eventos)
        e = lote.eventos[b]
        print(io, lote.alpha, ',', semilla, ',', _csv_wf(lote.horizonte), ',', c.codigos[i], ',', b,
              ',', _csv_wf(e.primera_extincion), ',', _csv_wf(e.fijacion), ',', _csv_wf(e.apellido_fijado))
        for j in eachindex(lote.destinos)
            print(io, ',', _csv_wf(lote.T_positivo[b,j]), ',', _csv_wf(lote.R[b,j]))
        end
        for foto in view(lote.fotos, b, :)
            print(io, ',', foto.vivos, ',', _csv_wf(foto.cuota_primero), ',', _csv_wf(foto.diversidad))
        end
        println(io)
    end
end

function sensibilidad!(filas, io, ganadores, c, semilla, lote)
    B = length(lote.eventos)
    k0 = count(>(0), lote.inicio)
    for (col, h) in pairs(lote.cortes)
        fotos = view(lote.fotos, :, col)
        todos = count(f -> f.vivos == k0, fotos)
        coexisten = count(f -> f.vivos > 1, fotos)
        ic_todos = intervalo_mc_wf(todos, B)
        ic_coex = intervalo_mc_wf(coexisten, B)
        restringido = mean(e -> ismissing(e.fijacion) ? h : min(h,e.fijacion), lote.eventos)
        fila = (; caso=c.caso, N=sum(lote.inicio), K=k0, alpha=lote.alpha, H=h, replicas=B, semilla,
                todos, p_todos=todos/B, li_todos=ic_todos[1], ls_todos=ic_todos[2],
                censuradas=coexisten, p_coex=coexisten/B, li_coex=ic_coex[1], ls_coex=ic_coex[2],
                vivos_medios=mean(f -> f.vivos, fotos), cuota_Rodriguez=mean(f -> f.cuota_primero, fotos),
                diversidad=mean(f -> f.diversidad, fotos), tiempo_fijacion_restringido=restringido)
        push!(filas, fila)
        _fila_csv_wf(io, values(fila))
        for (j, apellido) in pairs(c.apellidos)
            cuenta = count(e -> !ismissing(e.fijacion) && e.fijacion <= h && e.apellido_fijado == j, lote.eventos)
            ic = intervalo_mc_wf(cuenta, B)
            _fila_csv_wf(ganadores, (c.caso,lote.alpha,h,B,semilla,j,apellido,cuenta,cuenta/B,ic...))
        end
    end
end

function ejecutar_caso!(c, tmp, archivos, sensibilidad)
    espacial = c.metodo == :saltos ? "soportes" : "conteos"
    transitorios = findall(z -> count(>(0),z)>1, c.origenes)
    reloj = Dict{Int,Tuple{Int,BigInt,BigInt}}()
    for (i, z) in pairs(c.origenes)
        _fila_csv_wf(archivos.estados, (c.caso,espacial,c.codigos[i],join(c.destinos[i],'|'),
                                        join(z,'|'),join(findall(>(0),z),'|')))
    end
    if c.metodo == :saltos
        _fila_csv_wf(archivos.fundamental, ["origen"; c.codigos[transitorios]])
        _fila_csv_wf(archivos.visitas, ["origen"; c.codigos])
    end
    open(joinpath(tmp, "replicas_"*c.caso*".csv"), "w") do raw
        cab = ["alpha","semilla","H","origen","replica","primera_extincion","fijacion","ganador"]
        for d in c.codigos
            append!(cab, ["T_"*d, "R_"*d])
        end
        for h in c.cortes
            append!(cab, ["vivos_$h","cuota_Rodriguez_$h","diversidad_$h"])
        end
        _fila_csv_wf(raw, cab)
        for (a, alpha) in pairs(c.alfas)
            for (i, z) in pairs(c.origenes)
                semilla = c.base + 100*a + i
                lote = clasificar_wright_fisher(z, alpha, c.destinos, c.replicas; semilla,
                    metodo=c.metodo, horizonte=c.horizonte, cortes=c.cortes)
                resumen = resumir_clasificacion_wf(lote)
                for (j, v) in pairs(resumen)
                    _fila_csv_wf(archivos.clasificacion, (c.caso,espacial,alpha,sum(z),length(z),
                        c.horizonte,c.replicas,semilla,c.codigos[i],c.codigos[j],values(v)...))
                end
                escribir_replicas(raw, c, i, semilla, lote)
                for v in distribucion_primer_paso_wf(lote,i)
                    _fila_csv_wf(archivos.retornos, (c.caso,alpha,c.horizonte,c.codigos[i],
                        c.replicas,semilla,v.tiempo,v.frecuencia,v.proporcion))
                end
                if i==1 && !isempty(c.cortes)
                    sensibilidad!(sensibilidad, archivos.sensibilidad, archivos.ganadores, c, semilla, lote)
                end
                if c.metodo == :saltos
                    _fila_csv_wf(archivos.visitas, (c.codigos[i], (v.G for v in resumen)...))
                end
                if c.metodo == :saltos && i in transitorios
                    _fila_csv_wf(archivos.fundamental,
                        (c.codigos[i], (resumen[j].N_fundamental for j in transitorios)...))
                    k = length(c.destinos[i])
                    n, s, q = get(reloj,k,(0,big(0),big(0)))
                    reloj[k] = (n + c.replicas, s + sum(e -> e.primera_extincion, lote.eventos),
                                q + sum(e -> e.primera_extincion^2, lote.eventos))
                end
            end
            println("Completado ", c.caso, " con alpha = ", alpha)
            flush(stdout)
        end
    end
    for k in sort!(collect(keys(reloj)))
        n, s, q = reloj[k]
        N = sum(first(c.origenes))
        # Inclusión-exclusión independiente de la tabla por sobreyecciones usada para simular.
        salidas = sum(l -> (-1)^(l+1) * binomial(big(k),l) * big(k-l)^N, 1:k)
        teoria = big(k)^N // salidas
        media = s // n
        ee = sqrt(BigFloat(n*q - s^2) / (big(n)^2*(n-1)))
        _fila_csv_wf(archivos.reloj, (N,k,n,media,ee,teoria,BigFloat(media-teoria)/ee))
    end
end

function ejecutar_aplicacion()
    casos = escenarios_aplicados()
    carpeta = joinpath(RAIZ_WF, "docs", "generalizacion_wright_fisher", "resultados")
    salida = joinpath(RAIZ_WF, "output", "clasificacion_wright_fisher")
    mkpath(carpeta)
    mkpath(salida)
    nombres = (estados="estados.csv", clasificacion="clasificacion.csv", sensibilidad="sensibilidad.csv",
               ganadores="fijaciones.csv", fundamental="fundamental_soportes.csv", visitas="G_soportes.csv",
               retornos="primer_retorno.csv", reloj="verificacion_acelerador.csv")
    mktempdir(salida) do tmp
        archivos = map(n -> open(joinpath(tmp,n), "w"), nombres)
        filas = NamedTuple[]
        try
            println(archivos.estados, "caso,espacio,id,estado,z0,indices_vivos")
            println(archivos.clasificacion, "caso,espacio,alpha,N,K,H,replicas,semilla,origen,destino,diagonal,observados,imposibles,censurados,f,ic_inf,ic_sup,f_paso1,media_condicional,media_restringida,G,ee_G,N_fundamental,M_ii")
            println(archivos.sensibilidad, "caso,N,K,alpha,H,replicas,semilla,todos,p_todos,li_todos,ls_todos,censuradas,p_coex,li_coex,ls_coex,vivos_medios,cuota_Rodriguez,diversidad,tiempo_fijacion_restringido")
            println(archivos.ganadores, "caso,alpha,H,replicas,semilla,indice,apellido,fijaciones,proporcion,li,ls")
            println(archivos.retornos, "caso,alpha,H,origen,replicas,semilla,n,frecuencia,proporcion")
            println(archivos.reloj, "N,k,replicas,espera_media_MC,error_estandar_MC,espera_media_exacta,diferencia_en_errores_estandar")
            for c in casos
                ejecutar_caso!(c, tmp, archivos, filas)
            end
        finally
            foreach(close, archivos)
        end
        grafico_sensibilidad(filas, joinpath(tmp,"sensibilidad.png"))
        for nombre in (values(nombres)..., "sensibilidad.png")
            mv(joinpath(tmp,nombre), joinpath(carpeta,nombre); force=true)
        end
        for c in casos
            nombre = "replicas_"*c.caso*".csv"
            mv(joinpath(tmp,nombre), joinpath(salida,nombre); force=true)
        end
    end
    println("Tablas y figura en ", carpeta, "\nMediciones por réplica en ", salida)
end

include(joinpath(@__DIR__, "grafico_sensibilidad_wright_fisher.jl"))
if abspath(PROGRAM_FILE) == @__FILE__
    ejecutar_aplicacion()
end
