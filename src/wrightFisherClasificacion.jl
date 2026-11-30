# Primer paso positivo y visitas por réplica. Guía en docs/generalizacion_wright_fisher/Aplicacion_y_clasificacion.md.
const _FotoClasificacionWF = @NamedTuple{vivos::Int, cuota_primero::Union{Missing,Float64},
                                         diversidad::Union{Missing,Float64}}

mutable struct _ObservadorVisitasWF{T<:Integer}
    destinos::Vector{Vector{Int}}
    cortes::Vector{T}
    siguiente_corte::Int
    primero::Vector{T}       # Cero hasta la primera visita positiva.
    visitas::Vector{T}
    fotos::Vector{_FotoClasificacionWF}
end

function _observador_visitas(destinos, cortes::Vector{T}) where T<:Integer
    m = length(destinos)
    return _ObservadorVisitasWF(destinos, cortes, 1, zeros(T, m), zeros(T, m),
                                Vector{_FotoClasificacionWF}(undef, length(cortes)))
end

function _destinos_wf(destinos, K, N, soportes)
    estados = Vector{Int}[]
    for destino in destinos
        all(x -> x isa Integer, destino) || throw(ArgumentError("Los estados deben ser enteros."))
        d = collect(Int, destino)
        if soportes
            all(i -> 1 <= i <= K, d) && 1 <= length(d) <= N && allunique(d) ||
                throw(ArgumentError("Soporte inválido: $d"))
            sort!(d)
        else
            length(d) == K && _poblacion_wf(d) == N ||
                throw(ArgumentError("El destino debe tener K conteos con suma N."))
        end
        push!(estados, d)
    end
    !isempty(estados) && allunique(estados) || throw(ArgumentError("Se requieren destinos distintos."))
    return estados
end

function _cortes_visitas_wf(cortes, horizonte, T)
    isnothing(horizonte) || horizonte >= 0 || throw(ArgumentError("Horizonte negativo."))
    all(c -> c isa Integer && c >= 0 && (isnothing(horizonte) || c <= horizonte), cortes) ||
        throw(ArgumentError("Los cortes deben ser generaciones dentro del horizonte."))
    return sort!(unique(collect(T, cortes)))
end

# Un intervalo incluye ambos extremos. Una ocupación inicial comienza a contar en t=1.
function _observar_intervalo!(o, estado, vivos, desde, hasta, N, soportes)
    desde <= hasta || return
    primero = max(one(desde), desde)
    if primero <= hasta
        j = findfirst(==(estado), o.destinos)
        if !isnothing(j)
            iszero(o.primero[j]) && (o.primero[j] = primero)
            o.visitas[j] += (hasta - primero) + 1
        end
    end
    while o.siguiente_corte <= length(o.cortes) && o.cortes[o.siguiente_corte] <= hasta
        if soportes
            cuota = vivos == 1 ? Float64(only(estado) == 1) : missing
            diversidad = vivos == 1 ? 0.0 : missing
        else
            cuota = estado[1] / N
            diversidad = 1 - sum(x -> (x / N)^2, estado)
        end
        o.fotos[o.siguiente_corte] = (; vivos, cuota_primero=cuota, diversidad)
        o.siguiente_corte += 1
    end
end

function _cerrar_visitas(o::_ObservadorVisitasWF{T}, estado, activos, t, limite, N, soportes) where T
    fijada = length(activos) == 1
    final = isnothing(limite) ? (isempty(o.cortes) ? t : max(t, last(o.cortes))) : limite
    if t < final
        fijada || throw(ArgumentError("Falta observar la trayectoria hasta el horizonte solicitado."))
        _observar_intervalo!(o, estado, 1, t + 1, final, N, soportes)
    end
    isnothing(limite) && !fijada && throw(ArgumentError("La trayectoria termina antes de la fijación."))

    tiempos = Vector{Union{T,Float64,Missing}}(undef, length(o.destinos))
    visitas = Vector{Union{T,Float64}}(o.visitas)
    for (j, destino) in pairs(o.destinos)
        if isnothing(limite) && fijada && destino == estado
            visitas[j] = Inf                      # La cadena sigue en el vértice para siempre.
            tiempos[j] = max(one(T), o.primero[j])
        elseif !iszero(o.primero[j])
            tiempos[j] = o.primero[j]
        else
            necesarios = soportes ? destino : findall(>(0), destino)
            tiempos[j] = issubset(necesarios, activos) ? missing : Inf
        end
    end
    return (; T_positivo=tiempos, R=visitas, fotos=o.fotos)
end

function _medir_soportes_wf(o, historia, limite, N)
    ultimo = first(historia)
    fin = big(0)
    for (i, salto) in pairs(historia)
        !isnothing(limite) && salto.generacion > limite && break
        fin = if i < length(historia)
            historia[i+1].generacion - 1
        elseif length(salto.activos) == 1 || isnothing(limite)
            salto.generacion
        else
            limite
        end
        !isnothing(limite) && (fin = min(limite, fin))
        _observar_intervalo!(o, salto.activos, length(salto.activos), salto.generacion, fin, N, true)
        ultimo = salto
    end
    return _cerrar_visitas(o, ultimo.activos, ultimo.activos, fin, limite, N, true)
end

"""
    medir_trayectoria_wf(z, destinos; horizonte=size(z,2)-1, cortes=[], soportes=false)

Calcula T positivo y R por destino de una matriz de conteos ya simulada. Un paso
igual al estado inicial cuenta como retorno. Inf indica imposibilidad demostrada
y missing indica censura. Una trayectoria fijada admite extensión absorbente.
"""
function medir_trayectoria_wf(z::AbstractMatrix{<:Integer}, destinos;
                              horizonte::Union{Nothing,Integer}=size(z,2)-1, cortes=Int[], soportes=false)
    isempty(z) && throw(ArgumentError("Se requiere una trayectoria."))
    N = _poblacion_wf(view(z, :, 1))
    ds = _destinos_wf(destinos, size(z,1), N, soportes)
    o = _observador_visitas(ds, _cortes_visitas_wf(cortes, horizonte, Int))
    limite = isnothing(horizonte) ? nothing : Int(horizonte)
    t = min(size(z,2) - 1, something(limite, size(z,2) - 1))
    for n in 0:t
        actual = view(z, :, n+1)
        k = count(>(0), actual)
        estado = soportes ? findall(>(0), actual) : actual
        _observar_intervalo!(o, estado, k, n, n, N, soportes)
    end
    actual = view(z, :, t+1)
    activos = findall(>(0), actual)
    return _cerrar_visitas(o, soportes ? activos : actual, activos, t, limite, N, soportes)
end

"""Mide una historia comprimida. Pasar el horizonte original del lote de saltos."""
function medir_trayectoria_wf(historia::AbstractVector{_SaltoWF}, destinos;
                              horizonte::Union{Nothing,Integer}, cortes=Int[])
    isempty(historia) && throw(ArgumentError("Se requiere el soporte inicial."))
    # Un destino puede contener etiquetas ya ausentes al inicio.
    K = max(maximum(first(historia).activos), maximum((maximum(d; init=0) for d in destinos); init=0))
    ds = _destinos_wf(destinos, K, K, true)
    o = _observador_visitas(ds, _cortes_visitas_wf(cortes, horizonte, BigInt))
    limite = isnothing(horizonte) ? nothing : big(horizonte)
    return _medir_soportes_wf(o, historia, limite, K)
end

"""
    clasificar_wright_fisher(z0, alpha, destinos, replicas; horizonte=1000,
                             cortes=[], metodo=:multinomial, semilla=2026, paralelo=true)

Una fila de origen. R[b,j] y T_positivo[b,j] son los resultados de la réplica b.
Con :saltos los destinos son conjuntos de índices vivos y se requiere alpha=0.
Con :multinomial o :uniformes son composiciones exactas. horizonte=nothing
observa hasta fijación y continúa conceptualmente el vértice para siempre.
"""
function clasificar_wright_fisher(z0::AbstractVector{<:Integer}, alpha::Real, destinos, replicas::Int;
                                  horizonte::Union{Nothing,Integer}=1000, cortes=Int[],
                                  metodo::Symbol=:multinomial, semilla::Integer=2026, paralelo::Bool=true)
    isfinite(alpha) && alpha >= 0 || throw(ArgumentError("alpha debe ser finito y no negativo."))
    replicas > 0 && semilla >= 0 || throw(ArgumentError("Se requiere un lote positivo y semilla no negativa."))
    metodo in (:multinomial, :uniformes, :saltos) || throw(ArgumentError("Método desconocido."))
    soportes = metodo === :saltos
    soportes && !iszero(alpha) && throw(ArgumentError("Los saltos de soporte requieren alpha=0."))
    N = _poblacion_wf(z0)
    inicio = collect(Int, z0)
    activos = findall(>(0), inicio)
    ds = _destinos_wf(destinos, length(inicio), N, soportes)
    T = soportes ? BigInt : Int
    hs = _cortes_visitas_wf(cortes, horizonte, T)
    limite = isnothing(horizonte) ? nothing : T(horizonte)
    tabla = soportes && limite != 0 ? _tabla_saltos_wf(N, length(activos)) : nothing

    tiempos = Matrix{Union{T,Float64,Missing}}(undef, replicas, length(ds))
    R = Matrix{Union{T,Float64}}(undef, replicas, length(ds))
    fotos = Matrix{_FotoClasificacionWF}(undef, replicas, length(hs))
    eventos = Vector{_RegistroWF{T}}(undef, replicas)
    function correr!(b, rng)
        o = _observador_visitas(ds, hs)
        if soportes
            evento, historia = _replica_saltos_wf(inicio, tabla, limite, true, rng)
            medida = _medir_soportes_wf(o, historia, limite, N)
        else
            observar(t,z,a) = _observar_intervalo!(o, z, length(a), t, t, N, false)
            evento, final, vivos, t = _recorrer_conteos_wf(inicio, N, alpha, metodo, limite, rng, observar)
            medida = _cerrar_visitas(o, final, vivos, t, limite, N, false)
        end
        eventos[b] = evento
        tiempos[b,:] = medida.T_positivo
        R[b,:] = medida.R
        fotos[b,:] = medida.fotos
    end
    _correr_replicas_wf!(correr!, replicas, semilla, paralelo)
    return (; inicio, alpha, metodo, horizonte=limite, destinos=ds, cortes=hs,
            T_positivo=tiempos, R, fotos, eventos)
end

"""Intervalo de Wilson marginal del 95 % para una proporción de réplicas."""
function intervalo_mc_wf(exitos, replicas)
    p = exitos / replicas
    z = 1.959963984540054
    den = 1 + z^2 / replicas
    centro = (p + z^2 / (2 * replicas)) / den
    radio = z * sqrt((p*(1-p) + z^2/(4*replicas)) / replicas) / den
    return (exitos == 0 ? 0.0 : centro-radio, exitos == replicas ? 1.0 : centro+radio)
end

"""Distribución empírica de T positivo, con categorías distintas para Inf y censura."""
function distribucion_primer_paso_wf(lote, j)
    tiempos = view(lote.T_positivo, :, j)
    frecuencias = Dict{eltype(tiempos),Int}()
    for t in tiempos
        frecuencias[t] = get(frecuencias,t,0) + 1
    end
    orden(t) = ismissing(t) ? (2,0) : isinf(t) ? (1,0) : (0,t)
    return [(; tiempo=t, frecuencia=frecuencias[t], proporcion=frecuencias[t]/length(tiempos))
            for t in sort!(collect(keys(frecuencias)); by=orden)]
end

"""Agrega por destino las probabilidades, G, la fundamental transitoria y M_ii."""
function resumir_clasificacion_wf(lote)
    soportes = lote.metodo === :saltos
    activos = findall(>(0), lote.inicio)
    origen = soportes ? activos : lote.inicio
    B = length(lote.eventos)
    return map(eachindex(lote.destinos)) do j
        d = lote.destinos[j]
        etiquetas = soportes ? d : findall(>(0), d)
        diagonal = d == origen
        absorbente = length(etiquetas) == 1
        tiempos = view(lote.T_positivo, :, j)
        observados = [t for t in tiempos if !ismissing(t) && isfinite(t)]
        h = length(observados)
        pendientes = count(ismissing, tiempos)
        suma_t = sum(BigInt, observados; init=big(0))
        media_condicional = h == 0 ? missing : suma_t // h
        media_restringida = isnothing(lote.horizonte) ? missing : (suma_t + big(B-h)*lote.horizonte) // B
        if isnothing(lote.horizonte) && absorbente
            # Un vértice accesible tiene infinitas visitas con probabilidad positiva.
            G = issubset(etiquetas, activos) ? Inf : 0
            ee_G = isinf(G) || B == 1 ? missing : 0.0
        else
            visitas = view(lote.R, :, j)
            suma = sum(BigInt, visitas)
            cuadrados = sum(x -> big(x)^2, visitas)
            G = suma // B
            ee_G = B == 1 ? missing : sqrt(BigFloat(B*cuadrados - suma^2) / (big(B)^2*(B-1)))
        end
        N_fundamental = length(activos) > 1 && !absorbente ? G + Int(diagonal) : missing
        M_ii = diagonal ? (absorbente ? 1 : Inf) : missing
        ic = intervalo_mc_wf(h, B)
        (; diagonal, observados=h, imposibles=B-h-pendientes, censurados=pendientes,
           f=h/B, ic_inf=ic[1], ic_sup=ic[2], f_paso1=count(isequal(1), observados)/B,
           media_condicional, media_restringida, G, ee_G, N_fundamental, M_ii)
    end
end
