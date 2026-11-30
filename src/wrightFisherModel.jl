# Wright–Fisher generalizado para conteos de apellidos.
# Guía de uso y fundamento de los dos muestreos en docs/code/wrightFisherModel.md.

using Distributions: Multinomial
using Random: AbstractRNG, default_rng, rand!

function _probabilidades_apellidos_activos!(p, conteos, alpha, N)
    resize!(p, length(conteos))
    if iszero(alpha)
        fill!(p, 1 / length(conteos))
    elseif isone(alpha)
        p .= conteos ./ N
    else
        # Dividir por el máximo conserva las probabilidades y evita desbordar zᵢ^α.
        p .= (conteos ./ maximum(conteos)) .^ alpha
        p ./= sum(p)
    end
    return p
end

function _poblacion_wf(z0)
    all(>=(0), z0) || throw(ArgumentError("Los conteos iniciales deben ser no negativos."))
    N = mapreduce(Int, Base.Checked.checked_add, z0; init=0)
    N > 0 || throw(ArgumentError("La población inicial debe tener al menos una persona."))
    return N
end

function _paso_wf!(siguiente, actual, activos, p, N, alpha, metodo, rng)
    fill!(siguiente, 0)
    _probabilidades_apellidos_activos!(p, view(actual, activos), alpha, N)
    destino = view(siguiente, activos)
    if metodo === :multinomial
        rand!(rng, Multinomial(N, p), destino)
    else
        _muestrear_con_uniformes!(rng, destino, N, p)
    end
    filter!(i -> siguiente[i] > 0, activos)
    return siguiente
end

function _muestrear_con_uniformes!(rng, siguiente, N, p)
    acumuladas = cumsum(p)
    acumuladas ./= last(acumuladas)  # El último intervalo termina exactamente en 1.
    fill!(siguiente, 0)
    for _ in 1:N
        # La primera acumulada estrictamente mayor que U indica el apellido.
        i = searchsortedlast(acumuladas, rand(rng)) + 1
        siguiente[i] += 1
    end
    return siguiente
end

"""
    simular_wright_fisher(z0, alpha, generaciones; metodo=:multinomial, rng=default_rng())

Simula una trayectoria desde los conteos iniciales `z0`, con población constante
y exponente `alpha` finito y no negativo. Cada apellido presente se transmite
con probabilidad proporcional a su conteo elevado a `alpha`.

Devuelve una matriz entera con una fila por apellido. La columna `n + 1`
contiene los conteos de la generación `n`, incluida la generación inicial.
Los métodos `:multinomial` y `:uniformes` muestrean la misma ley de transición.
"""
function simular_wright_fisher(z0::AbstractVector{<:Integer}, alpha::Real, generaciones::Int;
                              metodo::Symbol=:multinomial, rng::AbstractRNG=default_rng())
    generaciones >= 0 || throw(ArgumentError("El número de generaciones debe ser no negativo."))
    isfinite(alpha) && alpha >= 0 || throw(ArgumentError("alpha debe ser finito y no negativo."))
    metodo in (:multinomial, :uniformes) || throw(ArgumentError("Usa :multinomial o :uniformes."))
    N = _poblacion_wf(z0)

    trayectoria = zeros(Int, length(z0), generaciones + 1)
    trayectoria[:, 1] = z0
    activos = findall(>(0), view(trayectoria, :, 1))
    p = Vector{promote_type(Float64, typeof(alpha))}()
    for n in 1:generaciones
        if length(activos) == 1
            trayectoria[only(activos), n+1:end] .= N
            break
        end

        _paso_wf!(view(trayectoria, :, n + 1), view(trayectoria, :, n),
                  activos, p, N, alpha, metodo, rng)
    end
    return trayectoria
end

"""Extrae la primera pérdida de un apellido inicialmente presente, la fijación y su ganador."""
function eventos_wright_fisher(trayectoria::AbstractMatrix{<:Integer})
    isempty(trayectoria) && throw(ArgumentError("Se requiere al menos la generación inicial."))
    iniciales = count(>(0), view(trayectoria, :, 1))
    iniciales > 0 || throw(ArgumentError("La población inicial está vacía."))
    primera_extincion = missing
    for (columna, z) in enumerate(eachcol(trayectoria))
        vivos = count(>(0), z)
        generacion = columna - 1
        if ismissing(primera_extincion) && vivos < iniciales
            primera_extincion = generacion
        end
        if vivos == 1
            return (; primera_extincion, fijacion=generacion, apellido_fijado=findfirst(>(0), z))
        end
    end
    return (; primera_extincion, fijacion=missing, apellido_fijado=missing)
end

include("wrightFisherSaltos.jl")
include("wrightFisherMonteCarlo.jl")
include("wrightFisherClasificacion.jl")
