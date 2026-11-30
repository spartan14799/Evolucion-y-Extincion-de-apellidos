# Monte Carlo por trayectorias independientes. Véase docs/code/monteCarloWrightFisher.md.
import Random

const _RegistroWF{T} = NamedTuple{(:primera_extincion, :fijacion, :apellido_fijado),
    Tuple{Union{Missing,T}, Union{Missing,T}, Union{Missing,Int}}}

function _eventos_finales_wf(primera_extincion, t, activos)
    if length(activos) == 1
        return (; primera_extincion, fijacion=t, apellido_fijado=only(activos))
    end
    return (; primera_extincion, fijacion=missing, apellido_fijado=missing)
end

function _recorrer_conteos_wf(z0, N, alpha, metodo, horizonte, rng, observar)
    actual = copy(z0)
    siguiente = similar(actual)
    activos = findall(>(0), actual)
    k_inicial = length(activos)
    p = Vector{promote_type(Float64, typeof(alpha))}()
    primera_extincion = missing
    t = 0
    isnothing(observar) || observar(t, actual, activos)
    while length(activos) > 1 && (isnothing(horizonte) || t < horizonte)
        _paso_wf!(siguiente, actual, activos, p, N, alpha, metodo, rng)
        actual, siguiente = siguiente, actual
        t = Base.Checked.checked_add(t, 1)
        if ismissing(primera_extincion) && length(activos) < k_inicial
            primera_extincion = t
        end
        isnothing(observar) || observar(t, actual, activos)
    end
    eventos = _eventos_finales_wf(primera_extincion, t, activos)
    return eventos, actual, activos, t
end

function _replica_conteos_wf(z0, N, alpha, metodo, horizonte, guardar, rng)
    historia = guardar ? Vector{Vector{Int}}() : nothing
    observar = guardar ? ((t, z, activos) -> push!(historia, copy(z))) : nothing
    eventos, _, _, _ = _recorrer_conteos_wf(z0, N, alpha, metodo, horizonte, rng, observar)
    return eventos, guardar ? reduce(hcat, historia) : nothing
end

function _correr_replicas_wf!(correr!, replicas, semilla, paralelo)
    flujo = _flujos_wf(semilla, replicas)
    if paralelo && Threads.nthreads() > 1
        Threads.@threads for i in 1:replicas
            correr!(i, flujo(i))
        end
    else
        for i in 1:replicas
            correr!(i, flujo(i))
        end
    end
    return nothing
end

function _flujos_wf(semilla, replicas)
    @static if isdefined(Random, :jump_128!)
        maestro = Random.Xoshiro(semilla)
        flujos = Vector{typeof(maestro)}(undef, replicas)
        for i in eachindex(flujos)
            flujos[i] = copy(maestro)
            Random.jump_128!(maestro)
        end
        return i -> flujos[i]
    else
        # Compatibilidad con las versiones anteriores de Julia admitidas por Project.toml.
        prefijo = big(semilla) << 64
        return i -> Random.MersenneTwister(prefijo + (i - 1))
    end
end

function _resumen_montecarlo_wf(eventos, K)
    fijaciones = zeros(Int, K)
    for evento in eventos
        if !ismissing(evento.apellido_fijado)
            fijaciones[evento.apellido_fijado] += 1
        end
    end
    replicas = length(eventos)
    censuradas = replicas - sum(fijaciones)
    probabilidad_observada = fijaciones ./ replicas
    error_mc = sqrt.(probabilidad_observada .* (1 .- probabilidad_observada) ./ replicas)
    return (; replicas, censuradas, fijaciones, probabilidad_observada, error_mc)
end

"""
    montecarlo_wright_fisher(z0, alpha, replicas; metodo=:multinomial, horizonte=1000,
                             semilla=2026, paralelo=true, guardar_trayectorias=false)
    montecarlo_wright_fisher(N, K, alpha, replicas; ...)

Simula réplicas desde el mismo `z0` hasta la fijación o el horizonte (inclusivo).
Con `horizonte=nothing` continúa hasta la fijación. Cada réplica tiene su propio
flujo aleatorio, determinado por la semilla y su posición en el lote.
La forma con `N, K` sortea un estado inicial multinomial uniforme propio para cada réplica.

`eventos[i]` contiene primera extinción, fijación y apellido fijado. `missing`
indica un evento sin observar. `resumen` usa todas las réplicas como denominador.
Al guardar trayectorias se obtienen matrices de conteos con `:multinomial` o
`:uniformes`, y cambios de soporte con tiempos `BigInt` con `:saltos` (alpha = 0).
"""
function montecarlo_wright_fisher(z0::AbstractVector{<:Integer}, alpha::Real, replicas::Int; opciones...)
    N = _poblacion_wf(z0)
    inicio = collect(Int, z0)
    return _lote_wf(rng -> inicio, N, length(inicio), count(>(0), inicio), alpha, replicas; opciones...)
end

function montecarlo_wright_fisher(N::Int, K::Int, alpha::Real, replicas::Int; opciones...)
    N > 0 && K > 0 || throw(ArgumentError("N y K deben ser positivos."))
    inicial = Multinomial(N, fill(1 / K, K))
    return _lote_wf(rng -> rand(rng, inicial), N, K, min(N, K), alpha, replicas; opciones...)
end

function _lote_wf(generar_inicio, N, K, k_max, alpha, replicas; metodo::Symbol=:multinomial,
                  horizonte::Union{Nothing,Integer}=1000, semilla::Integer=2026,
                  paralelo::Bool=true, guardar_trayectorias::Bool=false)
    isfinite(alpha) && alpha >= 0 || throw(ArgumentError("alpha debe ser finito y no negativo."))
    replicas > 0 || throw(ArgumentError("Se requiere al menos una réplica."))
    semilla >= 0 || throw(ArgumentError("La semilla debe ser no negativa."))
    isnothing(horizonte) || horizonte >= 0 || throw(ArgumentError("El horizonte debe ser no negativo."))
    metodo in (:multinomial, :uniformes, :saltos) || throw(ArgumentError("Método desconocido: $metodo"))
    saltos = metodo === :saltos
    saltos && !iszero(alpha) && throw(ArgumentError("Los saltos de soporte requieren alpha = 0."))
    T = saltos ? BigInt : Int
    limite = isnothing(horizonte) ? nothing : T(horizonte)
    tabla = saltos && limite != 0 ? _tabla_saltos_wf(N, k_max) : nothing
    eventos = Vector{_RegistroWF{T}}(undef, replicas)
    historia_por_replica = saltos ? Vector{_SaltoWF} : Matrix{Int}
    trayectorias = guardar_trayectorias ? Vector{historia_por_replica}(undef, replicas) : nothing

    function correr!(i, rng)
        inicio = generar_inicio(rng)
        registro, historia = if saltos
            _replica_saltos_wf(inicio, tabla, limite, guardar_trayectorias, rng)
        else
            _replica_conteos_wf(inicio, N, alpha, metodo, limite, guardar_trayectorias, rng)
        end
        eventos[i] = registro
        guardar_trayectorias && (trayectorias[i] = historia)
        return nothing
    end
    _correr_replicas_wf!(correr!, replicas, semilla, paralelo)
    resumen = _resumen_montecarlo_wf(eventos, K)
    return (; eventos, trayectorias, resumen, horizonte=limite)
end
