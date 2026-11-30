# Cadena de soportes para alpha = 0. Véase docs/code/monteCarloWrightFisher.md.
using Random: shuffle!

struct _SalidaSoporteWF
    probabilidad::Rational{BigInt}
    acumulados::Vector{BigInt}  # Pesos de salir hacia 1, 2, ..., k-1 apellidos.
end

function _tabla_saltos_wf(N, k_inicial)
    filas = _SalidaSoporteWF[]
    sobreyectivas = BigInt[1]  # Asignaciones que ocupan exactamente j etiquetas dadas.
    for k in 2:k_inicial
        total = big(k)^N
        acumulados = BigInt[]
        salidas = big(0)
        for j in 1:(k - 1)
            salidas += binomial(big(k), j) * sobreyectivas[j]
            push!(acumulados, salidas)
        end
        push!(filas, _SalidaSoporteWF(salidas // total, acumulados))
        push!(sobreyectivas, total - salidas)
    end
    return filas
end

# Bernoulli de probabilidad (1-a/b)^q para q*a <= b. Tras j aciertos seguidos
# la probabilidad de seguir en el bucle era binomial(q_inicial,j)*(a/b)^j.
# La probabilidad de salir con paridad par es la expansión binomial alternada.
function _ningun_exito_wf(rng, q, a, b)
    par = true
    j = 1
    while q > 0 && rand(rng, big(1):(j * b)) <= q * a
        par = !par
        q -= 1
        j += 1
    end
    return par
end

# En un bloque de m=floor(b/a) generaciones, cada posición q (desde cero)
# se propone con probabilidad a/b y se acepta con probabilidad (1-a/b)^q.
# La probabilidad restante equivale a pasar el bloque entero sin extinción.
function _espera_geometrica_wf(rng, p::Rational{BigInt})
    a, b = numerator(p), denominator(p)
    bloque = div(b, a)
    transcurrido = big(0)
    while true
        q = div(rand(rng, big(0):(b - 1)), a)
        if q < bloque && _ningun_exito_wf(rng, q, a, b)
            return transcurrido + q + 1
        end
        transcurrido += bloque
    end
end

const _SaltoWF = @NamedTuple{generacion::BigInt, activos::Vector{Int}}

function _replica_saltos_wf(z0, tabla, horizonte, guardar, rng)
    activos = findall(>(0), z0)
    t = big(0)
    primera_extincion = missing
    historia = guardar ? _SaltoWF[(generacion=t, activos=copy(activos))] : nothing
    while length(activos) > 1 && (isnothing(horizonte) || t < horizonte)
        fila = tabla[length(activos) - 1]
        proximo = t + _espera_geometrica_wf(rng, fila.probabilidad)
        !isnothing(horizonte) && proximo > horizonte && break
        t = proximo
        if ismissing(primera_extincion)
            primera_extincion = t
        end
        boleto = rand(rng, big(1):last(fila.acumulados))
        j = searchsortedfirst(fila.acumulados, boleto)
        shuffle!(rng, activos)
        resize!(activos, j)
        guardar && push!(historia, (generacion=t, activos=sort(activos)))
    end
    return _eventos_finales_wf(primera_extincion, t, activos), historia
end
