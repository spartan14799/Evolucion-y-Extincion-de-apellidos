# Cálculo exacto sobre los soportes que pueden existir en una población de N personas.
using LinearAlgebra: I, UpperTriangular, diag

const _FraccionWF = Rational{BigInt}

function soportes_reducidos(N::Int, K::Int)
    N > 0 && K > 0 || throw(ArgumentError("N y K deben ser positivos."))
    soportes = [Int[]]
    for i in 1:K
        append!(soportes, [vcat(s,i) for s in soportes if length(s) < N])
    end
    return sort!(filter!(!isempty, soportes); by=s -> (-length(s), s))
end

"""
    teoria_soportes_wf(N, K)

Transición, ley de primer paso positivo y visitas en la cadena de herencia uniforme.
Las matrices usan fracciones de enteros grandes. Las filas son orígenes y las
columnas destinos. La fundamental solo tiene índices transitorios.
"""
function teoria_soportes_wf(N::Int, K::Int)
    estados = soportes_reducidos(N,K)
    tamanos = length.(estados)
    sobreyectivas = [sum(l -> (-1)^l * binomial(big(j),l) * big(j-l)^N, 0:j)
                     for j in 1:maximum(tamanos)]
    P = [issubset(t,s) ? sobreyectivas[length(t)] // big(length(s))^N : zero(_FraccionWF)
         for s in estados, t in estados]
    transitorios = findall(>(1), tamanos)
    absorbentes = findall(==(1), tamanos)
    Q = P[transitorios,transitorios]
    identidad = Matrix{_FraccionWF}(I, size(Q)...)
    fundamental = UpperTriangular(identidad - Q) \ identidad
    absorcion = fundamental * P[transitorios,absorbentes]
    delta = 1 .- diag(P)

    F = zeros(_FraccionWF, size(P))
    for j in transitorios
        F[transitorios,j] = fundamental[:,j] / fundamental[j,j]
        F[j,j] = P[j,j]  # Primer paso positivo, se excluye t=0.
    end
    F[transitorios,absorbentes] = absorcion
    F[absorbentes,absorbentes] = P[absorbentes,absorbentes]

    G = zeros(_FraccionWF, size(P))
    for j in transitorios
        G[:,j] = F[:,j] / delta[j]
    end
    for j in absorbentes, i in eachindex(estados)
        G[i,j] = iszero(F[i,j]) ? 0 : big(1)//0
    end

    # x[i,j] = E_i[T_ij ; T_ij finito], proposición de la diapositiva 20.
    # Al pasar a un subconjunto propio aumenta el índice en el orden canónico.
    momento = copy(F)
    for j in eachindex(estados), i in reverse(transitorios)
        (i == j || iszero(F[i,j])) && continue
        acumulado = F[i,j]
        for k in (i+1):length(estados)
            k == j && continue
            acumulado += P[i,k] * momento[k,j]
        end
        momento[i,j] = acumulado / delta[i]
    end
    media_condicional = [iszero(f) ? missing : x/f for (f,x) in zip(F,momento)]
    M = [isone(f) ? x : big(1)//0 for (f,x) in zip(F,momento)]
    return (; N, K, estados, transitorios, absorbentes, P, Q, fundamental, absorcion,
            delta, F, G, media_condicional, M)
end

"""
    primer_paso_reducido(t, j, n)

Vector de probabilidades exactas f_ij(n) para un destino j y un paso finito n.
Elimina las trayectorias que ya alcanzaron j en un paso positivo anterior.
"""
function primer_paso_reducido(t, j::Int, n::Int)
    n >= 0 || throw(ArgumentError("El paso debe ser no negativo."))
    columna = t.P[:,j]
    iszero(n) && return zero(columna)
    isone(n) && return columna
    evitar = copy(t.P)
    evitar[:,j] .= 0
    return evitar^(n-1) * columna
end

"""Parámetros exactos de la distribución de R_j bajo el origen i, desde el primer paso."""
function ley_visitas_reducida(t, i, j)
    f = t.F[i,j]
    delta = t.delta[j]
    return (; p_cero=1-f, p_positiva=f, delta, p_infinito=iszero(delta) ? f : zero(f))
end

"""P(R_j ≥ m), para un entero positivo, evaluada sin restar un delta diminuto a 1."""
function cola_visitas_reducida(ley, m::Integer)
    m >= 1 || throw(ArgumentError("El umbral debe ser positivo."))
    f = BigFloat(ley.p_positiva)
    (isone(m) || iszero(f) || iszero(ley.delta)) && return f
    return f * exp(BigFloat(m-1) * log1p(-BigFloat(ley.delta)))
end
