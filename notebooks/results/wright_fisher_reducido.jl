### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# This Pluto notebook uses @bind for interactivity. When running this notebook outside of Pluto, the following 'mock version' of @bind gives bound variables a default value (instead of an error).
macro bind(def, element)
    #! format: off
    return quote
        local iv = try Base.loaded_modules[Base.PkgId(Base.UUID("6e696c72-6542-2067-7265-42206c756150"), "AbstractPlutoDingetjes")].Bonds.initial_value catch; b -> missing; end
        local el = $(esc(element))
        global $(esc(def)) = Core.applicable(Base.get, el) ? Base.get(el) : iv(el)
        el
    end
    #! format: on
end

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000002
begin
    import Pkg
    raiz_proyecto = normpath(joinpath(@__DIR__, "..", ".."))
    Pkg.activate(raiz_proyecto; io=devnull)
    using PlutoUI
    using Printf: @sprintf
    using Random: MersenneTwister
    using LinearAlgebra: I
    nothing
end

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000003
WF = begin
    include(joinpath(raiz_proyecto, "src", "wrightFisherModel.jl"))
    include(joinpath(raiz_proyecto, "src", "wrightFisherTeoriaReducida.jl"))
    include(joinpath(raiz_proyecto, "src", "experiments", "wrightFisherContraste.jl"))
    include(joinpath(raiz_proyecto, "src", "experiments", "wrightFisherGrafo.jl"))
    @__MODULE__
end;

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000001
md"""
# Extinción de cuatro apellidos en una población de 1000 personas

¿Cuántas generaciones se conserva un conjunto de apellidos? ¿Qué probabilidad hay de volver a verlo? En este experimento se siguen **Rodríguez (1), Martínez (2), García (3) y Gómez (4)** en una población cerrada. Se calcula la ley exacta de la cadena de Markov y se contrasta con trayectorias de Monte Carlo hasta la fijación de un solo apellido.

El caso de dos apellidos ilustra la escala del problema. La espera media hasta perder uno es ``2^{999}`` generaciones. Aun así, la probabilidad de **volver al mismo conjunto en la generación 1** es ``1-2^{-999}``. La distinción entre retorno y primera extinción es observable en las tablas del cuaderno.
"""

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000004
TableOfContents(title="Contenido", depth=2, aside=false)

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000005
begin
    function numero(x)
        ismissing(x) && return "—"
        isinf(x) && return "∞"
        # Restar en racionales conserva probabilidades como 1 - 2^(-999).
        if x isa Rational && 0 < 1-x < 1//big(10)^10
            return "1 − " * numero(1-x)
        end
        partes = split(@sprintf("%.5g", BigFloat(x)), 'e')
        mantisa = replace(partes[1], '.'=>',', '-'=>'−')
        length(partes) == 1 && return mantisa
        exponente = string(parse(Int, partes[2]))
        potencia = replace(exponente, '-'=>'⁻', '0'=>'⁰', '1'=>'¹', '2'=>'²',
                           '3'=>'³', '4'=>'⁴', '5'=>'⁵', '6'=>'⁶', '7'=>'⁷', '8'=>'⁸', '9'=>'⁹')
        return mantisa * " × 10" * potencia
    end
    porcentaje(x) = replace(@sprintf("%.2f", BigFloat(x)), '.'=>',', '-'=>'−') * " %"
    soporte(s) = "S" * join(s)
    function tabla(cabeceras, filas)
        linea(celdas) = "| " * join(celdas, " | ") * " |"
        separadores = [":---"; fill("---:", length(cabeceras)-1)]
        contenido = [linea(cabeceras), linea(separadores)]
        append!(contenido, (linea(fila) for fila in filas))
        Markdown.parse(join(contenido, "\n"))
    end
    nothing
end

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000006
md"""
## Del modelo general al modelo reducido

En cada generación se reemplazan las ``N=1000`` personas. El vector ``Z_n=(Z_{n1},\ldots,Z_{n4})`` recoge los conteos de los cuatro apellidos y suma ``N``. El conjunto ``S(z)=\{i:z_i>0\}`` contiene los apellidos presentes. Sin inmigración ni mutación, cada nueva persona escoge independientemente su apellido con probabilidades

```math
p_i(z;\alpha)=
\begin{cases}
z_i^\alpha/\displaystyle\sum_{\ell\in S(z)}z_\ell^\alpha,&i\in S(z),\\
0,&i\notin S(z),
\end{cases}
\qquad Z_{n+1}\mid Z_n=z\sim\operatorname{Multinomial}(N,p(z;\alpha)).
```

Con ``\alpha=0``, cada conteo positivo elevado a cero vale uno. Si sobreviven ``k`` apellidos, cada uno se transmite con probabilidad ``1/k``. Así, ``(999,1,0,0)`` y ``(500,500,0,0)`` dan la misma distribución de la generación siguiente. La distribución de ``X_{n+1}=S(Z_{n+1})`` depende únicamente de ``X_n=S(Z_n)``. Esta proyección es la **cadena reducida**. Para ``\alpha>0`` las proporciones de los conteos vuelven a intervenir.

Los cuatro apellidos corresponden a los de mayor incidencia estimada por Forebears en Colombia en 2014. El vector ilustrativo ``(314,241,223,222)`` reescala sus proporciones entre esos cuatro apellidos a 1000 personas. Las generaciones posteriores proceden de la simulación del mecanismo de transmisión uniforme. [Conteos de Forebears para Colombia](https://forebears.io/colombia/surnames)
"""

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000007
begin
    N = 1000
    K = 4
    alfa = 0
    replicas = 2048
    semilla_base = 400100
    z_ilustrativo = [314, 241, 223, 222]
    apellidos = ["Rodríguez", "Martínez", "García", "Gómez"]
    teoria = WF.teoria_soportes_wf(N, K)
    ids = soporte.(teoria.estados)
    opciones_soportes = [i => nombre for (i,nombre) in pairs(ids)]
    nothing
end

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000008
md"""
### Los 15 estados

La cadena de conteos admite ``\binom{1003}{3}=167\,668\,501`` composiciones. En la reducida hay ``2^4-1=15`` conjuntos no vacíos. La etiqueta `S12` representa el conjunto ``\{1,2\}``, cualquiera que sea el número de personas que lleva cada apellido. Los 11 soportes con dos o más apellidos son transitorios. Los cuatro de un solo apellido son absorbentes. Cada fila del experimento fija uno de estos 15 soportes como origen.
"""

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000009
tabla(["Apellidos presentes", "Soportes", "Clase"], [
    (string(k), join(soporte.(filter(s -> length(s)==k, teoria.estados)), ", "),
     k==1 ? "Absorbentes" : "Transitorios") for k in K:-1:1
])

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000050
md"""
## Grafo de la cadena de Markov

Lee el grafo de arriba hacia abajo. Cada nodo es un conjunto de apellidos presentes y cada flecha representa **una generación**. Con ``N=1000``, hay una flecha ``S\to T`` exactamente cuando ``\varnothing\ne T\subseteq S``. La figura usa las entradas positivas de la matriz teórica, incluso para sucesos tan raros como pasar de `S1234` a `S1` en un paso, con probabilidad ``4^{-1000}``.

Una flecha discontinua atraviesa niveles porque varios apellidos se pierden a la vez. Un bucle conserva el conjunto, aunque cambien sus conteos. Elige un origen para aislar sus salidas. La tabla debajo del grafo reúne todos sus destinos posibles y el puntero sobre una flecha muestra su probabilidad.

**Origen** $(@bind origen_grafo Select([0 => "Todos los orígenes"; opciones_soportes]; default=0))

$(@bind mostrar_perdidas_multiples CheckBox(default=true)) **Mostrar pérdidas simultáneas**
"""

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000051
grafo_cadena = WF.grafo_soportes_wf(teoria, ids, apellidos, numero;
    origen=origen_grafo, mostrar_multiples=mostrar_perdidas_multiples);

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000052
PlutoUI.WideCell(PlutoUI.@htl("""
    <div class="wf-vista-grafo" tabindex="0" role="region" aria-label="Grafo de los soportes de apellidos">
      <style>
        .wf-vista-grafo { overflow-x: auto; }
        .wf-vista-grafo svg { display: block; width: 100%; min-width: 720px; height: auto; }
      </style>
      $(grafo_cadena)
    </div>
    """); max_width=1040)

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000053
if iszero(origen_grafo)
    md"""
    Desde `S12` solo se puede permanecer en `S12` o llegar a `S1` o `S2`. Las dos flechas de fijación tienen probabilidad ``2^{-1000}`` cada una y el bucle tiene probabilidad ``1-2^{-999}``. Una vez perdido un apellido, ningún camino permite recuperarlo. Así, cada nodo forma su propia clase de comunicación y las cuatro clases cerradas son los estados de doble borde.
    """
else
    let i = origen_grafo
        destinos = findall(>(0), view(teoria.P,i,:))
        filas = map(length(teoria.estados[i]):-1:1) do k
            js = filter(j -> length(teoria.estados[j])==k, destinos)
            (join(ids[js], ", "), numero(teoria.P[i,first(js)]), numero(sum(teoria.P[i,js])))
        end
        tabla(["Todos los destinos desde $(ids[i])", "Probabilidad por destino", "Probabilidad total del grupo"], filas)
    end
end

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000010
md"""
## Cálculo teórico

Si el soporte actual ``S`` tiene ``k`` apellidos, hay ``k^N`` asignaciones equiprobables. Para llegar a un conjunto específico ``T\subseteq S`` deben aparecer todos sus ``j=|T|`` apellidos. Por inclusión-exclusión,

```math
a_j=\sum_{\ell=0}^{j}(-1)^\ell {j\choose\ell}(j-\ell)^N,\qquad
P_{ST}=\mathbf1_{\{T\subseteq S\}}\frac{a_j}{k^N}.
```

Ordenamos los soportes de mayor a menor tamaño. El bloque ``Q`` de transiciones entre estados transitorios es triangular superior y ``I-Q`` tiene diagonal ``\delta_i=1-P_{ii}``. El núcleo teórico usa enteros grandes para construir ``P`` y fracciones exactas para resolver el siguiente sistema de Julia.

```julia
Q = P[transitorios, transitorios]
identidad = Matrix{Rational{BigInt}}(I, size(Q)...)
fundamental = UpperTriangular(identidad - Q) \ identidad
```

La celda siguiente calcula por separado la probabilidad de que desaparezca el apellido 4 en un paso y permanezcan exactamente los otros tres. La fracción se conserva hasta presentar el resultado.
"""

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000011
let k = 4, j = 3
    asignaciones = sum((-1)^l * binomial(big(j), l) * big(j-l)^N for l in 0:j)
    probabilidad = asignaciones // big(k)^N
    @assert probabilidad == teoria.P[1,2]
    @assert (I - teoria.Q) * teoria.fundamental == I
    md"De **S1234** a **S123** en una generación, la probabilidad es **$(numero(probabilidad))**."
end

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000012
md"""
## Cómo se simula una trayectoria

La simulación generacional sortea directamente la multinomial con los apellidos activos. La siguiente celda hace ese sorteo una vez con ``\alpha=0``. Los conteos pueden cambiar mucho aun cuando el soporte siga siendo `S1234`.
"""

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000013
let
    z = WF.simular_wright_fisher(z_ilustrativo, alfa, 1; rng=MersenneTwister(2026))
    tabla(["Generación", "Rodríguez", "Martínez", "García", "Gómez", "Soporte"],
          [(string(n), string.(z[:,n+1])..., soporte(findall(>(0), z[:,n+1]))) for n in 0:1])
end

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000014
md"""
### El acelerador para ``\alpha=0``

Mientras sigamos en ``S``, la probabilidad ``\delta_k=1-P_{SS}`` de perder algún apellido es constante. Se sortea **la primera generación de salida** ``W`` y después el subconjunto superviviente. Para ``w=1,2,\ldots`` y un subconjunto propio no vacío ``T``,

```math
\Pr(W=w)=(1-\delta_k)^{w-1}\delta_k,\qquad
\Pr(X_{n+W}=T\mid X_n=S,\ \text{salida})=\frac{P_{ST}}{\delta_k}.
```

El simulador precalcula pesos enteros para cada posible número de supervivientes, ``\binom{k}{j}a_j``. Primero sortea ``j`` con esos pesos y después elige uniformemente ``j`` etiquetas entre las presentes. Un salto puede perder varios apellidos. La espera geométrica se genera con sorteos enteros por bloques y un reloj `BigInt`. Esto permite representar exactamente generaciones del orden de ``10^{300}``.

En `src/wrightFisherSaltos.jl`, estas operaciones avanzan el reloj y actualizan las etiquetas vivas durante una iteración hasta la fijación.

```julia
fila = tabla[length(activos) - 1]
t += _espera_geometrica_wf(rng, fila.probabilidad)
boleto = rand(rng, big(1):last(fila.acumulados))
j = searchsortedfirst(fila.acumulados, boleto)
shuffle!(rng, activos)
resize!(activos, j)
```

Con cuatro apellidos hay a lo sumo tres cambios antes de fijarse uno. Si se llega a un soporte en ``a`` y se sale en ``b``, se ocupan las generaciones ``a,\ldots,b-1``. Al contar visitas positivas se excluye ``n=0``. Este procedimiento conserva tanto el orden de los soportes como el tiempo generacional. Las frecuencias individuales entre saltos requieren la simulación de conteos.
"""

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000015
historia = only(WF.montecarlo_wright_fisher(z_ilustrativo, alfa, 1;
    metodo=:saltos, horizonte=nothing, guardar_trayectorias=true,
    semilla=semilla_base+1).trayectorias);

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000016
tabla(["Soporte de la réplica 1", "Generación de entrada", "Visitas desde n = 1"], [
    (soporte(h.activos), numero(h.generacion),
     b==length(historia) ? "∞" : numero(historia[b+1].generacion - max(big(1), h.generacion)))
    for (b,h) in pairs(historia)
])

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000017
md"""
## Monte Carlo hasta fijación

Se simulan **2048 réplicas independientes por cada uno de los 15 soportes iniciales**, 30.720 en total. Cualquier composición de 1000 personas con el soporte indicado induce la misma cadena reducida. Cada trayectoria termina al fijarse un apellido y conserva la permanencia infinita en el vértice alcanzado.

Cada origen usa la semilla `400100 + i`, donde `i` es su posición en el orden de la tabla. Julia distribuye las réplicas mediante `Threads.@threads` cuando hay varios hilos disponibles. Cada réplica posee su propio flujo aleatorio y escribe en su propia fila. Las generaciones dentro de una trayectoria se simulan en orden. La celda que sigue ejecuta el lote completo. Cambiar los selectores de resultados más abajo reutiliza este lote.

El reparto del trabajo en `src/wrightFisherMonteCarlo.jl` asigna el generador por índice de réplica. En Julia 1.12 los subflujos de `Random.Xoshiro` se separan por ``2^{128}`` pasos. Así se obtienen los mismos resultados al cambiar el número de hilos.

```julia
flujo = _flujos_wf(semilla, replicas)
Threads.@threads for b in 1:replicas
    correr!(b, flujo(b))
end
```
"""

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000018
lotes = [
    WF.clasificar_wright_fisher(WF.inicio_en_soporte(teoria, s), alfa, teoria.estados, replicas;
        metodo=:saltos, horizonte=nothing, semilla=semilla_base+i, paralelo=true)
    for (i,s) in pairs(teoria.estados)
];

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000019
begin
    resumenes = WF.resumir_clasificacion_wf.(lotes)
    relojes = [i in teoria.transitorios ? WF.primer_salto(lotes[i],i) : nothing for i in eachindex(ids)]
    comparaciones = [WF.medidas_par_reducido(teoria, lotes[i], resumenes[i][j], i, j, relojes[i])
                     for i in eachindex(ids), j in eachindex(ids)]
    nothing
end

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000020
md"""
## Transición en un paso y llegada eventual

La columna **MC paso 1** cuenta cuántas trayectorias están en el destino en la generación 1. Para estimar probabilidades de salida mucho menores que ``1/2048``, la columna **MC por reloj** usa la suma de las primeras esperas. Con ``L`` réplicas y ``C_{ij}`` primeras salidas de ``i`` hacia ``j\ne i``,

```math
\widehat{\delta}_i=\frac{L}{\sum_b W_b},\qquad
\widehat P_{ij}^{\rm reloj}=\frac{C_{ij}}{\sum_b W_b},\qquad
\widehat P_{ii}^{\rm reloj}=1-\widehat\delta_i.
```

La probabilidad de llegada ``F_{ij}=\Pr_i(T^+_{ij}<\infty)`` cuenta una visita en **cualquier** generación positiva, incluso tras pasar por estados intermedios. Para dos transitorios distintos se obtiene ``F_{ij}=\mathcal N_{ij}/\mathcal N_{jj}`` porque al llegar a ``j`` empieza una permanencia de media ``\mathcal N_{jj}``. Desde los transitorios, las probabilidades de fijación se obtienen como ``\mathcal N B``, donde ``B`` es el bloque de transición en un paso a los cuatro absorbentes. Las cifras se muestran con cinco dígitos significativos. Las diferencias se calculan antes de redondear.
"""

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000021
tabla(["Origen → destino", "P teórica", "MC paso 1", "MC por reloj"], [
    ("$(ids[i]) → $(ids[j])", numero(teoria.P[i,j]), numero(comparaciones[i,j].p1),
     numero(comparaciones[i,j].p_reloj)) for (i,j) in [(1,1), (1,2), (1,6), (1,12), (6,12)]
])

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000022
tabla(["Origen → destino", "F teórica", "F en MC", "Llegadas / réplicas"], [
    ("$(ids[i]) → $(ids[j])", numero(teoria.F[i,j]), numero(comparaciones[i,j].f_mc),
     "$(resumenes[i][j].observados) / $replicas") for (i,j) in [(1,2), (1,6), (1,12), (6,12), (6,2)]
])

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000023
md"""
Desde `S1234`, el paso directo al par `S12` tiene probabilidad del orden de ``10^{-302}``. Se observan visitas al par porque la cadena puede pasar primero por un triple. La fijación de un apellido dado desde el soporte completo tiene probabilidad exacta ``1/4`` por simetría.
"""

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000024
md"""
## Primer retorno y tiempo medio de recurrencia

Usamos la definición de la presentación del curso, ``T^+_{ij}=\inf\{n\ge1:X_n=j\mid X_0=i\}``. Un bucle en el primer paso cuenta como retorno. Cuando la cadena abandona un soporte, un apellido se ha perdido para siempre. Por tanto, desde **cada** estado inicial,

```math
\Pr_i(T^+_{ii}=1)=F_{ii}=1-\delta_i,\qquad
\Pr_i(2\le T^+_{ii}<\infty)=0,\qquad
\Pr_i(T^+_{ii}=\infty)=\delta_i.
```

La tabla muestra un representante de cada tamaño. El Monte Carlo registra el tiempo individual y promedia los tiempos completos de las réplicas, incluyendo cualquier valor infinito si ocurre. Para un estado transitorio, la masa teórica en infinito hace que ``M_{ii}=\mathbb E_i[T^+_{ii}]=\infty``. En un estado absorbente la media es 1.
"""

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000025
retornos = map(eachindex(ids)) do i
    tiempos = view(lotes[i].T_positivo,:,i)
    nunca = count(isinf, tiempos)
    unos = count(isequal(1), tiempos)
    media = nunca > 0 ? Inf : sum(BigInt, tiempos)//replicas
    (; unos, nunca, media)
end;

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000026
tabla(["Origen", "Fᵢᵢ teórica", "Retornos en t = 1 (MC)", "Mᵢᵢ teórico", "Media en MC"], [
    (ids[i], numero(teoria.F[i,i]), "$(retornos[i].unos) / $replicas",
     numero(teoria.M[i,i]), numero(retornos[i].media)) for i in [1,2,6,12]
])

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000027
md"""
Todas las réplicas del lote de referencia volvieron al origen en el paso 1. Desde `S12` la probabilidad de no volver es apenas ``2^{-999}``. La media muestral de 1 generación recoge lo observado en el lote. La espera media hasta la **salida** de ese mismo par es ``2^{999}`` generaciones.
"""

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000028
md"""
## Número de visitas, matriz G y matriz fundamental

Cada trayectoria aporta un conteo ``R_{ij}^{(b)}=\sum_{n=1}^{\infty}\mathbf1_{\{X_n^{(b)}=j\}}`` al comenzar en ``i``. La **matriz de visitas aleatorias** contiene una distribución por par de estados. La probabilidad de cero visitas es ``1-F_{ij}``. Si el destino ``j`` es transitorio, el número de visitas después de la primera llegada sigue una permanencia geométrica y

```math
\Pr_i(R_{ij}=m)=F_{ij}\,\delta_j(1-\delta_j)^{m-1},\quad m\ge1,\qquad
G_{ij}=\mathbb E_i[R_{ij}]=F_{ij}/\delta_j.
```

En un destino absorbente se observan cero visitas o infinitas visitas, según la trayectoria termine en otro apellido o en ese destino. Entre transitorios, la fundamental añade la visita de la generación cero, ``\mathcal N_{ij}=G_{ij}+\mathbf1_{\{i=j\}}``. En Monte Carlo se promedian los conteos de visitas y se añade esa misma unidad en la diagonal.

```math
\mathcal N=(I-Q)^{-1}=\sum_{n=0}^{\infty}Q^n,\qquad
\widehat G_{ij}=\frac{1}{L}\sum_{b=1}^{L}R_{ij}^{(b)}.
```

La primera tabla compara tres sucesos del número de visitas. Para el soporte completo se usa el umbral ``m=\lceil1/\delta_4\rceil``, su permanencia media redondeada hacia arriba. La segunda tabla compara las esperanzas.
"""

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000044
let cola = comparaciones[1,1], par = comparaciones[1,6], fijacion = comparaciones[1,12]
    tabla(["Origen → destino", "Suceso para Rᵢⱼ", "Probabilidad teórica", "Frecuencia en MC"], [
        ("S1234 → S1234", "Al menos $(numero(cola.umbral)) visitas", numero(cola.cola),
         numero(big(cola.excedencias)//replicas)),
        ("S1234 → S12", "Cero visitas", numero(1-teoria.F[1,6]), numero(par.p_cero_mc)),
        ("S1234 → S1", "Infinitas visitas", numero(teoria.F[1,12]), numero(fijacion.p_inf_mc))
    ])
end

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000029
tabla(["Origen → destino", "G teórica", "G en MC", "𝒩 teórica", "𝒩 en MC"], [
    ("$(ids[i]) → $(ids[j])", numero(teoria.G[i,j]), numero(comparaciones[i,j].g_mc),
     numero(i in teoria.transitorios && j in teoria.transitorios ? teoria.fundamental[i,j] : missing),
     numero(comparaciones[i,j].n_mc)) for (i,j) in [(1,1), (1,2), (1,6), (6,6), (1,12)]
])

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000030
md"""
Para `S12` la teoría da exactamente ``G_{ii}=2^{999}-1`` y ``\mathcal N_{ii}=2^{999}``. A cinco cifras las dos entradas diagonales se ven iguales. La fundamental se define exclusivamente para pares transitorios. Un guion indica que la cantidad carece de definición para el par elegido.
"""

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000045
md"""
## Matrices completas de teoría y Monte Carlo

Lee cada fila como **soporte de origen** y cada columna como **soporte de destino**. Las dos tablas de cada par tienen los mismos encabezados. Al desplazarte horizontalmente en una, la otra muestra las mismas columnas. Coloca el puntero sobre una entrada para leer juntos sus dos valores.

Las matrices de transición y de visitas incluyen los 15 soportes. La fundamental incluye los 11 transitorios y cuenta la visita inicial. Las cifras se redondean a cinco dígitos significativos. En Monte Carlo, `0*` señala una entrada teórica positiva para la cual la simulación arrojó cero. En ``G``, **∞** indica infinitas visitas en esperanza.

**Cómo estimar la transición en Monte Carlo** $(@bind estimador_p_completa Select([
    :reloj => "Reloj de salida", :paso1 => "Frecuencia en la generación 1"]; default=:reloj))
"""

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000046
function matrices_lado_a_lado(titulo, etiquetas, teorica, simulada; titulo_mc="Monte Carlo")
    estados = eachindex(etiquetas)
    size(teorica) == size(simulada) == (length(estados), length(estados)) ||
        throw(DimensionMismatch("Las dos matrices deben corresponder a los mismos soportes."))
    cifras_teoria = numero.(teorica)
    cifras_mc = map((t, s) -> iszero(s) && t > 0 ? "0*" : numero(s), teorica, simulada)

    # Cada columna tiene el mismo ancho en ambos paneles, incluso si contiene infinitos o ceros.
    anchos = [max(textwidth("Origen"), maximum(textwidth, etiquetas)) + 2]
    for j in estados
        push!(anchos, 2 + max(textwidth(etiquetas[j]), maximum(textwidth, view(cifras_teoria,:,j)),
                              maximum(textwidth, view(cifras_mc,:,j))))
    end
    columnas = [PlutoUI.@htl("<col style=$("width: $(ancho)ch")>") for ancho in anchos]
    destinos = [PlutoUI.@htl("<th scope=col>$(etiqueta)</th>") for etiqueta in etiquetas]
    function panel(enfoque, cifras)
        rotulo = "$titulo · $enfoque"
        filas = map(estados) do i
            celdas = map(estados) do j
                detalle = "$(etiquetas[i]) → $(etiquetas[j]) · Teoría $(cifras_teoria[i,j]) · Monte Carlo $(cifras_mc[i,j])"
                clase = iszero(teorica[i,j]) && iszero(simulada[i,j]) ? "wf-cero" : ""
                PlutoUI.@htl("<td class=$clase title=$detalle>$(cifras[i,j])</td>")
            end
            PlutoUI.@htl("<tr><th scope=row>$(etiquetas[i])</th>$celdas</tr>")
        end
        PlutoUI.@htl("""
        <figure><figcaption>$enfoque</figcaption>
          <div class="wf-matriz-vista" role="region" tabindex="0" aria-label=$rotulo>
            <table aria-label=$rotulo style=$("width: $(sum(anchos))ch")>
              <colgroup>$columnas</colgroup>
              <thead><tr><th scope="col">Origen</th>$destinos</tr></thead>
              <tbody>$filas</tbody>
            </table>
          </div>
        </figure>
        """)
    end
    vista = PlutoUI.@htl("""
    <section class="wf-matrices">
      <h3>$titulo</h3>
      <div class="wf-matrices-par">$(panel("Teoría", cifras_teoria))$(panel(titulo_mc, cifras_mc))</div>
      <style>
        .wf-matrices-par { display: grid; grid-template-columns: repeat(2, minmax(0, 1fr)); gap: .35rem .8rem; }
        .wf-matrices-par figure { display: grid; grid-row: span 2; grid-template-rows: subgrid; margin: 0; min-width: 0; }
        .wf-matrices-par figcaption { align-self: end; font-weight: 650; }
        .wf-matriz-vista { overflow-x: auto; overscroll-behavior-x: contain; }
        .wf-matriz-vista table { margin: 0; min-width: 100%; border-collapse: separate; border-spacing: 0;
          table-layout: fixed; font: .8rem/1.5 var(--julia-mono-font-stack, monospace); font-variant-numeric: tabular-nums; }
        .wf-matriz-vista table :is(th, td) { box-sizing: border-box; padding: .18rem .5ch;
          white-space: nowrap; text-align: right; font: inherit; }
        .wf-matriz-vista table th { font-weight: 650; }
        .wf-matriz-vista tbody tr:nth-child(even) { background-color: color-mix(in srgb, currentColor 4%, transparent); }
        .wf-matriz-vista td.wf-cero { opacity: .65; }
        .wf-matriz-vista thead th { border-bottom: 1px solid var(--table-border-color, GrayText); }
        .wf-matriz-vista tr > :first-child { position: sticky; left: 0; z-index: 1; text-align: left;
          background: var(--pluto-output-bg-color, Canvas); border-right: 1px solid var(--table-border-color, GrayText); }
      </style>
      <script>
        const paneles = currentScript.closest(".wf-matrices").querySelectorAll(".wf-matriz-vista")
        paneles.forEach((panel, i) => panel.addEventListener("scroll", () => {
          const otro = paneles[1 - i]
          if (Math.abs(otro.scrollLeft - panel.scrollLeft) > 0.5) otro.scrollLeft = panel.scrollLeft
        }, {passive: true}))
      </script>
    </section>
    """)
    return PlutoUI.WideCell(vista; max_width=1800)
end;

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000047
let por_reloj = estimador_p_completa == :reloj
    p_mc = map(m -> por_reloj ? m.p_reloj : m.p1, comparaciones)
    matrices_lado_a_lado("P · Transición en una generación", ids, teoria.P, p_mc;
        titulo_mc=por_reloj ? "Monte Carlo · reloj de salida" : "Monte Carlo · generación 1")
end

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000048
matrices_lado_a_lado("G · Visitas esperadas desde la generación 1", ids, teoria.G,
                     map(m -> m.g_mc, comparaciones))

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000049
let t = teoria.transitorios
    n_mc = map(m -> m.n_mc, view(comparaciones, t, t))
    matrices_lado_a_lado("𝒩 · Ocupación de los estados transitorios", ids[t], teoria.fundamental, n_mc)
end

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000031
md"""
## Explorar un origen y un destino

Elige cualquiera de las 225 parejas y una réplica del lote. **Tiempo si llega** promedia únicamente las trayectorias que alcanzan el destino en tiempo positivo. Para comprobar la ley de visitas a un transitorio se compara la frecuencia por encima de ``m_j=\lceil1/\delta_j\rceil``, inclusive. Para un absorbente se compara la probabilidad de infinitas visitas.
"""

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000032
md"""
**Soporte de origen** $(@bind origen Select(opciones_soportes; default=1))

**Soporte de destino** $(@bind destino Select(opciones_soportes; default=6))

**Réplica individual** $(@bind replica_elegida NumberField(1:replicas; default=1))
"""

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000033
let i=origen, j=destino, b=replica_elegida
    tiempos = lotes[i].T_positivo[b,j]
    visitas = lotes[i].R[b,j]
    propio = lotes[i].T_positivo[b,i]
    md"En la réplica **$(b)** desde **$(ids[i])**, el primer retorno al origen ocurrió en tiempo **$(numero(propio))**. Para **$(ids[j])**, el tiempo de primera llegada positiva fue **$(numero(tiempos))** y el número de visitas desde la generación 1 fue **$(numero(visitas))**. Un tiempo infinito indica que ese destino quedó inalcanzable."
end

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000034
let i=origen, j=destino
    m = comparaciones[i,j]
    v = resumenes[i][j]
    ley = WF.ley_visitas_reducida(teoria,i,j)
    n = i in teoria.transitorios && j in teoria.transitorios ? teoria.fundamental[i,j] : missing
    filas = [
        ("Probabilidad en el primer paso", numero(teoria.P[i,j]), numero(m.p1)),
        ("Probabilidad en un paso estimada por el reloj", numero(teoria.P[i,j]), numero(m.p_reloj)),
        ("Probabilidad de llegada eventual", numero(teoria.F[i,j]), numero(m.f_mc)),
        ("Tiempo si llega (generaciones)", numero(teoria.media_condicional[i,j]), numero(v.media_condicional)),
        ("Probabilidad de cero visitas", numero(ley.p_cero), numero(m.p_cero_mc)),
        ("Probabilidad de infinitas visitas", numero(ley.p_infinito), numero(m.p_inf_mc)),
        ("Visitas esperadas Gᵢⱼ", numero(teoria.G[i,j]), numero(m.g_mc)),
        ("Ocupación fundamental 𝒩ᵢⱼ", numero(n), numero(m.n_mc)),
        ("Primer retorno al origen en t = 1", numero(teoria.F[i,i]), numero(big(retornos[i].unos)//replicas)),
        ("Primer retorno al origen en t = ∞", numero(teoria.delta[i]), numero(big(retornos[i].nunca)//replicas)),
        ("Tiempo medio de recurrencia del origen", numero(teoria.M[i,i]), numero(retornos[i].media)),
    ]
    if !isinf(m.umbral)
        insert!(filas, 7, ("Probabilidad de al menos $(numero(m.umbral)) visitas",
                           numero(m.cola), numero(big(m.excedencias)//replicas)))
    end
    tabla(["$(ids[i]) → $(ids[j])", "Teoría", "Monte Carlo"], filas)
end

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000035
md"""**Ver la fila completa de** $(@bind objeto Select([
    "P" => "P · transición en un paso (MC por reloj)", "F" => "F · llegada eventual",
    "R" => "R · visitas por réplica y probabilidad de cero visitas", "G" => "G · visitas esperadas",
    "N" => "𝒩 · ocupación transitoria"]; default="G"))"""

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000036
let i = origen
    if objeto == "N" && !(i in teoria.transitorios)
        md"**$(ids[i])** es absorbente. La matriz fundamental tiene filas para los 11 orígenes transitorios."
    else
        js = objeto=="N" ? teoria.transitorios : eachindex(ids)
        filas = map(js) do j
            m = comparaciones[i,j]
            exacta, empirica = if objeto == "P"
                (teoria.P[i,j], m.p_reloj)
            elseif objeto == "F"
                (teoria.F[i,j], m.f_mc)
            elseif objeto == "R"
                (1-teoria.F[i,j], m.p_cero_mc)
            elseif objeto == "N"
                (teoria.fundamental[i,j], m.n_mc)
            else
                (teoria.G[i,j], m.g_mc)
            end
            fila = (ids[j], numero(exacta), numero(empirica))
            objeto == "R" ? (fila..., numero(lotes[i].R[replica_elegida,j])) : fila
        end
        cabeceras = objeto == "R" ? ["Destino", "P(cero) teórica", "P(cero) en MC", "Visitas en la réplica $replica_elegida"] :
                                    ["Destino", "Teoría", "Monte Carlo"]
        PlutoUI.details("Fila de $(ids[i]) para $(objeto) · $(length(js)) destinos",
                        tabla(cabeceras, filas))
    end
end

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000037
md"""
## Discrepancias y repetición independiente

Cada celda coloreada compara una entrada positiva de ``G`` entre soportes transitorios. El color mide la diferencia en unidades del **error estándar de la media** de ``L=2048`` réplicas. Las celdas grises corresponden a destinos inalcanzables. Para un destino transitorio, la ley de visitas da

```math
\operatorname{Var}_i(R_{ij})=\frac{F_{ij}(2-\delta_j-F_{ij})}{\delta_j^2},
\qquad z_{ij}=\frac{\widehat G_{ij}-G_{ij}}{\sqrt{\operatorname{Var}_i(R_{ij})/L}}.
```
"""

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000038
z_visitas = [Float64(coalesce(comparaciones[i,j].z_g, NaN))
             for i in teoria.transitorios, j in teoria.transitorios];

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000039
WF.grafico_discrepancias(ids[teoria.transitorios], z_visitas)

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000040
let
    positivos = filter(isfinite, vec(z_visitas))
    pares = [(i,j) for i in eachindex(ids) for j in eachindex(ids) if i!=j && 0<teoria.F[i,j]<1]
    cubiertos = count(pares) do (i,j)
        v = resumenes[i][j]
        v.ic_inf <= teoria.F[i,j] <= v.ic_sup
    end
    colas = [m for m in comparaciones if 0 < m.cola < 1]
    colas_cubiertas = count(m -> m.ic_cola[1] <= m.cola <= m.ic_cola[2], colas)
    md"""
    **$(count(x -> abs(x)<=1.96, positivos)) de $(length(positivos))** entradas finitas positivas de ``G`` quedaron a menos de 1,96 errores estándar de la teoría. Para la probabilidad de llegada, **$(cubiertos) de $(length(pares))** pares distintos con ``0<F_{ij}<1`` incluyeron el valor exacto en su intervalo marginal de Wilson del 95 %. En las colas de las distribuciones de visitas, la cobertura observada fue **$(colas_cubiertas) de $(length(colas))**. Las entradas de la misma fila comparten trayectorias.
    """
end

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000041
confirmacion = WF.confirmar_discrepancias(teoria, z_visitas, replicas, semilla_base);

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000042
tabla(["Origen → destino", "Error con 2048", "Error con 16.384", "z final"], [
    ("$(ids[r.i]) → $(ids[r.j])", porcentaje(comparaciones[r.i,r.j].rel_g),
     porcentaje(r.relativo), numero(r.z)) for r in confirmacion
])

# ╔═╡ cf7948d2-21f9-46bc-85e4-000000000043
md"""
En la repetición se simulan 16.384 trayectorias por cada origen que tuvo alguna entrada con ``|z|>1{,}96``. Se emplean semillas nuevas y se evalúan juntos los destinos del mismo origen. En el lote inicial, la diferencia relativa más grande apareció de `S1234` a `S24` (−19,33 %). En el lote independiente bajó a −0,12 %. La repetición muestra la variabilidad de la estimación de visitas largas, que combinan la probabilidad de llegar al soporte y la duración de la permanencia allí.

**Referencias del ejercicio.** La presentación *Clasificación de estados de una Cadena de Markov* del Departamento de Matemáticas de la Universidad Nacional de Colombia define los primeros pasos en las diapositivas 4–8, las visitas y su esperanza en 12–17, la recurrencia en 19–21 y la fundamental en 25–27. La formulación reducida está en `docs/generalizacion_wright_fisher/Modelo-2-Reducido.md`. Las tablas originales y las fracciones exactas se encuentran en `docs/generalizacion_wright_fisher/resultados/teoria_reducida/`. El script `scripts/teoria_modelo_reducido.jl` reproduce el mismo contraste por línea de comandos.
"""

# ╔═╡ Cell order:
# ╟─cf7948d2-21f9-46bc-85e4-000000000001
# ╟─cf7948d2-21f9-46bc-85e4-000000000002
# ╟─cf7948d2-21f9-46bc-85e4-000000000003
# ╟─cf7948d2-21f9-46bc-85e4-000000000004
# ╟─cf7948d2-21f9-46bc-85e4-000000000005
# ╟─cf7948d2-21f9-46bc-85e4-000000000006
# ╠═cf7948d2-21f9-46bc-85e4-000000000007
# ╟─cf7948d2-21f9-46bc-85e4-000000000008
# ╟─cf7948d2-21f9-46bc-85e4-000000000009
# ╟─cf7948d2-21f9-46bc-85e4-000000000050
# ╟─cf7948d2-21f9-46bc-85e4-000000000051
# ╟─cf7948d2-21f9-46bc-85e4-000000000052
# ╟─cf7948d2-21f9-46bc-85e4-000000000053
# ╟─cf7948d2-21f9-46bc-85e4-000000000010
# ╠═cf7948d2-21f9-46bc-85e4-000000000011
# ╟─cf7948d2-21f9-46bc-85e4-000000000012
# ╠═cf7948d2-21f9-46bc-85e4-000000000013
# ╟─cf7948d2-21f9-46bc-85e4-000000000014
# ╠═cf7948d2-21f9-46bc-85e4-000000000015
# ╟─cf7948d2-21f9-46bc-85e4-000000000016
# ╟─cf7948d2-21f9-46bc-85e4-000000000017
# ╠═cf7948d2-21f9-46bc-85e4-000000000018
# ╟─cf7948d2-21f9-46bc-85e4-000000000019
# ╟─cf7948d2-21f9-46bc-85e4-000000000020
# ╟─cf7948d2-21f9-46bc-85e4-000000000021
# ╟─cf7948d2-21f9-46bc-85e4-000000000022
# ╟─cf7948d2-21f9-46bc-85e4-000000000023
# ╟─cf7948d2-21f9-46bc-85e4-000000000024
# ╟─cf7948d2-21f9-46bc-85e4-000000000025
# ╟─cf7948d2-21f9-46bc-85e4-000000000026
# ╟─cf7948d2-21f9-46bc-85e4-000000000027
# ╟─cf7948d2-21f9-46bc-85e4-000000000028
# ╟─cf7948d2-21f9-46bc-85e4-000000000044
# ╟─cf7948d2-21f9-46bc-85e4-000000000029
# ╟─cf7948d2-21f9-46bc-85e4-000000000030
# ╟─cf7948d2-21f9-46bc-85e4-000000000045
# ╟─cf7948d2-21f9-46bc-85e4-000000000046
# ╟─cf7948d2-21f9-46bc-85e4-000000000047
# ╟─cf7948d2-21f9-46bc-85e4-000000000048
# ╟─cf7948d2-21f9-46bc-85e4-000000000049
# ╟─cf7948d2-21f9-46bc-85e4-000000000031
# ╟─cf7948d2-21f9-46bc-85e4-000000000032
# ╟─cf7948d2-21f9-46bc-85e4-000000000033
# ╟─cf7948d2-21f9-46bc-85e4-000000000034
# ╟─cf7948d2-21f9-46bc-85e4-000000000035
# ╟─cf7948d2-21f9-46bc-85e4-000000000036
# ╟─cf7948d2-21f9-46bc-85e4-000000000037
# ╟─cf7948d2-21f9-46bc-85e4-000000000038
# ╟─cf7948d2-21f9-46bc-85e4-000000000039
# ╟─cf7948d2-21f9-46bc-85e4-000000000040
# ╠═cf7948d2-21f9-46bc-85e4-000000000041
# ╟─cf7948d2-21f9-46bc-85e4-000000000042
# ╟─cf7948d2-21f9-46bc-85e4-000000000043
