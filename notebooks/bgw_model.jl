### A Pluto.jl notebook ###
# v1.0.3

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

# ╔═╡ 00000002-0002-0002-0002-000000000001
begin
	using Random, Distributions, Plots, PlutoUI, Printf

	# ══════════════════════════════════════════════════════════════════
	#  Código que antes vivía en src/numericalMethods.jl
	#  Nos da: biseccion, newton, secante
	# ══════════════════════════════════════════════════════════════════

	# src/NumericalMethods.jl


	"""
	    biseccion(f, a, b; M=100, delta=1e-5, epsilon=1e-5)

	Encuentra una raiz de `f` en el intervalo `[a, b]` usando el metodo de Biseccion.
	"""
	function biseccion(f::Function, a::Float64, b::Float64;
	                   M::Int=100, delta::Float64=1e-5, epsilon::Float64=1e-5)
	    u = f(a)
	    v = f(b)
	    e = b - a

	    if sign(u) == sign(v)
	        error("La funcion debe tener signos opuestos en a y b.")
	    end

	    for k in 1:M
	        e = e / 2.0
	        c = a + e
	        w = f(c)

	        if abs(e) < delta || abs(w) < epsilon
	            return (raiz = c, iteraciones = k, convergio = true)
	        end

	        if sign(w) != sign(u)
	            b = c
	            v = w
	        else
	            a = c
	            u = w
	        end
	    end

	    @warn "Biseccion no convergio en $M iteraciones."
	    return (raiz = a + e, iteraciones = M, convergio = false)
	end

	"""
	    newton(f, df, x0; M=50, delta=1e-5, epsilon=1e-5)

	Encuentra una raiz de `f` usando su derivada `df` y un punto inicial `x0`.
	"""
	function newton(f::Function, df::Function, x0::Float64;
	                M::Int=50, delta::Float64=1e-5, epsilon::Float64=1e-5)
	    v = f(x0)

	    if abs(v) < epsilon
	        return (raiz = x0, iteraciones = 0, convergio = true)
	    end

	    for k in 1:M
	        derivada = df(x0)
	        if derivada == 0
	            error("Derivada cero en x = $x0")
	        end

	        x1 = x0 - v / derivada
	        v = f(x1)

	        if abs(x1 - x0) < delta || abs(v) < epsilon
	            return (raiz = x1, iteraciones = k, convergio = true)
	        end

	        x0 = x1
	    end

	    @warn "Newton no convergio en $M iteraciones."
	    return (raiz = x0, iteraciones = M, convergio = false)
	end

	"""
	    secante(f, a, b; M=50, delta=1e-5, epsilon=1e-5)

	Encuentra una raíz de `f` usando el método de la Secante con puntos iniciales `a` y `b`.
	"""
	function secante(f::Function, a::Float64, b::Float64;
	                M::Int=50, delta::Float64=1e-5, epsilon::Float64=1e-5)
	    fa = f(a)
	    fb = f(b)

	    for k in 2:M
	        #Intercambio para asegurar que 'a' sea la mejor aproximacion
	        if abs(fa) > abs(fb)
	            a, b = b, a
	            fa, fb = fb, fa
	        end

	        #No dividir por 0
	        if fb - fa == 0
	            error("Division por cero, iteracion: $k")
	        end

	        # Calculo del nuevo punto
	        s = (b-a) / (fb - fa)
	        b = a
	        fb = fa
	        a = a - fa * s
	        fa = f(a)

	        if abs(fa) < epsilon || abs(b-a) < delta
	            return (raiz = a, iteraciones = k, convergio = true)
	        end
	    end

	    @warn "Secante no convergio en $M iteraciones."
	    return (raiz = a, iteraciones = M, convergio = false)
	end

	# ══════════════════════════════════════════════════════════════════
	#  Código que antes vivía en src/markovModels.jl
	#  Nos da: ModeloPBGW, esperanza, es_extincion_segura, fgp,
	#          probabilidad_extincion, simular_generaciones, frecuencia_extincion
	# ══════════════════════════════════════════════════════════════════

	"""
	    ModeloPBGW

	Estructura que representa un Proceso de Bienayme-Galton-Watson para unico apellidos.
	Almacena la distribucion de probabilidad de descendencia.
	"""
	struct ModeloPBGW
	    pk::Vector{Float64}

	    function ModeloPBGW(pk::Vector{Float64})
	        if any(p -> p < 0.0, pk) error("Probabilidades negativas.") end
	        if !isapprox(sum(pk), 1.0, atol=1e-5) error("No suman 1.0") end
	        new(pk)
	    end

	    function ModeloPBGW(tasa_natalidad::Float64; max_hijos::Int=15)
	        # Poisson lambda = tasa_natalidad
	        dist = Poisson(tasa_natalidad)

	        pk = [pdf(dist, k) for k in 0:max_hijos]

	        # Normalizamos para segurar que sumen exactamente 1
	        pk = pk ./ sum(pk)

	        new(pk)
	    end
	end

	"""
	Calcula el promedio de hijos por individuo (Esperanza m = E[X]).
	"""
	function esperanza(modelo::ModeloPBGW)
	    return sum((k - 1) * modelo.pk[k] for k in 1:length(modelo.pk))
	end

	"""
	Verifica si la extincion es matematicamente 100% segura (m <= 1).
	"""
	function es_extincion_segura(modelo::ModeloPBGW)
	    return esperanza(modelo) <= 1.0
	end

	"""
	Evalua la Funcion Generadora de Probabilidad
	"""
	function fgp(modelo::ModeloPBGW, t::Float64)
	    return sum(modelo.pk[k] * (t^(k - 1)) for k in 1:length(modelo.pk))
	end



	"""
	    probabilidad_extincion(modelo; buscador=:biseccion)

	Devuelve un `Float64` en [0, 1].
	"""
	function probabilidad_extincion(modelo::ModeloPBGW; buscador::Symbol=:biseccion)
	    # Caso subcritico o critico: la extincion es segura.
	    if es_extincion_segura(modelo)
	        return 1.0
	    end

	    # Caso supercritico (m > 1): buscamos el punto fijo q en (0, 1).
	    # h(t) = g(t) - t.  Se cumple h(0) = p0 > 0  y  h(1) = 0.
	    # El menor punto fijo esta en (0, 1); buscamos en [0, 1 - margen]
	    # para evitar capturar la raiz trivial t = 1.
	    h(t::Float64) = fgp(modelo, t) - t

	    margen = 1e-6
	    a, b = 0.0, 1.0 - margen

	    # Si en [a, b] no hay cambio de signo, el punto fijo esta muy cerca de 1.
	    if sign(h(a)) == sign(h(b))
	        return 1.0
	    end

	    resultado = if buscador == :biseccion
	        biseccion(h, a, b)
	    elseif buscador == :secante
	        # La secante es un metodo ABIERTO: no queda confinado al intervalo.
	        # Como t = 1 siempre es raiz de h (la raiz trivial), arrancar cerca de
	        # 1 hace que la secante converja a esa raiz en vez de a q en (0, 1).
	        # Para evitarlo, primero acotamos q con unos pocos pasos de biseccion
	        # y luego lanzamos la secante desde ese intervalo estrecho, donde el
	        # unico punto fijo es q.
	        pre = biseccion(h, a, b; M = 20)
	        c = pre.raiz
	        secante(h, max(c - 0.05, 0.0), min(c + 0.05, b))
	    else
	        error("Buscador no soportado: $buscador (usa :biseccion o :secante)")
	    end

	    q = clamp(resultado.raiz, 0.0, 1.0)
	    return q
	end

	"""
	    simular_generaciones(modelo, generaciones; poblacion_inicial=1, rng=Random.default_rng())

	Simula la evolucion estocastica del numero de portadores de un apellido a lo
	largo de `generaciones` generaciones, partiendo de `poblacion_inicial`.

	En cada generacion, cada portador vivo genera un numero aleatorio de hijos
	muestreado de la distribucion de descendencia `pk` del modelo. La poblacion
	de la siguiente generacion es la suma de todos los hijos.

	Devuelve un `Vector{Int}` de longitud `generaciones + 1` con la poblacion en
	cada paso (indice 1 = generacion 0 = poblacion inicial). Si la poblacion llega
	a 0, el apellido se extingue y permanece en 0.

	`tope_poblacion` acota el tamano maximo del linaje. En modelos supercriticos
	(m > 1) la poblacion de los linajes que no se extinguen crece de forma
	exponencial, lo que haria la simulacion inviable. Al superar el tope, el
	linaje se considera "establecido" (ya no se extinguira) y la poblacion se
	fija al tope, evitando iterar sobre millones de individuos sin alterar el
	resultado de extincion.
	"""
	function simular_generaciones(modelo::ModeloPBGW, generaciones::Int;
	                              poblacion_inicial::Int=1,
	                              tope_poblacion::Int=1_000_000,
	                              rng::AbstractRNG=Random.default_rng())
	    generaciones >= 0 || error("generaciones debe ser >= 0")
	    poblacion_inicial >= 0 || error("poblacion_inicial debe ser >= 0")
	    tope_poblacion >= 1 || error("tope_poblacion debe ser >= 1")

	    # Distribucion categorica: pk[k] es P(k-1 hijos).
	    dist_hijos = Categorical(modelo.pk)

	    trayectoria = Vector{Int}(undef, generaciones + 1)
	    trayectoria[1] = poblacion_inicial
	    poblacion = poblacion_inicial

	    for g in 1:generaciones
	        if poblacion == 0
	            trayectoria[g + 1] = 0
	            continue
	        end
	        # Si el linaje ya supero el tope, se considera establecido: no se
	        # extinguira, asi que mantenemos la poblacion en el tope.
	        if poblacion >= tope_poblacion
	            trayectoria[g + 1] = tope_poblacion
	            poblacion = tope_poblacion
	            continue
	        end
	        # Cada individuo produce (muestra - 1) hijos, porque la categoria 1
	        # corresponde a 0 hijos.
	        hijos_totales = 0
	        for _ in 1:poblacion
	            hijos_totales += rand(rng, dist_hijos) - 1
	        end
	        poblacion = hijos_totales
	        trayectoria[g + 1] = poblacion
	    end

	    return trayectoria
	end

	"""
	    frecuencia_extincion(modelo, generaciones; n_sim=10_000, poblacion_inicial=1, rng=...)

	Estima por Monte Carlo la fraccion de linajes que se extinguen dentro de
	`generaciones` generaciones, ejecutando `n_sim` simulaciones independientes.

	Devuelve un `Float64` en [0, 1]: proporcion de simulaciones que terminaron
	con poblacion 0. Util para contrastar contra `probabilidad_extincion`.
	"""
	function frecuencia_extincion(modelo::ModeloPBGW, generaciones::Int;
	                              n_sim::Int=10_000,
	                              poblacion_inicial::Int=1,
	                              tope_poblacion::Int=1_000_000,
	                              rng::AbstractRNG=Random.default_rng())
	    extintos = 0
	    for _ in 1:n_sim
	        traj = simular_generaciones(modelo, generaciones;
	                                    poblacion_inicial=poblacion_inicial,
	                                    tope_poblacion=tope_poblacion, rng=rng)
	        if traj[end] == 0
	            extintos += 1
	        end
	    end
	    return extintos / n_sim
	end

	
	# Constantes y utilidades compartidas por todo el cuaderno

	# Duración en años de una generación supuesta
	anios_por_generacion = 28

	# Fuente en negrita para las anotaciones dentro de las graficas.
	fuente_negrita = Sys.iswindows() ? "arialbd" : "sans-serif"

	# Formato de miles con punto
	fmt_miles(n::Integer) = replace(string(n), r"(?<=\d)(?=(\d{3})+$)" => ".")

	# Clasifica el régimen según la media de descendencia m = Σ k·pₖ.
	# La tolerancia es simétrica alrededor de m = 1 para absorber el error de
	# redondeo en punto flotante de la suma que calcula funcion: "esperanza".
	function clasificar_regimen(m::Real; tol::Real = 1e-6)
		if isapprox(m, 1.0; atol = tol)
			return "Crítico"
		elseif m < 1.0
			return "Subcrítico"
		else
			return "Supercrítico"
		end
	end

	# Probabilidad exacta de extinción hasta la generación n, para n = 0, 1, …, n_max:
	#
	#     P(Z_n = 0 | Z_0 = z0) = [ g_n(0) ]^z0 ,   con   g_{n+1}(0) = g( g_n(0) ),  g_0(0) = 0.
	#
	# (sección 4.3 del encabezado). Se itera la FGP del proyecto, `fgp`, partiendo de 0.
	# La potencia z0 se evalúa como exp(z0·ln s) para no acumular error de redondeo
	# cuando z0 es grande (del orden de 10⁵ en el caso de los apellidos).
	function prob_extincion_curva(modelo::ModeloPBGW, n_max::Int, z0::Int)
		s = 0.0                                   # s = g_n(0); empieza en g_0(0) = 0
		curva = Vector{Float64}(undef, n_max + 1)
		for n in 0:n_max
			# min(1, ·) protege frente a un redondeo que dejara s ligeramente por encima de 1
			curva[n + 1] = s <= 0.0 ? 0.0 : min(1.0, exp(z0 * log(s)))
			s = fgp(modelo, s)                    # g_{n+1}(0) = g( g_n(0) )
		end
		return curva
	end

	# P(Z_n = 0 | Z_0 = z0) en una sola generación n.
	prob_extincion_hasta(modelo::ModeloPBGW, n::Int, z0::Int) =
		prob_extincion_curva(modelo, n, z0)[end]

	# Cuantas generaciones tiene que pasar para haya al menos una probabilidad del
	# 50% de que ya se haya extinguido.
	# Devuelve `nothing` si no se alcanza en n_max generaciones (p. ej. si la
	# extinción no es segura, o si m está muy cerca de 1 y z0 es muy grande).
	function mediana_extincion_teorica(modelo::ModeloPBGW, z0::Int; n_max::Int = 20_000)
		s = 0.0
		for n in 1:n_max
			s = fgp(modelo, s)                    # s = g_n(0)
			# [g_n(0)]^z0 ≥ 1/2  ⇔  z0·ln g_n(0) ≥ ln(1/2)
			if s > 0.0 && z0 * log(s) >= log(0.5)
				return n
			end
		end
		return nothing
	end
end

# ╔═╡ 00000002-0002-0002-0002-000000000085
TableOfContents(title = "Índice", indent = true, depth = 5, aside = true)

# ╔═╡ 00000002-0002-0002-0002-000000000002
md"""
# Modelo de Bienaymé-Galton-Watson (PBGW)
## ¿Se extinguirá un apellido? Un proceso de ramificación visto como cadena de Markov

---

Si un apellido pasa de padres a hijos, ¿desaparece o sobrevive con el tiempo? Esta pregunta, planteada para los apellidos aristocráticos del siglo XIX, dio origen al **proceso de ramificación de Bienaymé-Galton-Watson** (PBGW). Bienaymé lo formuló en 1845 y, de forma independiente, Galton y Watson en 1875.

**La idea en cuatro pasos.**

1. Cada portador del apellido tiene un número **aleatorio** de hijos, que heredarán el apellido.
2. En cada generación contamos cuántos portadores hay: $Z_0, Z_1, Z_2, \dots$
3. Si algún $Z_n$ llega a $0$, el apellido **se extingue** y no vuelve a aparecer.
4. Casi todo depende de un único número, la **media de hijos por portador** ($m$): si $m \le 1$ la extinción es segura; si $m > 1$, el apellido puede sobrevivir.

| Parte | Qué contiene |
|:--|:--|
| **I. Fundamento teórico** | El modelo explicado paso a paso, con la cadena de Markov y su matriz de transición $P$ en vivo (sección 2.6) |
| **II. Análisis interactivo** | Experimentos con la ley de descendencia, contrastados con las funciones del proyecto (`src/markovModels.jl` y `src/numericalMethods.jl`) y con simulación Monte Carlo |
| **III. Aplicación a Colombia** | Cuándo se extinguirían los diez apellidos más frecuentes del país |


"""

# ╔═╡ 00000002-0002-0002-0002-000000000074
md"""
---

## Parte I. Fundamento teórico

### 1. Definición del proceso

!!! tip "Intuición"
    Imaginemos una generación de portadores del apellido. Cada uno tiene, al azar, cierto número de hijos (quizá ninguno). La siguiente generación está formada por todos esos hijos juntos, y el proceso se repite. $Z_n$ es el tamaño de la generación $n$.

Sea $\{X_{n,i}\}_{n \ge 0,\; i \ge 1}$ una familia de variables aleatorias independientes e idénticamente distribuidas (i.i.d.) con valores en $\mathbb{N} = \{0, 1, 2, \dots\}$ y ley común

$$p_k = \mathbb{P}(X = k), \qquad k \ge 0, \qquad \sum_{k \ge 0} p_k = 1 .$$

A $\{p_k\}$ se le llama **ley de descendencia**. La variable $X_{n,i}$ es el número de hijos del individuo $i$ de la generación $n$. El **proceso de Bienaymé-Galton-Watson** es la sucesión $\{Z_n\}_{n \ge 0}$ definida por recurrencia:

$$Z_0 = z_0, \qquad Z_{n+1} = \sum_{i=1}^{Z_n} X_{n,i}, \qquad n \ge 0,$$

con la convención de que una suma vacía vale $0$. $Z_n$ es el número de individuos de la generación $n$; para nuestro caso, el número de portadores del apellido.

**Observación (qué es y qué no es la cadena de Markov).** El objeto a analizar como cadena de Markov no es el árbol genealógico completo, sino la sucesión de **tamaños generacionales** $\{Z_n\}$. El árbol contiene más información (quién es hijo de quién), que está fuera del alcance de la pregunta de extinción.

**Hipótesis.**

* (H1) Las variables $X_{n,i}$ son independientes entre individuos y entre generaciones: lo que le ocurre a un individuo no afecta la descendencia de los demás.
* (H2) Todas tienen la misma ley $\{p_k\}$: las reglas no cambian con el tiempo (la cadena es **homogénea**).
* (H3) La media $m = \mathbb{E}[X] = \sum_k k\,p_k$ es finita.
* (H4, no degeneración) $p_1 < 1$. Si $p_1 = 1$, cada individuo tiene exactamente un hijo, $Z_n \equiv z_0$ y no hay extinción.

**Notación y correspondencia con el código.**

| Símbolo | Significado | En el código |
|:--|:--|:--|
| $Z_n$ | tamaño de la generación $n$ | vector devuelto por `simular_generaciones` (posición $n+1$) |
| $X$ | número de hijos de un individuo | — |
| $p_k = \mathbb{P}(X=k)$ | ley de descendencia | `modelo.pk[k+1]` (los vectores de Julia empiezan en 1) |
| $m = \mathbb{E}[X]$ | media de descendencia | `esperanza(modelo)` |
| $\sigma^2 = \mathrm{Var}(X)$ | varianza de la descendencia | — |
| $g(t) = \mathbb{E}[t^X]$ | función generadora de probabilidad | `fgp(modelo, t)` |
| $q$ | probabilidad de extinción partiendo de un individuo | `probabilidad_extincion(modelo)` |
| $T = \inf\{n \ge 0 : Z_n = 0\}$ | tiempo de extinción | primera posición con valor $0$, menos uno |
"""

# ╔═╡ 00000002-0002-0002-0002-000000000075
md"""
### 2. El PBGW como cadena de Markov

!!! tip "Intuición"
    Una cadena de Markov es un proceso sin memoria: para saber qué pasará en la siguiente generación solo importa **cuántos portadores hay hoy**. Toda la información en la **matriz de transición** $P$: la fila indica cuántos portadores hay hoy y la columna, cuántos habrá en la siguiente generación.

#### 2.1 Espacio de estados

$$S = \mathbb{N} = \{0, 1, 2, \dots\},$$

donde el estado $i$ significa "la generación actual tiene exactamente $i$ individuos".

#### 2.2 Distribución inicial

El proceso comienza con $z_0$ individuos, así que la distribución inicial es concentrar toda la probabilidad en $z_0$:

$$\mu_0 = \delta_{z_0}, \qquad \text{es decir,} \qquad \mathbb{P}(Z_0 = z_0) = 1 .$$

Lo habitual es $z_0 = 1$ (un único ancestro). En el cuaderno, $\mu_0$ se representa como un vector fila $\pi_0$ con un $1$ en la posición $z_0$ y ceros en las demás.

#### 2.3 Matriz de transición

Si $Z_n = i$, entonces $Z_{n+1}$ es la suma de $i$ copias independientes de $X$. Por tanto

$$P(i,j) = \mathbb{P}(Z_{n+1} = j \mid Z_n = i) = p_j^{*i} = \sum_{\substack{k_1, \dots, k_i \ge 0 \\ k_1 + \cdots + k_i = j}} p_{k_1} p_{k_2} \cdots p_{k_i},$$

donde $p^{*i}$ es la **convolución $i$-ésima** de la ley $p$ consigo misma, con la convención $p^{*0} = \delta_0$. La convolución es simplemente **contar combinaciones**: $p_j^{*i}$ es la probabilidad de que $i$ individuos independientes sumen exactamente $j$ hijos entre todos.

La estructura por filas es:

* **Fila $0$.** $P(0,0) = 1$ y $P(0,j) = 0$ para $j \ge 1$. Sin individuos no hay quien se reproduzca: el $0$ es un estado **absorbente** (extinción).
* **Fila $1$.** $P(1,j) = p_j$. La primera fila con individuos es exactamente la ley de descendencia.
* **Fila $i \ge 2$.** $P(i,j) = p_j^{*i}$.

$$P = \begin{pmatrix}
1 & 0 & 0 & 0 & \cdots \\
p_0 & p_1 & p_2 & p_3 & \cdots \\
p_0^2 & 2p_0p_1 & p_1^2 + 2p_0p_2 & 2p_0p_3 + 2p_1p_2 & \cdots \\
\vdots & \vdots & \vdots & \vdots & \ddots
\end{pmatrix}$$

Cada fila suma $1$; la fila $i$ tiene media $i\,m$ y varianza $i\,\sigma^2$, por ser la distribución de una suma de $i$ variables i.i.d.

#### 2.4 Por qué es una cadena de Markov

El vector $\left(Z_0, \dots, Z_n\right)$ es función exclusivamente de las variables $\{X_{k,l} : k < n\}$, que son independientes de $\{X_{n,l}\}_{l \ge 1}$. Dado $Z_n = i$, el valor de $Z_{n+1}$ depende solo de $X_{n,1}, \dots, X_{n,i}$. Entonces

$$\mathbb{P}(Z_{n+1} = j \mid Z_n = i, Z_{n-1} = i_{n-1}, \dots, Z_0 = i_0) = \mathbb{P}\Big(\sum_{l=1}^{i} X_{n,l} = j\Big) = p_j^{*i} = P(i,j).$$

Esta es la propiedad de Markov. Como el lado derecho no depende de $n$, la cadena es **homogénea en el tiempo**.

#### 2.5 Distribución en la generación $n$ y propiedad de ramificación

Si $\pi_n(j) = \mathbb{P}(Z_n = j)$ y $\pi_n$ se escribe como vector fila, las ecuaciones de Chapman–Kolmogorov dan

$$\pi_{n+1} = \pi_n P, \qquad \pi_n = \pi_0 P^n .$$

Además, la cadena tiene la **propiedad de ramificación**: partiendo de $i$ individuos, el proceso es la suma de $i$ procesos independientes, cada uno iniciado en un individuo. En particular, $\mathbb{P}_i(Z_n = 0) = \mathbb{P}_1(Z_n = 0)^i$. Esta propiedad justifica que la extinción con $z_0$ individuos iniciales tenga probabilidad $q^{z_0}$ (sección 5).
"""

# ╔═╡ 00000002-0002-0002-0002-000000000084
md"""
#### 2.6 Visualización interactiva de la matriz $P$ y de la cadena

##### 2.6.1 Parámetros de la cadena
"""

# ╔═╡ 00000002-0002-0002-0002-000000000086
md"**Tasa de natalidad $\lambda$** (Poisson): $(@bind lambda_markov_slider Slider(0.1:0.1:3, default=0.5, show_value=true))"

# ╔═╡ 00000002-0002-0002-0002-000000000062
md"**Tope de estados a visualizar ($M$):** $(@bind M_slider Slider(3:1:12, default=8, show_value=true))"

# ╔═╡ 00000002-0002-0002-0002-000000000063
md"**Estado inicial $Z_0$ para la cadena:** $(@bind z0_markov_slider Slider(1:1:8, default=1, show_value=true))"

# ╔═╡ 00000002-0002-0002-0002-000000000087
md"""
##### 2.6.2 Matriz de transición truncada
"""

# ╔═╡ 00000002-0002-0002-0002-000000000083
begin
	# Matriz de transición truncada del PBGW con descendencia Poisson(λ).
	#
	# Estados 0, 1, …, M (posiciones 1, …, M+1 de la matriz); el último es "M+".
	#   Fila 0:  P(0,0) = 1  (absorbente).
	#   Fila i:  con i portadores la descendencia total es Poisson(i·λ) (propiedad
	#            reproductiva de Poisson), así que P(i,j) = P(Poisson(iλ) = j) para
	#            j = 0, …, M-1, y P(i, M+) = P(Poisson(iλ) ≥ M) es la cola agregada.
	#
	# `max_hijos` debe ser grande para que la cola quede bien representada: el
	# constructor ModeloPBGW corta la ley en max_hijos y RENORMALIZA, de modo que un
	# corte en M distorsionaría tanto P(i,j) como la columna M+ (sección 7.2).
	function matriz_transicion_truncada(lambda::Float64, M::Int; max_hijos::Int = 200)
		P = zeros(Float64, M + 1, M + 1)
		P[1, 1] = 1.0                                   # estado 0 absorbente
		for i in 1:M
			pk_i = ModeloPBGW(i * lambda; max_hijos = max_hijos).pk   # pk_i[k+1] = P(Poisson(iλ) = k)
			P[i + 1, 1:M] = pk_i[1:M]                   # P(i, j) para j = 0, …, M-1
			P[i + 1, M + 1] = sum(pk_i[(M + 1):end])    # P(i, ≥ M): toda la cola va a "M+"
		end
		return P
	end
end

# ╔═╡ 00000002-0002-0002-0002-000000000064
begin
	M_dim = M_slider
	lambda_p = lambda_markov_slider

	# Matriz de transición explícita (filas = estado actual i, columnas = estado siguiente j)
	P_mat = matriz_transicion_truncada(lambda_p, M_dim)

	# Etiquetas de los estados: "0", "1", …, "M+"
	etiquetas_estados = [string(i) for i in 0:M_dim]
	etiquetas_estados[end] = "$(M_dim)+"

	# Paleta 
	cmap_mat_markov = cgrad([:white, "#fef08a", "#fdba74", "#f87171", "#ef4444"], [0.0, 0.05, 0.35, 0.7, 1.0])
	fsize_p = M_dim <= 8 ? 10 : 8

	# Los ejes son numéricos (0, …, M) con marcas de texto. Así las coordenadas de las
	# anotaciones coinciden exactamente con el centro de cada celda del mapa de calor.
	p_heatmap_P = heatmap(
		0:M_dim, 0:M_dim, P_mat,
		yflip = true,
		xticks = (0:M_dim, etiquetas_estados), yticks = (0:M_dim, etiquetas_estados),
		title = "Matriz de transición P — $(M_dim + 1)×$(M_dim + 1) (λ = $(@sprintf("%.2f", lambda_p)))",
		xlabel = "Estado destino en la siguiente generación (j)",
		ylabel = "Estado origen actual (i)",
		colorbar_title = "Probabilidad",
		color = cmap_mat_markov, clims = (0.0, 1.0),
		size = (680, 560), aspect_ratio = :equal
	)

	# Valor de cada entrada P(i,j), centrado en su celda
	for i in 0:M_dim
		for j in 0:M_dim
			txt = @sprintf("%.2f", P_mat[i + 1, j + 1])
			annotate!(p_heatmap_P, j, i, text(txt, font(fsize_p, :center, :black, fuente_negrita)))
		end
	end

	p_heatmap_P
end

# ╔═╡ 00000002-0002-0002-0002-000000000065
begin
	# Verificación de que P es una matriz estocástica: cada fila suma 1
	error_filas = maximum(abs.(vec(sum(P_mat, dims = 2)) .- 1.0))
	error_txt = @sprintf("%.1e", error_filas)

	md"""
	##### 2.6.3 Interpretación directa de la matriz

	- **Fila cero.** Es $[1.00, 0.00, 0.00, \ldots]$ y representa el **estado absorbente**: una vez que el apellido llega a 0 portadores, nunca sale.
	- **Filas $i > 0$.** Entrada $\left(i,j\right)$ = probabilidad de pasar de $i$ a $j$ personas en la siguiente generación. Cada fila suma 1 (error numérico máximo: $(error_txt)).
	- **Última fila y última columna ("$M+$").** La última columna acumula la probabilidad de alcanzar $M$ o más portadores. Los valores menores que 0.005 se muestran como 0.00.
	- **Sesgo hacia la izquierda.** Cuando $\lambda < 1$, la masa de cada fila se concentra a la izquierda de la diagonal (hacia números menores de portadores), lo que empuja la distribución hacia el estado cero. Si $\lambda > 1$, la masa se desplaza hacia la derecha.
	"""
end

# ╔═╡ 00000002-0002-0002-0002-000000000072
md"""
##### 2.6.4 Diagrama de estados de la cadena (grafo de transición)

Cada círculo es un estado (número de portadores) y cada flecha, una transición de una generación con su probabilidad. En rojo, el camino hacia la extinción; en naranja, la disminución sin llegar a $0$; en azul, el crecimiento; y una flecha que vuelve al mismo círculo indica que el tamaño no cambia.
"""

# ╔═╡ 7ed37ea7-5801-4fdd-bbf5-f0ae8dac704b
md"""
![Grafo de transición](https://i.imgur.com/KtCf17s.png)
"""


# ╔═╡ 00000002-0002-0002-0002-000000000088
md"""
##### 2.6.5 Distribución $\pi_n$ en la generación $n$
"""

# ╔═╡ 00000002-0002-0002-0002-000000000066
md"**Paso de tiempo / generación ($n$) para el vector de estado $\boldsymbol{\pi}_n$:** $(@bind gen_pi_slider Slider(0:1:25, default=3, show_value=true))"

# ╔═╡ 00000002-0002-0002-0002-000000000067
begin
	M_curr = M_slider
	z0_c = min(z0_markov_slider, M_curr)     # el estado inicial no puede superar el tope M

	# Distribución inicial μ₀ = δ_{z0} (sección 2.2): vector fila con un 1 en la
	# posición z0 (índice z0+1) y ceros en las demás
	pi_0 = zeros(Float64, M_curr + 1)
	pi_0[z0_c + 1] = 1.0

	# Distribución en la generación n: πₙ = π₀ Pⁿ (sección 2.5). Se aplica P una vez
	# por generación: πₖ₊₁ = πₖ P (vector fila por matriz).
	pi_n = copy(pi_0)
	for _ in 1:gen_pi_slider
		pi_n = vec(pi_n' * P_mat)
	end

	colores_pi = [k == 0 ? "#e53935" : "#1e88e5" for k in 0:M_curr]

	# Ejes numéricos con marcas de texto: las anotaciones quedan centradas sobre las barras
	p_bar_pi = bar(
		0:M_curr, pi_n,
		xticks = (0:M_curr, etiquetas_estados),
		xlabel = "Número de portadores (estado)",
		ylabel = "Probabilidad πₙ(k)",
		title = "Distribución πₙ en la generación n = $(gen_pi_slider) (Z₀ = $(z0_c))",
		color = colores_pi, alpha = 0.85, legend = false,
		ylims = (0.0, 1.15), size = (680, 420)
	)

	# Porcentaje sobre las barras
	for (k, p_val) in zip(0:M_curr, pi_n)
		if p_val > 0.015
			annotate!(p_bar_pi, k, p_val + 0.04, text(@sprintf("%.1f%%", p_val * 100), 8, :center, :black, fuente_negrita))
		end
	end

	p_bar_pi
end

# ╔═╡ 00000002-0002-0002-0002-000000000089
md"""
##### 2.6.6 Evolución del flujo de probabilidad
"""

# ╔═╡ 00000002-0002-0002-0002-000000000068
begin
	max_g_flujo = 20
	M_flujo = M_slider
	z0_f = min(z0_markov_slider, M_flujo)

	# Cada fila de mat_flujo es πₙ para n = 0, 1, …, max_g_flujo (πₙ₊₁ = πₙ P)
	mat_flujo = zeros(Float64, max_g_flujo + 1, M_flujo + 1)
	vec_temp = zeros(Float64, M_flujo + 1)
	vec_temp[z0_f + 1] = 1.0
	mat_flujo[1, :] = vec_temp

	for g in 1:max_g_flujo
		vec_temp = vec(vec_temp' * P_mat)
		mat_flujo[g + 1, :] = vec_temp
	end

	p_flujo = heatmap(
		0:M_flujo, 0:max_g_flujo, mat_flujo,
		yflip = true,
		xticks = (0:M_flujo, etiquetas_estados), yticks = 0:2:max_g_flujo,
		title = "Evolución del flujo de probabilidad desde Z₀ = $(z0_f)",
		xlabel = "Estado (portadores)", ylabel = "Generación (n)",
		colorbar_title = "Probabilidad",
		color = cmap_mat_markov, clims = (0.0, 1.0),
		size = (760, 540)
	)
	p_flujo
end

# ╔═╡ 00000002-0002-0002-0002-000000000090
md"""
##### 2.6.7 Curva de absorción: cadena truncada frente al proceso exacto

La curva roja es la probabilidad de que la cadena truncada ya esté en el estado $0$ en la generación $n$, y la discontinua negra es la del proceso exacto. Si $\lambda \le 1$ son parecidas (la truncada queda ligeramente por encima, sección 7.1). Si $\lambda > 1$ se separan: el proceso exacto se estabiliza en $q^{Z_0} < 1$, porque el apellido puede sobrevivir, mientras que la cadena truncada termina en $1$, ya que al agrupar los estados "$M$ o más" desde cualquiera de ellos hay siempre cierta probabilidad de extinguirse. Esa diferencia es un efecto del truncamiento, no del modelo.
"""

# ╔═╡ 00000002-0002-0002-0002-000000000069
begin
	gens_curva_p = 0:25
	z0_curva = min(z0_markov_slider, M_dim)

	# Curva de la cadena truncada: P(Zₙ = 0) es la componente 0 de πₙ = π₀ Pⁿ
	prob_ext_cadena = Float64[]
	vec_t = zeros(Float64, M_dim + 1)
	vec_t[z0_curva + 1] = 1.0
	for g in gens_curva_p
		push!(prob_ext_cadena, vec_t[1])          # P(Z_g = 0)
		vec_t = vec(vec_t' * P_mat)
	end

	# Modelo exacto (sin truncar) con el mismo λ de esta sección
	modelo_cadena = ModeloPBGW(lambda_markov_slider; max_hijos = 20)

	# Curva exacta del proceso sin truncar: P(Zₙ = 0) = [gₙ(0)]^Z₀ (sección 4.3)
	prob_ext_exacta = prob_extincion_curva(modelo_cadena, last(gens_curva_p), z0_curva)

	# La leyenda va debajo del área de datos para no tapar ninguna de las curvas
	p_ext_acum = plot(
		gens_curva_p, prob_ext_cadena,
		xlabel = "Generación (n)", ylabel = "Probabilidad acumulada P(Zₙ = 0)",
		title = "Curva de absorción: ¿con qué rapidez cae la cadena al estado 0?",
		label = "Cadena truncada (matriz P)", color = :red, linewidth = 3,
		size = (680, 420), ylims = (0.0, 1.05), grid = true,
		legend = :outerbottom, legend_columns = 2
	)
	plot!(p_ext_acum, gens_curva_p, prob_ext_exacta,
		label = "Proceso exacto: [gₙ(0)]^Z₀", color = :black, linewidth = 2, linestyle = :dash)
	hline!(p_ext_acum, [0.5], label = "Mediana (50 %)", color = :gray, linestyle = :dash)
	hline!(p_ext_acum, [1.0], label = "Absorción total (100 %)", color = :black, linestyle = :dot)
	p_ext_acum
end

# ╔═╡ 00000002-0002-0002-0002-000000000076
md"""
### 3. La función generadora de probabilidad (FGP)

!!! tip "Intuición"
    La FGP es una forma compacta de guardar la ley de descendencia: un polinomio cuyos coeficientes son las probabilidades de tener $0, 1, 2, \dots$ hijos. Su gran ventaja es que **sumar** variables independientes equivale a **multiplicar** polinomios, y eso permite calcular todo lo que necesitamos sin hacer convoluciones a mano.

#### 3.1 Definición

Para una variable aleatoria $X$ con valores en $\mathbb{N}$ y $p_k = \mathbb{P}(X = k)$, su **función generadora de probabilidad** es

$$g(t) = \mathbb{E}[t^X] = \sum_{k=0}^{\infty} p_k\, t^k, \qquad t \in [0,1].$$

Es una serie de potencias cuyos **coeficientes son las probabilidades**: contiene exactamente la misma información que la sucesión $\left(p_0, p_1, p_2, \dots\right)$, escrita como un polinomio.

#### 3.2 Propiedades

| Propiedad | Consecuencia |
|:--|:--|
| $g(0) = p_0$ | Probabilidad de que un individuo no tenga hijos |
| $g(1) = 1$ | Las probabilidades suman $1$ (siempre sirve como verificación) |
| $g'(1) = \sum_k k\,p_k = m$ | Media de descendencia |
| $g$ es creciente y **convexa** en $[0,1]$ | $g''(t) = \sum_k k(k-1)p_k t^{k-2} \ge 0$; es estrictamente convexa si $p_0 + p_1 < 1$ |

#### 3.3 La propiedad clave: las sumas independientes se convierten en productos

Si $X$ e $Y$ son independientes,

$$\mathbb{E}\big[t^{X+Y}\big] = \mathbb{E}\big[t^{X}\, t^{Y}\big] = \mathbb{E}\big[t^{X}\big]\,\mathbb{E}\big[t^{Y}\big].$$

La FGP de la suma es el producto de las FGP. Al multiplicar dos polinomios se multiplica cada término del primero por cada término del segundo y los **exponentes se suman**: el exponente $a + b$ representa "$a$ hijos del primer individuo más $b$ hijos del segundo". Al agrupar términos semejantes, el coeficiente de $t^j$ reúne (con sus probabilidades) todas las parejas que suman $j$. 

#### 3.4 La fila $i$ de $P$ sale de $g(t)^i$

Dado $Z_n = i$, la siguiente generación es la suma de $i$ copias independientes de $X$, y su FGP es $g(t) \cdots g(t) = g(t)^i$. Por tanto

$$\sum_{j \ge 0} P(i,j)\, t^j = \big[g(t)\big]^{i}.$$

**Cómo obtenemos la fila $i$:** (1) escribir $g(t) = \sum_k p_k t^k$; (2) calcular el polinomio $[g(t)]^i$; (3) leer como $P(i,j)$ el coeficiente de $t^j$. Si $X$ pertenece a una familia cerrada bajo sumas (Bernoulli, Poisson, binomial negativa), el paso (2) puede omitirse: la suma de $i$ copias pertenece a la misma familia.

#### 3.5 Ejemplo: descendencia uniforme en $\{0, 1, 2\}$

Aquí $p_0 = p_1 = p_2 = 1/3$ y $g(t) = \tfrac13 (1 + t + t^2)$. La media es $m = 1$ (caso crítico). Los polinomios de las primeras filas son:

| $i$ | $\big(1 + t + t^2\big)^i$ | Se divide entre |
|:--|:--|:--|
| 1 | $1 + t + t^2$ | $3$ |
| 2 | $1 + 2t + 3t^2 + 2t^3 + t^4$ | $9$ |
| 3 | $1 + 3t + 6t^2 + 7t^3 + 6t^4 + 3t^5 + t^6$ | $27$ |

Para $i = 2$ hay $3 \times 3 = 9$ combinaciones igualmente probables $\left(a,b\right)$ de hijos de cada individuo. Las parejas cuyo total es $0, 1, 2, 3, 4$ son $1, 2, 3, 2, 1$ respectivamente; de ahí los coeficientes de la segunda fila. Si se agrupa en un último estado "$3$ o más" todo lo que supera $2$ (truncamiento con $M = 3$), la matriz de transición es

$$P = \begin{pmatrix}
1 & 0 & 0 & 0 \\
\tfrac{1}{3} & \tfrac{1}{3} & \tfrac{1}{3} & 0 \\
\tfrac{1}{9} & \tfrac{2}{9} & \tfrac{3}{9} & \tfrac{3}{9} \\
\tfrac{1}{27} & \tfrac{3}{27} & \tfrac{6}{27} & \tfrac{17}{27}
\end{pmatrix},$$

con $\mu_0 = (0, 1, 0, 0)$ si se parte de un individuo. La última entrada de la fila 2 es $\tfrac{2+1}{9}$ (totales $3$ y $4$) y la de la fila 3 es $\tfrac{7+6+3+1}{27}$ (totales $3$ a $6$).

#### 3.6 Dos usos distintos de $g$: potencia frente a composición

* **Potencia $g^i$** (multiplicar): más individuos **en la misma generación**. Da la fila $i$ de $P$.
* **Composición $g \circ g$**: más **generaciones**. Da la ley de $Z_2$ partiendo de un individuo (sección 4).
"""

# ╔═╡ 00000002-0002-0002-0002-000000000077
md"""
### 4. Iteración de la FGP

!!! tip "Intuición"
    Para describir la generación $n$ basta aplicar la FGP $n$ veces seguidas, $g \circ g \circ \cdots \circ g$: es repetir el mismo paso generación tras generación. De ahí salen la media, la varianza y la probabilidad de que el apellido ya se haya extinguido en la generación $n$.

#### 4.1 Teorema (iteración)

Sea $Z_0 = 1$ y $g_n(s) = \mathbb{E}[s^{Z_n}]$. Entonces

$$g_1 = g, \qquad g_{n+1} = g_n \circ g = g \circ g_n, \qquad \text{es decir,} \qquad g_n = \underbrace{g \circ g \circ \cdots \circ g}_{n \text{ veces}} .$$

*Demostración.* Se pueden condicionar dos instantes distintos.

* Condicionando en $Z_n = i$, la FGP de $Z_{n+1}$ es $g(s)^i$ (sección 3.4). Luego $g_{n+1}(s) = \sum_i \mathbb{P}(Z_n = i)\, g(s)^i = g_n\big(g(s)\big)$, pues $\sum_i \mathbb{P}(Z_n = i)\,t^i$ es, por definición, $g_n(t)$ evaluada en $t = g(s)$.
* Condicionando en $Z_1 = i$ y usando la propiedad de ramificación, $Z_{n+1}$ es la suma de $i$ copias independientes de $Z_n$ iniciadas en un individuo, con FGP $g_n(s)^i$. Luego $g_{n+1}(s) = \sum_i p_i\, g_n(s)^i = g\big(g_n(s)\big)$. $\square$

Si $Z_0 = z_0$, por la propiedad de ramificación $\mathbb{E}[s^{Z_n}] = g_n(s)^{z_0}$.

"""

# ╔═╡ 00000002-0002-0002-0002-000000000003
md"""
### 5. Probabilidad de extinción y regímenes

!!! tip "Intuición"
    La probabilidad de extinción $q$ es la **menor solución** de la ecuación $g(s) = s$. Si cada portador tiene en promedio $m \le 1$ hijos, la extinción es segura ($q = 1$). Si $m > 1$, hay una probabilidad positiva, $1 - q$, de que el apellido sobreviva para siempre (salvo en el caso degenerado en que todos tienen exactamente un hijo).

#### 5.1 Definición

$$q = \mathbb{P}(\text{extinción} \mid Z_0 = 1) = \mathbb{P}(T < \infty) = \lim_{n \to \infty} \mathbb{P}(Z_n = 0) = \lim_{n \to \infty} g_n(0).$$

El límite existe porque los sucesos $\{Z_n = 0\}$ son crecientes: el $0$ es absorbente.

#### 5.2 Teorema (Galton–Watson)

Sea $p_1 < 1$. La probabilidad de extinción $q$ es la **menor raíz no negativa de la ecuación**

$$g(s) = s, \qquad s \in [0, 1].$$

Además, $q = 1$ si y solo si $m \le 1$. Si $m > 1$, entonces $q < 1$ y $q$ es la única raíz de $g(s) = s$ en $[0, 1)$.

#### 5.3 Demostración

**(i) $q$ es un punto fijo.** Se condiciona en el número de hijos del ancestro y se usa la propiedad de ramificación (cada hijo inicia un linaje independiente que se extingue con probabilidad $q$):

$$q = \sum_{k \ge 0} p_k\, q^{k} = g(q).$$

**(ii) $q$ es el menor punto fijo.** Sea $q_n = g_n(0) = \mathbb{P}(Z_n = 0)$. Se cumple $q_0 = 0$ y $q_{n+1} = g(q_n)$. Si $s^\ast \in [0,1]$ es cualquier punto fijo de $g$, como $g$ es creciente, $q_n \le s^\ast$ implica $q_{n+1} = g(q_n) \le g(s^\ast) = s^\ast$. Por inducción, $q_n \le s^\ast$ para todo $n$ y, pasando al límite, $q \le s^\ast$.

**(iii) Localización de las raíces.** Sea $h(s) = g(s) - s$. Es convexa, con $h(0) = p_0 \ge 0$, $h(1) = 0$ y $h'(1) = m - 1$.

* Si $m \le 1$: $h'(1) \le 0$ y, por convexidad (estricta bajo la hipótesis $p_1 < 1$), $h > 0$ en $[0,1)$. La única raíz es $1$, luego $q = 1$.
* Si $m > 1$: $h'(1) > 0$, así que $h < 0$ a la izquierda de $1$, mientras que $h(0) = p_0 \ge 0$. Por el teorema del valor intermedio hay una raíz en $[0,1)$, única por convexidad. $\square$

**Caso $Z_0 = z_0$.** Los $z_0$ linajes son independientes y todos deben extinguirse:

$$\mathbb{P}(\text{extinción} \mid Z_0 = z_0) = q^{z_0}.$$

Por eso el cuaderno compara la frecuencia observada con $q^{Z_0}$, y no con $q$, cuando $Z_0 > 1$.

#### 5.4 Los tres regímenes

| Régimen | Condición | $q$ | $\mathbb{E}[Z_n] = z_0 m^n$ | Función del proyecto |
|:--|:--|:--|:--|:--|
| **Subcrítico** | $m < 1$ | $q = 1$ | decae geométricamente | `es_extincion_segura() → true` |
| **Crítico** | $m = 1$ | $q = 1$ | constante | `es_extincion_segura() → true` |
| **Supercrítico** | $m > 1$ | $q < 1$ | crece geométricamente | `es_extincion_segura() → false` |

* **Subcrítico.** El linaje se contrae y desaparece con rapidez geométrica de razón $m$.
* **Crítico.** La extinción es segura aunque la media se mantenga constante: las trayectorias que sobreviven alcanzan tamaños cada vez mayores que compensan a las extintas. Si $\sigma^2 < \infty$, $n\,\mathbb{P}(Z_n > 0) \to 2/\sigma^2$ (Kolmogorov), de modo que la extinción es muy lenta.
* **Supercrítico.** Con probabilidad $1 - q$ el linaje crece sin cota (dicotomía de la sección 6).
* **Caso degenerado.** Si $p_1 = 1$ (cada individuo tiene un único hijo), $m = 1$ pero $q = 0$: no hay extinción. La hipótesis $p_1 < 1$ del teorema excluye este caso; el cuaderno lo trata de forma explícita.

**Comportamiento cerca del umbral.** Al aproximarse a $m = 1$ por la derecha, $q \approx 1 - 2(m-1)/\sigma^2$. La función $q(m)$ es **continua pero no derivable en $m = 1$**: ese cambio cualitativo es la *transición de fase* que muestra la gráfica de $q$ frente a $m$.

#### 5.5 Cálculo numérico de $q$

Para $m > 1$ se resuelve $h(t) = g(t) - t = 0$. Como $t = 1$ siempre es raíz, se busca en $[0,\, 1 - \varepsilon]$ con $\varepsilon = 10^{-6}$. En ese intervalo $h(0) = p_0 > 0$ y $h(1-\varepsilon) < 0$, de modo que hay **cambio de signo** y el método de bisección converge a $q$. Para $m \le 1$, `probabilidad_extincion` devuelve directamente $1$. Una alternativa equivalente es la iteración de punto fijo $q_{n+1} = g(q_n)$ desde $q_0 = 0$, que converge de forma monótona a $q$ (paso (ii) de la demostración).
"""

# ╔═╡ 00000002-0002-0002-0002-000000000004
md"""
### 6. Clasificación de estados y comportamiento asintótico

!!! tip "Intuición"
    El estado $0$ es una **absorbente**: Una vez que se llega, no se sale. Todos los demás estados son solo de paso (transitorios). Por eso el apellido o bien desaparece, o bien crece sin límite; nunca se estabiliza en un tamaño intermedio.

Se supone $p_0 > 0$ (con descendencia de Poisson, $p_0 = e^{-\lambda} > 0$ siempre).

| Propiedad | Resultado | Justificación |
|:--|:--|:--|
| Estado $0$ | **absorbente** y recurrente | $P(0,0) = 1$ |
| Estados $i \ge 1$ | **transitorios** | desde $i$ se llega a $0$ con probabilidad $p_0^{\,i} > 0$ y de $0$ no se regresa |
| Irreducibilidad | **no irreducible** | de los estados positivos se llega a $0$, pero no al revés |
| Clases de comunicación (Poisson) | $\{0\}$ cerrada y $\{1, 2, 3, \dots\}$ abierta | como $p_k > 0$ para todo $k$, los estados positivos se comunican entre sí |
| Periodicidad | **aperiódica** | $P(i,i) > 0$ para todo $i$ |
| Distribución estacionaria | única: $\delta_0$ | toda masa en estados transitorios termina disipándose |

Si $p_1 < 1$ y $Z_0 = 1$, entonces $\mathbb{P}(Z_n \to 0) = q$ y $\mathbb{P}(Z_n \to \infty) = 1 - q$. Ningún estado positivo es visitado infinitas veces, así que el proceso no puede estabilizarse en un tamaño finito positivo.

**Límite de la distribución $\pi_n$.**

* Si $m \le 1$: $\pi_n \to \delta_0$ para cualquier distribución inicial. Toda la masa de probabilidad termina concentrada en el estado $0$, y el tiempo de absorción es finito con probabilidad $1$.
* Si $m > 1$: $\pi_n(0) \to q^{z_0}$ y $\pi_n(j) \to 0$ para todo $j \ge 1$. La masa restante, $1 - q^{z_0}$, escapa a infinito: no existe distribución límite sobre $S$.
"""

# ╔═╡ 00000002-0002-0002-0002-000000000078
md"""
### 7. Truncamiento del espacio de estados y métodos numéricos

!!! tip "Intuición"
    La matriz $P$ real tiene infinitas filas y columnas. Para dibujarla se corta en un tope $M$ y todo lo que sea $M$ o más portadores se agrupa en un último estado, "$M+$". Con descendencia Poisson, las filas se calculan con una fórmula directa (sección 7.2).

#### 7.1 Matriz de transición truncada

La matriz $P$ es infinita. Para mostrarla de forma explícita se trunca a $S_M = \{0, 1, \dots, M\}$, agrupando en el último estado a todos los linajes con $M$ o más portadores:

$$P_M(i,j) = P(i,j) \quad (0 \le j < M), \qquad P_M(i,M) = \sum_{j \ge M} P(i,j) = 1 - \sum_{j < M} P(i,j).$$

Para el estado agregado "$M+$" se usa la fila del estado $M$. Esto es una **aproximación**: el proceso agregado no es exactamente markoviano, porque los estados $M, M+1, \dots$ tienen filas distintas. Tratar "$M+$" como si fuera exactamente $M$ subestima el tamaño del linaje y, por tanto, **sobrestima ligeramente la probabilidad de extinción**. El error es pequeño cuando es poco probable superar $M$ (régimen subcrítico con $M$ moderado); el cuaderno lo cuantifica comparando la curva $\mathbb{P}(Z_n = 0)$ de la cadena truncada con la fórmula exacta $[g_n(0)]^{z_0}$.

#### 7.2 Atajo de Poisson para las filas de $P$

Si $X \sim \mathrm{Poisson}(\lambda)$, la suma de $i$ copias independientes es $\mathrm{Poisson}(i\lambda)$. La fila $i$ de $P$ es entonces

$$P(i,j) = e^{-i\lambda}\,\frac{(i\lambda)^{j}}{j!}, \qquad j \ge 0,$$

sin necesidad de calcular convoluciones. La FGP lo confirma: $[g(t)]^i = \big(e^{\lambda(t-1)}\big)^i = e^{i\lambda(t-1)}$, que es la FGP de una Poisson$\left(i\lambda\right)$.

**Nota de implementación.** El constructor `ModeloPBGW(λ; max_hijos)` corta la ley de Poisson en `max_hijos` y **renormaliza** el vector resultante. Para $\lambda \le 4$ y `max_hijos = 20` el error es inferior a $10^{-8}$. Pero para construir las filas de $P$ hace falta la **cola** $\mathbb{P}(X \ge M)$ de una Poisson$\left(i\lambda\right)$, y para ello hay que cortar muy por encima de $M$ (el cuaderno usa `max_hijos = 200`). Un corte en $M$ seguido de renormalización distorsionaría tanto las probabilidades individuales como la columna "$M+$": por ejemplo, con $\lambda = 0{,}5$ y $M = 3$ la entrada $P(3,3+)$ saldría $0{,}134$ en lugar del valor correcto $0{,}191$.

#### 7.3 Métodos numéricos y simulación

* **Bisección** (`biseccion` en `src/numericalMethods.jl`) sobre $h(t) = g(t) - t$, con tolerancia $10^{-5}$ tanto en el intervalo como en el valor de $h$. Converge linealmente y garantiza una raíz porque hay cambio de signo.
* **Simulación hacia adelante** (`simular_generaciones`): en cada generación se sortea, para cada individuo vivo, su número de hijos con `Categorical(modelo.pk)` y se suman. Es Monte Carlo directo sobre la cadena $\{Z_n\}$.
* **Estimador de extinción** (`frecuencia_extincion`): fracción de $N$ simulaciones con $Z_G = 0$. Estima $\mathbb{P}(Z_G = 0)$ y no $q^{z_0}$: esa probabilidad crece con $G$ hacia $q^{z_0}$ sin superarlo, de modo que el estimador queda (en promedio) por debajo de la extinción asintótica. Su error estándar es $\sqrt{\hat p(1-\hat p)/N}$.
* **Tope de población** (`tope_poblacion`): en regímenes supercríticos, un linaje que supera el tope se declara establecido (ya no se extinguirá) y se detiene su simulación. Esto acota el costo computacional sin alterar de forma apreciable el resultado de extinción.
"""

# ╔═╡ 00000002-0002-0002-0002-000000000079
md"""
### 8. Supuestos y limitaciones del modelo aplicado a apellidos

1. **Transmisión patrilineal.** El primer apellido se hereda del padre, de modo que el proceso describe la **línea masculina**: $X$ es el número de **hijos varones** de un hombre y $\lambda$ su media. Si $\mathrm{TGF}$ es la tasa global de fecundidad y la proporción de varones al nacer es cercana a $0{,}512$, entonces $\lambda \approx 0{,}512 \cdot \mathrm{TGF}$, bajo el supuesto de que los hombres tienen en promedio tantos hijos como las mujeres.
2. **Población inicial.** Los conteos usados como $Z_0$ corresponden a **personas** con el apellido, de ambos sexos. Estrictamente, $Z_0$ debería ser el número de **varones** portadores, aproximadamente la mitad. Usar el total sobrestima el tiempo de extinción en $\ln 2 / \ln(1/\lambda)$ generaciones (una generación cuando $\lambda = 0{,}5$).
3. **Generaciones discretas y no solapadas.** El modelo agrupa el tiempo en generaciones sucesivas. La conversión a años usa una duración generacional constante de 28 años, que es un supuesto del modelo y no un dato.
4. **Homogeneidad e independencia.** Todos los portadores comparten la misma ley de descendencia y se reproducen de forma independiente. Se ignoran las diferencias por región, nivel socioeconómico o cohorte, y la tasa se mantiene constante en el tiempo.
5. **Forma de la ley.** La ley de Poisson impone varianza igual a la media. Otras leyes con la misma media dan el mismo $q$ cuando $m \le 1$ (extinción segura), pero distinto tiempo de extinción, porque la constante $c$ de la sección 4.4 depende de toda la ley.
6. **Población cerrada.** No se consideran inmigración, cambios de apellido ni la aparición de nuevos portadores por mecanismos distintos de la descendencia paterna.
7. **Truncamiento numérico.** La ley de Poisson se corta en `max_hijos` y se renormaliza (sección 7.2), con un error despreciable para los valores de $\lambda$ usados.

Estas limitaciones afectan la interpretación cuantitativa. Las conclusiones cualitativas (extinción segura si $m \le 1$ y dependencia logarítmica de $Z_0$) son menos sensibles a ellas.
"""

# ╔═╡ 00000002-0002-0002-0002-000000000080
md"""
### 9. Referencias

- Bienaymé, I.-J. (1845). De la loi de multiplication et de la durée des familles. *Société Philomathique de Paris, Extraits*, 5, 37–39.
- DANE. *Estadísticas Vitales (EEVV): nacimientos y defunciones*, años 2024 y 2025 (preliminar).
- Galton, F. y Watson, H. W. (1875). On the probability of the extinction of families. *Journal of the Anthropological Institute of Great Britain and Ireland*, 4, 138–144.
- Grimmett, G. R. y Stirzaker, D. R. (2001). *Probability and Random Processes* (3.ª ed.). Oxford University Press. Sección 5.4.
- Harris, T. E. (1963). *The Theory of Branching Processes*. Springer.
- Norris, J. R. (1997). *Markov Chains*. Cambridge University Press.
"""

# ╔═╡ 00000002-0002-0002-0002-000000000005
md"""
---

## Parte II. Análisis interactivo del modelo

### 1. Panel de control

Elige la ley de descendencia y sus parámetros, y todas las gráficas de esta parte se actualizan solas. Un buen recorrido es empezar con $\lambda < 1$ (el apellido se extingue) y subirlo por encima de $1$ (el apellido puede sobrevivir) para ver el cambio.
"""

# ╔═╡ 00000002-0002-0002-0002-000000000006
md"**Tipo de distribución de natalidad:** $(@bind dist_tipo Select([\"Poisson\" => \"Poisson (λ)\", \"Binomial\" => \"Binomial (n, p)\"], default=\"Poisson\"))"

# ╔═╡ 00000002-0002-0002-0002-000000000007
md"""
!!! info "Leyes de descendencia disponibles"
    - **Poisson(λ).** Cada portador tiene en promedio λ hijos y no existe un máximo fijo (el cuaderno corta la ley en 20 hijos y renormaliza). Es el modelo clásico y se construye con `ModeloPBGW(λ)`. La media es m = λ y la varianza σ² = λ.

    - **Binomial(n, p).** Cada portador tiene como máximo `n` hijos, cada uno con probabilidad `p`. La media es m = n·p y la varianza σ² = n·p·(1 − p). Resulta apropiada cuando existe un número máximo natural de hijos. Se construye pasando el vector `pk` a `ModeloPBGW(pk)`.
"""

# ╔═╡ 00000002-0002-0002-0002-000000000009
if dist_tipo == "Binomial"
	md"**Máximo de hijos (n):** $(@bind n_binom_slider Slider(1:1:15, default=5, show_value=true))"
else
	md""
end

# ╔═╡ 00000002-0002-0002-0002-000000000010
if dist_tipo == "Binomial"
	md"**Probabilidad por hijo (p):** $(@bind p_binom_slider Slider(0.05:0.05:1.0, default=0.4, show_value=true))"
else
	md""
end

# ╔═╡ 00000002-0002-0002-0002-000000000008
if dist_tipo == "Poisson"
	md"**Tasa de natalidad λ** (media de hijos): $(@bind lambda_slider Slider(0.1:0.1:4.0, default=1.5, show_value=true))"
else
	md""
end

# ╔═╡ 00000002-0002-0002-0002-000000000011
md"**Población inicial de portadores** ($Z_0$): $(@bind z0_slider Slider(1:1:20, default=1, show_value=true))"

# ╔═╡ 00000002-0002-0002-0002-000000000012
md"**Generaciones a simular:** $(@bind gen_slider Slider(5:5:200, default=20, show_value=true))"

# ╔═╡ 00000002-0002-0002-0002-000000000013
md"**Semilla aleatoria:** $(@bind seed_slider Slider(1:100, default=42, show_value=true))"

# ╔═╡ 00000002-0002-0002-0002-000000000014
begin
	# ── 1. Construcción del modelo de descendencia ──
	if dist_tipo == "Poisson"
		# Poisson(λ) cortada en 20 hijos y renormalizada (sección 7.2 del encabezado)
		modelo = ModeloPBGW(lambda_slider; max_hijos=20)
		param_str = "Poisson(λ=$(lambda_slider))"
	else
		# Binomial(n, p): tiene soporte finito {0, …, n}, así que no requiere truncamiento.
		# pk_binom[k+1] = P(X = k)
		dist_binom = Distributions.Binomial(n_binom_slider, p_binom_slider)
		pk_binom = [pdf(dist_binom, k) for k in 0:n_binom_slider]
		pk_binom = pk_binom ./ sum(pk_binom)  # corrige desvíos de redondeo en la suma
		modelo = ModeloPBGW(pk_binom)
		param_str = "Binomial(n=$(n_binom_slider), p=$(p_binom_slider))"
	end

	# ── 2. Cantidades teóricas (sección 5 del encabezado) ──
	# Media de descendencia m = Σ k·pₖ  (= g'(1))
	m_esperanza = esperanza(modelo)

	# Caso degenerado p₁ = 1 (cada portador tiene exactamente un hijo): entonces
	# Zₙ ≡ Z₀ y nunca hay extinción, aunque m = 1. El teorema de extinción exige
	# p₁ < 1, así que este caso se trata aparte para no reportar q = 1 por error.
	degenerado = length(modelo.pk) >= 2 && isapprox(modelo.pk[2], 1.0; atol = 1e-12)

	# Probabilidad de extinción partiendo de un individuo: menor raíz de g(q) = q
	q_extincion = degenerado ? 0.0 : probabilidad_extincion(modelo)
	extincion_segura = !degenerado && es_extincion_segura(modelo)
	regimen = degenerado ? "Degenerado (p₁ = 1)" : clasificar_regimen(m_esperanza)

	# Con Z₀ portadores iniciales los linajes son independientes y todos deben
	# extinguirse, de modo que P(extinción | Z₀) = q^Z₀  (sección 5.3)
	q_z0 = q_extincion^z0_slider

	texto_segura = if degenerado
		"No (caso degenerado, p₁ = 1)"
	else
		extincion_segura ? "Sí (m ≤ 1)" : "No (m > 1)"
	end

	md"""
	#### 1.1 Análisis del modelo: $(param_str)

	| Parámetro | Valor |
	|:--|:--|
	| Distribución | **$(param_str)** |
	| Media de descendencia (m) | **$(round(m_esperanza, digits=4))** — `esperanza(modelo)` |
	| Régimen | **$(regimen)** |
	| ¿Extinción segura? | **$(texto_segura)** — `es_extincion_segura(modelo)` |
	| Probabilidad de extinción (q) | **$(round(q_extincion, digits=6))** — `probabilidad_extincion(modelo)` |
	| Probabilidad de supervivencia (1 − q) | **$(round(1 - q_extincion, digits=6))** |
	| Población inicial (Z₀) | **$(z0_slider)** |
	| Probabilidad de extinción con Z₀ portadores (q^Z₀) | **$(round(q_z0, digits=6))** |
	"""
end

# ╔═╡ 00000002-0002-0002-0002-000000000015
md"""
### 2. Distribución de descendencia $\{p_k\}$

Cada portador tiene un número aleatorio de hijos; esta gráfica muestra qué tan probable es cada cantidad. El vector `modelo.pk` almacena las probabilidades: `pk[1]` es $P(X=0)$, `pk[2]` es $P(X=1)$, y así sucesivamente (los vectores de Julia empiezan en el índice 1). La línea discontinua marca la media $m$.
"""

# ╔═╡ 00000002-0002-0002-0002-000000000016
begin
	# Se recorta la cola de probabilidad despreciable (< 1e-6) para que el eje sea legible
	pk_vec = modelo.pk
	ultimo_significativo = findlast(x -> x > 1e-4, pk_vec)
	k_rango = 0:(ultimo_significativo - 1)        # k = número de hijos
	pk_plot = pk_vec[1:ultimo_significativo]      # pₖ = P(X = k)

	p_dist = bar(
		collect(k_rango), pk_plot,
		xlabel = "Número de hijos (k)",
		ylabel = "Probabilidad P(X = k)",
		title = "Distribución de descendencia - $(param_str)",
		label = false, color = :teal, alpha = 0.8,
		size = (680, 420), xticks = k_rango,
		ylims = (0, 1.2 * maximum(pk_plot))       # margen superior para que ninguna barra toque el borde
	)
	vline!(p_dist, [m_esperanza],
		label = "Media m = $(round(m_esperanza, digits=3))",
		color = :red, linewidth = 2, linestyle = :dash)
	p_dist
end

# ╔═╡ 00000002-0002-0002-0002-000000000017
md"""
### 3. Función generadora de probabilidad $g(t)$ y punto fijo

`probabilidad_extincion()` calcula $q$ resolviendo $g(t) = t$ (Parte I, sección 5):

- **Panel izquierdo.** $g(t)$ frente a la identidad $y = t$. La probabilidad de extinción es la menor intersección de ambas curvas en $[0,1]$.
- **Panel derecho.** $h(t) = g(t) - t$. La raíz de $h$ es $q$, hallada con `biseccion()`.

Si $m \le 1$, las curvas solo se tocan en $t = 1$ y por tanto $q = 1$. Si $m > 1$ aparece un segundo cruce más a la izquierda: ese es $q$.
"""

# ╔═╡ 00000002-0002-0002-0002-000000000018
begin
	ts = range(0, 1, length=500)
	# g(t) evaluada con la FGP del proyecto, y h(t) = g(t) − t, cuya raíz es q
	g_vals = [fgp(modelo, t) for t in ts]
	h_vals = g_vals .- ts

	# ¿Existe una raíz de g(t) = t distinta de t = 1? (solo si el modelo es supercrítico)
	hay_q_interior = q_extincion < 1.0 - 1e-6
	etiqueta_t1 = hay_q_interior ? "t = 1 (raíz trivial)" : "t = 1 (única raíz, q = 1)"

	p_fgp = plot(layout = (1, 2), size = (680, 420))

	# Panel izquierdo: g(t) frente a la identidad
	plot!(p_fgp[1], ts, g_vals, label = "g(t) = fgp(modelo, t)", color = :blue, linewidth = 2.5)
	plot!(p_fgp[1], ts, ts, label = "y = t", color = :gray, linewidth = 1.5, linestyle = :dash)
	if hay_q_interior
		scatter!(p_fgp[1], [q_extincion], [q_extincion],
			label = "q = $(round(q_extincion, digits=4))",
			color = :red, markersize = 8, markershape = :star5)
	end
	scatter!(p_fgp[1], [1.0], [1.0], label = etiqueta_t1, color = :orange, markersize = 6)
	plot!(p_fgp[1], xlabel = "t", ylabel = "g(t)", title = "FGP y punto fijo",
		legend = :outerbottom)

	# Panel derecho: h(t) = g(t) − t
	plot!(p_fgp[2], ts, h_vals, label = "h(t) = g(t) - t", color = :purple, linewidth = 2.5)
	hline!(p_fgp[2], [0], label = false, color = :gray, linestyle = :dash)
	if hay_q_interior
		scatter!(p_fgp[2], [q_extincion], [0],
			label = "Raíz q = $(round(q_extincion, digits=4))",
			color = :red, markersize = 8, markershape = :star5)
	end
	scatter!(p_fgp[2], [1.0], [0.0], label = etiqueta_t1, color = :orange, markersize = 6)
	plot!(p_fgp[2], xlabel = "t", ylabel = "h(t)", title = "Raíz de h(t) - biseccion()",
		legend = :outerbottom)

	p_fgp
end

# ╔═╡ 00000002-0002-0002-0002-000000000019
md"""
### 4. Trayectorias del linaje - `simular_generaciones()`

Cada línea es una historia posible del linaje. Se genera con `simular_generaciones(modelo, gen; poblacion_inicial=Z₀)`, que simula la cadena $\{Z_n\}$ hacia adelante. Las trayectorias en rojo se extinguieron dentro del horizonte simulado y las verdes siguen vivas al final.

**Qué mirar.** Con $m < 1$ casi todas las líneas caen a cero; con $m > 1$, algunas se extinguen pronto y otras crecen sin parar.
"""

# ╔═╡ 00000002-0002-0002-0002-000000000020
md"**Número de trayectorias:** $(@bind n_traj_slider Slider(1:1:20, default=8, show_value=true))"

# ╔═╡ 00000002-0002-0002-0002-000000000021
begin
	rng_traj = MersenneTwister(seed_slider)   # generador reproducible a partir de la semilla
	tope_sim = 10_000                         # tope de población de la simulación (ver nota abajo)

	# Se simulan todas las trayectorias con el mismo generador y en orden
	trayectorias = [simular_generaciones(modelo, gen_slider;
			poblacion_inicial = z0_slider, tope_poblacion = tope_sim, rng = rng_traj)
		for _ in 1:n_traj_slider]

	# Una trayectoria está extinta si termina en 0 al final del horizonte
	extinta_flag = [tr[end] == 0 for tr in trayectorias]
	n_extintas = count(extinta_flag)
	n_vivas = n_traj_slider - n_extintas

	# El eje vertical reserva espacio arriba para la leyenda, de modo que no tape las curvas
	y_max_traj = maximum(maximum.(trayectorias))

	p_traj = plot(
		xlabel = "Generación (n)", ylabel = "Portadores (Zₙ)",
		title = "Trayectorias de Zₙ - $(param_str), Z₀ = $(z0_slider)",
		size = (680, 420), legend = :topleft,
		ylims = (-0.03 * y_max_traj, 1.4 * y_max_traj),
		grid = true, gridstyle = :dash, gridalpha = 0.3
	)

	# Solo se etiqueta la primera trayectoria de cada tipo para mantener breve la leyenda
	i_primera_extinta = findfirst(extinta_flag)
	i_primera_viva = findfirst(!, extinta_flag)
	for (i, tr) in enumerate(trayectorias)
		extinta = extinta_flag[i]
		etiqueta = false
		if extinta && i == i_primera_extinta
			etiqueta = "Extinguida (Zₙ = 0)"
		elseif !extinta && i == i_primera_viva
			etiqueta = "Sobrevive"
		end
		plot!(p_traj, 0:(length(tr) - 1), tr, label = etiqueta,
			color = extinta ? :red : :green,
			alpha = extinta ? 0.55 : 0.8, linewidth = extinta ? 1.5 : 2.0)
	end

	# Nota: cuando un linaje alcanza el tope se declara "establecido" y su población
	# se congela en el tope. La meseta resultante es un artefacto de la simulación,
	# no un comportamiento del modelo, y se señala explícitamente.
	if any(maximum(tr) >= tope_sim for tr in trayectorias)
		hline!(p_traj, [tope_sim],
			label = "Tope de simulación ($(tope_sim)): linaje establecido",
			color = :gray, linestyle = :dot, linewidth = 1.5)
	end

	p_traj
end

# ╔═╡ 00000002-0002-0002-0002-000000000022
begin
	# Probabilidad exacta de que el linaje ya se haya extinguido en la generación
	# gen_slider: [g_G(0)]^Z₀  (sección 4.3). Es la referencia correcta para la
	# frecuencia observada en un horizonte finito.
	p_hasta_gen = prob_extincion_hasta(modelo, gen_slider, z0_slider)
	frec_trayectorias = n_extintas / n_traj_slider

	md"""
	**De $(n_traj_slider) trayectorias:** $(n_extintas) extintas y $(n_vivas) con linaje vivo al final del horizonte.

	| Cantidad | Valor |
	|:--|:--|
	| Frecuencia observada de extinción | **$(round(frec_trayectorias, digits=4))** |
	| Probabilidad exacta de extinción hasta la generación $(gen_slider) | **$(round(p_hasta_gen, digits=4))** |
	| Probabilidad asintótica de extinción, q^Z₀ | **$(round(q_z0, digits=4))** |

	Con pocas trayectorias la frecuencia observada fluctúa mucho; la validación cuantitativa se hace en la sección siguiente con miles de simulaciones.
	"""
end

# ╔═╡ 00000002-0002-0002-0002-000000000023
md"""
### 5. Validación Monte Carlo - `frecuencia_extincion()`

Se simulan muchos linajes, se cuenta qué fracción se extinguió y se compara con lo que predice la teoría. Hay que comparar cantidades del mismo tipo:

- `frecuencia_extincion(modelo, G)` estima $\mathbb{P}(Z_G = 0)$, la probabilidad de extinción **hasta la generación $G$**. Su valor exacto es $[g_G(0)]^{Z_0}$ y es la referencia contra la que se mide el error de Monte Carlo.
- La probabilidad asintótica $q^{Z_0}$ es el límite de $\mathbb{P}(Z_G = 0)$ cuando $G \to \infty$. Esa probabilidad crece con $G$ sin superar nunca a $q^{Z_0}$, y solo se le acerca si $G$ es grande; cerca del umbral $m = 1$ la convergencia es lenta.
"""

# ╔═╡ 00000002-0002-0002-0002-000000000024
md"**Simulaciones Monte Carlo:** $(@bind n_mc_slider Slider(500:500:10000, default=3000, show_value=true))"

# ╔═╡ 00000002-0002-0002-0002-000000000025
begin
	rng_mc = MersenneTwister(seed_slider + 7777)

	# Estimación Monte Carlo con la función del proyecto: fracción de simulaciones con Z_G = 0
	freq_mc = frecuencia_extincion(modelo, gen_slider;
		n_sim=n_mc_slider, poblacion_inicial=z0_slider,
		tope_poblacion=10_000, rng=rng_mc)

	# Referencia teórica exacta al mismo horizonte G = gen_slider
	p_exacta = prob_extincion_hasta(modelo, gen_slider, z0_slider)

	# Error estándar del estimador (proporción binomial). El piso 1e-12 evita dividir
	# por cero cuando p_exacta es 0 o 1.
	se_mc = sqrt(max(p_exacta * (1 - p_exacta), 1e-12) / n_mc_slider)
	diferencia = abs(freq_mc - p_exacta)
	z_score = (freq_mc - p_exacta) / se_mc       # desviación en unidades de error estándar

	concordancia = abs(z_score) <= 3 ? "Consistente (a menos de 3 errores estándar)" : "Discrepante (a más de 3 errores estándar)"
	txt_diferencia = "$(round(diferencia, digits=6)) ($(round(z_score, digits=2)) errores estándar)"

	md"""
	| Medida | Valor | Cómo se obtiene |
	|:--|:--|:--|
	| Extinción asintótica, q^Z₀ | **$(round(q_z0, digits=6))** | `probabilidad_extincion(modelo)` elevada a Z₀ |
	| Extinción exacta hasta la generación $(gen_slider) | **$(round(p_exacta, digits=6))** | iteración de `fgp`: [gₙ(0)]^Z₀ |
	| Frecuencia empírica (N = $(n_mc_slider)) | **$(round(freq_mc, digits=6))** | `frecuencia_extincion(modelo, gen_slider)` |
	| Error estándar | **$(round(se_mc, digits=6))** | √(p(1−p)/N) con p exacta |
	| Diferencia respecto a la exacta | **$(txt_diferencia)** | |
	| Concordancia | **$(concordancia)** | |
	"""
end

# ╔═╡ 00000002-0002-0002-0002-000000000026
md"""
### 6. Extinción frente a supervivencia

¿Cómo cambia $q$ al variar la media $m$? Mientras $m \le 1$ la extinción es segura ($q = 1$); apenas $m$ pasa de $1$, sobrevivir se vuelve posible y $q$ empieza a bajar. En $m = 1$ se produce una **transición**: $q(m)$ es continua pero no derivable.

Cada punto se calcula con `probabilidad_extincion(ModeloPBGW(λ))`, con descendencia Poisson($\lambda$), para la cual $m = \lambda$:
"""

# ╔═╡ 00000002-0002-0002-0002-000000000027
begin
	lambdas = range(0.1, 4.0, length=100)
	qs = Float64[]
	for lam in lambdas
		# Para cada λ se construye el modelo Poisson y se calcula q con el proyecto:
		# q = 1 si λ ≤ 1; q = menor raíz de g(t) = t (bisección) si λ > 1
		mod_temp = ModeloPBGW(lam; max_hijos=20)
		push!(qs, probabilidad_extincion(mod_temp))
	end

	p_phase = plot(
		lambdas, qs,
		xlabel = "Tasa de natalidad (λ = media m)",
		ylabel = "Probabilidad de extinción (q)",
		title = "Transición: q frente a m",
		label = "q(m) - probabilidad_extincion()",
		color = :darkblue, linewidth = 3,
		size = (680, 420), ylims = (-0.05, 1.1), grid = true
	)
	vline!(p_phase, [1.0], label = "m = 1 (umbral)", color = :red, linestyle = :dash, linewidth = 2)

	# Se marca el modelo actual solo si es Poisson (la curva q(m) es la de Poisson)
	if dist_tipo == "Poisson"
		scatter!(p_phase, [lambda_slider], [q_extincion],
			label = "Modelo actual (λ=$(lambda_slider))",
			color = :orange, markersize = 10, markershape = :star5)
	end

	annotate!(p_phase, 0.5, 0.3, text("Subcrítico\n(extinción segura)", 9, :red))
	annotate!(p_phase, 2.5, 0.3, text("Supercrítico\n(supervivencia posible)", 9, :green))

	p_phase
end

# ╔═╡ 00000002-0002-0002-0002-000000000028
md"""
### 7. Tabla resumen para distintas tasas de natalidad
"""

# ╔═╡ 00000002-0002-0002-0002-000000000029
begin
	lineas_tabla = [
		"| λ (media m) | Régimen | q (extinción) | 1 − q (supervivencia) |",
		"|:--|:--|:--|:--|"
	]
	for lam in [0.5, 0.8, 1.0, 1.2, 1.5, 2.0, 2.5, 3.0]
		mod_t = ModeloPBGW(lam; max_hijos=20)
		m_t = esperanza(mod_t)                  # media de descendencia del modelo
		q_t = probabilidad_extincion(mod_t)     # probabilidad de extinción
		push!(lineas_tabla, "| $(lam) | $(clasificar_regimen(m_t)) | $(round(q_t, digits=4)) | $(round(1 - q_t, digits=4)) |")
	end
	Markdown.parse(join(lineas_tabla, "\n"))
end

# ╔═╡ 00000002-0002-0002-0002-000000000030
md"""
### 8. Probabilidad de absorción con $Z_0 > 1$

Cuando el linaje empieza con $Z_0 > 1$ portadores, cada uno genera un sublinaje **independiente** y todos deben extinguirse para que el apellido desaparezca.

$$P(\text{extinción} \mid Z_0) = q^{Z_0}.$$

Más portadores iniciales significan más "oportunidades" de sobrevivir, así que la probabilidad de extinción baja de forma exponencial con $Z_0$. Esto puede verificarse con `frecuencia_extincion(modelo, gen; poblacion_inicial=Z₀)`.
"""

# ╔═╡ 00000002-0002-0002-0002-000000000031
begin
	z0_vals = 1:10
	q_z0_vals = [q_extincion^z for z in z0_vals]       # q^Z₀ para Z₀ = 1, …, 10

	# Formato de porcentaje que no oculta valores pequeños pero no nulos
	function fmt_pct(x)
		x == 0 && return "0%"
		x < 0.001 && return "<0.1%"
		return string(round(x * 100, digits = 1), "%")
	end

	p_absorcion = bar(
		collect(z0_vals), q_z0_vals,
		xlabel = "Población inicial Z₀",
		ylabel = "P(extinción) = q^Z₀",
		title = "Efecto de Z₀ — $(param_str) (q = $(round(q_extincion, digits=3)))",
		label = false,
		color = [qz < 0.5 ? :green : :red for qz in q_z0_vals],   # verde si la extinción es menos probable que no
		alpha = 0.8, size = (800, 420), xticks = z0_vals,
		ylims = (0, 1.3), yticks = 0:0.25:1                       # margen para etiquetas y leyenda; marcas solo en [0, 1]
	)
	hline!(p_absorcion, [0.5], label = "Umbral 50%", color = :gray, linestyle = :dash)
	for (z, q_z) in zip(z0_vals, q_z0_vals)
		annotate!(p_absorcion, z, q_z + 0.05, text(fmt_pct(q_z), 7, :center))
	end
	p_absorcion
end

# ╔═╡ 00000002-0002-0002-0002-000000000032
md"""
### 9. Conclusiones Parte II

- **Todo gira en torno a $m$**, la media de hijos por portador: si $m \leq 1$ la extinción es segura; si $m > 1$, el apellido puede sobrevivir.
- **La FGP da respuestas exactas.** Resolver $g(t) = t$ entrega la probabilidad de extinción $q$, e iterar $g_n(0)$ entrega la probabilidad de que el apellido ya se haya extinguido en cada generación $n$.
- **La simulación confirma la teoría.** `frecuencia_extincion` coincide con $[g_G(0)]^{Z_0}$ dentro del error estadístico, y se mantiene por debajo de `probabilidad_extincion` elevada a $Z_0$.
- **Más portadores iniciales, extinción menos probable.** Con $Z_0 > 1$, la probabilidad de extinción es $q^{Z_0}$ y disminuye exponencialmente.

**Funciones del proyecto utilizadas en este cuaderno:**

| Función | Archivo | Propósito |
|:--|:--|:--|
| `ModeloPBGW(λ)` / `ModeloPBGW(pk)` | `src/markovModels.jl` | Construir el modelo con descendencia Poisson o con un vector explícito |
| `esperanza(modelo)` | `src/markovModels.jl` | Media de descendencia $m$ |
| `es_extincion_segura(modelo)` | `src/markovModels.jl` | Verificar si $m \leq 1$ |
| `fgp(modelo, t)` | `src/markovModels.jl` | Función generadora $g(t)$ |
| `probabilidad_extincion(modelo)` | `src/markovModels.jl` | Resolver $g(t) = t$ con bisección |
| `simular_generaciones(modelo, gen)` | `src/markovModels.jl` | Simular una trayectoria de $\{Z_n\}$ |
| `frecuencia_extincion(modelo, gen)` | `src/markovModels.jl` | Monte Carlo: fracción de linajes extintos |
| `biseccion(h, a, b)` | `src/numericalMethods.jl` | Búsqueda de raíces (usada internamente) |
| `secante(h, a, b)` | `src/numericalMethods.jl` | Búsqueda de raíces (alternativa) |

---
*Cuaderno interactivo del proyecto [Evolución y Extinción de Apellidos](https://github.com/spartan14799/Evolucion-y-Extincion-de-apellidos)*
"""

# ╔═╡ 00000002-0002-0002-0002-000000000040
md"""
---

## Parte III. Aplicación: ¿cuándo se extinguirán los apellidos de Colombia?
### 1. Proceso de Bienaymé-Galton–Watson con los apellidos más frecuentes del país

#### 1.1 Contexto demográfico

En Colombia la tasa global de fecundidad (TGF) ha bajado de forma sostenida. Según el [DANE (Estadísticas Vitales, p. 8)](https://www.dane.gov.co/files/operaciones/EEVV/2026/24-sep-2026/bol-EEVV-Isem2026pr.pdf), fue de **1,1 hijos por mujer en 2024** y de **1,0 en 2025** (cifra preliminar), muy por debajo del nivel de reemplazo, de aproximadamente 2,1 hijos por mujer.

Como tradicionalmente el primer apellido lo transmite el padre:

- Con una TGF cercana a 1,0 y una proporción de varones al nacer de aproximadamente 0,512, cada hombre que porta el apellido tiene en promedio $\lambda \approx 0{,}51$ hijos varones que continuarán su linaje. El valor por defecto del control, $\lambda = 0{,}5$, resume este caso.
- Como $m = \lambda < 1$, el linaje está en **régimen subcrítico** y, por el teorema de la Parte I, la extinción matemática es **segura** ($q = 1$).

La pregunta deja de ser *si* el apellido se extingue y pasa a ser **cuándo**: ¿en cuántas generaciones desaparecerían los apellidos más numerosos de Colombia?
"""

# ╔═╡ 00000002-0002-0002-0002-000000000041
md"**Seleccione un apellido de Colombia:** $(@bind ap_col_select Select([\"Rodríguez\" => \"1. Rodríguez (754.991 personas)\", \"Martínez\" => \"2. Martínez (602.593 personas)\", \"García\" => \"3. García (574.856 personas)\", \"Gómez\" => \"4. Gómez (569.534 personas)\", \"López\" => \"5. López (565.394 personas)\", \"Hernández\" => \"6. Hernández (502.626 personas)\", \"Pérez\" => \"7. Pérez (493.764 personas)\", \"Sánchez\" => \"8. Sánchez (487.112 personas)\", \"González\" => \"9. González (470.505 personas)\", \"Ramírez\" => \"10. Ramírez (441.179 personas)\"], default=\"Rodríguez\"))"

# ╔═╡ 00000002-0002-0002-0002-000000000042
md"**Tasa de natalidad masculina $\lambda$** : $(@bind lambda_col_slider Slider(0.1:0.05:1.2, default=0.5, show_value=true))"

# ╔═╡ 00000002-0002-0002-0002-000000000043
md"**Probabilidad de extinción acumulada hasta la generación ($X$):** $(@bind gen_eval_slider Slider(5:1:40, default=20, show_value=true))"

# ╔═╡ 00000002-0002-0002-0002-000000000044
md"**Simulaciones Monte Carlo:** $(@bind n_sims_col_slider Slider(50:25:500, default=100, show_value=true))"

# ╔═╡ 00000002-0002-0002-0002-000000000045
md"**Semilla aleatoria:** $(@bind semilla_col_slider Slider(1:100, default=42, show_value=true))"

# ╔═╡ 00000002-0002-0002-0002-000000000046
begin
	apellidos_colombia = [
		"Rodríguez", "Martínez", "García", "Gómez", "López",
		"Hernández", "Pérez", "Sánchez", "González", "Ramírez"
	]
	conteos_dane = [754991, 602593, 574856, 569534, 565394, 502626, 493764, 487112, 470505, 441179]
	dane_dict = Dict(zip(apellidos_colombia, conteos_dane))

	# Población inicial Z₀ = número de portadores del apellido seleccionado
	z0_seleccionado = dane_dict[ap_col_select]

	# Modelo de descendencia: Poisson(λ) para los hijos varones de cada portador,
	# instanciado con ModeloPBGW de src/markovModels.jl
	modelo_colombia = ModeloPBGW(lambda_col_slider; max_hijos = 15)

	# Tabla comparativa que resalta el apellido activo
	filas_tabla = [
		"| Puesto | Apellido | Portadores DANE 2018 (\$Z_0\$) | Estado en la simulación |",
		"|:---|:---|:---|:---|"
	]
	for (idx, (ap, cnt)) in enumerate(zip(apellidos_colombia, conteos_dane))
		marca = ap == ap_col_select ? "**SELECCIONADO**" : "En espera"
		ap_fmt = ap == ap_col_select ? "**$ap**" : ap
		push!(filas_tabla, "| $idx | $ap_fmt | $(fmt_miles(cnt)) | $marca |")
	end
	Markdown.parse(join(filas_tabla, "\n"))
end

# ╔═╡ 00000002-0002-0002-0002-000000000047
md"""
### 2. Aspectos numéricos y tipo de Monte Carlo utilizado

#### 2.1 Cómo se simula y qué aporta la propiedad reproductiva de Poisson

En `src/markovModels.jl`, `simular_generaciones` recorre los individuos uno por uno y sortea el número de hijos de cada uno con la distribución categórica `Categorical(modelo.pk)`:

```julia
for _ in 1:poblacion
    hijos_totales += rand(rng, dist_hijos) - 1
end
```

Si la descendencia individual es Poisson($\lambda$), la **propiedad reproductiva** (la suma de Poisson independientes es Poisson con la suma de las medias) implica

$$\sum_{i=1}^{Z_n} X_i \sim \mathrm{Poisson}(Z_n \lambda).$$

La fila $i$ de la matriz de transición es una Poisson$\left(i\lambda\right)$, por lo que la matriz se obtiene sin convoluciones.
"""

# ╔═╡ 00000002-0002-0002-0002-000000000048
begin
	# Simulación Monte Carlo con las funciones de src/markovModels.jl.
	# Devuelve las estadísticas del tiempo de extinción y una muestra de trayectorias.
	function correr_montecarlo_colombia(modelo::ModeloPBGW, z0::Int, n_sims::Int, gen_eval::Int, semilla::Int)
		rng = MersenneTwister(semilla)
		# Horizonte de simulación: al menos 35 generaciones y 15 más allá de la evaluada
		max_gen_sim = max(gen_eval + 15, 35)
		tiempos_ext = Int[]            # generación de extinción de cada simulación que se extinguió
		trayectorias_muestra = Vector{Vector{Int}}()
		extintos_en_X = 0              # simulaciones extintas en ≤ gen_eval generaciones

		for s in 1:n_sims
			traj = simular_generaciones(modelo, max_gen_sim; poblacion_inicial = z0, rng = rng)
			if s <= 6
				push!(trayectorias_muestra, copy(traj))
			end
			# traj[k] es la población en la generación k-1; el primer 0 marca la extinción
			idx_cero = findfirst(==(0), traj)
			if idx_cero !== nothing
				gen_ext = idx_cero - 1
				push!(tiempos_ext, gen_ext)
				if gen_ext <= gen_eval
					extintos_en_X += 1
				end
			end
		end

		# Estimador de P(T ≤ gen_eval): fracción de simulaciones extintas hasta gen_eval
		prob_ext_X = extintos_en_X / n_sims

		# Simulaciones censuradas: no se extinguieron dentro del horizonte simulado.
		# Los estadísticos del tiempo de extinción solo son válidos si se tiene en cuenta
		# esta censura, porque promediar únicamente las simulaciones extintas sesga a la baja.
		n_censuradas = n_sims - length(tiempos_ext)

		# Mediana de T entre las n_sims simulaciones: el elemento k_med-ésimo en orden
		# creciente (las censuradas ocupan las últimas posiciones). Solo está determinada
		# si al menos la mitad de las simulaciones se extinguió.
		ordenados = sort(tiempos_ext)
		k_med = cld(n_sims, 2)
		mediana_ext = length(ordenados) >= k_med ? ordenados[k_med] : nothing

		# La media solo está determinada si ninguna simulación quedó censurada
		media_ext = n_censuradas == 0 ? sum(tiempos_ext) / n_sims : nothing

		return (
			tiempos_ext = tiempos_ext,
			trayectorias_muestra = trayectorias_muestra,
			extintos_en_X = extintos_en_X,
			prob_ext_X = prob_ext_X,
			n_censuradas = n_censuradas,
			mediana_ext = mediana_ext,
			media_ext = media_ext,
			max_gen_sim = max_gen_sim
		)
	end

	res_sim_col = correr_montecarlo_colombia(modelo_colombia, z0_seleccionado, n_sims_col_slider, gen_eval_slider, semilla_col_slider)
	tiempos_ext = res_sim_col.tiempos_ext
	trayectorias_muestra = res_sim_col.trayectorias_muestra
	extintos_en_X = res_sim_col.extintos_en_X
	prob_ext_X = res_sim_col.prob_ext_X
	n_censuradas = res_sim_col.n_censuradas
	mediana_ext = res_sim_col.mediana_ext
	media_ext = res_sim_col.media_ext
	max_gen_sim = res_sim_col.max_gen_sim

	# ── Validación teórica con las funciones del proyecto ──
	m_esp = esperanza(modelo_colombia)                    # m = λ (salvo truncamiento)
	q_teorico = probabilidad_extincion(modelo_colombia)   # q = 1 si m ≤ 1

	# Teoría exacta : P(T ≤ n) = [g_n(0)]^Z₀, evaluada por iteración de fgp
	prob_ext_X_teo = prob_extincion_hasta(modelo_colombia, gen_eval_slider, z0_seleccionado)
	mediana_teo = mediana_extincion_teorica(modelo_colombia, z0_seleccionado)

	# Textos de las filas de la tabla (se construyen aparte para tratar los casos sin valor)
	txt_mediana_mc = mediana_ext === nothing ?
		"No observada: más de la mitad de las simulaciones sigue viva tras $(max_gen_sim) generaciones" :
		"Gen $(mediana_ext) (~$(mediana_ext * anios_por_generacion) años)"
	txt_mediana_teo = mediana_teo === nothing ?
		"No alcanzada en el rango calculado" :
		"Gen $(mediana_teo) (~$(mediana_teo * anios_por_generacion) años)"
	txt_media_mc = media_ext === nothing ?
		"No determinada: $(n_censuradas) simulaciones censuradas" :
		"Gen $(round(media_ext, digits=1))"
	txt_regimen = clasificar_regimen(m_esp)

	md"""
	### 3. Resultados del Monte Carlo para **$(ap_col_select)**

	| Métrica | Valor | Significado y validación teórica |
	|:---|:---|:---|
	| **Población inicial (Z₀)** | **$(fmt_miles(z0_seleccionado))** | Portadores del apellido según la tabla de datos |
	| **Media de descendencia (m = E[X])** | **$(round(m_esp, digits=3))** | Evaluada con `esperanza(modelo)` |
	| **Régimen del proceso** | **$(txt_regimen)** | Evaluado con `es_extincion_segura(modelo)` |
	| **Probabilidad asintótica de extinción (q)** | **$(round(q_teorico * 100, digits=2))%** | Calculada con `probabilidad_extincion(modelo)` |
	| **Extinción hasta la generación $(gen_eval_slider), Monte Carlo** | **$(round(prob_ext_X * 100, digits=2))%** | Fracción observada con `simular_generaciones` |
	| **Extinción hasta la generación $(gen_eval_slider), teoría exacta** | **$(round(prob_ext_X_teo * 100, digits=2))%** | [gₙ(0)]^Z₀ por iteración de `fgp` (Parte I, sección 4.3) |
	| **Generación mediana de extinción, Monte Carlo** | **$(txt_mediana_mc)** | El 50 % de las simulaciones se extinguió en esa generación o antes |
	| **Generación mediana de extinción, teoría exacta** | **$(txt_mediana_teo)** | Menor n con [gₙ(0)]^Z₀ ≥ 1/2 |
	| **Generación media de extinción, Monte Carlo** | **$(txt_media_mc)** | Promedio aritmético de los tiempos de extinción |
	"""
end

# ╔═╡ 00000002-0002-0002-0002-000000000049
begin
	# Distribución del tiempo de extinción: frecuencias observadas frente a la
	# distribución teórica exacta
	if !isempty(tiempos_ext)
		g_min, g_max = minimum(tiempos_ext), maximum(tiempos_ext)
		gens_x = g_min:g_max
		# Número de simulaciones que se extinguieron exactamente en la generación g
		conteos = [count(==(g), tiempos_ext) for g in gens_x]

		# Teoría: n_sims · P(T = g) = n_sims · [P(T ≤ g) − P(T ≤ g−1)], con
		# P(T ≤ g) = [g_g(0)]^Z₀  (la posición g+1 de la curva corresponde a la generación g)
		curva_acum = prob_extincion_curva(modelo_colombia, g_max, z0_seleccionado)
		teorico = [n_sims_col_slider * (curva_acum[g + 1] - (g >= 1 ? curva_acum[g] : 0.0)) for g in gens_x]

		# Las barras hasta la generación X se resaltan en rojo; el resto en gris
		colores_barras_hist = [g <= gen_eval_slider ? "#e53935" : "#b0bec5" for g in gens_x]
		paso_x = max(1, cld(length(gens_x), 12))           # marcas enteras y legibles
		y_tope = 1.3 * max(maximum(conteos), maximum(teorico))

		p_hist_ext = bar(
			collect(gens_x), conteos,
			bar_width = 1.0, color = colores_barras_hist, alpha = 0.85, label = false,
			xlabel = "Generación de extinción (1 generación ≈ $(anios_por_generacion) años)",
			ylabel = "Número de simulaciones",
			title = "Tiempo de extinción de $(ap_col_select) (N = $(n_sims_col_slider))",
			legend = :topright, size = (680, 420),
			xticks = collect(g_min:paso_x:g_max), ylims = (0, y_tope),
			xlims = (g_min - 1.5, g_max + 1.5)
		)
		plot!(p_hist_ext, collect(gens_x), teorico,
			label = "Teoría exacta: N · P(T = k)",
			color = :black, marker = :circle, markersize = 4, linewidth = 1.5)
		# Línea de la mediana observada (si está determinada)
		if mediana_ext !== nothing
			vline!(p_hist_ext, [mediana_ext], label = "Mediana observada = Gen $(mediana_ext)",
				color = :black, linewidth = 2, linestyle = :dash)
		end
		# El umbral "≤ X" corresponde al borde derecho de la barra X, es decir, X + 0.5
		vline!(p_hist_ext, [gen_eval_slider + 0.5],
			label = "Umbral X = Gen $(gen_eval_slider): $(round(prob_ext_X * 100, digits=1)) % extinto",
			color = :blue, linewidth = 2)
		p_hist_ext
	else
		# Ninguna simulación se extinguió dentro del horizonte (censura total)
		txt_teo = mediana_teo === nothing ? "no alcanzada en el rango calculado" : "Gen $(mediana_teo)"
		plot(title = "Ninguna simulación se extinguió en $(max_gen_sim) generaciones (mediana teórica exacta: $(txt_teo))",
			titlefontsize = 11, framestyle = :none, size = (900, 200))
	end
end

# ╔═╡ 00000002-0002-0002-0002-000000000050
begin
	# Trayectorias en escala logarítmica. En esta escala Zₙ = 0 no es representable;
	# las extinciones se dibujan en piso_log = 0.5.
	piso_log = 0.5
	gens_x_log = 0:max_gen_sim

	# Media esperada E[Zₙ] = Z₀ λⁿ, sin recortes: en escala log es una recta
	curva_esperada = [z0_seleccionado * lambda_col_slider^g for g in gens_x_log]
	y_max_log = 3 * max(z0_seleccionado, maximum(maximum.(trayectorias_muestra)))
	# La leyenda va en la esquina libre: arriba a la derecha si el linaje decae
	pos_leyenda_log = lambda_col_slider < 1.0 ? :topright : :bottomright

	# tope_poblacion por defecto de simular_generaciones (src/markovModels.jl): un linaje
	# que lo alcanza se declara establecido y su población se congela en ese valor
	tope_pob_col = 1_000_000
	tit_log = lambda_col_slider < 1.0 ? "Caída del linaje" : "Trayectorias estocásticas de linajes"

	p_log = plot(
		xlabel = "Generación (n)", ylabel = "Portadores (escala log₁₀)",
		title = "$(tit_log) - $(ap_col_select) ($(@sprintf("%.2f", lambda_col_slider)) varones por varón)",
		yaxis = :log10, size = (680, 420), legend = pos_leyenda_log,
		ylims = (0.3, y_max_log),
		grid = true, gridstyle = :dash, gridalpha = 0.3
	)

	plot!(p_log, gens_x_log, curva_esperada, label = "Media esperada E[Zₙ] = Z₀·λⁿ",
		color = :black, linewidth = 2.5, linestyle = :dash)

	for (idx, tr) in enumerate(trayectorias_muestra)
		tr_plot = [max(piso_log, Float64(x)) for x in tr]     # los ceros se dibujan en piso_log
		plot!(p_log, 0:(length(tr_plot) - 1), tr_plot,
			label = idx == 1 ? "Simulaciones individuales (Zₙ = 0 se dibuja en 0.5)" : false,
			alpha = 0.7, linewidth = 1.5)
	end
	hline!(p_log, [1.0], label = "1 portador", color = :red, linestyle = :dot, linewidth = 1.5)
	if any(maximum(tr) >= tope_pob_col for tr in trayectorias_muestra)
		hline!(p_log, [tope_pob_col], label = "Tope de simulación (10⁶): linaje establecido",
			color = :gray, linestyle = :dot, linewidth = 1.5)
	end
	p_log
end

# ╔═╡ 00000002-0002-0002-0002-000000000051
begin
	# Comparación de los 10 apellidos: mediana del tiempo de extinción obtenida con
	# simular_generaciones (n_rep simulaciones por apellido, horizonte gen_max).
	function calcular_medianas_10(modelo::ModeloPBGW; gen_max::Int = 35, n_rep::Int = 30)
		medianas = Float64[]
		rng_comp = MersenneTwister(123)
		for cnt in conteos_dane
			tiempos_i = Int[]
			for _ in 1:n_rep
				traj_i = simular_generaciones(modelo, gen_max; poblacion_inicial = cnt, rng = rng_comp)
				idx_0 = findfirst(==(0), traj_i)
				# Una simulación que no se extingue dentro del horizonte se registra como
				# gen_max + 1 (censura): la mediana resultante es solo una cota inferior.
				push!(tiempos_i, idx_0 !== nothing ? idx_0 - 1 : gen_max + 1)
			end
			push!(medianas, median(tiempos_i))
		end
		return medianas
	end

	gen_max_comp = 35
	tiempos_medios_10 = calcular_medianas_10(modelo_colombia; gen_max = gen_max_comp)
	censurado_10 = tiempos_medios_10 .> gen_max_comp          # mediana fuera del horizonte simulado

	# Referencia teórica exacta para cada apellido (iteración de la FGP, sección 4.3)
	medianas_teo_10 = [mediana_extincion_teorica(modelo_colombia, cnt) for cnt in conteos_dane]

	# Colores: apellido seleccionado en rojo, el resto en azul, censurados en gris
	colores_barras = [censurado_10[i] ? "#9e9e9e" : (apellidos_colombia[i] == ap_col_select ? "#e53935" : "#1e88e5") for i in 1:10]

	# Orden inverso para que el puesto 1 (Rodríguez) aparezca arriba
	posiciones = 1:10
	aps_rev = reverse(apellidos_colombia)
	tiempos_rev = reverse(tiempos_medios_10)
	censurado_rev = reverse(censurado_10)
	colores_rev = reverse(colores_barras)
	teo_rev = reverse(medianas_teo_10)

	# Marcadores de la mediana teórica exacta (donde está definida)
	pos_teo = Int[posiciones[i] for i in 1:10 if teo_rev[i] !== nothing]
	val_teo = Float64[teo_rev[i] for i in 1:10 if teo_rev[i] !== nothing]

	# El eje X debe abarcar tanto las barras como las medianas teóricas
	x_tope = maximum([tiempos_medios_10; val_teo]) * 1.45

	p_comp = bar(
		posiciones, tiempos_rev,
		orientation = :horizontal,
		yticks = (posiciones, aps_rev),
		xlabel = "Generaciones hasta la extinción (mediana de 30 simulaciones)",
		ylabel = "Apellido",
		title = "¿Cuánto tarda en extinguirse cada apellido? (λ = $(@sprintf("%.2f", lambda_col_slider)))",
		color = colores_rev, alpha = 0.85, label = false,
		legend = isempty(val_teo) ? false : :outerbottom, size = (680, 420),
		ylims = (0.4, 10.6), xlims = (0, x_tope)
	)
	scatter!(p_comp, val_teo, pos_teo, marker = :diamond, markersize = 6, color = :black,
		label = "Mediana teórica exacta (iteración de la FGP)")

	# Etiqueta de cada barra, a la derecha del extremo más lejano (barra o marcador)
	for (idx, t_med) in enumerate(tiempos_rev)
		x_fin = teo_rev[idx] === nothing ? t_med : max(t_med, teo_rev[idx])
		etiqueta = if censurado_rev[idx]
			"> $(gen_max_comp) gen. (censurado)"
		else
			"Gen $(round(Int, t_med)) (~$(round(Int, t_med * anios_por_generacion)) años)"
		end
		annotate!(p_comp, x_fin + 0.025 * x_tope, idx, text(etiqueta, 8, :left, :black, fuente_negrita))
	end
	p_comp
end

# ╔═╡ 00000002-0002-0002-0002-000000000091
md"""
### 4. Conclusiones de la Parte III

- **La extinción es cuestión de tiempo, no de si ocurre.** Con $\lambda < 1$ (el caso colombiano), todo apellido se extingue con probabilidad $1$.
- **El tamaño ayuda poco.** El tiempo de extinción crece con el *logaritmo* de la población inicial: duplicar los portadores añade solo $\ln 2 / \ln(1/\lambda)$ generaciones, es decir, una sola cuando $\lambda = 0{,}5$.
- **Los resultados son orientativos.** Dependen de los supuestos de la Parte I (sección 8): línea patrilineal, tasa constante, población cerrada y generaciones de unos 28 años.
"""

# ╔═╡ 4c85c2e9-5396-43d7-bea1-aed1414de316
html"""
<style>
    .markdown p, .markdown li {
        text-align: justify;
    }
</style>
"""

# ╔═╡ 00000000-0000-0000-0000-000000000001
PLUTO_PROJECT_TOML_CONTENTS = """
[deps]
Distributions = "31c24e10-a181-5473-b8eb-7969acd0382f"
Plots = "91a5bcdd-55d7-5caf-9e0b-520d859cae80"
PlutoUI = "7f904dfe-b85e-4ff6-b463-dae2292396a8"
Printf = "de0858da-6303-5e67-8744-51eddeeeb8d7"
Random = "9a3f8284-a2c9-5f02-9a11-845980a1fd5c"

[compat]
Distributions = "~0.25.134"
Plots = "~1.41.7"
PlutoUI = "~0.7.84"
"""

# ╔═╡ 00000000-0000-0000-0000-000000000002
PLUTO_MANIFEST_TOML_CONTENTS = """
# This file is machine-generated - editing it directly is not advised

julia_version = "1.13.1"
manifest_format = "2.1"
project_hash = "e0a950bb1e786b94fbe3e1946941ce8c0a1dbed3"

[[deps.AbstractPlutoDingetjes]]
git-tree-sha1 = "e71ee7b4aa06b045259a7d6101e1cb45ad140bce"
registries = "General"
uuid = "6e696c72-6542-2067-7265-42206c756150"
version = "1.4.1"

[[deps.Accessors]]
deps = ["CompositionsBase", "ConstructionBase", "Dates", "InverseFunctions", "MacroTools"]
git-tree-sha1 = "8c0bc12397dabf5d2dfc4b5763ec463854cc44d3"
registries = "General"
uuid = "7d9f7c33-5ae7-4f3b-8dc6-eff91059b697"
version = "0.1.46"

    [deps.Accessors.extensions]
    AxisKeysExt = "AxisKeys"
    IntervalSetsExt = "IntervalSets"
    LinearAlgebraExt = "LinearAlgebra"
    StaticArraysExt = "StaticArrays"
    StructArraysExt = "StructArrays"
    TestExt = "Test"
    UnitfulExt = "Unitful"

    [deps.Accessors.weakdeps]
    AxisKeys = "94b1ba4f-4ee9-5380-92f1-94cde586c3c5"
    IntervalSets = "8197267c-284f-5f27-9208-e0e47529a953"
    LinearAlgebra = "37e2e46d-f89d-539d-b4ee-838fcccc9c8e"
    StaticArrays = "90137ffa-7385-5640-81b9-e52037218182"
    StructArrays = "09ab397b-f2b6-538f-b94a-2f83cf4a842a"
    Test = "8dfed614-e22c-5e08-85e1-65c5234f0b40"
    Unitful = "1986cc42-f94f-5a68-af5c-568840ba703d"

[[deps.AliasTables]]
deps = ["PtrArrays", "Random"]
git-tree-sha1 = "9876e1e164b144ca45e9e3198d0b689cadfed9ff"
registries = "General"
uuid = "66dad0bd-aa9a-41b7-9441-69ab47430ed8"
version = "1.1.3"

[[deps.ArgTools]]
uuid = "0dad84c5-d112-42e6-8d28-ef12dabb789f"
version = "1.1.2"

[[deps.Artifacts]]
uuid = "56f22d72-fd6d-98f1-02f0-08ddc0907c33"
version = "1.11.0"

[[deps.Base64]]
uuid = "2a0f44e3-6c83-55bd-87e4-b1978d98bd5f"
version = "1.11.0"

[[deps.Bzip2_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "1b96ea4a01afe0ea4090c5c8039690672dd13f2e"
registries = "General"
uuid = "6e34b625-4abd-537c-b88f-471c36dfa7a0"
version = "1.0.9+0"

[[deps.Cairo_jll]]
deps = ["Artifacts", "Bzip2_jll", "CompilerSupportLibraries_jll", "Fontconfig_jll", "FreeType2_jll", "Glib_jll", "JLLWrappers", "Libdl", "Pixman_jll", "Xorg_libXext_jll", "Xorg_libXrender_jll", "Zlib_jll", "libpng_jll"]
git-tree-sha1 = "0cfb779e24fdced77a05df1dbe99200821a9f563"
registries = "General"
uuid = "83423d85-b0ee-5818-9007-b63ccbeb887a"
version = "1.18.8+1"

[[deps.ColorSchemes]]
deps = ["ColorTypes", "ColorVectorSpace", "Colors", "FixedPointNumbers", "PrecompileTools", "Random"]
git-tree-sha1 = "b0fd3f56fa442f81e0a47815c92245acfaaa4e34"
registries = "General"
uuid = "35d6a980-a343-548e-a6ea-1d62b119f2f4"
version = "3.31.0"

[[deps.ColorTypes]]
deps = ["FixedPointNumbers", "Random"]
git-tree-sha1 = "61761f58648aa7217445f24f841839b78c712232"
registries = "General"
uuid = "3da002f7-5984-5a60-b8a6-cbb66c0b333f"
version = "0.12.3"
weakdeps = ["StyledStrings"]

    [deps.ColorTypes.extensions]
    StyledStringsExt = "StyledStrings"

[[deps.ColorVectorSpace]]
deps = ["ColorTypes", "FixedPointNumbers", "LinearAlgebra", "Requires", "Statistics", "TensorCore"]
git-tree-sha1 = "8b3b6f87ce8f65a2b4f857528fd8d70086cd72b1"
registries = "General"
uuid = "c3611d14-8923-5661-9e6a-0046d554d3a4"
version = "0.11.0"
weakdeps = ["SpecialFunctions"]

    [deps.ColorVectorSpace.extensions]
    SpecialFunctionsExt = "SpecialFunctions"

[[deps.Colors]]
deps = ["ColorTypes", "FixedPointNumbers", "LinearAlgebra", "Reexport"]
git-tree-sha1 = "a633156e74096f90b3b5e833529292b651b5671a"
registries = "General"
uuid = "5ae59095-9a9b-59fe-a467-6f913c188581"
version = "0.13.3"

[[deps.CommonSolve]]
deps = ["PrecompileTools"]
git-tree-sha1 = "6c389fa857f6ca5a95474b52a52023fd77f24cb7"
registries = "General"
uuid = "38540f10-b2f7-11e9-35d8-d573e4eb0ff2"
version = "0.2.14"

[[deps.CompilerSupportLibraries_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "e66e0078-7015-5450-92f7-15fbd957f2ae"
version = "1.5.5+2"

[[deps.CompositionsBase]]
git-tree-sha1 = "802bb88cd69dfd1509f6670416bd4434015693ad"
registries = "General"
uuid = "a33af91c-f02d-484b-be07-31d278c5ca2b"
version = "0.1.2"
weakdeps = ["InverseFunctions"]

    [deps.CompositionsBase.extensions]
    CompositionsBaseInverseFunctionsExt = "InverseFunctions"

[[deps.ConstructionBase]]
git-tree-sha1 = "b1bc10667320dd5367aff450a992c951ea38fbbc"
registries = "General"
uuid = "187b0558-2788-49d3-abe0-74a17ed4e7c9"
version = "1.6.1"

    [deps.ConstructionBase.extensions]
    ConstructionBaseIntervalSetsExt = "IntervalSets"
    ConstructionBaseLinearAlgebraExt = "LinearAlgebra"
    ConstructionBaseStaticArraysExt = "StaticArrays"

    [deps.ConstructionBase.weakdeps]
    IntervalSets = "8197267c-284f-5f27-9208-e0e47529a953"
    LinearAlgebra = "37e2e46d-f89d-539d-b4ee-838fcccc9c8e"
    StaticArrays = "90137ffa-7385-5640-81b9-e52037218182"

[[deps.Contour]]
git-tree-sha1 = "439e35b0b36e2e5881738abc8857bd92ad6ff9a8"
registries = "General"
uuid = "d38c429a-6771-53c6-b99e-75d170b6e991"
version = "0.6.3"

[[deps.DataAPI]]
git-tree-sha1 = "abe83f3a2f1b857aac70ef8b269080af17764bbe"
registries = "General"
uuid = "9a962f9c-6df0-11e9-0e5d-c546b8b5ee8a"
version = "1.16.0"

[[deps.DataStructures]]
deps = ["OrderedCollections"]
git-tree-sha1 = "50fc132ca085b05b7e09fe54447adc179c96df41"
registries = "General"
uuid = "864edb3b-99cc-5e75-8d2d-829cb0a9cfe8"
version = "0.19.7"

[[deps.Dates]]
deps = ["Printf"]
uuid = "ade2ca70-3891-5945-98fb-dc099432e06a"
version = "1.11.0"

[[deps.Dbus_jll]]
deps = ["Artifacts", "Expat_jll", "JLLWrappers", "Libdl"]
git-tree-sha1 = "473e9afc9cf30814eb67ffa5f2db7df82c3ad9fd"
registries = "General"
uuid = "ee1fde0b-3d02-5ea6-8484-8dfef6360eab"
version = "1.16.2+0"

[[deps.DelimitedFiles]]
deps = ["Mmap"]
git-tree-sha1 = "9e2f36d3c96a820c678f2f1f1782582fcf685bae"
registries = "General"
uuid = "8bb1440f-4735-579b-a4ab-409b98df4dab"
version = "1.9.1"

[[deps.Distributions]]
deps = ["AliasTables", "FillArrays", "LinearAlgebra", "PDMats", "Printf", "QuadGK", "Random", "Roots", "SpecialFunctions", "Statistics", "StatsAPI", "StatsBase", "StatsFuns"]
git-tree-sha1 = "478d3450b1cc56521d1d99ad923acf43f8813c6d"
registries = "General"
uuid = "31c24e10-a181-5473-b8eb-7969acd0382f"
version = "0.25.134"

    [deps.Distributions.extensions]
    DistributionsChainRulesCoreExt = "ChainRulesCore"
    DistributionsDensityInterfaceExt = "DensityInterface"
    DistributionsSparseConnectivityTracerExt = "SparseConnectivityTracer"
    DistributionsTestExt = "Test"

    [deps.Distributions.weakdeps]
    ChainRulesCore = "d360d2e6-b24c-11e9-a2a3-2a2ae2dbcce4"
    DensityInterface = "b429d917-457f-4dbc-8f4c-0cc954292b1d"
    SparseConnectivityTracer = "9f842d2f-2579-4b1d-911e-f412cf18a3f5"
    Test = "8dfed614-e22c-5e08-85e1-65c5234f0b40"

[[deps.DocStringExtensions]]
git-tree-sha1 = "38ef52f18cbdfa783ec6c25acc23fb1e8525ec16"
registries = "General"
uuid = "ffbed154-4ef7-542d-bbb7-c09d3a79fcae"
version = "0.10.2"

[[deps.Downloads]]
deps = ["ArgTools", "FileWatching", "LibCURL", "NetworkOptions"]
uuid = "f43a241f-c20a-4ad4-852c-f6b1247861c6"
version = "1.7.0"

[[deps.EpollShim_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "8a4be429317c42cfae6a7fc03c31bad1970c310d"
registries = "General"
uuid = "2702e6a9-849d-5ed8-8c21-79e8b8f9ee43"
version = "0.0.20230411+1"

[[deps.Expat_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "f2659a735f9360fedfa29925812380f322679e93"
registries = "General"
uuid = "2e619515-83b5-522b-bb60-26c02a35a201"
version = "2.10.0+0"

[[deps.FFMPEG]]
deps = ["FFMPEG_jll"]
git-tree-sha1 = "7bd13840b4148949e290748071bbe6826b3eabcd"
registries = "General"
uuid = "c87230d0-a227-11e9-1b43-d7ebe4e7570a"
version = "0.4.6"

[[deps.FFMPEG_jll]]
deps = ["Artifacts", "Bzip2_jll", "FreeType2_jll", "FriBidi_jll", "JLLWrappers", "LAME_jll", "Libdl", "Ogg_jll", "OpenSSL_jll", "Opus_jll", "PCRE2_jll", "Zlib_jll", "libaom_jll", "libass_jll", "libfdk_aac_jll", "libva_jll", "libvorbis_jll", "x264_jll", "x265_jll"]
git-tree-sha1 = "d9d3cd382f2c999f684e6bfa4039fcc16c153b6f"
registries = "General"
uuid = "b22a6f82-2f65-5046-a5b2-351ab43fb4e5"
version = "9.0.2+0"

[[deps.FileWatching]]
uuid = "7b1f6079-737a-58dc-b8bc-7a2ca5c1b5ee"
version = "1.11.0"

[[deps.FillArrays]]
deps = ["LinearAlgebra"]
git-tree-sha1 = "889174c6aef868dc0e5f083dd6d94b4d3b786d7f"
registries = "General"
uuid = "1a297f60-69ca-5386-bcde-b61e274b549b"
version = "1.19.0"

    [deps.FillArrays.extensions]
    FillArraysPDMatsExt = "PDMats"
    FillArraysSparseArraysExt = "SparseArrays"
    FillArraysStaticArraysExt = "StaticArrays"
    FillArraysStatisticsExt = "Statistics"

    [deps.FillArrays.weakdeps]
    PDMats = "90014a1f-27ba-587c-ab20-58faa44d9150"
    SparseArrays = "2f01184e-e22b-5df5-ae63-d93ebab69eaf"
    StaticArrays = "90137ffa-7385-5640-81b9-e52037218182"
    Statistics = "10745b16-79ce-11e8-11f9-7d13ad32a3b2"

[[deps.FixedPointNumbers]]
deps = ["Random", "Statistics"]
git-tree-sha1 = "59af96b98217c6ef4ae0dfe065ac7c20831d1a84"
registries = "General"
uuid = "53c48c17-4a7d-5ca2-90c5-79b7896eea93"
version = "0.8.6"

[[deps.Fontconfig_jll]]
deps = ["Artifacts", "Bzip2_jll", "Expat_jll", "FreeType2_jll", "JLLWrappers", "Libdl", "Libuuid_jll", "Zlib_jll"]
git-tree-sha1 = "e1e9ba3a8f5d71e6ae698f138a1362aeabb42e9f"
registries = "General"
uuid = "a3f928ae-7b40-5064-980b-68af3947d34b"
version = "2.18.3+0"

[[deps.Format]]
git-tree-sha1 = "9c68794ef81b08086aeb32eeaf33531668d5f5fc"
registries = "General"
uuid = "1fa38f19-a742-5d3f-a2b9-30dd87b9d5f8"
version = "1.3.7"

[[deps.FreeType2_jll]]
deps = ["Artifacts", "Bzip2_jll", "JLLWrappers", "Libdl", "Zlib_jll"]
git-tree-sha1 = "d95a7a3a7e0f2fffc6291bd33035830aab01310b"
registries = "General"
uuid = "d7e528f0-a631-5988-bf34-fe36492bcfd7"
version = "2.15.0+0"

[[deps.FriBidi_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "e894be022a2eba58463939f1bf1f7f7006f27f52"
registries = "General"
uuid = "559328eb-81f9-559d-9380-de523a88c83c"
version = "1.0.19+0"

[[deps.GLFW_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Libglvnd_jll", "Xorg_libXcursor_jll", "Xorg_libXi_jll", "Xorg_libXinerama_jll", "Xorg_libXrandr_jll", "libdecor_jll", "xkbcommon_jll"]
git-tree-sha1 = "64bbbb7d1499297751b536dd39c58b20750ab1db"
registries = "General"
uuid = "0656b61e-2033-5cc2-a64a-77c0f6c09b89"
version = "3.5.1+0"

[[deps.GR]]
deps = ["Artifacts", "Base64", "DelimitedFiles", "Downloads", "GR_jll", "JSON", "Libdl", "LinearAlgebra", "Preferences", "Printf", "Qt6Wayland_jll", "Random", "Serialization", "Sockets", "TOML", "Tar", "Test", "p7zip_jll"]
git-tree-sha1 = "4d777f73c46b46b8b5276206059cf8a195499314"
registries = "General"
uuid = "28b8d3ca-fb5f-59d9-8090-bfdbd6d07a71"
version = "0.73.27"

    [deps.GR.extensions]
    IJuliaExt = "IJulia"

    [deps.GR.weakdeps]
    IJulia = "7073ff75-c697-5162-941a-fcdaad2a7d2a"

[[deps.GR_jll]]
deps = ["Artifacts", "Bzip2_jll", "Cairo_jll", "FFMPEG_jll", "Fontconfig_jll", "FreeType2_jll", "GLFW_jll", "JLLWrappers", "JpegTurbo_jll", "Libdl", "Libtiff_jll", "Pixman_jll", "Qt6Base_jll", "Zlib_jll", "libpng_jll"]
git-tree-sha1 = "f8eb8f7ba13ea75083531647fc8faeda8d541f07"
registries = "General"
uuid = "d2c73de3-f751-5644-a686-071e5b155ba9"
version = "0.73.27+0"

[[deps.Gamma]]
deps = ["LogExpFunctions"]
git-tree-sha1 = "462ab5e6578928370f632705e96af82f6c1c09a1"
registries = "General"
uuid = "a0844989-3bd2-4988-8bea-c9407ab0941b"
version = "1.2.1"

[[deps.GettextRuntime_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "JLLWrappers", "Libdl", "Libiconv_jll"]
git-tree-sha1 = "45288942190db7c5f760f59c04495064eedf9340"
registries = "General"
uuid = "b0724c58-0f36-5564-988d-3bb0596ebc4a"
version = "0.22.4+0"

[[deps.Ghostscript_jll]]
deps = ["Artifacts", "JLLWrappers", "JpegTurbo_jll", "Libdl", "Zlib_jll"]
git-tree-sha1 = "38044a04637976140074d0b0621c1edf0eb531fd"
registries = "General"
uuid = "61579ee1-b43e-5ca0-a5da-69d92c66a64b"
version = "9.55.1+0"

[[deps.Glib_jll]]
deps = ["Artifacts", "GettextRuntime_jll", "JLLWrappers", "Libdl", "Libffi_jll", "Libiconv_jll", "Libmount_jll", "PCRE2_jll", "Zlib_jll"]
git-tree-sha1 = "ea9f1fb37ff10597353b56f3ba0ebd525acef6e0"
registries = "General"
uuid = "7746bdde-850d-59dc-9ae8-88ece973131d"
version = "2.90.1+0"

[[deps.Graphite2_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "69ffb934a5c5b7e086a0b4fee3427db2556fba6e"
registries = "General"
uuid = "3b182d85-2403-5c21-9c21-1e1f0cc25472"
version = "1.3.16+0"

[[deps.HarfBuzz_jll]]
deps = ["Artifacts", "Cairo_jll", "Fontconfig_jll", "FreeType2_jll", "Glib_jll", "Graphite2_jll", "JLLWrappers", "Libdl", "Libffi_jll"]
git-tree-sha1 = "59d266e426ab9695f625fe2b6a51c2d3a04f1ecd"
registries = "General"
uuid = "2e76f6c2-a576-52d4-95c1-20adfe4de566"
version = "100.15001.0+0"

[[deps.HypergeometricFunctions]]
deps = ["Gamma", "LinearAlgebra"]
git-tree-sha1 = "c28dceeadc1c9c699656a3ac9d63f79cfaa17472"
registries = "General"
uuid = "34004b35-14d8-5ef3-9330-4cdb6864b03a"
version = "0.3.31"

[[deps.Hyperscript]]
deps = ["Test"]
git-tree-sha1 = "179267cfa5e712760cd43dcae385d7ea90cc25a4"
registries = "General"
uuid = "47d2ed2b-36de-50cf-bf87-49c2cf4b8b91"
version = "0.0.5"

[[deps.HypertextLiteral]]
deps = ["Tricks"]
git-tree-sha1 = "d1a86724f81bcd184a38fd284ce183ec067d71a0"
registries = "General"
uuid = "ac1192a8-f4b3-4bfe-ba22-af5b92cd3ab2"
version = "1.0.0"

[[deps.IOCapture]]
deps = ["Logging", "Random"]
git-tree-sha1 = "0ee181ec08df7d7c911901ea38baf16f755114dc"
registries = "General"
uuid = "b5f81e59-6552-4d32-b1f0-c071b021bf89"
version = "1.0.0"

[[deps.InteractiveUtils]]
deps = ["Markdown"]
uuid = "b77e0a4c-d291-57a0-90e8-8db25a27a240"
version = "1.11.0"

[[deps.InverseFunctions]]
git-tree-sha1 = "5cc6ad3e2bfc75a11eed92632ee341d37f4a4536"
registries = "General"
uuid = "3587e190-3f89-42d0-90ee-14403ec27112"
version = "0.1.18"
weakdeps = ["Dates", "Test"]

    [deps.InverseFunctions.extensions]
    InverseFunctionsDatesExt = "Dates"
    InverseFunctionsTestExt = "Test"

[[deps.IrrationalConstants]]
git-tree-sha1 = "d22e8bdb3f03c300a103ff23c0dd5a654c6701de"
registries = "General"
uuid = "92d709cd-6900-40b7-9082-c6be49f344b6"
version = "0.2.7"

[[deps.JLFzf]]
deps = ["REPL", "Random", "fzf_jll"]
git-tree-sha1 = "82f7acdc599b65e0f8ccd270ffa1467c21cb647b"
registries = "General"
uuid = "1019f520-868f-41f5-a6de-eb00f4b6a39c"
version = "0.1.11"

[[deps.JLLWrappers]]
deps = ["Artifacts", "Preferences"]
git-tree-sha1 = "7204148362dafe5fe6a273f855b8ccbe4df8173e"
registries = "General"
uuid = "692b3bcd-3c85-4b1f-b108-f13ce0eb3210"
version = "1.8.0"

[[deps.JSON]]
deps = ["Dates", "Logging", "Parsers", "PrecompileTools", "StructUtils", "UUIDs", "Unicode"]
git-tree-sha1 = "06d90f699285d055e34f0b014636a75a17ff2252"
registries = "General"
uuid = "682c06a0-de6a-54ab-a142-c8b1cf79cde6"
version = "1.13.4"

    [deps.JSON.extensions]
    JSONArrowExt = ["ArrowTypes"]
    JSONSerializationExt = ["Serialization"]

    [deps.JSON.weakdeps]
    ArrowTypes = "31f734f8-188a-4ce0-8406-c8a06bd891cd"
    Serialization = "9e88b42a-f829-5b0c-bbe9-9e923198166b"

[[deps.JpegTurbo_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "e06b451acfb1c6fa5ea753b5042207226271f455"
registries = "General"
uuid = "aacddb02-875f-59d6-b918-886e6ef4fbf8"
version = "3.2.1+0"

[[deps.JuliaSyntaxHighlighting]]
deps = ["StyledStrings"]
uuid = "ac6e5ff7-fb65-4e79-a425-ec3bc9c03011"
version = "1.12.0"

[[deps.LAME_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "059aabebaa7c82ccb853dd4a0ee9d17796f7e1bc"
registries = "General"
uuid = "c1c5ebd0-6772-5130-a774-d5fcae4a789d"
version = "3.100.3+0"

[[deps.LERC_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "6d7c65411dda4bfa0beb7490476122b4f805cf31"
registries = "General"
uuid = "88015f11-f218-50d7-93a8-a6af411a945d"
version = "4.3.0+0"

[[deps.LLVMOpenMP_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "e5b100780d4d30d63b4618d7930d48af409c1772"
registries = "General"
uuid = "1d63c593-3942-5779-bab2-d838dc0a180e"
version = "23.1.1+0"

[[deps.LaTeXStrings]]
git-tree-sha1 = "f88f3ccef05a6a72a0cf0ed417c8fd68530f4ab2"
registries = "General"
uuid = "b964fa9f-0449-5b57-a5c2-d3ea65f4040f"
version = "1.4.1"

[[deps.Latexify]]
deps = ["Format", "Ghostscript_jll", "InteractiveUtils", "LaTeXStrings", "MacroTools", "Markdown", "OrderedCollections", "Requires"]
git-tree-sha1 = "df7566479bd64f20bd16b09960145e70160ffb3b"
registries = "General"
uuid = "23fbe1c1-3f47-55db-b15f-69d7ec21a316"
version = "0.16.12"

    [deps.Latexify.extensions]
    DataFramesExt = "DataFrames"
    SparseArraysExt = "SparseArrays"
    SymEngineExt = "SymEngine"
    TectonicExt = "tectonic_jll"

    [deps.Latexify.weakdeps]
    DataFrames = "a93c6f00-e57d-5684-b7b6-d8193f3e46c0"
    SparseArrays = "2f01184e-e22b-5df5-ae63-d93ebab69eaf"
    SymEngine = "123dc426-2d89-5057-bbad-38513e3affd8"
    tectonic_jll = "d7dd28d6-a5e6-559c-9131-7eb760cdacc5"

[[deps.LibCURL]]
deps = ["LibCURL_jll", "MozillaCACerts_jll"]
uuid = "b27032c2-a3e7-50c8-80cd-2d36dbcbfd21"
version = "1.0.0"

[[deps.LibCURL_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "LibSSH2_jll", "Libdl", "OpenSSL_jll", "Zlib_jll", "Zstd_jll", "nghttp2_jll"]
uuid = "deac9b47-8bc7-5906-a0fe-35ac56dc84c0"
version = "8.18.0+1"

[[deps.LibGit2]]
deps = ["LibGit2_jll", "NetworkOptions", "Printf", "SHA"]
uuid = "76f85450-5226-5b5a-8eaa-529ad045b433"
version = "1.11.0"

[[deps.LibGit2_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "LibSSH2_jll", "Libdl", "OpenSSL_jll", "PCRE2_jll", "Zlib_jll"]
uuid = "e37daf67-58a4-590a-8e99-b0245dd2ffc5"
version = "1.9.1+0"

[[deps.LibSSH2_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl", "OpenSSL_jll", "Zlib_jll"]
uuid = "29816b5a-b9ab-546f-933c-edad1886dfa8"
version = "1.11.104+0"

[[deps.Libdl]]
uuid = "8f399da3-3557-5675-b5ff-fb832c97cbdb"
version = "1.11.0"

[[deps.Libffi_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "c8da7e6a91781c41a863611c7e966098d783c57a"
registries = "General"
uuid = "e9f186c6-92d2-5b65-8a66-fee21dc1b490"
version = "3.4.7+0"

[[deps.Libglvnd_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll", "Xorg_libXext_jll"]
git-tree-sha1 = "d36c21b9e7c172a44a10484125024495e2625ac0"
registries = "General"
uuid = "7e76a0d4-f3c7-5321-8279-8d96eeed0f29"
version = "1.7.1+1"

[[deps.Libiconv_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "be484f5c92fad0bd8acfef35fe017900b0b73809"
registries = "General"
uuid = "94ce4f54-9a6c-5748-9c1c-f9c7231a4531"
version = "1.18.0+0"

[[deps.Libmount_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "b8a91037379e1fd661e9b5ff3d7a770424b1f9f2"
registries = "General"
uuid = "4b2f31a3-9ecc-558c-b454-b3730dcb73e9"
version = "2.42.4+0"

[[deps.Libtiff_jll]]
deps = ["Artifacts", "JLLWrappers", "JpegTurbo_jll", "LERC_jll", "Libdl", "XZ_jll", "Zlib_jll", "Zstd_jll"]
git-tree-sha1 = "aebd334d06cee9f24cea70bd19a39749daf73881"
registries = "General"
uuid = "89763e89-9b03-5906-acba-b20f662cd828"
version = "4.7.3+0"

[[deps.Libuuid_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "9e887184f306b28dbfcff88cefbb0ec80f1aa9e0"
registries = "General"
uuid = "38a345b3-de98-5d2b-a5d3-14cd9215e700"
version = "2.42.4+0"

[[deps.LinearAlgebra]]
deps = ["Libdl", "OpenBLAS_jll", "libblastrampoline_jll"]
uuid = "37e2e46d-f89d-539d-b4ee-838fcccc9c8e"
version = "1.13.0"

[[deps.LogExpFunctions]]
deps = ["DocStringExtensions", "IrrationalConstants", "LinearAlgebra"]
git-tree-sha1 = "52847246e86dd3dd88c39716748c57fd2bc43dce"
registries = "General"
uuid = "2ab3a3ac-af41-5b50-aa03-7779005ae688"
version = "1.0.6"

    [deps.LogExpFunctions.extensions]
    LogExpFunctionsChainRulesCoreExt = "ChainRulesCore"
    LogExpFunctionsChangesOfVariablesExt = "ChangesOfVariables"
    LogExpFunctionsInverseFunctionsExt = "InverseFunctions"

    [deps.LogExpFunctions.weakdeps]
    ChainRulesCore = "d360d2e6-b24c-11e9-a2a3-2a2ae2dbcce4"
    ChangesOfVariables = "9e997f8a-9a97-42d5-a9f1-ce6bfc15e2c0"
    InverseFunctions = "3587e190-3f89-42d0-90ee-14403ec27112"

[[deps.Logging]]
uuid = "56ddb016-857b-54e1-b83d-db4d58db5568"
version = "1.11.0"

[[deps.MIMEs]]
git-tree-sha1 = "c64d943587f7187e751162b3b84445bbbd79f691"
registries = "General"
uuid = "6c6e2e6c-3030-632d-7369-2d6c69616d65"
version = "1.1.0"

[[deps.MacroTools]]
git-tree-sha1 = "1e0228a030642014fe5cfe68c2c0a818f9e3f522"
registries = "General"
uuid = "1914dd2f-81c6-5fcd-8719-6d5c9610ff09"
version = "0.5.16"

[[deps.Markdown]]
deps = ["Base64", "JuliaSyntaxHighlighting", "StyledStrings"]
uuid = "d6f4376e-aef5-505a-96c1-9c027394607a"
version = "1.11.0"

[[deps.Measures]]
git-tree-sha1 = "b513cedd20d9c914783d8ad83d08120702bf2c77"
registries = "General"
uuid = "442fdcdd-2543-5da2-b0f3-8c86c306513e"
version = "0.3.3"

[[deps.Missings]]
deps = ["DataAPI"]
git-tree-sha1 = "d9d20d6eb2a3290ba5c70a1c013b45305cc39c9e"
registries = "General"
uuid = "e1d29d7a-bbdc-5cf2-9ac0-f12de2c33e28"
version = "1.2.1"

[[deps.Mmap]]
uuid = "a63ad114-7e13-5084-954f-fe012c677804"
version = "1.11.0"

[[deps.MozillaCACerts_jll]]
uuid = "14a3606d-f60d-562e-9121-12d972cd8159"
version = "2026.8.13"

[[deps.NaNMath]]
deps = ["OpenLibm_jll"]
git-tree-sha1 = "676c0f1c1c34224d6869675047a54b42fdc7b8c5"
registries = "General"
uuid = "77ba4419-2d1f-58cd-9bb1-8ffee604a2e3"
version = "1.1.5"

[[deps.NetworkOptions]]
uuid = "ca575930-c2e3-43a9-ace4-1e988b2c1908"
version = "1.3.0"

[[deps.Ogg_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "b6aa4566bb7ae78498a5e68943863fa8b5231b59"
registries = "General"
uuid = "e7412a2a-1a6e-54c0-be00-318e2571c051"
version = "1.3.6+0"

[[deps.OpenBLAS_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl"]
uuid = "4536629a-c528-5b80-bd46-f80d51c5b363"
version = "0.3.30+0"

[[deps.OpenLibm_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl"]
uuid = "05823500-19ac-5b8b-9628-191a04bc5112"
version = "0.8.7+0"

[[deps.OpenSSL_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "458c3c95-2e84-50aa-8efc-19380b2a3a95"
version = "3.5.6+0"

[[deps.OpenSpecFun_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "JLLWrappers", "Libdl"]
git-tree-sha1 = "1346c9208249809840c91b26703912dff463d335"
registries = "General"
uuid = "efe28fd5-8261-553b-a9e1-b2916fc3738e"
version = "0.5.6+0"

[[deps.Opus_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "e2bb57a313a74b8104064b7efd01406c0a50d2ff"
registries = "General"
uuid = "91d4177d-7536-5919-b921-800302f37372"
version = "1.6.1+0"

[[deps.OrderedCollections]]
git-tree-sha1 = "b079a6affebde167dad8ffe0d670b53917fbcb68"
registries = "General"
uuid = "bac558e1-5e72-5ebc-8fee-abe8a469f55d"
version = "2.0.3"

[[deps.PCRE2_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "efcefdf7-47ab-520b-bdef-62a2eaa19f15"
version = "10.46.0+0"

[[deps.PDMats]]
deps = ["LinearAlgebra", "SparseArrays", "SuiteSparse"]
git-tree-sha1 = "123266c25174ef6c8d4718920abc206452cf8de6"
registries = "General"
uuid = "90014a1f-27ba-587c-ab20-58faa44d9150"
version = "0.11.41"
weakdeps = ["StatsBase"]

    [deps.PDMats.extensions]
    StatsBaseExt = "StatsBase"

[[deps.Pango_jll]]
deps = ["Artifacts", "Cairo_jll", "Fontconfig_jll", "FreeType2_jll", "FriBidi_jll", "Glib_jll", "HarfBuzz_jll", "JLLWrappers", "Libdl"]
git-tree-sha1 = "1912a9f1b9ca55005b03ba075f8e19993583e237"
registries = "General"
uuid = "36c8627f-9965-5494-a995-c6b170f724f3"
version = "1.58.2+0"

[[deps.Parsers]]
deps = ["Dates", "PrecompileTools"]
git-tree-sha1 = "e5ae52d1f4f19a9591d615cb0f1ef8d415b40933"
registries = "General"
uuid = "69de0a69-1ddd-5017-9359-2bf0b02dc9f0"
version = "3.0.6"

[[deps.Pixman_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "JLLWrappers", "LLVMOpenMP_jll", "Libdl"]
git-tree-sha1 = "e4a6721aa89e62e5d4217c0b21bd714263779dda"
registries = "General"
uuid = "30392449-352a-5448-841d-b1acce4e97dc"
version = "0.46.4+0"

[[deps.Pkg]]
deps = ["Artifacts", "Dates", "Downloads", "FileWatching", "LibGit2", "Libdl", "Logging", "Markdown", "Printf", "Random", "SHA", "TOML", "Tar", "UUIDs", "Zstd_jll", "p7zip_jll"]
uuid = "44cfe95a-1eb2-52ea-b672-e2afdf69b78f"
version = "1.13.0"
weakdeps = ["REPL"]

    [deps.Pkg.extensions]
    REPLExt = "REPL"

[[deps.PlotThemes]]
deps = ["PlotUtils", "Statistics"]
git-tree-sha1 = "41031ef3a1be6f5bbbf3e8073f210556daeae5ca"
registries = "General"
uuid = "ccf2f8ad-2431-5c83-bf29-c5338b663b6a"
version = "3.3.0"

[[deps.PlotUtils]]
deps = ["ColorSchemes", "Colors", "Dates", "PrecompileTools", "Printf", "Reexport", "Statistics"]
git-tree-sha1 = "ddcc36fd83fb4cd459a53c891981697bde0d3de6"
registries = "General"
uuid = "995b91a9-d308-5afd-9ec6-746e21dbc043"
version = "1.5.1"

[[deps.Plots]]
deps = ["Base64", "Contour", "Dates", "Downloads", "FFMPEG", "FixedPointNumbers", "GR", "JLFzf", "JSON", "LaTeXStrings", "Latexify", "LinearAlgebra", "Measures", "NaNMath", "Pkg", "PlotThemes", "PlotUtils", "PrecompileTools", "Printf", "REPL", "Random", "RecipesBase", "RecipesPipeline", "Reexport", "RelocatableFolders", "Requires", "Scratch", "Showoff", "SparseArrays", "Statistics", "StatsBase", "TOML", "UUIDs", "UnicodeFun", "Unzip"]
git-tree-sha1 = "83bd514e8ff16b5858ac54c53fa0bcf6002a3b00"
registries = "General"
uuid = "91a5bcdd-55d7-5caf-9e0b-520d859cae80"
version = "1.41.7"

    [deps.Plots.extensions]
    FileIOExt = "FileIO"
    GeometryBasicsExt = "GeometryBasics"
    IJuliaExt = "IJulia"
    ImageInTerminalExt = "ImageInTerminal"
    UnitfulExt = "Unitful"

    [deps.Plots.weakdeps]
    FileIO = "5789e2e9-d7fb-5bc7-8068-2c6fae9b9549"
    GeometryBasics = "5c1252a2-5f33-56bf-86c9-59e7332b4326"
    IJulia = "7073ff75-c697-5162-941a-fcdaad2a7d2a"
    ImageInTerminal = "d8c32880-2388-543b-8c61-d9f865259254"
    Unitful = "1986cc42-f94f-5a68-af5c-568840ba703d"

[[deps.PlutoUI]]
deps = ["AbstractPlutoDingetjes", "Base64", "ColorTypes", "Dates", "Downloads", "FixedPointNumbers", "Hyperscript", "HypertextLiteral", "IOCapture", "InteractiveUtils", "Logging", "MIMEs", "Markdown", "Random", "Reexport", "URIs", "UUIDs"]
git-tree-sha1 = "9869376035f47756b8b8e711fd0d06a06d51da6f"
registries = "General"
uuid = "7f904dfe-b85e-4ff6-b463-dae2292396a8"
version = "0.7.84"

[[deps.PrecompileTools]]
deps = ["Preferences"]
git-tree-sha1 = "edbeefc7a4889f528644251bdb5fc9ab5348bc2c"
registries = "General"
uuid = "aea7be01-6a6a-4083-8856-8a6e6704d82a"
version = "1.3.4"

[[deps.Preferences]]
deps = ["TOML"]
git-tree-sha1 = "aef1987d90dcc2e2cbd919ad10b2d25bcce4f418"
registries = "General"
uuid = "21216c6a-2e73-6563-6e65-726566657250"
version = "1.6.1"

[[deps.Printf]]
deps = ["Unicode"]
uuid = "de0858da-6303-5e67-8744-51eddeeeb8d7"
version = "1.11.0"

[[deps.PtrArrays]]
git-tree-sha1 = "4fbbafbc6251b883f4d2705356f3641f3652a7fe"
registries = "General"
uuid = "43287f4e-b6f4-7ad1-bb20-aadabca52c3d"
version = "1.4.0"

[[deps.Qt6Base_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Fontconfig_jll", "Glib_jll", "JLLWrappers", "Libdl", "Libglvnd_jll", "OpenSSL_jll", "Vulkan_Loader_jll", "Xorg_libSM_jll", "Xorg_libXext_jll", "Xorg_libXrender_jll", "Xorg_libxcb_jll", "Xorg_xcb_util_cursor_jll", "Xorg_xcb_util_image_jll", "Xorg_xcb_util_keysyms_jll", "Xorg_xcb_util_renderutil_jll", "Xorg_xcb_util_wm_jll", "Zlib_jll", "libinput_jll", "xkbcommon_jll"]
git-tree-sha1 = "144895f6166994730ee7ff8113b981fc360638f1"
registries = "General"
uuid = "c0090381-4147-56d7-9ebc-da0b1113ec56"
version = "6.10.2+2"

[[deps.Qt6Declarative_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Qt6Base_jll", "Qt6ShaderTools_jll", "Qt6Svg_jll"]
git-tree-sha1 = "159d253ab126d5b29230cf53521899bea4ef4648"
registries = "General"
uuid = "629bc702-f1f5-5709-abd5-49b8460ea067"
version = "6.10.2+2"

[[deps.Qt6ShaderTools_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Qt6Base_jll"]
git-tree-sha1 = "4d85eedf69d875982c46643f6b4f66919d7e157b"
registries = "General"
uuid = "ce943373-25bb-56aa-8eca-768745ed7b5a"
version = "6.10.2+1"

[[deps.Qt6Svg_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Qt6Base_jll"]
git-tree-sha1 = "81587ff5ff25a4e1115ce191e36285ede0334c9d"
registries = "General"
uuid = "6de9746b-f93d-5813-b365-ba18ad4a9cf3"
version = "6.10.2+0"

[[deps.Qt6Wayland_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Qt6Base_jll", "Qt6Declarative_jll"]
git-tree-sha1 = "672c938b4b4e3e0169a07a5f227029d4905456f2"
registries = "General"
uuid = "e99dba38-086e-5de3-a5b1-6e4c66e897c3"
version = "6.10.2+1"

[[deps.QuadGK]]
deps = ["DataStructures", "LinearAlgebra"]
git-tree-sha1 = "5e8e8b0ab68215d7a2b14b9921a946fee794749e"
registries = "General"
uuid = "1fd47b50-473d-5c70-9696-f719f8f3bcdc"
version = "2.11.3"

    [deps.QuadGK.extensions]
    QuadGKEnzymeExt = "Enzyme"

    [deps.QuadGK.weakdeps]
    Enzyme = "7da242da-08ed-463a-9acd-ee780be4f1d9"

[[deps.REPL]]
deps = ["Base64", "Dates", "FileWatching", "InteractiveUtils", "JuliaSyntaxHighlighting", "Markdown", "Sockets", "StyledStrings", "Unicode"]
uuid = "3fa0cd96-eef1-5676-8a61-b3b8758bbffb"
version = "1.11.0"

[[deps.Random]]
deps = ["SHA"]
uuid = "9a3f8284-a2c9-5f02-9a11-845980a1fd5c"
version = "1.11.0"

[[deps.RecipesBase]]
deps = ["PrecompileTools"]
git-tree-sha1 = "0c0dcffc464cda2ff33fc8ffc1dd1bdd53cd98be"
registries = "General"
uuid = "3cdcf5f2-1ef4-517c-9805-6587b60abb01"
version = "1.4.0"

[[deps.RecipesPipeline]]
deps = ["Dates", "NaNMath", "PlotUtils", "PrecompileTools", "RecipesBase"]
git-tree-sha1 = "45cf9fd0ca5839d06ef333c8201714e888486342"
registries = "General"
uuid = "01d81517-befc-4cb6-b9ec-a95719d0359c"
version = "0.6.12"

[[deps.Reexport]]
git-tree-sha1 = "45e428421666073eab6f2da5c9d310d99bb12f9b"
registries = "General"
uuid = "189a3867-3050-52da-a836-e630ba90ab69"
version = "1.2.2"

[[deps.RelocatableFolders]]
deps = ["SHA", "Scratch"]
git-tree-sha1 = "ffdaf70d81cf6ff22c2b6e733c900c3321cab864"
registries = "General"
uuid = "05181044-ff0b-4ac5-8273-598c1e38db00"
version = "1.0.1"

[[deps.Requires]]
deps = ["UUIDs"]
git-tree-sha1 = "62389eeff14780bfe55195b7204c0d8738436d64"
registries = "General"
uuid = "ae029012-a4dd-5104-9daa-d747884805df"
version = "1.3.1"

[[deps.Rmath]]
deps = ["Random", "Rmath_jll"]
git-tree-sha1 = "5b3d50eb374cea306873b371d3f8d3915a018f0b"
registries = "General"
uuid = "79098fc4-a85e-5d69-aa6a-4863f24498fa"
version = "0.9.0"

[[deps.Rmath_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "6d40b2fe70437b01397d2a4d5b020008da4e7019"
registries = "General"
uuid = "f50d1b31-88e8-58de-be2c-1cc44531875f"
version = "0.5.2+0"

[[deps.Roots]]
deps = ["Accessors", "CommonSolve", "Printf"]
git-tree-sha1 = "15f266d7b3039ca0608d2c53bb32225b96932310"
registries = "General"
uuid = "f2b01f46-fcfa-551c-844a-d8ac1e96c665"
version = "3.0.14"

    [deps.Roots.extensions]
    RootsChainRulesCoreExt = "ChainRulesCore"
    RootsForwardDiffExt = "ForwardDiff"
    RootsIntervalRootFindingExt = "IntervalRootFinding"
    RootsSymPyExt = "SymPy"
    RootsSymPyPythonCallExt = "SymPyPythonCall"
    RootsUnitfulExt = "Unitful"

    [deps.Roots.weakdeps]
    ChainRulesCore = "d360d2e6-b24c-11e9-a2a3-2a2ae2dbcce4"
    ForwardDiff = "f6369f11-7733-5829-9624-2563aa707210"
    IntervalRootFinding = "d2bf35a9-74e0-55ec-b149-d360ff49b807"
    SymPy = "24249f21-da20-56a4-8eb1-6a02cf4ae2e6"
    SymPyPythonCall = "bc8888f7-b21e-4b7c-a06a-5d9c9496438c"
    Unitful = "1986cc42-f94f-5a68-af5c-568840ba703d"

[[deps.SHA]]
uuid = "ea8e919c-243c-51af-8825-aaa63cd721ce"
version = "1.0.0"

[[deps.Scratch]]
deps = ["Dates"]
git-tree-sha1 = "9b81b8393e50b7d4e6d0a9f14e192294d3b7c109"
registries = "General"
uuid = "6c6a2e73-6563-6170-7368-637461726353"
version = "1.3.0"

[[deps.Serialization]]
uuid = "9e88b42a-f829-5b0c-bbe9-9e923198166b"
version = "1.11.0"

[[deps.Showoff]]
deps = ["Dates"]
git-tree-sha1 = "8238217340ad0aaabe11afe39c1098b5bc9f4c8e"
registries = "General"
uuid = "992d4aef-0814-514b-bc4d-f2e9a6c4116f"
version = "1.1.1"

[[deps.Sockets]]
uuid = "6462fe0b-24de-5631-8697-dd941f90decc"
version = "1.11.0"

[[deps.SortingAlgorithms]]
deps = ["DataStructures"]
git-tree-sha1 = "13cd91cc9be159e3f4d95b857fa2aa383b53772a"
registries = "General"
uuid = "a2af1166-a08f-5f64-846c-94a0d3cef48c"
version = "1.2.3"

[[deps.SparseArrays]]
deps = ["Libdl", "LinearAlgebra", "Random", "Serialization", "SuiteSparse_jll"]
uuid = "2f01184e-e22b-5df5-ae63-d93ebab69eaf"
version = "1.13.0"

[[deps.SpecialFunctions]]
deps = ["IrrationalConstants", "LogExpFunctions", "OpenLibm_jll", "OpenSpecFun_jll"]
git-tree-sha1 = "d1a08b3cb5d1470a2b6dc98ba644f1436d5a740f"
registries = "General"
uuid = "276daf66-3868-5448-9aa4-cd146d93841b"
version = "2.9.2"

    [deps.SpecialFunctions.extensions]
    SpecialFunctionsChainRulesCoreExt = "ChainRulesCore"

    [deps.SpecialFunctions.weakdeps]
    ChainRulesCore = "d360d2e6-b24c-11e9-a2a3-2a2ae2dbcce4"

[[deps.Statistics]]
deps = ["LinearAlgebra"]
git-tree-sha1 = "e2b53ce13a53367e96601081e33d34746b571bad"
registries = "General"
uuid = "10745b16-79ce-11e8-11f9-7d13ad32a3b2"
version = "1.11.5"
weakdeps = ["SparseArrays"]

    [deps.Statistics.extensions]
    SparseArraysExt = ["SparseArrays"]

[[deps.StatsAPI]]
deps = ["LinearAlgebra"]
git-tree-sha1 = "178ed29fd5b2a2cfc3bd31c13375ae925623ff36"
registries = "General"
uuid = "82ae8749-77ed-4fe6-ae5f-f523153014b0"
version = "1.8.0"

[[deps.StatsBase]]
deps = ["AliasTables", "DataAPI", "DataStructures", "IrrationalConstants", "LinearAlgebra", "LogExpFunctions", "Missings", "Printf", "Random", "SortingAlgorithms", "SparseArrays", "Statistics", "StatsAPI"]
git-tree-sha1 = "adb9da019510162e67a4493fc235c23203d8b09e"
registries = "General"
uuid = "2913bbd2-ae8a-5f71-8c99-4fb6c76f3a91"
version = "0.34.13"

[[deps.StatsFuns]]
deps = ["HypergeometricFunctions", "IrrationalConstants", "LogExpFunctions", "Reexport", "Rmath", "SpecialFunctions"]
git-tree-sha1 = "f99c17f6130ef0dad2d99983fa44d1c09e793142"
registries = "General"
uuid = "4c63d2b9-4356-54db-8cca-17b64c39e42c"
version = "2.3.0"

    [deps.StatsFuns.extensions]
    ChainRulesCoreExt = "ChainRulesCore"
    InverseFunctionsExt = "InverseFunctions"

    [deps.StatsFuns.weakdeps]
    ChainRulesCore = "d360d2e6-b24c-11e9-a2a3-2a2ae2dbcce4"
    InverseFunctions = "3587e190-3f89-42d0-90ee-14403ec27112"

[[deps.StructUtils]]
deps = ["Dates", "UUIDs"]
git-tree-sha1 = "d9cfc07e1d1a8985aa9d03870d642b5d7ab2cf33"
registries = "General"
uuid = "ec057cc2-7a8d-4b58-b3b3-92acb9f63b42"
version = "2.12.1"

    [deps.StructUtils.extensions]
    StructUtilsDBInterfaceExt = ["DBInterface", "Tables"]
    StructUtilsDataFramesExt = ["DataFrames"]
    StructUtilsLazilyInitializedFieldsExt = ["LazilyInitializedFields"]
    StructUtilsMeasurementsExt = ["Measurements"]
    StructUtilsStaticArraysCoreExt = ["StaticArraysCore"]
    StructUtilsTablesExt = ["Tables"]

    [deps.StructUtils.weakdeps]
    DBInterface = "a10d1c49-ce27-4219-8d33-6db1a4562965"
    DataFrames = "a93c6f00-e57d-5684-b7b6-d8193f3e46c0"
    LazilyInitializedFields = "0e77f7df-68c5-4e49-93ce-4cd80f5598bf"
    Measurements = "eff96d63-e80a-5855-80a2-b1b0885c5ab7"
    StaticArraysCore = "1e83bf80-4336-4d27-bf5d-d5a4f845583c"
    Tables = "bd369af6-aec1-5ad0-b16a-f7cc5008161c"

[[deps.StyledStrings]]
uuid = "f489334b-da3d-4c2e-b8f0-e476e12c162b"
version = "1.11.0"

[[deps.SuiteSparse]]
deps = ["Libdl", "LinearAlgebra", "Serialization", "SparseArrays"]
uuid = "4607b0f0-06f3-5cda-b6b1-a6196a1729e9"

[[deps.SuiteSparse_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl", "libblastrampoline_jll"]
uuid = "bea87d4a-7f5b-5778-9afe-8cc45184846c"
version = "7.10.1+0"

[[deps.TOML]]
deps = ["Dates"]
uuid = "fa267f1f-6049-4f14-aa54-33bafae1ed76"
version = "1.0.3"

[[deps.Tar]]
deps = ["ArgTools", "SHA"]
uuid = "a4e569a6-e804-4fa4-b0f3-eef7a1d5b13e"
version = "1.10.0"

[[deps.TensorCore]]
deps = ["LinearAlgebra"]
git-tree-sha1 = "1feb45f88d133a655e001435632f019a9a1bcdb6"
registries = "General"
uuid = "62fd8b95-f654-4bbd-a8a5-9c27f68ccd50"
version = "0.1.1"

[[deps.Test]]
deps = ["InteractiveUtils", "Logging", "Random", "Serialization"]
uuid = "8dfed614-e22c-5e08-85e1-65c5234f0b40"
version = "1.11.0"

[[deps.Tricks]]
git-tree-sha1 = "311349fd1c93a31f783f977a71e8b062a57d4101"
registries = "General"
uuid = "410a4b4d-49e4-4fbc-ab6d-cb71b17b3775"
version = "0.1.13"

[[deps.URIs]]
deps = ["Serialization"]
git-tree-sha1 = "eb3b85ca904a1d1647b15acc091b113b8874b648"
registries = "General"
uuid = "5c2747f8-b7ea-4ff2-ba2e-563bfd36b1d4"
version = "1.7.3"

[[deps.UUIDs]]
deps = ["Random", "SHA"]
uuid = "cf7118a7-6976-5b1a-9a39-7adc72f591a4"
version = "1.11.0"

[[deps.Unicode]]
uuid = "4ec0a83e-493e-50e2-b9ac-8f72acf5a8f5"
version = "1.11.0"

[[deps.UnicodeFun]]
deps = ["REPL"]
git-tree-sha1 = "53915e50200959667e78a92a418594b428dffddf"
registries = "General"
uuid = "1cfade01-22cf-5700-b092-accc4b62d6e1"
version = "0.4.1"

[[deps.Unzip]]
git-tree-sha1 = "ca0969166a028236229f63514992fc073799bb78"
registries = "General"
uuid = "41fe7b60-77ed-43a1-b4f0-825fd5a5650d"
version = "0.2.0"

[[deps.Vulkan_Loader_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Wayland_jll", "Xorg_libX11_jll", "Xorg_libXrandr_jll", "xkbcommon_jll"]
git-tree-sha1 = "2f0486047a07670caad3a81a075d2e518acc5c59"
registries = "General"
uuid = "a44049a8-05dd-5a78-86c9-5fde0876e88c"
version = "1.3.243+0"

[[deps.Wayland_jll]]
deps = ["Artifacts", "EpollShim_jll", "Expat_jll", "JLLWrappers", "Libdl", "Libffi_jll"]
git-tree-sha1 = "96478df35bbc2f3e1e791bc7a3d0eeee559e60e9"
registries = "General"
uuid = "a2964d1f-97da-50d4-b82a-358c7fce9d89"
version = "1.24.0+0"

[[deps.XZ_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "e52eca002a11c30a858185efdfb15311e1c7a6bf"
registries = "General"
uuid = "ffd25f8a-64ca-5728-b0f7-c24cf3aae800"
version = "5.8.4+0"

[[deps.Xorg_libICE_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "a3ea76ee3f4facd7a64684f9af25310825ee3668"
registries = "General"
uuid = "f67eecfb-183a-506d-b269-f58e52b52d7c"
version = "1.1.2+0"

[[deps.Xorg_libSM_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libICE_jll"]
git-tree-sha1 = "9c7ad99c629a44f81e7799eb05ec2746abb5d588"
registries = "General"
uuid = "c834827a-8449-5923-a945-d239c165b7dd"
version = "1.2.6+0"

[[deps.Xorg_libX11_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libxcb_jll", "Xorg_xtrans_jll"]
git-tree-sha1 = "ce91b54a5f90c4f27df6950706234b34e49cf79e"
registries = "General"
uuid = "4f6342f7-b3d2-589e-9d20-edeb45f2b2bc"
version = "1.8.14+0"

[[deps.Xorg_libXau_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "aa1261ebbac3ccc8d16558ae6799524c450ed16b"
registries = "General"
uuid = "0c0b7dd1-d40b-584c-a123-a41640f87eec"
version = "1.0.13+0"

[[deps.Xorg_libXcursor_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libXfixes_jll", "Xorg_libXrender_jll"]
git-tree-sha1 = "6c74ca84bbabc18c4547014765d194ff0b4dc9da"
registries = "General"
uuid = "935fb764-8cf2-53bf-bb30-45bb1f8bf724"
version = "1.2.4+0"

[[deps.Xorg_libXdmcp_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "52858d64353db33a56e13c341d7bf44cd0d7b309"
registries = "General"
uuid = "a3789734-cfe1-5b06-b2d0-1dd0d9d62d05"
version = "1.1.6+0"

[[deps.Xorg_libXext_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll"]
git-tree-sha1 = "1a4a26870bf1e5d26cd585e38038d399d7e65706"
registries = "General"
uuid = "1082639a-0dae-5f34-9b06-72781eeb8cb3"
version = "1.3.8+0"

[[deps.Xorg_libXfixes_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll"]
git-tree-sha1 = "75e00946e43621e09d431d9b95818ee751e6b2ef"
registries = "General"
uuid = "d091e8ba-531a-589c-9de9-94069b037ed8"
version = "6.0.2+0"

[[deps.Xorg_libXi_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libXext_jll", "Xorg_libXfixes_jll"]
git-tree-sha1 = "704274ca960c42049fd9bda089fc4be32af5cdca"
registries = "General"
uuid = "a51aa0fd-4e3c-5386-b890-e753decda492"
version = "1.8.5+0"

[[deps.Xorg_libXinerama_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libXext_jll"]
git-tree-sha1 = "0ba01bc7396896a4ace8aab67db31403c71628f4"
registries = "General"
uuid = "d1454406-59df-5ea1-beac-c340f2130bc3"
version = "1.1.7+0"

[[deps.Xorg_libXrandr_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libXext_jll", "Xorg_libXrender_jll"]
git-tree-sha1 = "6c174ef70c96c76f4c3f4d3cfbe09d018bcd1b53"
registries = "General"
uuid = "ec84b674-ba8e-5d96-8ba1-2a689ba10484"
version = "1.5.6+0"

[[deps.Xorg_libXrender_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll"]
git-tree-sha1 = "a54cf54677c9f6eac0d97e9d757c233b56bc21b9"
registries = "General"
uuid = "ea2f1a96-1ddc-540d-b46f-429655e07cfa"
version = "0.9.13+0"

[[deps.Xorg_libpciaccess_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Zlib_jll"]
git-tree-sha1 = "58972370b81423fc546c56a60ed1a009450177c3"
registries = "General"
uuid = "a65dc6b1-eb27-53a1-bb3e-dea574b5389e"
version = "0.19.0+0"

[[deps.Xorg_libxcb_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libXau_jll", "Xorg_libXdmcp_jll"]
git-tree-sha1 = "bfcaf7ec088eaba362093393fe11aa141fa15422"
registries = "General"
uuid = "c7cfdc94-dc32-55de-ac96-5a1b8d977c5b"
version = "1.17.1+0"

[[deps.Xorg_libxkbfile_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll"]
git-tree-sha1 = "ed756a03e95fff88d8f738ebc2849431bdd4fd1a"
registries = "General"
uuid = "cc61e674-0454-545c-8b26-ed2c68acab7a"
version = "1.2.0+0"

[[deps.Xorg_xcb_util_cursor_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_xcb_util_image_jll", "Xorg_xcb_util_jll", "Xorg_xcb_util_renderutil_jll"]
git-tree-sha1 = "9750dc53819eba4e9a20be42349a6d3b86c7cdf8"
registries = "General"
uuid = "e920d4aa-a673-5f3a-b3d7-f755a4d47c43"
version = "0.1.6+0"

[[deps.Xorg_xcb_util_image_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_xcb_util_jll"]
git-tree-sha1 = "f4fc02e384b74418679983a97385644b67e1263b"
registries = "General"
uuid = "12413925-8142-5f55-bb0e-6d7ca50bb09b"
version = "0.4.1+0"

[[deps.Xorg_xcb_util_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libxcb_jll"]
git-tree-sha1 = "68da27247e7d8d8dafd1fcf0c3654ad6506f5f97"
registries = "General"
uuid = "2def613f-5ad1-5310-b15b-b15d46f528f5"
version = "0.4.1+0"

[[deps.Xorg_xcb_util_keysyms_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_xcb_util_jll"]
git-tree-sha1 = "44ec54b0e2acd408b0fb361e1e9244c60c9c3dd4"
registries = "General"
uuid = "975044d2-76e6-5fbe-bf08-97ce7c6574c7"
version = "0.4.1+0"

[[deps.Xorg_xcb_util_renderutil_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_xcb_util_jll"]
git-tree-sha1 = "5b0263b6d080716a02544c55fdff2c8d7f9a16a0"
registries = "General"
uuid = "0d47668e-0667-5a69-a72c-f761630bfb7e"
version = "0.3.10+0"

[[deps.Xorg_xcb_util_wm_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_xcb_util_jll"]
git-tree-sha1 = "f233c83cad1fa0e70b7771e0e21b061a116f2763"
registries = "General"
uuid = "c22f9ab0-d5fe-5066-847c-f4bb1cd4e361"
version = "0.4.2+0"

[[deps.Xorg_xkbcomp_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libxkbfile_jll"]
git-tree-sha1 = "9a5e6e8f1a7c40941465c04840145e527f0d6b4b"
registries = "General"
uuid = "35661453-b289-5fab-8a00-3d9160c6a3a4"
version = "1.5.0+0"

[[deps.Xorg_xkeyboard_config_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_xkbcomp_jll"]
git-tree-sha1 = "df77b22eb77051b3d0ef30aab979684f7482c66f"
registries = "General"
uuid = "33bec58e-1273-512f-9401-5d533626f822"
version = "2.48.0+0"

[[deps.Xorg_xtrans_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "a63799ff68005991f9d9491b6e95bd3478d783cb"
registries = "General"
uuid = "c5fb5394-a638-5e4d-96e5-b29de1b5cf10"
version = "1.6.0+0"

[[deps.Zlib_jll]]
deps = ["Libdl"]
uuid = "83775a58-1f1d-513f-b197-d71354ab007a"
version = "1.3.1+2"

[[deps.Zstd_jll]]
deps = ["CompilerSupportLibraries_jll", "Libdl"]
uuid = "3161d3a3-bdf6-5164-811a-617609db77b4"
version = "1.5.7+1"

[[deps.eudev_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "c3b0e6196d50eab0c5ed34021aaa0bb463489510"
registries = "General"
uuid = "35ca27e7-8b34-5b7f-bca9-bdc33f59eb06"
version = "3.2.14+0"

[[deps.fzf_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "b6a34e0e0960190ac2a4363a1bd003504772d631"
registries = "General"
uuid = "214eeab7-80f7-51ab-84ad-2988db7cef09"
version = "0.61.1+0"

[[deps.libaom_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "21e05cef1411bfe6b22a1ca8cbdc64a297d4b447"
registries = "General"
uuid = "a4ae2306-e953-59d6-aa16-d00cac43593b"
version = "3.15.3+0"

[[deps.libass_jll]]
deps = ["Artifacts", "Bzip2_jll", "FreeType2_jll", "FriBidi_jll", "HarfBuzz_jll", "JLLWrappers", "Libdl", "Zlib_jll"]
git-tree-sha1 = "cb007192783c56d8249db4cf0e3495001edfe414"
registries = "General"
uuid = "0ac62f75-1d6f-5e53-bd7c-93b484bb37c0"
version = "0.17.5+0"

[[deps.libblastrampoline_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "8e850b90-86db-534c-a0d3-1478176c7d93"
version = "5.15.0+0"

[[deps.libdecor_jll]]
deps = ["Artifacts", "Dbus_jll", "JLLWrappers", "Libdl", "Libglvnd_jll", "Pango_jll", "Wayland_jll", "xkbcommon_jll"]
git-tree-sha1 = "9bf7903af251d2050b467f76bdbe57ce541f7f4f"
registries = "General"
uuid = "1183f4f0-6f2a-5f1a-908b-139f9cdfea6f"
version = "0.2.2+0"

[[deps.libdrm_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libpciaccess_jll"]
git-tree-sha1 = "28e57478e8a160d346a19c28b3fffb9273bcc9c2"
registries = "General"
uuid = "8e53e030-5e6c-5a89-a30b-be5b7263a166"
version = "2.4.134+0"

[[deps.libevdev_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "56d643b57b188d30cccc25e331d416d3d358e557"
registries = "General"
uuid = "2db6ffa8-e38f-5e21-84af-90c45d0032cc"
version = "1.13.4+0"

[[deps.libfdk_aac_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "646634dd19587a56ee2f1199563ec056c5f228df"
registries = "General"
uuid = "f638f0a6-7fb0-5443-88ba-1cc74229b280"
version = "2.0.4+0"

[[deps.libinput_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "eudev_jll", "libevdev_jll", "mtdev_jll"]
git-tree-sha1 = "91d05d7f4a9f67205bd6cf395e488009fe85b499"
registries = "General"
uuid = "36db933b-70db-51c0-b978-0f229ee0e533"
version = "1.28.1+0"

[[deps.libpng_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Zlib_jll"]
git-tree-sha1 = "1fcd6cf05d23adab0b5ffc496d020537215751dc"
registries = "General"
uuid = "b53b4c65-9356-5827-b1ea-8c7a1a84506f"
version = "1.6.59+1"

[[deps.libva_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libX11_jll", "Xorg_libXext_jll", "Xorg_libXfixes_jll", "libdrm_jll"]
git-tree-sha1 = "21cbc8fc2ac0bb182ed461e556d9c062ae6a3164"
registries = "General"
uuid = "9a156e7d-b971-5f62-b2c9-67348b8fb97c"
version = "2.24.1+0"

[[deps.libvorbis_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Ogg_jll"]
git-tree-sha1 = "11e1772e7f3cc987e9d3de991dd4f6b2602663a5"
registries = "General"
uuid = "f27f6e37-5d2b-51aa-960f-b287f2bc3b7a"
version = "1.3.8+0"

[[deps.mtdev_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "b4d631fd51f2e9cdd93724ae25b2efc198b059b1"
registries = "General"
uuid = "009596ad-96f7-51b1-9f1b-5ce2d5e8a71e"
version = "1.1.7+0"

[[deps.nghttp2_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl"]
uuid = "8e850ede-7688-5339-a07c-302acd2aaf8d"
version = "1.67.1+0"

[[deps.p7zip_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl"]
uuid = "3f19e933-33d8-53b3-aaab-bd5110c3b7a0"
version = "17.8.2+0"

[[deps.x264_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "14cc7083fc6dff3cc44f2bc435ee96d06ed79aa7"
registries = "General"
uuid = "1270edf5-f2f9-52d2-97e9-ab00b5d0237a"
version = "10164.0.1+0"

[[deps.x265_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "e7b67590c14d487e734dcb925924c5dc43ec85f3"
registries = "General"
uuid = "dfaa095f-4041-5dcd-9319-2fabd8486b76"
version = "4.1.0+0"

[[deps.xkbcommon_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Xorg_libxcb_jll", "Xorg_xkeyboard_config_jll"]
git-tree-sha1 = "a1fc6507a40bf504527d0d4067d718f8e179b2b8"
registries = "General"
uuid = "d8fb68d0-12a3-5cfd-a85a-d49703b185fd"
version = "1.13.0+0"

[registries.General]
url = "https://github.com/JuliaRegistries/General.git"
uuid = "23338594-aafe-5451-b93e-139f81909106"
"""

# ╔═╡ Cell order:
# ╟─00000002-0002-0002-0002-000000000001
# ╟─00000002-0002-0002-0002-000000000085
# ╟─00000002-0002-0002-0002-000000000002
# ╟─00000002-0002-0002-0002-000000000074
# ╟─00000002-0002-0002-0002-000000000075
# ╟─00000002-0002-0002-0002-000000000084
# ╟─00000002-0002-0002-0002-000000000086
# ╟─00000002-0002-0002-0002-000000000062
# ╟─00000002-0002-0002-0002-000000000063
# ╟─00000002-0002-0002-0002-000000000087
# ╟─00000002-0002-0002-0002-000000000083
# ╟─00000002-0002-0002-0002-000000000064
# ╟─00000002-0002-0002-0002-000000000065
# ╟─00000002-0002-0002-0002-000000000072
# ╟─7ed37ea7-5801-4fdd-bbf5-f0ae8dac704b
# ╟─00000002-0002-0002-0002-000000000088
# ╟─00000002-0002-0002-0002-000000000066
# ╟─00000002-0002-0002-0002-000000000067
# ╟─00000002-0002-0002-0002-000000000089
# ╟─00000002-0002-0002-0002-000000000068
# ╟─00000002-0002-0002-0002-000000000090
# ╟─00000002-0002-0002-0002-000000000069
# ╟─00000002-0002-0002-0002-000000000076
# ╟─00000002-0002-0002-0002-000000000077
# ╟─00000002-0002-0002-0002-000000000003
# ╟─00000002-0002-0002-0002-000000000004
# ╟─00000002-0002-0002-0002-000000000078
# ╟─00000002-0002-0002-0002-000000000079
# ╟─00000002-0002-0002-0002-000000000080
# ╟─00000002-0002-0002-0002-000000000005
# ╟─00000002-0002-0002-0002-000000000006
# ╟─00000002-0002-0002-0002-000000000007
# ╟─00000002-0002-0002-0002-000000000009
# ╟─00000002-0002-0002-0002-000000000010
# ╟─00000002-0002-0002-0002-000000000008
# ╟─00000002-0002-0002-0002-000000000011
# ╟─00000002-0002-0002-0002-000000000012
# ╟─00000002-0002-0002-0002-000000000013
# ╟─00000002-0002-0002-0002-000000000014
# ╟─00000002-0002-0002-0002-000000000015
# ╟─00000002-0002-0002-0002-000000000016
# ╟─00000002-0002-0002-0002-000000000017
# ╟─00000002-0002-0002-0002-000000000018
# ╟─00000002-0002-0002-0002-000000000019
# ╟─00000002-0002-0002-0002-000000000020
# ╟─00000002-0002-0002-0002-000000000021
# ╟─00000002-0002-0002-0002-000000000022
# ╟─00000002-0002-0002-0002-000000000023
# ╟─00000002-0002-0002-0002-000000000024
# ╟─00000002-0002-0002-0002-000000000025
# ╟─00000002-0002-0002-0002-000000000026
# ╟─00000002-0002-0002-0002-000000000027
# ╟─00000002-0002-0002-0002-000000000028
# ╟─00000002-0002-0002-0002-000000000029
# ╟─00000002-0002-0002-0002-000000000030
# ╟─00000002-0002-0002-0002-000000000031
# ╟─00000002-0002-0002-0002-000000000032
# ╟─00000002-0002-0002-0002-000000000040
# ╟─00000002-0002-0002-0002-000000000041
# ╟─00000002-0002-0002-0002-000000000042
# ╟─00000002-0002-0002-0002-000000000043
# ╟─00000002-0002-0002-0002-000000000044
# ╟─00000002-0002-0002-0002-000000000045
# ╟─00000002-0002-0002-0002-000000000046
# ╟─00000002-0002-0002-0002-000000000047
# ╟─00000002-0002-0002-0002-000000000048
# ╟─00000002-0002-0002-0002-000000000049
# ╟─00000002-0002-0002-0002-000000000050
# ╟─00000002-0002-0002-0002-000000000051
# ╟─00000002-0002-0002-0002-000000000091
# ╟─4c85c2e9-5396-43d7-bea1-aed1414de316
# ╟─00000000-0000-0000-0000-000000000001
# ╟─00000000-0000-0000-0000-000000000002
