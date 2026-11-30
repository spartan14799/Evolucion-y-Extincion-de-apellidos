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

# ╔═╡ 68d49678-7984-59ef-9ed4-402bea7bcfbc
begin
    using Random, LinearAlgebra
    using Statistics: mean
    using Printf: @sprintf
    using Distributions: Binomial, Multinomial, pdf
    using PlutoUI
    import Plots

    # GR genera las figuras dentro de Pluto sin abrir ventanas adicionales.
    get!(ENV, "GKSwstype", "100")
    nothing
end

# ╔═╡ cc469b20-9772-53fd-adbb-c2e22c6e9038
md"""
# Evolución y extinción de apellidos con Wright–Fisher
## ¿Qué queda de una población cuando pasan muchas generaciones?

---

Rodríguez, Martínez, García y Gómez arrancan con 314, 241, 223 y 222 portadores en una población de mil personas. Imaginemos que cada nueva generación vuelve a tener mil personas. Si cada una elige con la misma probabilidad uno de los apellidos presentes, ¿cuánto tarda en desaparecer el primero? ¿Cambia la respuesta si cada apellido se transmite en proporción a su frecuencia, o si la abundancia inicial le da una ventaja adicional?

Al final de cada trayectoria quedará un solo apellido. Hay dos maneras de mirar ese desenlace. Podemos preguntar **qué apellido se fija**, contando todas las poblaciones que iniciaron el experimento. También podemos esperar hasta una generación lejana, quedarnos con las poblaciones donde **todavía coexisten varios apellidos** y preguntar cómo se reparten sus portadores. La distinción entre esas dos preguntas nos acompañará desde un ejemplo de tres personas hasta los diez apellidos de Colombia.

| Parte | Qué se puede explorar |
|:--|:--|
| **I. Fundamento teórico** | Construir el estado y la transición. Ver en cuatro estados cómo surgen la fijación y la cuasiestacionariedad. |
| **II. Análisis interactivo** | Seguir una trayectoria, medir retornos y visitas, y contrastar matrices y distribuciones con Monte Carlo para cuatro apellidos. |
| **III. Aplicación a Colombia** | Usar las incidencias observadas para comparar quién se fija y qué apellidos coexisten en distintas escalas de tiempo. |

Los controles actualizan las tablas y figuras. El código se puede desplegar en cada celda.
"""

# ╔═╡ a9c2d47b-732e-5969-8b4c-c0dd20ce3717
TableOfContents(title="Índice", indent=true, depth=4, aside=true)

# ╔═╡ be993199-433d-5f31-9556-481d76bf2ab4
html"""
<style>
    .markdown p, .markdown li { line-height: 1.55; }
    .wf-pair { display: grid; grid-template-columns: repeat(2, minmax(0, 1fr)); gap: .8rem; }
    .wf-pair figure { margin: 0; min-width: 0; }
    .wf-pair figcaption { font-weight: 700; margin: 0 0 .4rem; }
    .wf-scroll { overflow: auto; overscroll-behavior-x: contain; }
    .wf-scroll:focus-visible { outline: 2px solid #33775b; outline-offset: 2px; }
    .wf-scroll table { width: max-content; min-width: 100%; border-collapse: separate; border-spacing: 0; }
    .wf-scroll th, .wf-scroll td {
        box-sizing: border-box; padding: .28rem .55ch; white-space: nowrap;
        font: .8rem/1.4 var(--julia-mono-font-stack, monospace); text-align: right;
        font-variant-numeric: tabular-nums;
    }
    .wf-scroll th { font-weight: 700; }
    .wf-scroll th:first-child { position: sticky; left: 0; text-align: left; z-index: 1;
        background: var(--main-bg-color, Canvas); border-right: 1px solid var(--table-border-color, GrayText); }
    .wf-scroll thead th { border-bottom: 1px solid var(--table-border-color, GrayText); }
    .wf-scroll tbody tr:nth-child(even) { background: color-mix(in srgb, currentColor 4%, transparent); }
    .wf-scroll td.zero { opacity: .63; }
    .wf-scroll td.rare { font-weight: 700; }
    .wf-graph svg { width: 100%; height: auto; min-width: 690px; display: block; }
    @media (max-width: 850px) { .wf-pair { grid-template-columns: minmax(0, 1fr); } }
</style>
"""

# ╔═╡ e5edf91b-5497-5936-bffd-c69b73e2a693
begin
    function numero_wf(x; digitos=6, conservar_uno=false)
        ismissing(x) && return "—"
        isinf(x) && return "∞"
        isnan(x) && return "—"
        if conservar_uno && x isa Rational && 0 < 1 - x < 1//10^6
            return "1 − " * numero_wf(1 - x; digitos)
        end
        texto = @sprintf("%.*g", digitos, BigFloat(x))
        partes = split(texto, 'e')
        mantisa = replace(first(partes), '.' => ',', '-' => '−')
        length(partes) == 1 && return mantisa
        exponent = string(parse(Int, partes[2]))
        super = replace(exponent, '-' => '⁻', '0' => '⁰', '1' => '¹', '2' => '²',
            '3' => '³', '4' => '⁴', '5' => '⁵', '6' => '⁶', '7' => '⁷', '8' => '⁸', '9' => '⁹')
        return mantisa * " × 10" * super
    end

    function porcentaje_wf(x; digitos=2)
        ismissing(x) && return "—"
        return replace(@sprintf("%.*f", digitos, 100 * Float64(x)), '.' => ',') * " %"
    end
    etiqueta_estado(z) = "(" * join(z, ", ") * ")"
    etiqueta_soporte(s) = "S" * join(s)
    fec_wf(x) = ismissing(x) ? "Censura" : isinf(x) ? "∞" : numero_wf(x)

    function tabla_wf(encabezados, filas)
        linea(celdas) = "| " * join(celdas, " | ") * " |"
        alineacion = [":---"; fill("---:", length(encabezados) - 1)]
        contenido = [linea(encabezados), linea(alineacion)]
        append!(contenido, (linea(fila) for fila in filas))
        Markdown.parse(join(contenido, "\n"))
    end

    function wilson_wf(aciertos, B)
        p = aciertos / B
        z = 1.959963984540054
        d = 1 + z^2/B
        c = (p + z^2/(2B))/d
        r = z * sqrt(p*(1-p)/B + z^2/(4B^2))/d
        return (iszero(aciertos) ? 0.0 : c-r, aciertos == B ? 1.0 : c+r)
    end

    texto_ic_wf(x, B) = "[" * join(porcentaje_wf.(wilson_wf(x, B)), ", ") * "]"

    paleta_wf = ["#245987", "#177763", "#AD5D2B", "#874B82", "#806328",
        "#3C777D", "#724B42", "#527A37", "#515493", "#AA3E59"]
    fondo_wf = "#F6F9F7"
    nada_wf = "#64746C"
    nothing
end

# ╔═╡ 68309cf5-bd63-54dc-8fc8-32f27990d584
md"""
---

## Parte I. Fundamento teórico

### 1. ¿Cuál es el estado de la cadena?

!!! tip "Intuición"
    Una fotografía de la generación actual basta si indica **cuántas personas llevan cada apellido**. Si solo sabemos que Rodríguez y Martínez siguen presentes, todavía ignoramos si están empatados o si queda un solo portador de Martínez. Esa diferencia puede determinar lo que ocurre en la siguiente generación.

Fijemos ``N\geq1`` personas por generación y ``K\geq2`` apellidos posibles, con etiquetas ``A_1,\ldots,A_K``. Cada persona tiene una única categoría de apellido en el modelo. Las generaciones son discretas y se reemplazan por completo. Dados los conteos actuales, las ``N`` personas nuevas eligen su apellido de manera independiente, todas bajo la misma regla. La población es cerrada y los apellidos extintos quedan fuera de los sorteos.

El estado en la generación ``n`` es el vector ordenado ``\mathbf Z_n=(Z_{n,1},\ldots,Z_{n,K})``, y ``Z_{n,i}`` cuenta los portadores de ``A_i``. Cada componente puede ser cero, el total siempre es ``N`` y el orden conserva la identidad. Por ejemplo, para ``N=3`` y dos apellidos, los estados son ``(3,0),(2,1),(1,2),(0,3)``. Un empate en el número de apellidos presentes entre ``(2,1)`` y ``(1,2)`` oculta cuál es mayoritario.

#### 1.1 Espacio de estados y cardinalidad

```math
\mathcal E_{N,K}=\left\{\mathbf z\in\mathbb Z_{\geq0}^K:\sum_{i=1}^K z_i=N\right\},
\qquad
|\mathcal E_{N,K}|=\binom{N+K-1}{K-1}.
```

La fórmula cuenta las formas de separar ``N`` unidades con ``K-1`` divisores. Admitir divisores juntos o en un extremo permite conteos cero. Para cuatro apellidos y mil personas da ``\binom{1003}{3}=167\,668\,501`` composiciones. Desde un origen con todos los apellidos presentes, cualquiera de ellas tiene probabilidad positiva en un paso para ``\alpha`` finito.

| Qué registramos | Ejemplo desde ``(999,1,0,0)`` | Qué información conserva |
|:--|:--|:--|
| Conteos ``\mathbf Z_n`` | ``(999,1,0,0)`` | La abundancia y la identidad de cada apellido. |
| Frecuencias ``\mathbf Y_n=\mathbf Z_n/N`` | ``(0{,}999,0{,}001,0,0)`` | Los mismos conteos expresados como proporciones, pues ``N`` es fijo. |
| Soporte ``X_n=S(\mathbf Z_n)`` | ``\{A_1,A_2\}`` | La identidad de los apellidos que aún tienen portadores. |
| Riqueza ``L_n=\lvert X_n\rvert`` | ``2`` | El número de apellidos presentes. |

En los experimentos aplicados se fija ``\mathbf Z_0=\mathbf z_0``. El planteamiento reducido original permite también sortear la generación inicial asignando cada una de las ``N`` personas uniformemente entre los ``K`` apellidos. En ese caso ``\mathbf Z_0\sim\operatorname{Multinomial}(N,(1/K,\ldots,1/K))``.
"""

# ╔═╡ a56f1603-f316-5d80-80ac-125803d15d21
md"""
### 2. De una generación a la siguiente

Si ``S(\mathbf z)=\{A_i:z_i>0\}``, la regla de transmisión es

```math
p_i(\mathbf z;\alpha)=
\begin{cases}
z_i^\alpha\big/\sum_{j:z_j>0}z_j^\alpha, & z_i>0,\\
0, & z_i=0,
\end{cases}
\qquad
\mathbf Z_{n+1}\mid\mathbf Z_n=\mathbf z
\sim\operatorname{Multinomial}(N,\mathbf p(\mathbf z;\alpha)).
```

Para obtener una composición específica ``\mathbf w`` hay ``N!/\prod_i w_i!`` órdenes posibles de las asignaciones individuales. Cada orden tiene el mismo producto de probabilidades. Por eso, cuando ``S(\mathbf w)\subseteq S(\mathbf z)``,

```math
P_\alpha(\mathbf z,\mathbf w)
=\frac{N!}{\prod_{i=1}^K w_i!}\prod_{i:w_i>0}p_i(\mathbf z;\alpha)^{w_i}.
```

Las otras transiciones tienen probabilidad cero. La ley de ``\mathbf Z_{n+1}`` queda determinada por ``\mathbf Z_n``, sin consultar generaciones anteriores. Esa es la propiedad de Markov. Con ``N`` y ``\alpha`` fijos se usa la misma regla en cada paso, de modo que la cadena es homogénea.

#### 2.1 ¿Qué cambia con el exponente?

Para dos apellidos activos, ``p_i/p_j=(z_i/z_j)^\alpha``. Si uno tiene ocho veces los portadores del otro, las probabilidades son iguales con ``\alpha=0``, su razón vale ``\sqrt{8}`` con ``\alpha=0{,}5``, ``8`` con ``\alpha=1`` y ``64`` con ``\alpha=2``.

| Exponente | Efecto sobre la transmisión |
|:--|:--|
| ``\alpha=0`` | Todos los apellidos presentes se transmiten con probabilidad ``1/\lvert S\rvert``. |
| ``0<\alpha<1`` | Comprime las diferencias relativas de abundancia. El apellido raro gana peso respecto al caso neutral. |
| ``\alpha=1`` | La probabilidad es la frecuencia ``z_i/N``. Es el Wright–Fisher neutral. |
| ``\alpha>1`` | Amplifica las diferencias relativas a favor de los apellidos abundantes. |
| ``\alpha\to\infty`` | La probabilidad se concentra en los conteos máximos, repartida entre ellos si hay empate. |

En cada paso, ``\mathbb E[Z_{n+1,i}/N\mid\mathbf Z_n=\mathbf z]=p_i(\mathbf z;\alpha)``. Esa esperanza describe el centro del sorteo. La trayectoria real fluctúa alrededor de ese valor. Con ``\alpha=1`` la frecuencia es una martingala y esas fluctuaciones constituyen la **deriva neutral**.
"""

# ╔═╡ aba2cb0d-b633-5b0e-894d-ef7f769d2230
md"""
### 3. Comunicación, período y fijación

La cadena puede pasar de cualquier composición ``\mathbf z`` a ``\mathbf w`` en un paso si todos los apellidos de ``\mathbf w`` están presentes en ``\mathbf z``. En consecuencia, dos composiciones se comunican exactamente cuando comparten el mismo soporte. Para un conjunto ``S`` con ``k`` apellidos, esa clase contiene ``\binom{N-1}{k-1}`` vectores, porque cada uno de los ``k`` conteos debe ser positivo. Con ``N=1000`` y ``K=4`` existen 15 clases, muchas de ellas con múltiples composiciones.

La cadena es **reducible** porque tiene varias clases. Todos los estados tienen **período uno**, pues repetir exactamente la composición tiene probabilidad positiva. Un estado con un único apellido es el vértice ``N\mathbf e_i``. Desde allí la generación siguiente repite el mismo estado con probabilidad uno, por lo que el vértice es **absorbente y recurrente positivo**.

Todos los demás estados son **transitorios**. Desde cualquier composición, algún apellido tiene probabilidad de transmisión de al menos ``1/K``. Que las ``N`` personas elijan ese apellido tiene probabilidad de al menos ``K^{-N}``. Al aplicar esta cota en cada paso anterior a la fijación, el tiempo ``T_F`` queda dominado en cola por una geométrica de parámetro ``K^{-N}``. Por tanto, la fijación sucede casi seguramente y ``\mathbb E[T_F]`` es finita. Esa cota demuestra el resultado y deja abierta la escala de tiempo, que puede ser enorme.

!!! tip "Extinción y fijación"
    Hay extinción cuando un conteo llega a cero. La **primera extinción** es ``T_E=\inf\{n\geq1:L_n<L_0\}``. La **fijación** es ``T_F=\inf\{n\geq0:L_n=1\}``. Desde cuatro apellidos, perder el primero y quedarse con un único apellido suelen ser sucesos separados por muchas generaciones.

Una consecuencia de esta clasificación es que podemos calcular quién termina como único apellido y, por separado, estudiar las poblaciones que aún conservan diversidad.
"""

# ╔═╡ 3f438eab-e3c7-5dc8-b93c-b7ab8c590bdf
md"""
### 4. ¿Cuándo basta con guardar el conjunto?

El criterio de **agrupabilidad** de Kemeny y Snell pide que, desde cualquier par de composiciones con un mismo soporte ``S``, la probabilidad total de pasar al grupo con soporte ``T`` sea la misma. Con ``\alpha=0``, todos los vectores del grupo tienen idénticas probabilidades de transmisión. Sumemos las transiciones multinomiales hacia las composiciones que ocupan justamente ``T``. Si ``k=|S|``, ``j=|T|`` y ``\varnothing\neq T\subseteq S``, resulta

```math
\begin{aligned}
q(k,j)
&=\frac{1}{k^N}
\sum_{\substack{m_1+\cdots+m_j=N\\m_1,\ldots,m_j\geq1}}
  \frac{N!}{m_1!\cdots m_j!}
=\frac{\operatorname{Sob}(N,j)}{k^N},\\
\operatorname{Sob}(N,j)
&=\sum_{\ell=0}^{j}(-1)^\ell\binom j\ell(j-\ell)^N.
\end{aligned}
```

La última suma se obtiene por inclusión y exclusión. Se empieza con todas las asignaciones a ``j`` apellidos, se quitan las que omiten uno y se restituyen las excluidas dos veces, hasta contar solo las que ocupan todos los apellidos de ``T``. Así, ``P_0^X(S,T)=q(k,j)`` para un **conjunto específico**. Para el número de supervivientes se multiplica por ``\binom{k}{j}``. Con una generación inicial uniforme aleatoria, la probabilidad de empezar en un conjunto específico ``T`` es ``q(K,|T|)``.

El espacio de ``X_n`` tiene ``\sum_{j=1}^{\min(N,K)}\binom Kj`` estados. En el caso ``N=1000,\ K=4`` son 15 soportes, y la riqueza ``L_n`` admite cuatro estados. Cuando ``\alpha>0`` y ``N\geq3``, el soporte por sí solo pierde información relevante. Desde ``(N-1,1)`` y ``(1,N-1)`` la probabilidad de pasar a ``(N,0)`` es ``p_1^N`` y toma valores distintos para cualquier ``\alpha>0``. El ejemplo se extiende a más apellidos agregando conteos cero. Si ``N\leq2``, cada soporte identifica una única composición y la proyección es trivial.

En la población de mil personas, ``(999,1,0,0)`` y ``(500,500,0,0)`` comparten soporte. Con ``\alpha=1``, la probabilidad de fijar el primer apellido en el próximo paso es aproximadamente ``0{,}368`` desde el primer vector y ``2^{-1000}`` desde el segundo. Esa diferencia explica por qué, en el panel de simulación, conservamos los conteos al trabajar con exponentes positivos.

!!! tip "Tres escalas para la misma población"
    Con ``\alpha=0`` podemos estudiar los tiempos de pérdida y el apellido ganador en la cadena de 15 soportes. Si interesa saber cuántos Rodríguez había en una fecha, necesitamos los conteos. La reducción depende de la pregunta que queremos responder.
"""

# ╔═╡ ecbe051b-2ce0-5d98-b098-4fa4fe9fb391
md"""
### 5. Cómo medir regresos, visitas y absorción

Ordenamos primero los estados transitorios ``\mathcal T`` y luego los vértices. El bloque ``Q_\alpha`` contiene las transiciones entre transitorios y ``B_\alpha`` recoge las transiciones en un paso a los vértices.

```math
P_\alpha=\begin{pmatrix}Q_\alpha&B_\alpha\\0&I\end{pmatrix},
\qquad
\mathsf N_\alpha=(I-Q_\alpha)^{-1}=\sum_{n\geq0}Q_\alpha^n.
```

#### 5.1 Tiempo positivo y probabilidad de retornar

Desde ``s_i``, el primer tiempo **positivo** de visita a ``s_j`` es ``T_j^+=\inf\{n\geq1:\mathbf Z_n=s_j\}``. Si ``i=j``, mide el primer retorno. Un bucle cuenta en la generación 1. La distribución tiene términos ``f_{ij}^{(n)}=\mathbb P_i(T_j^+=n)`` y puede tener masa en infinito. Escribimos ``F_{ij}=\mathbb P_i(T_j^+<\infty)``.

Para el cálculo exacto, sea ``D_j`` la identidad con un cero en la diagonal en la posición ``j``. Después de cada paso previo al último, ``D_j`` retira las trayectorias que ya llegaron al destino. Así, la probabilidad de que el paso ``n`` sea el primero es

```math
f_{ij}^{(n)}=\big[(P_\alpha D_j)^{n-1}P_\alpha\big]_{ij},
\qquad n\geq1.
```

En general, salir de un vector y luego regresar es posible mientras se conserve el soporte. En la cadena reducida, cambiar de soporte supone haber perdido un apellido. Por eso, para un origen ``S`` en esa cadena, el retorno ocurre en la generación 1 con probabilidad ``q(|S|,|S|)``, o queda para siempre sin ocurrir.

#### 5.2 La observación de una réplica y las dos matrices de ocupación

```math
R_{ij}=\sum_{n=1}^\infty\mathbf1_{\{\mathbf Z_n=s_j\}},\qquad
G_{ij}=\mathbb E_i[R_{ij}],\qquad
G_{\mathcal T,\mathcal T}=\mathsf N_\alpha-I.
```

``R_{ij}`` es un conteo aleatorio en una trayectoria iniciada en ``s_i``. ``G_{ij}`` es el promedio teórico de esos conteos. La matriz fundamental incluye, además, la visita de la generación 0 y tiene filas y columnas únicamente transitorias. Si ``s_j`` es absorbente y se alcanza, la cadena se queda allí y aporta infinitas visitas. Su entrada de ``G`` es ``\infty`` si la llegada tiene probabilidad positiva y cero si el destino es inaccesible.

Para un destino transitorio, la propiedad fuerte de Markov permite separar la primera llegada de los retornos que la siguen. Dado que se llegó, el conteo positivo es geométrico de parámetro ``1-F_{jj}``. En particular,

```math
\mathbb P_i(R_{ij}=0)=1-F_{ij},\quad
\mathbb P_i(R_{ij}=m)=F_{ij}(1-F_{jj})F_{jj}^{\,m-1}\quad(m\geq1),
\qquad
G_{ij}=\frac{F_{ij}}{1-F_{jj}}.
```

#### 5.3 Recurrencia y tiempo de fijación

El tiempo medio de recurrencia es ``M_{ii}=\mathbb E_i[T_i^+]``. En un vértice vale ``1``. En un transitorio vale ``\infty`` porque existe probabilidad positiva de que el retorno nunca ocurra. Entre quienes sí regresan, la media ``\mathbb E_i[T_i^+\mid T_i^+<\infty]`` es finita y responde a otra pregunta.

Por su parte, la matriz de probabilidades de fijación y el vector de tiempos medios de fijación se obtienen como

```math
H_\alpha=\mathsf N_\alpha B_\alpha,\qquad
\mathbf t_\alpha=\mathsf N_\alpha\mathbf1.
```

Una trayectoria que se fija en ``t`` aporta ``t`` observaciones transitorias contando la generación 0. En ``\alpha=0`` la simetría da a cada apellido inicialmente presente probabilidad de fijación ``1/|S(\mathbf z_0)|``. En ``\alpha=1`` la frecuencia es una martingala acotada y su valor final es el indicador de fijación, por lo que esa probabilidad es ``z_{0,i}/N``.
"""

# ╔═╡ fdd82dea-d4db-4dc0-b837-5512faf37d6b
md"""
### 6. ¿A qué distribución se acerca la población?

!!! tip "Dos maneras de contar las mismas trayectorias"
    Pensemos en mil poblaciones observadas en la generación ``n``. Para conocer la ley de ``\mathbf Z_n`` usamos las mil. Para saber cómo se reparte la diversidad que aún queda, retiramos las que ya llegaron a un único apellido y volvemos a calcular proporciones entre las que quedan. El denominador de la segunda pregunta disminuye con el tiempo.

#### 6.1 La ley estacionaria y el apellido que se fija

Escribimos las distribuciones como vectores fila. Una ley ``\pi`` es **estacionaria** si ``\pi P_\alpha=\pi``. Una población que empieza en el vértice ``v_i=N\mathbf e_i`` permanece allí. Además, como ``Q_\alpha^n\to0``, la masa transitoria de una ley estacionaria satisface ``\pi_{\mathcal T}=\pi_{\mathcal T}Q_\alpha^n\to0``. La primera expresión reúne **todas** las leyes estacionarias. La segunda identifica el límite que selecciona una composición inicial fija.

```math
\pi=\sum_{i=1}^K w_i\,\delta_{v_i},\quad w_i\ge0,\quad\sum_i w_i=1,
\qquad
\lim_{n\to\infty}\mathbb P_{\mathbf z_0}(\mathbf Z_n\in\cdot)
=\sum_{i=1}^K\mathbb P_{\mathbf z_0}(\mathbf Z_{T_F}=v_i)\,\delta_{v_i}.
```

Los pesos de la derecha son la fila de ``H_\alpha`` correspondiente al origen transitorio. Si partimos de un vértice, su peso es uno. Por ejemplo, una mezcla con peso ``1/4`` en cada uno de cuatro vértices significa que, al repetir el experimento, cada apellido gana una cuarta parte de las veces en el límite. En cada trayectoria individual el único apellido fijado tiene el cien por ciento de los portadores.

#### 6.2 La ley entre quienes siguen en coexistencia

Supongamos ``N\ge 2`` y sea ``\mu`` una ley inicial sobre los estados transitorios. La probabilidad de **seguir con dos o más apellidos** después de ``n`` generaciones y la distribución entre quienes siguen son, respectivamente,

```math
s_n=\mathbb P_\mu(T_F>n)=\mu Q_\alpha^n\mathbf1,\qquad
\eta_n=\mathcal L_\mu(\mathbf Z_n\mid T_F>n)=\frac{\mu Q_\alpha^n}{s_n}.
```

Una ley ``\nu`` es **cuasiestacionaria** si al iniciar la población con ella, pasar una generación y condicionar a la coexistencia se recupera la misma ley. Equivale a

```math
\nu Q_\alpha=\lambda\nu,\qquad
\nu\mathbf1=1,\quad \nu\ge0,\qquad
\lambda=\mathbb P_\nu(T_F>1)\in(0,1).
```

La distribución de las poblaciones supervivientes se conserva, aunque cada generación se fija una fracción ``1-\lambda`` de las que seguían. Por iteración, ``\mathbb P_\nu(T_F>n)=\lambda^n`` y ``\mathbb E_\nu[T_F]=1/(1-\lambda)``. Esta media empieza **en el régimen cuasiestacionario**. Desde la composición inicial observada, el tiempo medio es la correspondiente entrada de ``\mathsf N_\alpha\mathbf1``.

Un límite de ``\eta_n``, cuando existe, es cuasiestacionario. Un corte finito da una fotografía de los supervivientes y su composición puede seguir cambiando. Como ``Q_\alpha`` puede ser reducible, varios grupos de estados pueden sostener leyes cuasiestacionarias distintas. [Darroch y Seneta (1965)](https://doi.org/10.2307/3211876)

La elección del evento de supervivencia importa. Roitershtein y colaboradores restringen su matriz al **interior del símplex** para estudiar cuánto se mantienen **todos** los tipos. En este cuaderno una población con dos de sus diez apellidos originales todavía cuenta como superviviente. La pregunta del artículo corresponde en nuestra notación a ``T_E>n``, y la de esta sección a ``T_F>n``. [Roitershtein et al. (2023), ecuaciones 41–43](https://pmc.ncbi.nlm.nih.gov/articles/PMC10586398/)
"""

# ╔═╡ 06c34055-7a00-5429-bb5d-7218abef57b9
md"""
### 7. Un ejemplo que cabe en una hoja

Con dos apellidos y tres personas, ponemos los estados en el orden ``(2,1),(1,2),(3,0),(0,3)``. Desde ``(2,1)``, el primer apellido se transmite con probabilidad ``u=2^\alpha/(2^\alpha+1)`` y el segundo con ``v=1-u``. Hay tres formas de obtener dos portadores del primero y uno del segundo. De ahí sale la entrada ``3u^2v`` de la primera fila.

```math
P_\alpha=\begin{pmatrix}
3u^2v&3uv^2&u^3&v^3\\
3uv^2&3u^2v&v^3&u^3\\
0&0&1&0\\
0&0&0&1
\end{pmatrix}.
```

| ``\alpha`` | Fijación en el primer apellido desde ``(2,1)`` | Tiempo medio de fijación | Probabilidad eventual de volver a ``(2,1)`` |
|:--|--:|--:|--:|
| ``0`` | ``1/2`` | ``4`` | ``3/5`` |
| ``1`` | ``2/3`` | ``3`` | ``8/15`` |
| ``2`` | ``76/89`` | ``25/13`` | ``768/1925`` |

**Exponente del ejemplo** $(@bind alfa_mini Select([0 => "0 · Uniforme", 1 => "1 · Neutral", 2 => "2 · Superlineal"]; default=1))
"""

# ╔═╡ 4dbc66cc-2f57-5224-9ba2-76ce0f2018eb
mini_wf = let a = alfa_mini
    u = big(2)^a // (big(2)^a + 1)
    v = 1-u
    P = [3u^2*v 3u*v^2 u^3 v^3;
         3u*v^2 3u^2*v v^3 u^3;
         0 0 1 0;
         0 0 0 1]
    identidad = Matrix{Rational{BigInt}}(I, 2, 2)
    fundamental = (identidad - P[1:2, 1:2]) \ identidad
    G = fundamental - identidad
    fijacion = fundamental * P[1:2, 3:4]
    (; P, fundamental, G, fijacion, lambda=3u*v)
end;

# ╔═╡ f953a783-990f-4932-a697-30c0ee2eb1ce
let (; P, fundamental, G, fijacion) = mini_wf
    nombres = ["(2,1)", "(1,2)", "(3,0)", "(0,3)"]
    tabla_P = tabla_wf(["Origen"; nombres], [(nombres[i], numero_wf.(P[i,:])...) for i in 1:4])
    tabla_dos = tabla_wf(["Origen → destino", "G", "Fundamental", "F (llegada positiva)"],
        [(nombres[i] * " → " * nombres[j], numero_wf(G[i,j]), numero_wf(fundamental[i,j]),
          numero_wf(G[i,j]/fundamental[j,j])) for i in 1:2 for j in 1:2])
    probabilidad = porcentaje_wf(fijacion[1,1])
    media = numero_wf(sum(fundamental[1,:]))
    inmediato = porcentaje_wf(P[1,1])
    eventual = porcentaje_wf(G[1,1]/fundamental[1,1])
    partida, alternativo = nombres[1:2]
    lectura = Markdown.parse("""
    Desde $partida, la probabilidad de fijarse en el primer apellido es **$probabilidad** y el tiempo medio de fijación es **$media generaciones**. La probabilidad de regresar en el primer paso es **$inmediato** y la de regresar alguna vez es **$eventual**. La segunda incluye trayectorias que pasan por $alternativo antes de regresar.
    """)
    Markdown.MD(Any[md"**Transición en una generación**", tabla_P,
        md"**Visitas y retornos entre las dos composiciones transitorias**", tabla_dos, lectura])
end

# ╔═╡ 41946f85-2745-43cd-ae73-cd4a175efdcd
md"""
#### 7.1 Seguir a todas las poblaciones o solo a las que coexisten

Partimos de ``(2,1)``. Mueve el control una generación a la vez. En la primera columna de probabilidades va apareciendo masa en los vértices. Para construir la columna condicionada, conserva las dos primeras filas y divide por la suma de ambas. Las columnas de límite permiten anticipar hacia dónde va cada reparto.

**Generación observada** $(@bind n_mini_wf Slider(0:24; default=3, show_value=true))
"""

# ╔═╡ af0f3c05-9625-4165-8077-c0dd6fee4297
let (; P, fijacion, lambda) = mini_wf, n = n_mini_wf
    masa = (P^n)[1,:]
    supervivencia = sum(masa[1:2])
    limite = [0; 0; fijacion[1,:]]
    nombres = ["(2,1)", "(1,2)", "(3,0)", "(0,3)"]
    quedan = porcentaje_wf(supervivencia; digitos=4)
    unpaso = porcentaje_wf(lambda)
    tabla = tabla_wf(["Estado", "Todas, gen. $n", "Límite de todas", "Coexisten, gen. $n", "Límite condicionado"],
        [(nombres[j], porcentaje_wf(masa[j]), porcentaje_wf(limite[j]),
          j<=2 ? porcentaje_wf(masa[j]/supervivencia) : "—", j<=2 ? "50 %" : "—") for j in 1:4])
    lectura = Markdown.parse("""
    En la generación **$n** sigue en coexistencia el **$quedan** de las poblaciones en la teoría. Las dos filas transitorias de ``Q_\\alpha`` suman lo mismo. La probabilidad de seguir una generación más es ``\\lambda=3uv``, que aquí vale **$unpaso**. Por eso la supervivencia es exactamente ``\\lambda^n``. Entre supervivientes, el reparto se acerca a mitad y mitad entre ``(2,1)`` y ``(1,2)``. Por simetría, esa mezcla ya se reproduce a sí misma después de un paso condicionado.
    """)
    Markdown.MD(Any[tabla, lectura])
end

# ╔═╡ f3e8b3bb-7ec3-530d-bb74-56988dd199ad
md"""
---

## Parte II. Análisis interactivo

### 1. Simular una trayectoria generación por generación

La matriz de transición describe todas las posibilidades. Para producir una trayectoria basta con un sorteo desde el estado actual. Por ejemplo, desde ``(2,1)`` y bajo neutralidad sorteamos tres apellidos independientes con probabilidades ``(2/3,1/3)``. Si salen primero, segundo y segundo, el estado pasa a ``(1,2)``. En el próximo sorteo las probabilidades serán ``(1/3,2/3)``. Las tres funciones siguientes repiten exactamente esa operación con cualquier tamaño de población.

| Función | Qué hace |
|:--|:--|
| `probabilidades_activas!` | Calcula las probabilidades de los apellidos vivos. Para exponentes distintos de cero y uno, divide los conteos por el máximo antes de elevarlos a ``\alpha``. El factor común desaparece al normalizar. |
| `paso_wf!` | Dadas las probabilidades, genera ``N`` conteos totales con un sorteo multinomial y retira los índices que pasan a cero. |
| `recorrer_conteos_wf` | Alterna dos vectores, el actual y el siguiente, y avisa a un observador cada vez que hay una nueva composición. Registra la primera pérdida y se detiene en la fijación o en el horizonte. |

La opción `:uniformes` muestra la construcción equivalente. Se divide ``[0,1)`` en intervalos de longitudes ``p_i`` y se genera una uniforme por persona. Cada intervalo que recibe una uniforme suma un portador. La multinomial directa produce los mismos conteos en ley, con menos trabajo para una población grande.

Cuando el objetivo es dibujar una trayectoria, `simular_wf` guarda los estados en una matriz de ``K`` filas y ``H+1`` columnas. La columna ``n+1`` corresponde a la generación ``n``. Si se llega a un vértice antes de ``H``, se rellenan las columnas restantes con ese mismo estado.
"""

# ╔═╡ 196cb281-d81b-5e8f-81cc-289dc1427c7a
begin
    function probabilidades_activas!(p, conteos, N, alpha)
        resize!(p, length(conteos))
        if iszero(alpha)
            fill!(p, 1 / length(conteos))
        elseif isone(alpha)
            p .= conteos ./ N
        else
            p .= (conteos ./ maximum(conteos)) .^ alpha
            p ./= sum(p)
        end
        return p
    end

    function paso_wf!(siguiente, actual, activos, p, N, alpha, metodo, rng)
        fill!(siguiente, 0)
        probabilidades_activas!(p, view(actual, activos), N, alpha)
        destino = view(siguiente, activos)
        if metodo === :multinomial
            rand!(rng, Multinomial(N, p), destino)
        else
            acumuladas = cumsum(p)
            acumuladas ./= last(acumuladas)
            for _ in 1:N
                indice = searchsortedlast(acumuladas, rand(rng)) + 1
                destino[indice] += 1
            end
        end
        filter!(i -> siguiente[i] > 0, activos)
        return siguiente
    end

    """Recorre hasta el horizonte o la fijación y entrega cada estado al observador."""
    function recorrer_conteos_wf(observar, z0, alpha, horizonte, rng, metodo=:multinomial)
        all(>=(0), z0) || throw(ArgumentError("Los conteos iniciales deben ser no negativos."))
        isfinite(alpha) && alpha >= 0 || throw(ArgumentError("α debe ser finito y no negativo."))
        isnothing(horizonte) || horizonte >= 0 || throw(ArgumentError("El horizonte debe ser no negativo."))
        metodo in (:multinomial, :uniformes) || throw(ArgumentError("Método de conteos desconocido."))
        N = sum(z0)
        N > 0 || throw(ArgumentError("La población debe ser positiva."))

        actual = collect(Int, z0)
        siguiente = similar(actual)
        activos = findall(>(0), actual)
        k0 = length(activos)
        p = Float64[]
        t = 0
        extincion = missing
        observar(t, actual, activos)
        while length(activos) > 1 && (isnothing(horizonte) || t < horizonte)
            paso_wf!(siguiente, actual, activos, p, N, alpha, metodo, rng)
            actual, siguiente = siguiente, actual
            t += 1
            if ismissing(extincion) && length(activos) < k0
                extincion = t
            end
            observar(t, actual, activos)
        end
        fijacion = length(activos) == 1 ? t : missing
        ganador = length(activos) == 1 ? only(activos) : missing
        return (; actual, activos, t, extincion, fijacion, ganador)
    end

    function simular_wf(z0, alpha, H; rng, metodo=:multinomial)
        trayectoria = Matrix{Int}(undef, length(z0), H+1)
        observar(n, z, _) = (trayectoria[:, n+1] .= z)
        eventos = recorrer_conteos_wf(observar, z0, alpha, H, rng, metodo)
        for n in (eventos.t+1):H
            trayectoria[:, n+1] .= eventos.actual
        end
        return (; trayectoria, eventos)
    end
    nothing
end

# ╔═╡ af021a10-65f9-5183-b374-e209dad208e5
begin
    datos_colombia_wf = [
        ("Rodríguez", 903289), ("Martínez", 691617), ("García", 641560),
        ("Gómez", 637104), ("López", 635034), ("González", 591384),
        ("Hernández", 576804), ("Sánchez", 560923), ("Pérez", 535053), ("Ramírez", 504013),
    ]
    apellidos10_wf = first.(datos_colombia_wf)
    z_colombia_wf = last.(datos_colombia_wf)
    apellidos4_wf = apellidos10_wf[1:4]

    function restos_mayores_wf(conteos, N)
        productos = N .* conteos
        total = sum(conteos)
        bases = div.(productos, total)
        orden = sortperm(rem.(productos, total); rev=true)
        bases[orden[1:(N-sum(bases))]] .+= 1
        return bases
    end

    z_cuatro_wf = restos_mayores_wf(z_colombia_wf[1:4], 1000)
    origenes_wf = [z_cuatro_wf, [250,250,250,250], [999,1,0,0], [998,2,0,0], [1000,0,0,0]]
    ids_origen_wf = ["I", "U", "B", "C", "A"]
    opciones_origen_wf = [i => ids_origen_wf[i] * " · " * etiqueta_estado(z) for (i,z) in pairs(origenes_wf)]
    exponentes_wf = [0.0, 0.5, 0.99, 1.0, 1.01, 1.1, 1.5]
    opciones_alpha_wf = [a => numero_wf(a) for a in exponentes_wf]
    cortes_colombia_wf = [25, 100, 500, 2000]
    nothing
end

# ╔═╡ 20d749f1-8682-51ee-b2da-60476e866d50
md"""
#### 1.1 Panel de control

Cambia el exponente manteniendo el origen y la semilla. Al comparar ``0{,}99``, ``1`` y ``1{,}01``, fíjate primero en lo que ocurre en pocas generaciones y luego en cuánto tarda en perderse un apellido.

**Composición inicial** $(@bind origen_lab Select(opciones_origen_wf; default=1))

**Exponente ``\alpha``** $(@bind alfa_lab Select(opciones_alpha_wf; default=1.0))

**Horizonte en generaciones** $(@bind H_lab Select([50, 100, 250, 500, 1000, 2000]; default=1000))

**Semilla de la trayectoria** $(@bind semilla_lab NumberField(1:999999; default=2026))

**Método de muestreo** $(@bind metodo_lab Select([:multinomial => "Multinomial directa", :uniformes => "Una uniforme por persona"]; default=:multinomial))
"""

# ╔═╡ 7b131608-d0f9-5bc4-b3ae-6ccb33fc47c5
trayectoria_lab = simular_wf(origenes_wf[origen_lab], alfa_lab, H_lab;
    rng=MersenneTwister(semilla_lab), metodo=metodo_lab);

# ╔═╡ 13f5455f-38c5-51e3-9d09-026379101990
let z = origenes_wf[origen_lab]
    activos = findall(>(0), z)
    p = zeros(Float64, length(z))
    p[activos] = probabilidades_activas!(Float64[], z[activos], sum(z), alfa_lab)
    tabla_wf(["Apellido", "Portadores en la generación 0", "Probabilidad de transmisión", "Conteo esperado en la generación 1"],
        [(apellidos4_wf[i], z[i], porcentaje_wf(p[i]), numero_wf(sum(z)*p[i])) for i in eachindex(z)])
end

# ╔═╡ 6972cd73-eef7-5998-9c44-0befcb4a8884
let Z = trayectoria_lab.trayectoria, e = trayectoria_lab.eventos
    generaciones = 0:H_lab
    p = Plots.plot(; xlabel="Generación", ylabel="Frecuencia (%)", ylims=(0,102),
        title="Una trayectoria desde " * etiqueta_estado(origenes_wf[origen_lab]),
        legend=:outertop, linewidth=2, size=(790,390), background_color_inside=fondo_wf,
        fmt=:svg)
    for i in eachindex(apellidos4_wf)
        Plots.plot!(p, generaciones, 100 .* Z[i,:] ./ sum(origenes_wf[origen_lab]);
            color=paleta_wf[i], label=apellidos4_wf[i])
    end
    ismissing(e.extincion) || Plots.vline!(p, [e.extincion]; color="#66736C",
        linestyle=:dash, label="Primera pérdida")
    ismissing(e.fijacion) || Plots.vline!(p, [e.fijacion]; color="#273B32",
        linestyle=:dot, label="Fijación")
    p
end

# ╔═╡ 60df8e79-4bec-51a7-a359-ced12b1cab24
let e = trayectoria_lab.eventos
    texto(x) = ismissing(x) ? "Sin observar hasta la generación $(H_lab)" : string(x)
    ganador = ismissing(e.ganador) ? "Pendiente al cierre" : apellidos4_wf[e.ganador]
    vivos_iniciales = count(>(0), origenes_wf[origen_lab])
    primera = vivos_iniciales==1 ? "Origen ya fijado" : texto(e.extincion)
    perdidos = vivos_iniciales - length(e.activos)
    tabla_wf(["Primera pérdida", "Fijación", "Apellido fijado", "Apellidos perdidos al cierre"],
        [(primera, texto(e.fijacion), ganador, perdidos)])
end

# ╔═╡ 15194524-c30f-5990-a365-7bab48b519ec
md"""
### 2. Repetir el experimento con Monte Carlo

Una trayectoria cuenta lo que ocurrió en una réplica. Para estimar una probabilidad fijamos el mismo origen, repetimos los sorteos con flujos pseudoaleatorios separados y contamos en cuántas réplicas ocurrió el evento. `lote_conteos_wf` reutiliza el recorrido anterior. Conserva, por réplica, los eventos y las mediciones solicitadas.

`correr_replicas_wf!` reparte las réplicas entre los hilos disponibles con `Threads.@threads`. Cada réplica tiene su generador y escribe en su propia fila. En Julia 1.12, `jump_128!` asigna subflujos de `Xoshiro` separados por ``2^{128}`` avances. La semilla del lote y el índice de réplica determinan el flujo. El orden de ejecución de los hilos puede variar y la muestra se conserva en el mismo entorno. `paralelo=false` permite hacer la comparación secuencial.

Con un horizonte ``H``, la proporción de fijaciones de ``A_i`` estima ``\mathbb P(T_F\leq H,\ \text{ganador}=i)`` y el tiempo promedio registra ``\min(T_F,H)``. El denominador de la proporción incluye **todas** las réplicas. Si se sigue cada una hasta fijación, la proporción estima la probabilidad eventual de ganar.

#### 2.1 Qué se guarda en cada fila

- **Primer tiempo positivo.** El observador anota la primera generación ``n\geq1`` con el vector destino. Al terminar, una llegada sin observar queda en `missing` si sigue siendo posible y en `Inf` si se perdió un apellido necesario. El histograma distingue los tiempos finitos de estas dos categorías.
- **Probabilidad de retorno o llegada.** Se divide el número de primeros tiempos observados entre el total de réplicas. Con horizonte ``H`` estima ``F_{ij}^{[H]}=\mathbb P_i(T_j^+\leq H)``. El intervalo de Wilson del 95 % mide la incertidumbre de esa proporción.
- **Visitas ``R`` y promedio ``G``.** La fila de cada réplica contiene el número de apariciones de cada destino desde la generación 1. Se estima ``G_{ij}`` con la media de los ``B`` conteos de la columna. Una fijación en ``t\geq1`` aporta ``H-t+1`` visitas al vértice hasta ``H``. En tiempo infinito aporta ``\infty``.
- **Fundamental ``\mathsf N`` y recurrencia ``M_{ii}``.** Para pares transitorios, se suma uno al promedio de visitas cuando origen y destino coinciden. Con una ventana finita se estima ``\sum_{n=0}^{H}(Q_\alpha^n)_{ij}``. Para estimar la fundamental completa se cuentan todas las visitas hasta fijación. La clasificación teórica da ``M_{ii}=\infty`` en transitorios y ``M_{ii}=1`` en absorbentes.

El mismo cálculo sirve para cualquier par de composiciones que decidamos vigilar. Las trayectorias pueden pasar por composiciones que no estén en la lista y visitarlas después. Al partir de ``B=(999,1,0,0)``, por ejemplo, se puede pasar por ``C=(998,2,0,0)`` antes de volver a ``B``.

!!! tip "La media depende de a quién contamos"
    Si solo se promedian las réplicas que volvieron hasta ``H``, el resultado estima ``\mathbb E_i[T_i^+\mid T_i^+\leq H]``. Una media finita entre quienes volvieron es compatible con ``M_{ii}=\infty``.
"""

# ╔═╡ 9b4e4dc8-b0c1-5133-b524-f42d1f79102f
begin
    function correr_replicas_wf!(hacer!, B, semilla, paralelo)
        if isdefined(Random, :jump_128!)
            maestro = Xoshiro(semilla)
            flujos = Vector{typeof(maestro)}(undef, B)
            for b in eachindex(flujos)
                flujos[b] = copy(maestro)
                Random.jump_128!(maestro)
            end
            flujo = b -> flujos[b]
        else
            prefijo = big(semilla) << 64
            flujo = b -> MersenneTwister(prefijo + (b-1))
        end
        if paralelo && Threads.nthreads() > 1
            Threads.@threads for b in 1:B
                hacer!(b, flujo(b))
            end
        else
            for b in 1:B
                hacer!(b, flujo(b))
            end
        end
        return nothing
    end

    const FotoWF = NamedTuple{(:vivos, :frecuencia, :diversidad),Tuple{Int,Float64,Float64}}
    foto_wf(z, activos, N) = FotoWF((length(activos), z[1]/N, 1-sum(x -> (x/N)^2, z)))

    """Guarda una fila de primeros tiempos y visitas por réplica, y fotos en los cortes solicitados."""
    function lote_conteos_wf(z0, alpha, B; horizonte=1000, destinos=Vector{Int}[], cortes=Int[],
                            semilla=2026, paralelo=true, metodo=:multinomial)
        B > 0 || throw(ArgumentError("Se requiere al menos una réplica."))
        N = sum(z0)
        all(d -> length(d)==length(z0) && all(>=(0),d) && sum(d)==N, destinos) ||
            throw(ArgumentError("Los destinos deben ser composiciones de la misma población."))
        allunique(destinos) || throw(ArgumentError("Los destinos deben ser distintos."))
        hs = sort!(unique(collect(cortes)))
        all(h -> h >= 0 && (isnothing(horizonte) || h <= horizonte), hs) ||
            throw(ArgumentError("Los cortes deben estar dentro del horizonte."))
        primeros = Matrix{Union{Int,Float64,Missing}}(undef, B, length(destinos))
        R = Matrix{Union{Int,Float64}}(undef, B, length(destinos))
        fotos = Matrix{FotoWF}(undef, B, length(hs))
        extinciones = Vector{Union{Missing,Int}}(undef, B)
        fijaciones = similar(extinciones)
        ganadores = similar(extinciones)

        function hacer!(b, rng)
            primero = zeros(Int, length(destinos))
            visitas = zeros(Int, length(destinos))
            proximo_corte = Ref(1)
            function observar(n, z, vivos)
                if n > 0
                    j = findfirst(==(z), destinos)
                    if !isnothing(j)
                        iszero(primero[j]) && (primero[j] = n)
                        visitas[j] += 1
                    end
                end
                c = proximo_corte[]
                if c <= length(hs) && n == hs[c]
                    fotos[b,c] = foto_wf(z, vivos, N)
                    proximo_corte[] += 1
                end
                return nothing
            end
            e = recorrer_conteos_wf(observar, z0, alpha, horizonte, rng, metodo)
            extinciones[b], fijaciones[b], ganadores[b] = e.extincion, e.fijacion, e.ganador
            for c in proximo_corte[]:length(hs)
                fotos[b,c] = foto_wf(e.actual, e.activos, N)
            end

            for (j,d) in pairs(destinos)
                if !ismissing(e.fijacion) && e.actual == d
                    entrada = max(1, e.t)
                    if isnothing(horizonte)
                        primeros[b,j], R[b,j] = entrada, Inf
                    else
                        primeros[b,j] = entrada <= horizonte ? entrada : missing
                        R[b,j] = max(0, horizonte-entrada+1)
                    end
                else
                    posible = all(i -> iszero(d[i]) || e.actual[i] > 0, eachindex(d))
                    primeros[b,j] = primero[j] > 0 ? primero[j] : posible ? missing : Inf
                    R[b,j] = visitas[j]
                end
            end
            return nothing
        end
        correr_replicas_wf!(hacer!, B, semilla, paralelo)
        return (; primeros, R, fotos, extinciones, fijaciones, ganadores, z0, destinos, horizonte, hs)
    end

    function resumir_destino_wf(lote, j)
        T = view(lote.primeros, :, j)
        R = view(lote.R, :, j)
        B = length(T)
        observados = [t for t in T if !ismissing(t) && isfinite(t)]
        destino = lote.destinos[j]
        diagonal = lote.z0 == destino
        transitorios = count(>(0), lote.z0)>1 && count(>(0), destino)>1
        absorbente_accesible = count(>(0), destino)==1 &&
            all(i -> iszero(destino[i]) || lote.z0[i]>0, eachindex(destino))
        G = isnothing(lote.horizonte) && absorbente_accesible ? Inf : mean(R)
        M = count(>(0),destino)==1 ? 1 : Inf
        return (; n=length(observados), p1=count(isequal(1), T)/B, F=length(observados)/B,
            censuras=count(ismissing,T), imposibles=count(t -> isequal(t,Inf),T),
            media=isempty(observados) ? missing : mean(observados), G,
            fundamental=transitorios ? G+diagonal : missing, M=diagonal ? M : missing)
    end
    nothing
end

# ╔═╡ 2b3430d4-49cb-5ca1-af0f-e7554145570d
md"""
#### 2.2 Monte Carlo con el panel anterior

El lote usa el origen, ``\alpha`` y horizonte del panel y genera cada transición con la multinomial directa. Al elegir ``B`` o ``C`` como origen suele ser más fácil observar retornos al vector exacto. Las cantidades se calculan para el origen elegido, los estados ``B`` y ``C`` y el vértice de Rodríguez, con los destinos repetidos eliminados.

**Réplicas** $(@bind B_lab Select([200, 600, 1200, 2000]; default=600))

**Semilla del lote** $(@bind semilla_lote_lab NumberField(1:999999; default=100401))
"""

# ╔═╡ e0e786f5-e557-56d3-89a2-d286c2d14de7
mediciones_lab = lote_conteos_wf(origenes_wf[origen_lab], alfa_lab, B_lab;
    horizonte=H_lab, destinos=unique([origenes_wf[origen_lab], origenes_wf[3:5]...]),
    semilla=semilla_lote_lab);

# ╔═╡ c40bced3-c6b1-5441-a73a-0061f710c489
let lote = mediciones_lab
    t = [ismissing(x) ? H_lab : min(H_lab, x) for x in lote.fijaciones]
    c = count(ismissing, lote.fijaciones)
    fije = [count(isequal(i), lote.ganadores) for i in eachindex(apellidos4_wf)]
    tablas = tabla_wf(["Apellido", "Fijaciones hasta H", "Proporción sobre todo el lote", "IC de Wilson 95 %"],
        [(apellidos4_wf[i], fije[i], porcentaje_wf(fije[i]/B_lab), texto_ic_wf(fije[i],B_lab))
         for i in eachindex(fije)])
    md"""
    **$(B_lab) réplicas**, con **$(c)** todavía en coexistencia en la generación **$(H_lab)**.
    El promedio restringido de fijación es **$(numero_wf(mean(t))) generaciones**.

    $(tablas)
    """
end

# ╔═╡ 83ebfa0d-23f8-5538-8787-b31f996b7403
let lote = mediciones_lab
    filas = map(eachindex(lote.destinos)) do j
        r = resumir_destino_wf(lote, j)
        (etiqueta_estado(lote.destinos[j]), porcentaje_wf(r.p1), r.n,
         porcentaje_wf(r.F), r.censuras, r.imposibles, numero_wf(r.media), numero_wf(r.G),
         numero_wf(r.fundamental), numero_wf(r.M))
    end
    tabla_wf(["Destino", "P̂ en paso 1", "Llegadas", "F̂ hasta H", "Censuras", "Imposibles",
        "Media al llegar", "Ĝ hasta H", "𝒩̂ hasta H", "Mᵢᵢ teórico"], filas)
end

# ╔═╡ 85f4aa34-b970-56b4-af2e-cb8cd2f29f01
let lote = mediciones_lab
    T = lote.primeros[:,1]
    T_finito = [Int(t) for t in T if !ismissing(t) && isfinite(t)]
    bins = 1:min(12, H_lab)
    y = [count(==(n), T_finito) for n in bins]
    colas = count(>(last(bins)), T_finito)
    imposibles = count(isequal(Inf), T)
    censuras = count(ismissing, T)
    categorias = [string.(bins); "Más tarde"; "∞"; "Censura"]
    Plots.bar(categorias, 100 .* [y; colas; imposibles; censuras] ./ B_lab;
        xlabel="Primera generación de retorno", ylabel="Porcentaje de réplicas", legend=false,
        color=[fill(paleta_wf[1], length(bins)+1); "#A47753"; nada_wf], linecolor=:transparent,
        title="Primer retorno al vector " * etiqueta_estado(lote.z0), xrotation=25,
        size=(790,340), background_color_inside=fondo_wf, fmt=:svg)
end

# ╔═╡ d6b02638-b772-5a4b-846e-38f3ffca9921
let lote = mediciones_lab
    filas = [(b, join(fec_wf.(lote.primeros[b,:]), " · "), join(numero_wf.(lote.R[b,:]), " · "))
             for b in 1:min(4, B_lab)]
    tabla = tabla_wf(["Réplica", "Primeros tiempos positivos", "Visitas R desde la generación 1"], filas)
    md"""
    **Primeras cuatro réplicas.** Cada lista sigue el orden de los destinos de la tabla.
    Un cero en visitas indica que el destino quedó sin observar durante la ventana.

    $(tabla)
    """
end

# ╔═╡ 02f5a000-0e69-5284-af8f-f3987acbf5b1
md"""
### 3. El acelerador para herencia uniforme

Con cuatro apellidos y ``\alpha=0``, mucha de la simulación ordinaria se dedicaría a repetir el mismo **soporte**. Si quedan dos apellidos, la probabilidad de que todos elijan el mismo en la siguiente generación es ``2\cdot2^{-1000}=2^{-999}``. La primera pérdida, desde ese par, tarda en promedio ``2^{999}`` generaciones.

Cuando hay ``k`` apellidos presentes, la probabilidad de abandonar el conjunto es ``\delta_k=1-q(k,k)``. Mientras el conjunto permanezca intacto, esta probabilidad se mantiene. Podemos generar en un solo paso el tiempo ``W`` hasta la pérdida y, al salir, sortear el siguiente soporte.

```math
\mathbb P(W=w)=(1-\delta_k)^{w-1}\delta_k,\qquad w=1,2,\ldots
\qquad
\mathbb P(T\mid\text{salida de }S)=\frac{q(k,|T|)}{\delta_k},
\quad \varnothing\neq T\subsetneq S .
```

Condicionado a ``S``, el tiempo y el destino se sortean independientemente. Primero se elige el tamaño ``j`` del siguiente conjunto con peso ``\binom{k}{j}\operatorname{Sob}(N,j)``; después se elige un subconjunto uniforme de ese tamaño. Esto incluye perder varios apellidos en una misma generación. Desde cuatro apellidos, la historia completa tiene como máximo tres cambios de soporte.

!!! tip "Saltar en la simulación conserva el reloj generacional"
    Si el primer salto va de `S1234` a `S123` en la generación ``W``, la población estuvo en `S1234` durante las generaciones ``0,\ldots,W-1``. El soporte inicial aporta ``W-1`` visitas a ``R``, y ``W`` a la fundamental. Registrar solo la cantidad de saltos perdería las duraciones que queremos medir.

`tabla_saltos_wf` prepara los pesos con enteros grandes. Calcula las sobreyecciones por recurrencia, restando a ``k^N`` todas las asignaciones que ocuparon un subconjunto propio. `espera_geometrica_wf` usa la probabilidad racional ``\delta_k=a/b``. Propone posiciones dentro de bloques de ``\lfloor b/a\rfloor`` generaciones y acepta la posición ``q`` con probabilidad ``(1-a/b)^q``, mediante sorteos enteros. Un bloque rechazado significa que durante todas esas generaciones se conservó el soporte. Así se pueden simular tiempos como ``2^{999}`` y retener diferencias como ``1-2^{-999}``.

Cuando ``\alpha>0``, los conteos cambian aunque el soporte se mantenga, y con ellos puede cambiar el riesgo de perder un apellido. El recorrido multinomial de conteos sigue siendo el método del cuaderno para esos exponentes.
"""

# ╔═╡ da7b830c-652e-5f1d-9958-52d9dfa4dff9
begin
    function tabla_saltos_wf(N, max_k)
        sobreyectivas = BigInt[1]
        filas = NamedTuple{(:probabilidad,:acumulados),Tuple{Rational{BigInt},Vector{BigInt}}}[]
        for k in 2:max_k
            total = big(k)^N
            acumulados = cumsum([binomial(big(k), j)*sobreyectivas[j] for j in 1:k-1])
            salidas = last(acumulados)
            push!(filas, (; probabilidad=salidas//total, acumulados))
            push!(sobreyectivas, total-salidas)
        end
        return filas
    end

    function ningun_exito_wf(rng, q, a, b)
        par = true
        j = 1
        # La probabilidad de encadenar j aciertos es binomial(q inicial,j)*(a/b)^j.
        # La paridad implementa la expansión alternada de (1-a/b)^q.
        while q > 0 && rand(rng, big(1):(j*b)) <= q*a
            par = !par
            q -= 1
            j += 1
        end
        return par
    end

    function espera_geometrica_wf(rng, probabilidad)
        a, b = numerator(probabilidad), denominator(probabilidad)
        bloque = div(b,a)
        transcurrido = big(0)
        while true
            q = div(rand(rng, big(0):(b-1)), a)
            if q < bloque && ningun_exito_wf(rng, q, a, b)
                return transcurrido + q + 1
            end
            transcurrido += bloque
        end
    end

    function historia_soportes_wf(estado_inicial, tabla, rng)
        activos = copy(estado_inicial)
        t = big(0)
        historia = [(generacion=t, activos=copy(activos))]
        while length(activos) > 1
            fila = tabla[length(activos)-1]
            t += espera_geometrica_wf(rng, fila.probabilidad)
            boleto = rand(rng, big(1):last(fila.acumulados))
            supervivientes = searchsortedfirst(fila.acumulados, boleto)
            shuffle!(rng, activos)
            resize!(activos, supervivientes)
            push!(historia, (generacion=t, activos=sort(activos)))
        end
        return historia
    end

    function medir_saltos_wf!(primeros, R, historia, indice)
        fill!(primeros, Inf)
        fill!(R, big(0))
        for (h, evento) in pairs(historia)
            j = indice[Tuple(evento.activos)]
            inicio = max(big(1), evento.generacion)
            if h == length(historia)
                primeros[j], R[j] = inicio, Inf
            else
                fin = historia[h+1].generacion - 1
                if inicio <= fin
                    primeros[j], R[j] = inicio, fin-inicio+1
                end
            end
        end
        return nothing
    end

    function lote_soportes_wf(estados, i, tabla, B; semilla=400100+i, paralelo=true)
        m = length(estados)
        indice = Dict(Tuple(s) => j for (j,s) in pairs(estados))
        primeros = Matrix{Union{BigInt,Float64}}(undef,B,m)
        R = similar(primeros)
        fijaciones = Vector{BigInt}(undef,B)
        esperas = similar(fijaciones)
        destinos_salto = Vector{Int}(undef,B)
        function hacer!(b,rng)
            historia = historia_soportes_wf(estados[i],tabla,rng)
            medir_saltos_wf!(view(primeros,b,:),view(R,b,:),historia,indice)
            primer_cambio = historia[min(2,length(historia))]
            esperas[b] = primer_cambio.generacion
            destinos_salto[b] = indice[Tuple(primer_cambio.activos)]
            fijaciones[b] = last(historia).generacion
            return nothing
        end
        correr_replicas_wf!(hacer!, B, semilla, paralelo)
        return (; primeros, R, fijaciones, esperas, destinos_salto)
    end
    nothing
end

# ╔═╡ d95a64d0-3c3c-5308-992a-4ead44f8860b
md"""
### 4. Cuatro apellidos y mil personas

Vamos a calcular **todas las filas** de la cadena reducida con ``\alpha=0`` y a comparar ambas vías. Cada origen es uno de los 15 conjuntos no vacíos de Rodríguez, Martínez, García y Gómez. Identificamos esos apellidos por ``1,2,3,4`` en ese orden. Por ejemplo, `S24` conserva Martínez y Gómez y admite cualquier reparto positivo de los mil portadores entre ambos.

#### 4.1 Calcular la teoría exacta

`teoria_soportes_wf` ordena los conjuntos de mayor a menor tamaño. Usa inclusión y exclusión para calcular ``q(k,j)``, arma ``P^X_0`` y resuelve ``(I-Q)\mathsf N=I``. Con este orden, ``Q`` es triangular superior porque una salida reduce el tamaño del soporte. Los cálculos con `Rational{BigInt}` conservan las probabilidades pequeñas y sus complementos.

La distribución inicial prevista por el modelo reducido original es ``\pi^{(0)}(S)=q(4,|S|)`` si se sortea uniformemente el apellido de cada persona en la generación 0. En este contraste fijamos un soporte por fila. También se puede reconstruir la distribución de los desenlaces de la inicialización aleatoria ponderando cada fila por ``\pi^{(0)}(S)``.
"""

# ╔═╡ 3d3417b5-e815-57ee-82d8-a24ebb4fbb22
begin
    function teoria_soportes_wf(N, K)
        N > 0 && K > 0 || throw(ArgumentError("N y K deben ser positivos."))
        estados = [Int[]]
        for i in 1:K
            append!(estados, [vcat(s,i) for s in estados if length(s)<N])
        end
        sort!(filter!(!isempty, estados); by=s -> (-length(s), s))
        tamanos = length.(estados)
        a = [sum(l -> (-1)^l * binomial(big(j),l) * big(j-l)^N, 0:j)
             for j in 1:maximum(tamanos)]
        P = [issubset(T,S) ? a[length(T)] // big(length(S))^N : big(0)//1
             for S in estados, T in estados]
        transitorios = findall(>(1), tamanos)
        absorbentes = findall(==(1), tamanos)
        Q = P[transitorios, transitorios]
        identidad = Matrix{Rational{BigInt}}(I, size(Q)...)
        fundamental = UpperTriangular(identidad - Q) \ identidad
        H = fundamental * P[transitorios, absorbentes]
        delta = 1 .- diag(P)

        F = zeros(Rational{BigInt},size(P))
        G = similar(F)
        for j in transitorios
            F[transitorios,j] = fundamental[:,j] / fundamental[j,j]
            F[j,j] = P[j,j]
            G[:,j] = F[:,j] / delta[j]
        end
        F[transitorios,absorbentes] = H
        F[absorbentes,absorbentes] = P[absorbentes,absorbentes]
        for j in absorbentes, i in eachindex(estados)
            G[i,j] = iszero(F[i,j]) ? big(0)//1 : big(1)//0
        end
        # Primer momento de T⁺ en las trayectorias que llegan. Los soportes
        # menores están al final y se resuelven antes en la recurrencia.
        momento = copy(F)
        for j in eachindex(estados), i in reverse(transitorios)
            (i==j || iszero(F[i,j])) && continue
            avance = sum(P[i,k]*momento[k,j] for k in (i+1):length(estados) if k!=j;
                init=big(0)//1)
            momento[i,j] = (F[i,j]+avance)/delta[i]
        end
        media_condicional = [iszero(f) ? missing : mom/f for (f,mom) in zip(F,momento)]
        inicial_uniforme = [a[k]//big(K)^N for k in tamanos]
        return (; N,K,estados,tamanos,transitorios,absorbentes,P,Q,delta,F,G,media_condicional,
            fundamental,H,tiempo=vec(sum(fundamental;dims=2)),inicial_uniforme)
    end

    function primer_paso_exacto_wf(P,i,j,n)
        n >= 1 || throw(ArgumentError("El primer paso positivo empieza en 1."))
        masa = zeros(eltype(P),size(P,1))
        masa[i] = 1
        for _ in 1:n-1
            masa = transpose(P)*masa
            masa[j] = 0
        end
        return dot(masa,view(P,:,j))
    end

    function error_visitas_wf(t, i, j, B)
        f, delta = t.F[i,j], t.delta[j]
        iszero(delta) && return missing
        # Var(R_ij) se obtiene de la mezcla de una masa en cero y una geométrica positiva.
        return sqrt(BigFloat(f*(2-delta-f)/B)) / BigFloat(delta)
    end

    function resumir_soportes_wf(t, lotes)
        B = size(first(lotes).R,1)
        m = length(t.estados)
        P_paso = [big(count(isequal(1), view(lotes[i].primeros,:,j)))//B for i in 1:m, j in 1:m]
        P_reloj = copy(P_paso)
        for i in t.transitorios
            lote = lotes[i]
            reloj = sum(lote.esperas)
            P_reloj[i,:] = [big(count(==(j),lote.destinos_salto))//reloj for j in 1:m]
            P_reloj[i,i] = 1-big(B)//reloj
        end
        F = [big(count(isfinite,view(lotes[i].primeros,:,j)))//B for i in 1:m,j in 1:m]
        G = [let visitas = view(lotes[i].R,:,j)
            any(isinf,visitas) ? big(1)//0 : sum(BigInt,visitas)//B
        end for i in 1:m,j in 1:m]
        fundamental = G[t.transitorios,t.transitorios] + I
        z_G = [let ee = error_visitas_wf(t,i,j,B)
            ismissing(ee) || iszero(ee) ? NaN : Float64(BigFloat(G[i,j]-t.G[i,j])/ee)
        end for i in t.transitorios, j in t.transitorios]
        return (; B,P_paso,P_reloj,F,G,fundamental,z_G)
    end
    nothing
end

# ╔═╡ 91135aa3-b8f2-51b4-9d71-5870c4b216dd
begin
    teoria_wf = teoria_soportes_wf(1000,4)
    etiquetas_wf = etiqueta_soporte.(teoria_wf.estados)
    opciones_soportes_wf = collect(pairs(etiquetas_wf))
    tabla_reducida_wf = tabla_saltos_wf(teoria_wf.N,teoria_wf.K)
    nothing
end

# ╔═╡ 51d0a81d-5654-554d-95e3-2adbe9976ad4
let t = teoria_wf
    filas = map(4:-1:1) do k
        js = findall(==(k), t.tamanos)
        (k, join(etiquetas_wf[js], ", "), k==1 ? "Absorbente" : "Transitorio",
         numero_wf(t.inicial_uniforme[first(js)]; conservar_uno=true))
    end
    tabla_wf(["Apellidos", "Estados", "Clasificación", "Probabilidad inicial uniforme por estado"], filas)
end

# ╔═╡ 9e591148-68d6-5c2c-8522-a3d2708dd922
md"""
#### 4.2 Leer las transiciones en el grafo

Cada nodo es un estado de la cadena reducida. Cada flecha representa una transición posible en **una generación**. Los bucles conservan el conjunto, las flechas discontinuas permiten perder varios apellidos a la vez y el doble borde identifica los cuatro vértices absorbentes. Incluso aparece la flecha de `S1234` a `S1`, cuya probabilidad es ``4^{-1000}``.

**Soporte de origen** $(@bind origen_grafo_wf Select([0 => "Todos los orígenes"; opciones_soportes_wf]; default=1))

$(@bind multiples_grafo_wf CheckBox(default=true)) Mostrar pérdidas simultáneas
"""

# ╔═╡ 467ad175-8cf5-5916-ba2f-01ca38d70571
function grafo_soportes_wf(t, etiquetas, apellidos, formatear; origen=0, mostrar_multiples=true)
    estados = eachindex(t.estados)
    tamanos = length.(t.estados)
    niveles = maximum(tamanos)
    por_nivel = [findall(==(k), tamanos) for k in 1:niveles]
    x = zeros(Int, length(estados))
    y = 98 .+ 118 .* (niveles .- tamanos)
    # Los huecos entre nodos son carriles para las flechas que atraviesan ese nivel.
    carriles = map(por_nivel) do fila
        for (col, i) in pairs(fila)
            x[i] = round(Int, 106 + 814 * (col - 0.5) / length(fila))
        end
        [106; [(x[a]+x[b])÷2 for (a,b) in zip(fila, Iterators.drop(fila,1))]; 920]
    end
    aristas = [(i,j) for i in estados for j in estados if t.P[i,j] > 0]
    cambios = filter(p -> p[1] != p[2], aristas)
    salidas = [sort([j for (a,j) in cambios if a==i]; by=j -> (x[j],j)) for i in estados]
    entradas = [sort([i for (i,b) in cambios if b==j]; by=i -> (x[i],i)) for j in estados]
    function puerto(lista, estado)
        length(lista)==1 && return 0
        posicion = findfirst(==(estado), lista)
        return round(Int, -20 + 40*(posicion-1)/(length(lista)-1))
    end

    function camino(i, j)
        if i==j
            return "M $(x[i]+22) $(y[i]-15) C $(x[i]+30) $(y[i]-53) $(x[i]+75) $(y[i]-30) $(x[i]+41) $(y[i]-2)"
        end
        xi, yi = x[i]+puerto(salidas[i],j), y[i]+17
        xj, yj = x[j]+puerto(entradas[j],i), y[j]-18
        puntos = [(xi,yi)]
        for k in tamanos[i]-1:-1:tamanos[j]+1
            altura = y[first(por_nivel[k])]
            ideal = xi + (xj-xi) * (altura-yi)/(yj-yi)
            centro = carriles[k][argmin(abs.(carriles[k] .- ideal))]
            columna = centro + round(Int, clamp((ideal-centro)/4, -8, 8))
            push!(puntos, (columna,altura-28), (columna,altura+21))
        end
        push!(puntos, (xj,yj))
        trazo = IOBuffer()
        print(trazo, "M $xi $yi")
        for ((xa,ya),(xb,yb)) in zip(puntos, Iterators.drop(puntos,1))
            medio = (ya+yb)÷2
            print(trazo, " C $xa $medio $xb $medio $xb $yb")
        end
        return String(take!(trazo))
    end

    perdida(i,j) = tamanos[i]-tamanos[j]
    visibles = [(i,j) for (i,j) in aristas if (origen==0 || origen==i) && (mostrar_multiples || perdida(i,j)<=1)]
    # Dibujar las pérdidas simultáneas al fondo mantiene visibles las conexiones entre niveles contiguos.
    sort!(visibles; by=p -> -perdida(p...))
    tipos = ("bucle", "una", "varias")
    colores = ("#69596F", "#285F78", "#AB612A")
    marcas = map(tipos, colores) do tipo, color
        PlutoUI.@htl("""
        <marker id=$("wfg-punta-"*tipo) viewBox="0 0 8 8" refX="8" refY="4"
                markerWidth="7" markerHeight="7" markerUnits="userSpaceOnUse" orient="auto">
          <path d="M 0 0 L 8 4 L 0 8 L 1.5 4 Z" fill=$(color)></path>
        </marker>
        """)
    end
    flechas = map(visibles) do (i,j)
        indice = 1 + min(2, perdida(i,j))
        tipo, color = tipos[indice], colores[indice]
        d = camino(i,j)
        PlutoUI.@htl("""
        <g class=$("wfg-arista wfg-"*tipo) data-origen=$(etiquetas[i]) data-destino=$(etiquetas[j])>
          <title>$(etiquetas[i]) → $(etiquetas[j]) · P = $(formatear(t.P[i,j]))</title>
          <path class="wfg-trazo" d=$(d) fill="none" stroke=$(color) marker-end=$("url(#wfg-punta-"*tipo*")")></path>
          <path d=$(d) fill="none" stroke="transparent" stroke-width="8"></path>
        </g>
        """)
    end
    destinos = Set(j for (_,j) in visibles)
    nodos = map(estados) do i
        absorbente = i in t.absorbentes
        clase = absorbente ? "absorbente" : "transitorio"
        foco = i==origen ? " wfg-origen" : i in destinos ? "" : " wfg-inactivo"
        interior = absorbente ? PlutoUI.@htl("""<rect x="-33" y="-11" width="66" height="22" rx="9" fill="none"></rect>""") : nothing
        apellido = absorbente ? PlutoUI.@htl("""<text class="wfg-apellido" x="0" y="38">$(apellidos[only(t.estados[i])])</text>""") : nothing
        PlutoUI.@htl("""
        <g class=$("wfg-nodo wfg-"*clase*foco) data-estado=$(etiquetas[i]) transform=$("translate($(x[i]) $(y[i]))")>
          <title>$(etiquetas[i]) · $(join(apellidos[t.estados[i]], ", ")) · $(clase)</title>
          <rect class="wfg-marco" x="-38" y="-16" width="76" height="32" rx="13"></rect>
          $(interior)<text class="wfg-etiqueta" x="0" y="5.5">$(etiquetas[i])</text>$(apellido)
        </g>
        """)
    end
    rotulos = map(eachindex(por_nivel)) do k
        nombre = k==1 ? "1 apellido" : "$k apellidos"
        altura = y[first(por_nivel[k])] + 5
        PlutoUI.@htl("""<text class="wfg-nivel" x="15" y=$(altura)>$(nombre)</text>""")
    end
    pie = maximum(y) + 69
    vista = origen==0 ? "Todos los orígenes" : "Salidas de "*etiquetas[origen]
    return PlutoUI.@htl("""
    <svg xmlns="http://www.w3.org/2000/svg" width="960" height=$(pie+17) viewBox=$("0 0 960 $(pie+17)")
         role="img" aria-labelledby="wfg-titulo wfg-descripcion" class="wf-grafo-soportes">
      <title id="wfg-titulo">Grafo de la cadena reducida de Wright–Fisher · $(vista)</title>
      <desc id="wfg-descripcion">Cada nodo contiene los apellidos presentes. Las flechas apuntan al soporte de la generación siguiente. Los bucles indican permanencia y el doble borde indica fijación.</desc>
      <style>
        .wf-grafo-soportes { background: white; font-family: system-ui, sans-serif; }
        .wf-grafo-soportes text { fill: #213641; }
        .wf-grafo-soportes .wfg-trazo { stroke-width: 1.75; }
        .wf-grafo-soportes .wfg-varias .wfg-trazo { stroke-width: 1.4; stroke-dasharray: 5 4; }
        .wf-grafo-soportes .wfg-arista:hover .wfg-trazo { stroke-width: 3; }
        .wf-grafo-soportes .wfg-nodo { text-anchor: middle; }
        .wf-grafo-soportes .wfg-nodo rect { stroke: #36627A; }
        .wf-grafo-soportes .wfg-marco { fill: #EFF6FA; stroke-width: 1.7; }
        .wf-grafo-soportes .wfg-absorbente rect { stroke: #27705B; }
        .wf-grafo-soportes .wfg-absorbente .wfg-marco { fill: #E8F5ED; }
        .wf-grafo-soportes .wfg-inactivo rect { stroke: #B7C2C8; }
        .wf-grafo-soportes .wfg-inactivo .wfg-marco { fill: #F6F8F9; }
        .wf-grafo-soportes .wfg-inactivo text { fill: #65747D; }
        .wf-grafo-soportes .wfg-origen .wfg-marco { stroke-width: 3.5; }
        .wf-grafo-soportes .wfg-etiqueta { font-size: 16px; font-weight: 650; }
        .wf-grafo-soportes .wfg-apellido, .wf-grafo-soportes .wfg-nivel { font-size: 14px; }
        .wf-grafo-soportes .wfg-nivel { font-weight: 600; }
      </style>
      <defs>$(marcas)</defs>
      <rect x="0" y="0" width="960" height=$(pie+17) fill="white"></rect>
      <g font-size="14" aria-hidden="true">
        <path d="M 16 31 C 7 13 43 10 38 28" fill="none" stroke=$(colores[1]) stroke-width="1.8" marker-end="url(#wfg-punta-bucle)"></path>
        <text x="52" y="31">Permanencia</text>
        <path d="M 204 26 h 36" stroke=$(colores[2]) stroke-width="2" marker-end="url(#wfg-punta-una)"></path>
        <text x="248" y="31">Pierde un apellido</text>
        <path d="M 438 26 h 36" stroke=$(colores[3]) stroke-width="1.6" stroke-dasharray="5 4" marker-end="url(#wfg-punta-varias)"></path>
        <text x="482" y="31">Pierde varios apellidos</text>
        <rect x="714" y="16" width="35" height="20" rx="8" fill="#E8F5ED" stroke="#27705B"></rect>
        <rect x="718" y="20" width="27" height="12" rx="5" fill="none" stroke="#27705B"></rect>
        <text x="758" y="31">Estado absorbente</text>
      </g>
      <path d="M 15 48 H 944" stroke="#DCE4E7"></path>
      $(rotulos)$(flechas)$(nodos)
      <text x="15" y=$(pie) font-size="13">N = $(t.N) · K = $(t.K) · α = 0</text>
      <text x="944" y=$(pie) text-anchor="end" font-size="13">$(vista) · $(length(visibles)) $(length(visibles)==1 ? "transición" : "transiciones")</text>
    </svg>
    """)
end;

# ╔═╡ da38bd42-2380-577c-bbf3-1c7fd9bdc538
let grafo = grafo_soportes_wf(teoria_wf,etiquetas_wf,apellidos4_wf,
                             x -> numero_wf(x;conservar_uno=true);
                             origen=origen_grafo_wf, mostrar_multiples=multiples_grafo_wf)
    PlutoUI.WideCell(PlutoUI.@htl("""
      <div class="wf-scroll wf-graph" tabindex="0" role="region" aria-label="Grafo de soportes">
        $grafo
      </div>
    """); max_width=1040)
end

# ╔═╡ d110cc54-5d81-57ef-abbd-77a57d0239e1
if iszero(origen_grafo_wf)
    md"""
    Para leer un caso concreto, elige `S12`. Desde ese par se puede permanecer en el mismo conjunto o fijar uno de sus dos apellidos. Cada flecha de salida tiene probabilidad ``2^{-1000}``.
    """
else
    let i = origen_grafo_wf, t = teoria_wf
        filas = map(t.tamanos[i]:-1:1) do k
            js = [j for j in eachindex(t.estados) if t.tamanos[j]==k && t.P[i,j]>0]
            (join(etiquetas_wf[js], ", "), numero_wf(t.P[i,first(js)];conservar_uno=true),
             numero_wf(sum(t.P[i,js]);conservar_uno=true))
        end
        tabla_wf(["Salidas desde $(etiquetas_wf[i])", "Probabilidad por destino", "Probabilidad total del grupo"], filas)
    end
end

# ╔═╡ 6cf13190-4aeb-5ad9-b612-18e978beb845
md"""
#### 4.3 Repetir hasta la fijación

`lote_soportes_wf` crea una historia de saltos por réplica. `medir_saltos_wf!` añade la duración completa de cada intervalo a las visitas del soporte correspondiente. Para la última entrada, contiene al vértice desde su llegada en adelante, con infinitas visitas. El valor por defecto de **2048 réplicas por origen** reproduce el diseño de 30 720 trayectorias del proyecto, con semilla ``400100+i`` para el origen de índice ``i``.

**Réplicas por soporte** $(@bind B_reducido_wf Select([256,1024,2048,4096]; default=2048))
"""

# ╔═╡ 805e06c8-bdf6-555f-919b-6541884fe5f5
lotes_reducidos_wf = [lote_soportes_wf(teoria_wf.estados,i,tabla_reducida_wf,B_reducido_wf)
                      for i in eachindex(teoria_wf.estados)];

# ╔═╡ 1c19ccc7-09fa-59a9-90bf-b058a07d8912
comparacion_wf = resumir_soportes_wf(teoria_wf,lotes_reducidos_wf);

# ╔═╡ 331177ff-ead5-5471-9ee2-4483a02bfe16
let t = teoria_wf, lotes = lotes_reducidos_wf
    filas = map(4:-1:2) do k
        i = findfirst(==(k), t.tamanos)
        media_mc = sum(lotes[i].esperas)//B_reducido_wf
        (etiquetas_wf[i], numero_wf(t.delta[i]), numero_wf(inv(t.delta[i])), numero_wf(media_mc),
         numero_wf(1/media_mc))
    end
    tabla = tabla_wf(["Origen representativo", "Salida δ exacta", "Espera media exacta",
                       "Espera media simulada", "Salida δ estimada por reloj"], filas)
    completo = 1
    media_f = sum(lotes[completo].fijaciones)//B_reducido_wf
    fin = [count(isinf,view(lotes[completo].R,:,j)) for j in t.absorbentes]
    ganadores = tabla_wf(["Apellido", "Fijación teórica", "Fijaciones observadas", "Proporción Monte Carlo"],
        [(apellidos4_wf[i], porcentaje_wf(t.H[1,i]), fin[i], porcentaje_wf(fin[i]/B_reducido_wf))
            for i in eachindex(fin)])
    observados = count(isequal(1),view(lotes[completo].primeros,:,completo))
    teorica = numero_wf(t.tiempo[completo])
    simulada = numero_wf(media_f)
    salida = numero_wf(t.delta[completo])
    cantidad = B_reducido_wf
    lectura = Markdown.parse("""
    Desde `S1234`, la fijación tarda en promedio **$teorica** generaciones en la teoría y **$simulada** en el lote. El cálculo exacto usa ``\\mathsf N^X_0\\mathbf1``. Así pondera los tamaños que realmente se visitan, incluidas las trayectorias con pérdidas simultáneas.

    **$observados de $cantidad** réplicas desde `S1234` retornaron al conjunto en el primer paso. La probabilidad exacta de no regresar es **$salida**, de modo que ``M_{\\text{S1234},\\text{S1234}}=\\infty`` aunque todos los retornos observados sean inmediatos.
    """)
    Markdown.MD(Any[tabla, lectura, ganadores])
end

# ╔═╡ 1dae6622-a09f-5886-bda3-dfd1e1c9a067
let historia = historia_soportes_wf(teoria_wf.estados[1],tabla_reducida_wf,MersenneTwister(2026))
    filas = map(enumerate(historia)) do (i,h)
        permanencia = i==length(historia) ? "∞" : numero_wf(historia[i+1].generacion-h.generacion)
        (etiqueta_soporte(h.activos), numero_wf(h.generacion), permanencia)
    end
    tabla = tabla_wf(["Soporte", "Generación de entrada", "Generaciones en el soporte"], filas)
    md"""
    **Una historia comprimida.** Esta trayectoria se puede leer completa en unas pocas filas. Las fechas y duraciones se muestran redondeadas. El código guarda cada fecha como un entero.

    $(tabla)
    """
end

# ╔═╡ 59d9301b-c777-504d-ab60-adaeb7d47b15
md"""
#### 4.4 Comparar las matrices completas

Las filas son los soportes de origen y las columnas son los destinos. Cambia la cantidad que quieres ver. Al desplazar una tabla horizontalmente, la otra acompaña el desplazamiento. El puntero sobre una celda muestra los dos números para ese par.

- **Transición ``P``.** Podemos observar el primer paso de cada réplica o aprovechar el reloj. Sean ``W_b`` la primera espera y ``C_{ij}`` el número de primeros saltos de ``i`` hacia ``j``. La estimación por reloj usa ``\widehat P_{ij}=C_{ij}/\sum_b W_b`` para ``j\neq i`` y ``\widehat P_{ii}=1-B/\sum_b W_b``. Sus filas suman uno. El reloj permite estimar el orden de magnitud de una salida incluso si la generación 1 siempre conservó el soporte.
- **Llegada ``F``.** Cuenta qué fracción de las réplicas llegó al destino alguna vez a partir de la generación 1. Puede incluir varias pérdidas sucesivas.
- **Visitas ``G``.** Promedia los ``R_{ij}`` de cada fila. Una réplica que se fija en el destino aporta ``\infty`` y se identifica también por su proporción de llegada en ``F``.
- **Fundamental ``\mathsf N``.** Suma la visita inicial en la diagonal transitoria de ``G``. Tiene 11 filas y 11 columnas.

Las tablas muestran seis cifras significativas. En probabilidades demasiado próximas a uno se muestra el complemento como `1 − …`. La marca `0*` indica una entrada teórica positiva con estimación cero en el lote.

**Matriz** $(@bind matriz_wf Select([:P => "P · Transición", :F => "F · Llegada eventual", :G => "G · Visitas esperadas", :N => "𝒩 · Fundamental"]; default=:P))

**Estimador para la matriz P** $(@bind estimador_P_wf Select([:reloj => "Reloj de salida", :paso => "Frecuencia en la generación 1"]; default=:reloj))
"""

# ╔═╡ e4c8e430-77ff-570a-8471-a7d98b83cff9
function tablas_matrices_wf(etiquetas, exacta, simulada; probabilidad, titulo_mc)
    formato(x) = numero_wf(x; conservar_uno=probabilidad)
    exactos = formato.(exacta)
    estimados = map((t,s) -> iszero(s) && t>0 ? "0*" : formato(s), exacta, simulada)
    columnas = [max(7,textwidth(etiquetas[j]),maximum(textwidth,view(exactos,:,j)),
        maximum(textwidth,view(estimados,:,j)))+2 for j in eachindex(etiquetas)]
    anchos = [PlutoUI.@htl("<col style=$("width: $(w)ch")>") for w in [9; columnas]]
    cabecera = [PlutoUI.@htl("<th scope=col>$nombre</th>") for nombre in etiquetas]

    function panel(titulo, numeros)
        filas = map(eachindex(etiquetas)) do i
            celdas = map(eachindex(etiquetas)) do j
                detalle = "$(etiquetas[i]) → $(etiquetas[j]) · Teoría: $(exactos[i,j]) · Monte Carlo: $(estimados[i,j])"
                clase = numeros[i,j]=="0*" ? "rare" : iszero(exacta[i,j]) && iszero(simulada[i,j]) ? "zero" : ""
                PlutoUI.@htl("<td class=$clase title=$detalle>$(numeros[i,j])</td>")
            end
            PlutoUI.@htl("<tr><th scope=row>$(etiquetas[i])</th>$celdas</tr>")
        end
        return PlutoUI.@htl("""
            <figure>
              <figcaption>$titulo</figcaption>
              <div class="wf-scroll" tabindex="0" role="region" aria-label=$titulo>
                <table style=$("width: $(sum(columnas)+9)ch")>
                  <colgroup>$anchos</colgroup>
                  <thead><tr><th scope="col">Origen</th>$cabecera</tr></thead>
                  <tbody>$filas</tbody>
                </table>
              </div>
            </figure>
        """)
    end
    return PlutoUI.WideCell(PlutoUI.@htl("""
        <div class="wf-pair">
          $(panel("Teoría exacta", exactos))
          $(panel(titulo_mc, estimados))
          <script>
            const vistas = currentScript.closest(".wf-pair").querySelectorAll(".wf-scroll");
            vistas.forEach((vista, i) => vista.addEventListener("scroll", () => {
                const otra = vistas[1 - i];
                if (Math.abs(otra.scrollLeft - vista.scrollLeft) > 1) otra.scrollLeft = vista.scrollLeft;
            }, {passive: true}));
          </script>
        </div>
    """); max_width=1450)
end;

# ╔═╡ 453fcc9c-a36c-5705-b654-4e9035f094d4
let t = teoria_wf, c = comparacion_wf
    if matriz_wf === :P
        por_reloj = estimador_P_wf === :reloj
        tablas_matrices_wf(etiquetas_wf,t.P,por_reloj ? c.P_reloj : c.P_paso;
                          probabilidad=true, titulo_mc=por_reloj ? "Monte Carlo · reloj" : "Monte Carlo · paso 1")
    elseif matriz_wf === :F
        tablas_matrices_wf(etiquetas_wf,t.F,c.F; probabilidad=true,titulo_mc="Monte Carlo")
    elseif matriz_wf === :G
        tablas_matrices_wf(etiquetas_wf,t.G,c.G; probabilidad=false,titulo_mc="Monte Carlo")
    else
        tablas_matrices_wf(etiquetas_wf[t.transitorios],t.fundamental,c.fundamental;
                          probabilidad=false,titulo_mc="Monte Carlo")
    end
end

# ╔═╡ 59301655-f309-5d35-9f0e-d15fe7874d9f
md"""
#### 4.5 Explorar la historia de un par de estados

Prueba `S1234 → S24`. Una pérdida simultánea de dos apellidos puede llevar al par en un paso, aunque es extraordinariamente rara. La probabilidad de llegar alguna vez incluye pasar primero por un triple. Elegir `S12 → S12` permite leer la diferencia entre el primer retorno, las visitas posteriores y la visita inicial que agrega ``\mathsf N``.

**Origen** $(@bind par_origen_wf Select(opciones_soportes_wf; default=1))

**Destino** $(@bind par_destino_wf Select(opciones_soportes_wf; default=findfirst(==("S24"),etiquetas_wf)))
"""

# ╔═╡ 859952da-8b69-5804-a4a1-7c778a9fdb17
let i = par_origen_wf, j = par_destino_wf, t = teoria_wf, c = comparacion_wf
    lote = lotes_reducidos_wf[i]
    aps = view(lote.primeros,:,j)
    visitas = view(lote.R,:,j)
    B = c.B
    t_finitos = [x for x in aps if isfinite(x)]
    media_mc = isempty(t_finitos) ? missing : sum(BigInt,t_finitos)//length(t_finitos)
    par_transitorio = i in t.transitorios && j in t.transitorios
    nt = par_transitorio ? t.fundamental[i,j] : missing
    nm = par_transitorio ? c.fundamental[i,j] : missing
    M = i == j ? iszero(t.delta[i]) ? 1 : Inf : missing
    prob(x) = numero_wf(x;conservar_uno=true)
    tabla = tabla_wf(["$(etiquetas_wf[i]) → $(etiquetas_wf[j])", "Teoría", "Monte Carlo"],
        [("P en el primer paso",prob(t.P[i,j]),prob(c.P_paso[i,j])),
         ("P estimada por reloj",prob(t.P[i,j]),prob(c.P_reloj[i,j])),
         ("F llegada eventual",prob(t.F[i,j]),prob(c.F[i,j])),
         ("Probabilidad de no visitar desde la generación 1",prob(1-t.F[i,j]),prob(big(count(iszero,visitas))//B)),
         ("Probabilidad de infinitas visitas",prob(iszero(t.delta[j]) ? t.F[i,j] : 0),prob(big(count(isinf,visitas))//B)),
         ("Media de T⁺ al producirse la llegada",numero_wf(t.media_condicional[i,j]),numero_wf(media_mc)),
         ("G visitas esperadas",numero_wf(t.G[i,j]),numero_wf(c.G[i,j])),
         ("𝒩 ocupación transitoria",numero_wf(nt),numero_wf(nm)),
         ("Mᵢᵢ por la clasificación del estado",numero_wf(M),"—")])
    tabla_pasos = tabla_wf(["Primer tiempo positivo", "Probabilidad exacta", "Frecuencia Monte Carlo"],
        [(string(n), prob(primer_paso_exacto_wf(t.P,i,j,n)), prob(big(count(isequal(n),aps))//B)) for n in 1:4])
    intervalo = texto_ic_wf(length(t_finitos),B)
    lectura = Markdown.parse("Para la llegada eventual, el intervalo de Wilson marginal del 95 % es **$intervalo**. El guion indica una cantidad no definida o una media condicionada sin llegadas observadas.")
    Markdown.MD(Any[tabla, lectura, md"**Primeras cuatro generaciones**", tabla_pasos,
        md"Las llegadas posteriores también aportan a ``F``. El complemento ``1-F`` es la probabilidad de que el primer tiempo positivo sea infinito."])
end

# ╔═╡ f62f7874-5ac5-5168-8a93-0879cf33543c
let i = par_origen_wf, j = par_destino_wf, t = teoria_wf, c = comparacion_wf
    if iszero(t.delta[j])
        md"""
        El destino es absorbente. La ley de ``R`` tiene solo dos resultados, ``0`` y ``\infty``. Su masa en ``\infty`` es la probabilidad de llegada que se muestra en ``F``.
        """
    else
        delta = t.delta[j]
        escala = (0:20) .// 4
        minimo = [max(big(1),ceil(BigInt,q/delta)) for q in escala]
        cola_teoria = [Float64(BigFloat(t.F[i,j]) * exp(BigFloat(m-1)*log1p(-BigFloat(delta)))) for m in minimo]
        visitas = view(lotes_reducidos_wf[i].R,:,j)
        cola_mc = [count(>=(m),visitas)/c.B for m in minimo]
        p = Plots.plot(Float64.(escala),100 .* cola_teoria; label="Cálculo exacto de la ley",
            color=paleta_wf[1], linewidth=2.4, xlabel="Umbral como múltiplo de la permanencia media 1/δ",
            ylabel="Probabilidad de superar el umbral (%)", ylims=(0,103), legend=:topright,
            title="Cola de las visitas · $(etiquetas_wf[i]) → $(etiquetas_wf[j])",
            size=(790,365), background_color_inside=fondo_wf, fmt=:svg)
        Plots.scatter!(p,Float64.(escala),100 .* cola_mc;
            label="Proporción Monte Carlo", color=paleta_wf[3], markersize=4)
        p
    end
end

# ╔═╡ 5703c867-b7e8-5622-9987-d375a464bc97
md"""
En la cola de visitas se toma un umbral entero ``m\geq1``. La teoría da ``\mathbb P_i(R_{ij}\geq m)=F_{ij}(1-\delta_j)^{m-1}`` para un destino transitorio. El eje representa múltiplos de ``1/\delta_j`` para que el gráfico sea legible incluso cuando el umbral contiene cientos de dígitos. En el punto cero se usa ``m=1``, de manera que la altura inicial es la probabilidad de visitar el destino.

#### 4.6 ¿Cuánto cambia la comparación al repetir el lote?

El mapa mide la diferencia para ``G`` en unidades del error estándar de Monte Carlo. Las entradas grises no tienen visitas positivas posibles. Los errores estándar se calculan con la distribución teórica de ``R``, cuya varianza para un destino transitorio es ``F_{ij}(2-\delta_j-F_{ij})/\delta_j^2``. Los lotes de un mismo origen contribuyen a varias columnas, de modo que los contrastes por entrada son marginales.
"""

# ╔═╡ e92a851d-6f5f-5a68-8663-7cdd9d223603
let t = teoria_wf, c = comparacion_wf
    ids = etiquetas_wf[t.transitorios]
    pos = collect(eachindex(ids))
    finitos = filter(isfinite, vec(c.z_G))
    radio = max(3.0,maximum(abs,finitos))
    fondo = "#E5ECE7"
    p = Plots.heatmap(c.z_G; xticks=(pos,ids),yticks=(pos,ids),yflip=true,xrotation=40,
        xlabel="Destino",ylabel="Origen", color=Plots.cgrad(["#286293","#FBF9F1","#A7432F"]),
        clims=(-radio,radio), background_color_inside=fondo, colorbar_title="Errores estándar",
        title="Monte Carlo − teoría en G", size=(795,500), fmt=:svg, widen=false)
    for i in axes(c.z_G,1), j in axes(c.z_G,2)
        x = c.z_G[i,j]
        if isfinite(x)
            Plots.annotate!(p,j,i,Plots.text(@sprintf("%.1f",x),8,abs(x)>0.7radio ? :white : :black))
        end
    end
    p
end

# ╔═╡ dec13645-760b-5b49-930f-c1f690004268
let z = filter(isfinite,vec(comparacion_wf.z_G))
    dentro = count(x -> abs(x)<=1.96,z)
    md"""
    Con **$(B_reducido_wf)** réplicas por origen, **$(dentro) de $(length(z))** entradas transitorias con esperanza positiva quedaron a lo sumo a 1,96 errores estándar de la teoría. La tabla siguiente conserva la repetición que hizo el proyecto con nuevas semillas para los tres orígenes con discrepancias iniciales.
    """
end

# ╔═╡ f38c0cde-865c-52f6-ab39-91ac8273f2e4
tabla_wf(["Origen → destino", "Error relativo, 2048 réplicas", "Error relativo, 16 384 réplicas"],
    [("S1234 → S124","+13,78 %","+0,12 %"),
     ("S1234 → S24","−19,33 %","−0,12 %"),
     ("S123 → S13","+13,15 %","+2,53 %"),
     ("S12 → S12","−6,14 %","−0,43 %")])

# ╔═╡ eb93e8ea-02ea-56f3-85fc-6f23478a1ac9
md"""
La repetición utilizó las semillas 1400101, 1400102 y 1400106 para `S1234`, `S123` y `S12`. Los cuatro errores se redujeron. En este caso, una visita a un par es relativamente infrecuente y puede durar muchísimo cuando ocurre. El promedio de visitas necesita más información del lote que la sola proporción de llegadas.

#### 4.7 Qué queda al esperar mucho tiempo

Imaginemos dos recuentos desde `S1234`. En el primero, cada trayectoria se sigue hasta que queda un apellido. La tabla de fijaciones de la sección 4.3 estima la **ley límite estacionaria** del modelo uniforme. Los cuatro vértices reciben peso ``1/4`` cada uno. En el segundo recuento elegimos una generación común a todas las trayectorias y miramos solo las que aún conservan al menos dos apellidos.

¿Por qué terminan dominando los pares en el segundo recuento? En la matriz triangular de los soportes, las probabilidades de conservar cuatro, tres o dos apellidos son las entradas diagonales de ``Q``. El par tiene la más alta, ``\lambda_0=q(2,2)=1-2^{-999}``. Una población con tres o cuatro apellidos puede perder uno específico con probabilidad de al menos ``(2/3)^{1000}>2^{-999}`` por generación. Los estados con más apellidos, por tanto, pierden masa más deprisa. Desde un par, la única forma de seguir coexistiendo es conservar ese mismo par. La masa en cada par es cuasiestacionaria y cualquier mezcla de las seis también lo es. Al partir de `S1234`, la simetría de los sorteos da el mismo peso a los seis pares.

```math
\lim_{n\to\infty}\mathbb P(X_n=\{A_i,A_j\}\mid T_F>n)=\frac16,\qquad
\mathbb E_\nu[T_F]=2^{999}\ \text{generaciones}.
```

En los **conteos** también podemos decir cómo se reparten las mil personas. Dado el par superviviente, el número con el primero de sus dos apellidos tiene ley ``\operatorname{Binomial}(1000,1/2)`` condicionada a estar entre 1 y 999. Cada nueva generación vuelve a sortear los conteos, mientras que el soporte continúa siendo el mismo.

**Generación de observación** $(@bind corte_pares_wf Select([
    1=>"2 000", 2=>"10¹²⁵", 3=>"10¹⁷⁶", 4=>"10¹⁸⁰", 5=>"2⁹⁹⁹ · una espera media en un par",
    6=>"3 × 2⁹⁹⁹ · tres esperas medias en un par"]; default=5))
"""

# ╔═╡ e66d277a-4ad0-4370-af02-66ee15c1dad7
begin
    """Ley de la riqueza en la generación n, partiendo del soporte de mayor tamaño."""
    function ley_riqueza_wf(t, n::Integer)
        n >= 0 || throw(ArgumentError("La generación debe ser no negativa."))
        kmax = maximum(t.tamanos)
        representantes = [findfirst(==(k), t.tamanos) for k in 1:kmax]
        paso = [sum(t.P[i, t.tamanos .== j]) for i in representantes, j in 1:kmax]
        potencia = BigFloat.(paso)
        log_permanencia = [log1p(-BigFloat(t.delta[i])) for i in representantes]
        masa = zeros(BigFloat, kmax)
        masa[end] = 1
        tramo = big(1)
        pendiente = big(n)
        while pendiente > 0
            if isodd(pendiente)
                masa = transpose(potencia) * masa
            end
            pendiente >>= 1
            iszero(pendiente) && break
            tramo *= 2
            potencia = potencia * potencia
            # En un soporte no se puede salir y regresar. Su diagonal en cada potencia
            # es (1-δ)^tramo. log1p conserva riesgos tan pequeños como 2⁻⁹⁹⁹.
            for k in 2:kmax
                potencia[k,k] = exp(tramo * log_permanencia[k])
            end
        end
        return masa
    end

    """Reconstruye el soporte en la fecha n a partir de sus intervalos de ocupación."""
    function foto_soportes_wf(lote, origen, n::Integer)
        n >= 0 || throw(ArgumentError("La generación debe ser no negativa."))
        B, m = size(lote.R)
        conteo = zeros(Int, m)
        if iszero(n)
            conteo[origen] = B
            return conteo
        end
        for j in 1:m, b in 1:B
            entrada, visitas = lote.primeros[b,j], lote.R[b,j]
            if entrada <= n && (isinf(visitas) || n < entrada + visitas)
                conteo[j] += 1
            end
        end
        return conteo
    end
    nothing
end

# ╔═╡ 91b1fe67-aa64-4295-bf97-09f0b62ef428
let t = teoria_wf, lote = first(lotes_reducidos_wf)
    reloj = big(2)^(t.N-1)
    cortes = [big(2000), big(10)^125, big(10)^176, big(10)^180, reloj, 3reloj]
    n = cortes[corte_pares_wf]
    ley = ley_riqueza_wf(t,n)
    supervivencia = sum(ley[2:end])
    teorica = porcentaje_wf(supervivencia)
    ocupacion = foto_soportes_wf(lote,1,n)
    vivos = sum(ocupacion[t.transitorios])
    B = size(lote.R,1)
    pares = findall(==(2), t.tamanos)
    cond_mc(cuenta) = iszero(vivos) ? "—" : porcentaje_wf(cuenta/vivos)
    tabla = tabla_wf(["Apellidos vivos", "Probabilidad a esta fecha", "Entre supervivientes", "Entre supervivientes, MC"],
        [(k, porcentaje_wf(ley[k]), k>1 ? porcentaje_wf(ley[k]/supervivencia) : "—",
          k>1 ? cond_mc(sum(ocupacion[t.tamanos .== k])) : "—") for k in 4:-1:1])
    por_par = tabla_wf(["Par", "Condicionada a esta fecha", "Monte Carlo", "Límite condicionado"],
        [(join(apellidos4_wf[t.estados[j]], " y "), porcentaje_wf(ley[2]/(length(pares)*supervivencia)),
          cond_mc(ocupacion[j]), "1/6") for j in pares])
    md"""
    **Siguen coexistiendo $(vivos) de $(B) poblaciones** en el lote. La probabilidad teórica es **$(teorica)**. La primera tabla cuenta cuántos apellidos quedan. La segunda identifica a los pares entre **todos** los supervivientes, incluidos los que aún tienen más de dos apellidos.

    $(tabla)

    $(por_par)

    Prueba primero **2 000** y luego **una espera media en un par**. En el primer corte casi todos conservan los cuatro apellidos. En el segundo, cerca del 37 % sigue coexistiendo y prácticamente todos esos supervivientes son pares. La columna teórica eleva la matriz de riqueza de cuatro estados a la generación elegida por cuadrados sucesivos. La columna de Monte Carlo ubica esa fecha entre la entrada y la salida de cada soporte en las mismas historias de la sección 4.3.
    """
end

# ╔═╡ 350e21fc-6749-4533-87db-28ea34dcb7d8
md"""
### 5. Qué cambia bajo transmisión neutral

Con ``\alpha=1``, el número ``m`` de portadores del primer apellido de un par puede cambiar en cada paso. Mientras ambos apellidos estén presentes, hay ``N-1`` valores posibles de ``m``. Sus transiciones forman un bloque positivo ``C_N``. Su autovector izquierdo normalizado ``v_N`` describe el reparto de portadores **dentro de ese par** tras una coexistencia prolongada.

```math
C_N(m,r)=\binom Nr(m/N)^r(1-m/N)^{N-r},\quad 1\le m,r<N,\qquad
v_N C_N=(1-1/N)v_N,\quad \sum_{r=1}^{N-1}v_N(r)=1.
```

La forma de ``v_N`` es la misma para todos los pares por simetría de etiquetas. El **peso de cada par** sí depende de las abundancias iniciales. Si ``y_i=z_{0,i}/N`` y partimos con al menos dos apellidos, la distribución condicionada a una coexistencia muy prolongada asigna al par ``\{i,j\}`` el peso

```math
w_{ij}=\frac{y_i y_j}{\sum_{a<b}y_a y_b}.
```

Así se especifica la ley sobre **composiciones**. Primero se elige el par con pesos ``w_{ij}`` y después se reparte la población según ``v_N``. Bajo esa ley, la probabilidad de fijación en la generación siguiente es ``1/N``. La espera residual media es **1000 generaciones** en el ejemplo neutral, frente a ``2^{999}`` en el uniforme. Ambas cifras se refieren a poblaciones iniciadas en su respectiva ley cuasiestacionaria.
"""

# ╔═╡ 4a277c64-a005-491b-9b35-9f5bcf8eb1c4
PlutoUI.details("Por qué aparecen los productos de frecuencias y la espera de N generaciones", md"""
Sean ``Y_i'=Z_{n+1,i}/N`` y ``y_i=Z_{n,i}/N`` en un paso neutral. Para apellidos distintos, los momentos multinomiales dan

```math
\mathbb E[Y_i'Y_j'\mid\mathbf y]=\lambda_2 y_i y_j,\quad
\mathbb E[Y_i'Y_j'Y_k'\mid\mathbf y]=\lambda_3 y_i y_j y_k,\quad
\lambda_2=1-\frac1N,\qquad \lambda_3=\frac{(N-1)(N-2)}{N^2}.
```

Si el proceso está en un par, ``y_i y_j`` es estrictamente positivo hasta la fijación y vale cero en ambos vértices. Por la primera identidad es un autovector **derecho** positivo del bloque ``C_N``. Perron–Frobenius da su raíz dominante ``\lambda_2`` y un único autovector **izquierdo** normalizado ``v_N``. Esta ley de conteos condicionada es simétrica al intercambiar los dos apellidos.

Cuando hay tres o más apellidos vivos, alguna terna tiene producto de frecuencias al menos ``1/N^3``. La segunda identidad acota la probabilidad de que todavía quede una terna por una constante por ``\lambda_3^n``. Como ``\lambda_3<\lambda_2``, ese aporte decae más rápido que el de los pares. En cada par, el bloque positivo aproxima su composición condicionada a la misma ley ``v_N``. Las trayectorias que entran tarde desde un triple tienen un aporte de orden menor, por la misma cota.

En consecuencia, el momento ``\mathbb E[Y_{n,i}Y_{n,j}]=\lambda_2^n y_{0,i}y_{0,j}`` acaba siendo la masa del par ``\{i,j\}`` multiplicada, asintóticamente, por una constante positiva común a todos los pares, ``\mathbb E_{v_N}[m(N-m)/N^2]``. Al normalizar sobre todos los pares, esa constante se cancela. Así se obtienen los pesos ``w_{ij}``. Miden qué par hay **en una generación muy tardía condicionada a que aún haya coexistencia**. El orden en que se extinguen los apellidos a lo largo de una trayectoria es otra observación.
""")

# ╔═╡ e26b7e53-f1b3-4110-9511-4806717eff69
md"""
#### 5.1 Dentro del par, ¿quedan dos apellidos igualmente abundantes?

Dos poblaciones pueden tener exactamente el par Rodríguez–Martínez y repartirse como ``(500,500)`` o como ``(999,1)``. Llamemos ``U=\min(m,N-m)`` al número de portadores del apellido menos frecuente del par. El gráfico muestra, bajo cada ley cuasiestacionaria, la probabilidad de que ese apellido tenga **a lo sumo** cierto porcentaje de la población. Si eliges **10 %**, estás preguntando con qué frecuencia un par de larga coexistencia sigue vivo con cien portadores o menos en su grupo más pequeño.

**Porcentaje máximo para el menos frecuente** $(@bind umbral_par_wf Slider(1:50; default=10, show_value=true))
"""

# ╔═╡ 401001fc-322b-46a7-be6f-676bb95cffce
begin
    function leyes_minoritaria_wf(N)
        N >= 2 || throw(ArgumentError("Un par requiere al menos dos personas."))
        valores = 1:fld(N,2)
        d = length(valores)
        # r y N-r representan el mismo conteo minoritario. Un empate se cuenta una vez.
        C = Matrix{Float64}(undef,d,d)
        for m in valores
            binomial_neutral = Binomial(N,m/N)
            for r in valores
                C[m,r] = pdf(binomial_neutral,r) + (2r==N ? 0.0 : pdf(binomial_neutral,N-r))
            end
        end
        lambda = 1 - 1/N
        sistema = Matrix(transpose(C)) - lambda*I
        sistema[end,:] .= 1
        objetivo = zeros(d)
        objetivo[end] = 1
        neutral = sistema \ objetivo
        residuo = norm(transpose(C)*neutral - lambda*neutral,1)
        denom = big(2)^N - 2
        uniforme = [(2r==N ? 1 : 2)*binomial(big(N),r)//denom for r in valores]
        return (; N, valores, uniforme, neutral, residuo)
    end
    nothing
end

# ╔═╡ bf1cdc49-0411-4fcc-94ae-82122408b4f6
minoritaria_wf = leyes_minoritaria_wf(teoria_wf.N);

# ╔═╡ c4f5d238-3629-44ed-a32a-60fec5edb5fd
let ley = minoritaria_wf, umbral = umbral_par_wf
    x = [0; 100 .* ley.valores ./ ley.N]
    p = Plots.plot(x, 100 .* [0.0; cumsum(Float64.(ley.uniforme))]; seriestype=:steppost,
        label="Uniforme (α = 0)", color=paleta_wf[2], linewidth=2.5,
        xlabel="Portadores del apellido menos frecuente (% de la población)",
        ylabel="Probabilidad acumulada (%)", ylims=(0,103), xlims=(0,50),
        title="Reparto entre los dos apellidos · N = 1000", legend=:topleft,
        background_color_inside=fondo_wf, size=(790,365), left_margin=6Plots.mm,
        bottom_margin=6Plots.mm, top_margin=3Plots.mm, right_margin=3Plots.mm, fmt=:svg)
    Plots.plot!(p,x, 100 .* [0.0; cumsum(ley.neutral)]; seriestype=:steppost, label="Neutral (α = 1)",
        color=paleta_wf[1], linewidth=2.5)
    Plots.vline!(p,[umbral]; color=nada_wf, linestyle=:dot, label="Umbral elegido")
    p
end

# ╔═╡ 9c1c46f6-bed8-4171-bd3d-4e4b47f21ee1
let ley = minoritaria_wf
    r = fld(umbral_par_wf*ley.N,100)
    uniforme = numero_wf(100*sum(ley.uniforme[1:r]); digitos=4)
    neutral = porcentaje_wf(sum(ley.neutral[1:r]))
    error = numero_wf(ley.residuo; digitos=2)
    md"""
    Con **$(r) portadores o menos** en el grupo minoritario, la probabilidad es **$(uniforme) %** con transmisión uniforme y **$(neutral)** con transmisión neutral. La primera curva acumula las probabilidades de la binomial truncada. En la segunda se resuelve la ecuación para el autovector izquierdo, con suma uno. Agrupar ``m`` con ``N-m`` reduce los 999 conteos a 500 valores del menor. El residuo de la ecuación de cuasiestacionariedad, medido en norma uno, es **$(error)**.
    """
end

# ╔═╡ cb299348-9849-4bab-81a5-eab4d64645fd
md"""
!!! tip "Del experimento a Colombia"
    Ya tenemos dos predicciones que podemos hacer antes de simular. Con transmisión uniforme, cambiar las abundancias iniciales y conservar los mismos apellidos deja intactos los pesos del ganador y del par que coexiste a largo plazo. Bajo neutralidad, la abundancia de cada apellido determina su probabilidad de ganar, y el producto de dos abundancias determina el peso relativo de ese par. Ahora podemos ponerles nombres y comparar esas predicciones con las generaciones que realmente se simularon.
"""

# ╔═╡ 483825a0-85c7-5192-b661-6e3a23810e01
md"""
---

## Parte III. Aplicación a Colombia

### 1. Qué representa la población del ejercicio

Volvamos a la pregunta inicial. ¿Cómo cambia la coexistencia si partimos de las incidencias de apellidos colombianos? Usamos las diez primeras incidencias estimadas por Forebears para Colombia en 2014, incorporadas en este archivo. Su suma define una **población de referencia del modelo** de 6 276 781 portadores, cada uno asignado a una sola categoría. Así, el peso de Rodríguez se calcula entre los diez apellidos del ejercicio. [Incidencias de apellidos en Colombia](https://forebears.io/colombia/surnames)

Se estudia además una población de cuatro apellidos y mil personas. `restos_mayores_wf` multiplica las proporciones de los cuatro primeros por mil, toma las partes enteras y asigna las unidades que faltan a los mayores residuos. Así se obtiene ``(314,241,223,222)``, el origen de los ejemplos anteriores. Al comparar ambas poblaciones cambian el tamaño, el número de apellidos y la composición inicial.
"""

# ╔═╡ ade3c1a4-a0f0-57d0-af06-12033e7b9ec0
let total = sum(z_colombia_wf)
    tabla_wf(["Posición", "Apellido", "Incidencia", "Proporción entre los diez", "Conteo en la versión de cuatro"],
        [(i, apellidos10_wf[i], z_colombia_wf[i], porcentaje_wf(z_colombia_wf[i]/total),
          i<=4 ? string(z_cuatro_wf[i]) : "—") for i in eachindex(apellidos10_wf)])
end

# ╔═╡ ccfdf343-b67d-5b1a-8dac-085f25daff68
md"""
### 2. Cómo se simuló el estudio

Para cada población se simularon **2000 réplicas por escenario** desde la composición observada, con ``\alpha`` igual a ``0``, ``0{,}5``, ``0{,}99``, ``1``, ``1{,}01``, ``1{,}1`` o ``1{,}5``. Las mismas trayectorias se observan en las generaciones ``25``, ``100``, ``500`` y ``2000``. El caso de cuatro apellidos incluyó cuatro orígenes auxiliares y el de diez incluyó su vértice de Rodríguez. Con los lotes hasta fijación neutral y el contraste de la cadena reducida, el diseño principal del proyecto reunió **149 200 trayectorias**.

En cada corte se cuenta qué proporción conserva todos los apellidos iniciales y qué proporción conserva al menos dos. También se calcula la frecuencia media de Rodríguez y la media del índice ``D_n=1-\sum_i (Z_{n,i}/N)^2``. Este último mide la probabilidad de que dos categorías elegidas independientemente según las frecuencias actuales sean diferentes. Un vértice tiene ``D_n=0``.

`lote_conteos_wf` toma las cuatro fotos durante el recorrido y conserva las fijaciones con su fecha y su ganador. En un corte posterior a la fijación, la foto repite el vértice. Las proporciones de ganadores usan el total de 2000 como denominador. Este cuaderno incorpora los resultados del origen observado de `sensibilidad.csv` y `fijaciones.csv` y puede repetir uno de esos lotes al final de esta parte.
"""

# ╔═╡ ca083e29-b71d-5fbc-b73e-8840318b0911
# Datos de sensibilidad y fijación del experimento. Se guardan juntos por escenario y por corte.
# Columnas: caso,N,K,alpha,H,B,semilla,todos,coex,vivos,frecuencia,diversidad,media_fijacion,ganadores...
resultados_col_wf = let
    lineas = split(strip(raw"""
K4,1000,4,0.0,25,2000,100101,2000,2000,4.0,0.2499295000000001,0.7492653769999986,25.0,0,0,0,0
K4,1000,4,0.0,100,2000,100101,2000,2000,4.0,0.24997700000000012,0.7492387069999997,100.0,0,0,0,0
K4,1000,4,0.0,500,2000,100101,2000,2000,4.0,0.2502634999999999,0.7492458010000003,500.0,0,0,0,0
K4,1000,4,0.0,2000,2000,100101,2000,2000,4.0,0.24977350000000004,0.7492590509999997,2000.0,0,0,0,0
K4,1000,4,0.5,25,2000,100201,2000,2000,4.0,0.24941949999999996,0.7489958240000003,25.0,0,0,0,0
K4,1000,4,0.5,100,2000,100201,2000,2000,4.0,0.2494050000000001,0.7490112400000005,100.0,0,0,0,0
K4,1000,4,0.5,500,2000,100201,2000,2000,4.0,0.2502785000000002,0.7490004519999991,500.0,0,0,0,0
K4,1000,4,0.5,2000,2000,100201,2000,2000,4.0,0.24998599999999982,0.7490023649999996,2000.0,0,0,0,0
K4,1000,4,0.99,25,2000,100301,2000,2000,4.0,0.29992949999999996,0.7317752490000002,25.0,0,0,0,0
K4,1000,4,0.99,100,2000,100301,1997,2000,3.9985,0.27834199999999976,0.7161851819999998,100.0,0,0,0,0
K4,1000,4,0.99,500,2000,100301,1847,2000,3.9235,0.25722500000000004,0.7036197859999996,500.0,0,0,0,0
K4,1000,4,0.99,2000,2000,100301,1291,2000,3.639,0.2543764999999997,0.6793367750000002,2000.0,0,0,0,0
K4,1000,4,1.0,25,2000,100401,2000,2000,4.0,0.3163655,0.7256382320000011,25.0,0,0,0,0
K4,1000,4,1.0,100,2000,100401,1968,2000,3.984,0.3212595000000001,0.6714978820000005,100.0,0,0,0,0
K4,1000,4,1.0,500,2000,100401,318,1929,2.77,0.3265219999999998,0.44735110699999964,496.1165,42,9,12,8
K4,1000,4,1.0,2000,2000,100401,0,602,1.31,0.3092014999999999,0.10189493399999999,1406.325,452,342,280,324
K4,1000,4,1.01,25,2000,100501,2000,2000,4.0,0.3332109999999999,0.7175965079999995,25.0,0,0,0,0
K4,1000,4,1.01,100,2000,100501,1652,2000,3.8165,0.40014100000000014,0.5646053149999999,100.0,0,0,0,0
K4,1000,4,1.01,500,2000,100501,0,173,1.0895,0.48917600000000006,0.018420415,318.896,920,382,260,265
K4,1000,4,1.01,2000,2000,100501,0,0,1.0,0.4895,0.0,327.775,979,416,301,304
K4,1000,4,1.1,25,2000,100601,1423,1992,3.6655,0.772373000000001,0.28859000100000015,24.9985,8,0,0,0
K4,1000,4,1.1,100,2000,100601,0,1,1.0005,0.9010975,0.00015697499999999998,40.955,1802,115,42,40
K4,1000,4,1.1,500,2000,100601,0,0,1.0,0.901,0.0,40.9655,1802,116,42,40
K4,1000,4,1.1,2000,2000,100601,0,0,1.0,0.901,0.0,40.9655,1802,116,42,40
K4,1000,4,1.5,25,2000,100701,0,0,1.0,1.0,0.0,9.043,2000,0,0,0
K4,1000,4,1.5,100,2000,100701,0,0,1.0,1.0,0.0,9.043,2000,0,0,0
K4,1000,4,1.5,500,2000,100701,0,0,1.0,1.0,0.0,9.043,2000,0,0,0
K4,1000,4,1.5,2000,2000,100701,0,0,1.0,1.0,0.0,9.043,2000,0,0,0
Colombia10,6276781,10,0.0,25,2000,200101,2000,2000,10.0,0.09999933492979918,0.8999998561126233,25.0,0,0,0,0,0,0,0,0,0,0
Colombia10,6276781,10,0.0,100,2000,200101,2000,2000,10.0,0.10000336119740354,0.8999998565081377,100.0,0,0,0,0,0,0,0,0,0,0
Colombia10,6276781,10,0.0,500,2000,200101,2000,2000,10.0,0.09999834325906855,0.8999998563876984,500.0,0,0,0,0,0,0,0,0,0,0
Colombia10,6276781,10,0.0,2000,2000,200101,2000,2000,10.0,0.09999985422464158,0.8999998584524831,2000.0,0,0,0,0,0,0,0,0,0,0
Colombia10,6276781,10,0.5,25,2000,200201,2000,2000,10.0,0.09999825651078158,0.8999998097011719,25.0,0,0,0,0,0,0,0,0,0,0
Colombia10,6276781,10,0.5,100,2000,200201,2000,2000,10.0,0.0999958974193938,0.8999998092785417,100.0,0,0,0,0,0,0,0,0,0,0
Colombia10,6276781,10,0.5,500,2000,200201,2000,2000,10.0,0.09999822472697387,0.8999998052828028,500.0,0,0,0,0,0,0,0,0,0,0
Colombia10,6276781,10,0.5,2000,2000,200201,2000,2000,10.0,0.10000345551326395,0.8999998092797562,2000.0,0,0,0,0,0,0,0,0,0,0
Colombia10,6276781,10,0.99,25,2000,200301,2000,2000,10.0,0.13304852327968753,0.8983371342563183,25.0,0,0,0,0,0,0,0,0,0,0
Colombia10,6276781,10,0.99,100,2000,200301,2000,2000,10.0,0.1146143053262492,0.8996527600651015,100.0,0,0,0,0,0,0,0,0,0,0
Colombia10,6276781,10,0.99,500,2000,200301,2000,2000,10.0,0.10026331952636239,0.8999927552273371,500.0,0,0,0,0,0,0,0,0,0,0
Colombia10,6276781,10,0.99,2000,2000,200301,2000,2000,10.0,0.09998738828071262,0.8999926432800747,2000.0,0,0,0,0,0,0,0,0,0,0
Colombia10,6276781,10,1.0,25,2000,200401,2000,2000,10.0,0.1438892061870568,0.8971409101244658,25.0,0,0,0,0,0,0,0,0,0,0
Colombia10,6276781,10,1.0,100,2000,200401,2000,2000,10.0,0.1439243271351989,0.8971266176052441,100.0,0,0,0,0,0,0,0,0,0,0
Colombia10,6276781,10,1.0,500,2000,200401,2000,2000,10.0,0.14401455427551166,0.8970644516906005,500.0,0,0,0,0,0,0,0,0,0,0
Colombia10,6276781,10,1.0,2000,2000,200401,2000,2000,10.0,0.14388527280145674,0.8968665143581943,2000.0,0,0,0,0,0,0,0,0,0,0
Colombia10,6276781,10,1.01,25,2000,200501,2000,2000,10.0,0.1586812151802013,0.8950358060562993,25.0,0,0,0,0,0,0,0,0,0,0
Colombia10,6276781,10,1.01,100,2000,200501,2000,2000,10.0,0.2500439965166861,0.8710353106840706,100.0,0,0,0,0,0,0,0,0,0,0
Colombia10,6276781,10,1.01,500,2000,200501,0,0,1.0,1.0,0.0,404.1515,2000,0,0,0,0,0,0,0,0,0
Colombia10,6276781,10,1.01,2000,2000,200501,0,0,1.0,1.0,0.0,404.1515,2000,0,0,0,0,0,0,0,0,0
Colombia10,6276781,10,1.1,25,2000,200601,2000,2000,10.0,0.8668106777184048,0.24495187844022207,25.0,0,0,0,0,0,0,0,0,0,0
Colombia10,6276781,10,1.1,100,2000,200601,0,0,1.0,1.0,0.0,43.525,2000,0,0,0,0,0,0,0,0,0
Colombia10,6276781,10,1.1,500,2000,200601,0,0,1.0,1.0,0.0,43.525,2000,0,0,0,0,0,0,0,0,0
Colombia10,6276781,10,1.1,2000,2000,200601,0,0,1.0,1.0,0.0,43.525,2000,0,0,0,0,0,0,0,0,0
Colombia10,6276781,10,1.5,25,2000,200701,0,0,1.0,1.0,0.0,10.737,2000,0,0,0,0,0,0,0,0,0
Colombia10,6276781,10,1.5,100,2000,200701,0,0,1.0,1.0,0.0,10.737,2000,0,0,0,0,0,0,0,0,0
Colombia10,6276781,10,1.5,500,2000,200701,0,0,1.0,1.0,0.0,10.737,2000,0,0,0,0,0,0,0,0,0
Colombia10,6276781,10,1.5,2000,2000,200701,0,0,1.0,1.0,0.0,10.737,2000,0,0,0,0,0,0,0,0,0
"""), '\n')
    map(lineas) do linea
        c = split(linea,',')
        (; caso=Symbol(c[1]), N=parse(Int,c[2]), K=parse(Int,c[3]), alpha=parse(Float64,c[4]),
            H=parse(Int,c[5]), B=parse(Int,c[6]), semilla=parse(Int,c[7]), todos=parse(Int,c[8]),
            coex=parse(Int,c[9]), vivos=parse(Float64,c[10]), frecuencia=parse(Float64,c[11]),
            diversidad=parse(Float64,c[12]), media_fijacion=parse(Float64,c[13]),
            ganadores=parse.(Int,c[14:end]))
    end
end;

# ╔═╡ b55ff495-8226-5522-97bb-7c3bb58d5a0c
md"""
### 3. Comparar exponentes y horizontes

El primer gráfico coloca las dos poblaciones en la misma escala para el indicador elegido. Las barras, cuando aparecen, son intervalos de Wilson marginales del 95 %. Los exponentes se muestran como escenarios a igual distancia. La tabla y los dos gráficos siguientes detallan la población seleccionada.

**Población para el detalle** $(@bind poblacion_col_wf Select([:K4 => "4 apellidos · 1000 personas", :Colombia10 => "10 apellidos · 6 276 781 personas"]; default=:Colombia10))

**Generación del corte** $(@bind H_col_wf Select(cortes_colombia_wf; default=2000))

**Exponente para el detalle** $(@bind alfa_col_wf Select(opciones_alpha_wf; default=1.0))

**Indicador** $(@bind indicador_col_wf Select([:coex => "Coexisten al menos dos", :todos => "Conservan todos",
    :frecuencia => "Frecuencia media de Rodríguez", :diversidad => "Diversidad de Simpson"]; default=:coex))
"""

# ╔═╡ 146d5a1c-b830-5943-836b-66f1c699452f
begin
    nombres_col_wf = Dict(:K4=>"4 apellidos · 1000 personas", :Colombia10=>"10 apellidos · 6 276 781 personas")
    indicadores_col_wf = Dict(:coex=>"Coexisten al menos dos", :todos=>"Conservan todos",
        :frecuencia=>"Frecuencia media de Rodríguez", :diversidad=>"Diversidad de Simpson")

    function valor_corte_wf(fila, indicador)
        indicador===:coex && return fila.coex/fila.B
        indicador===:todos && return fila.todos/fila.B
        return getproperty(fila,indicador)
    end

    function barras_corte_wf(filas, indicador)
        y = [valor_corte_wf(f,indicador) for f in filas]
        if indicador in (:coex,:todos)
            n = [getproperty(f,indicador) for f in filas]
            intervalos = [wilson_wf(x,f.B) for (x,f) in zip(n,filas)]
            return (100 .* max.(0.0,y .- first.(intervalos)),
                    100 .* max.(0.0,last.(intervalos) .- y))
        end
        return nothing
    end

    function resumen_cortes_wf(lote, caso, alpha, semilla)
        B = length(lote.fijaciones)
        K = count(>(0),lote.z0)
        return map(enumerate(lote.hs)) do (j,h)
            fotos = view(lote.fotos,:,j)
            todos = count(f -> f.vivos==K,fotos)
            coex = count(f -> f.vivos>1,fotos)
            por_apellido = zeros(Int,length(lote.z0))
            restringido = 0
            for (t,ganador) in zip(lote.fijaciones,lote.ganadores)
                restringido += ismissing(t) ? h : min(h,t)
                if !ismissing(t) && t<=h
                    por_apellido[ganador] += 1
                end
            end
            (; caso,N=sum(lote.z0),K,alpha,H=h,B,semilla,todos,coex,
                vivos=mean(f -> f.vivos,fotos), frecuencia=mean(f -> f.frecuencia,fotos),
                diversidad=mean(f -> f.diversidad,fotos), media_fijacion=restringido/B,
                ganadores=por_apellido)
        end
    end
    nothing
end

# ╔═╡ 982f1c9f-ae5a-517e-b01c-4ddffca70ebe
let indicador = indicador_col_wf, h = H_col_wf
    casos = [:K4,:Colombia10]
    escala = indicador === :diversidad ? 1 : 100
    unidad = indicador === :diversidad ? "Índice (0 a 1)" : "Porcentaje"
    paneles = map(enumerate(casos)) do (i,caso)
        serie = sort([f for f in resultados_col_wf if f.caso===caso && f.H==h]; by=f->f.alpha)
        posiciones = collect(eachindex(serie))
        etiquetas = numero_wf.([f.alpha for f in serie])
        y = escala .* [valor_corte_wf(f,indicador) for f in serie]
        p = Plots.plot(posiciones,y; yerror=barras_corte_wf(serie,indicador),
            marker=:circle, markersize=4.5, linewidth=2.3, label=false, color=paleta_wf[i],
            xlabel="Exponente α", ylabel=i==1 ? unidad : "", title=nombres_col_wf[caso],
            xticks=(posiciones,etiquetas), xlims=(0.6,length(serie)+0.4),
            ylims=(-0.025escala,1.05escala), background_color_inside=fondo_wf, fmt=:svg)
        Plots.vline!(p,[findfirst(==(1.0),exponentes_wf)]; label=false,
            color=nada_wf, linestyle=:dot)
        p
    end
    Plots.plot(paneles...; layout=(1,2), size=(820,340), fmt=:svg,
        plot_title="$(indicadores_col_wf[indicador]) · generación $h", plot_titlefontsize=12)
end

# ╔═╡ c74390d3-cd11-5ed8-94d4-33654158ce76
let caso = poblacion_col_wf, h = H_col_wf
    filas = [f for f in resultados_col_wf if f.caso===caso && f.H==h]
    datos = [(numero_wf(f.alpha), porcentaje_wf(f.todos/f.B), porcentaje_wf(f.coex/f.B),
        porcentaje_wf(f.frecuencia), numero_wf(f.diversidad;digitos=4),
        numero_wf(f.media_fijacion), porcentaje_wf(first(f.ganadores)/f.B)) for f in filas]
    tabla = tabla_wf(["α", "Conservan todos", "Coexisten ≥2", "Frecuencia de Rodríguez",
        "Diversidad media", "Media de min(TF,H)", "Rodríguez fijado"], datos)
    escenario = nombres_col_wf[caso]
    md"""
    **$(escenario) · generación $(h)**

    $(tabla)
    """
end

# ╔═╡ 3ad74105-8407-5f74-b6ea-df322d7bee95
let caso = poblacion_col_wf, alpha = alfa_col_wf, metrica = indicador_col_wf
    serie = sort([f for f in resultados_col_wf if f.caso===caso && f.alpha==alpha]; by=f->f.H)
    fila = only(f for f in serie if f.H==H_col_wf)
    etiquetas = caso===:K4 ? apellidos4_wf : apellidos10_wf
    escala = metrica===:diversidad ? 1 : 100
    valor = escala .* [valor_corte_wf(f,metrica) for f in serie]
    posiciones = collect(eachindex(serie))
    a = Plots.plot(posiciones,valor; marker=:circle,markersize=5,linewidth=2.5,color=paleta_wf[2],
        yerror=barras_corte_wf(serie,metrica),xlabel="Generación (cortes)",
        ylims=(-0.025escala,1.05escala), title="$(indicadores_col_wf[metrica])\nα = $(numero_wf(alpha))",
        xticks=(posiciones,string.([f.H for f in serie])),label=false,background_color_inside=fondo_wf,
        fmt=:svg)
    seleccionado = findfirst(==(H_col_wf),[f.H for f in serie])
    Plots.scatter!(a,[seleccionado],[valor[seleccionado]];color=paleta_wf[3],markersize=7,label=false)
    b = Plots.bar(collect(eachindex(etiquetas)),100 .* fila.ganadores ./ fila.B;
        xticks=(collect(eachindex(etiquetas)),etiquetas), xrotation=45, ylims=(0,105),
        ylabel="Porcentaje de todas las réplicas", title="Apellido fijado\nGeneración $(fila.H)",
        color=paleta_wf[1],linecolor=:transparent,label=false,background_color_inside=fondo_wf,
        fmt=:svg)
    Plots.plot(a,b;layout=(1,2),size=(830,405),fmt=:svg, margin=3Plots.mm)
end

# ╔═╡ ad57aeb9-1ab1-5ff5-8079-351e0af95bba
md"""
### 4. Qué ocurrió en estas simulaciones

#### 4.1 Cuatro apellidos con mil personas

Con ``\alpha=0`` y ``0{,}5``, las 2000 réplicas conservaron los cuatro apellidos hasta la generación 2000. Con ``\alpha=0{,}99``, 709 perdieron al menos uno y todas conservaron al menos dos. En neutralidad, 602 seguían en coexistencia, el **30,10 %** del lote. Con ``\alpha=1{,}01``, ninguna seguía en coexistencia y Rodríguez se había fijado en **48,95 %** de las réplicas. Con ``\alpha=1{,}5`` se fijó Rodríguez en todo ese lote y el tiempo medio observado fue 9,04 generaciones.

En el lote neutral seguido hasta fijación desde ``(314,241,223,222)``, Rodríguez ganó **1274 de 4096** veces. El 31,10 % observado se acerca al 31,4 % que da su proporción inicial. En cambio, en la ventana de 2000 generaciones ya había ganado en el 22,60 % de las réplicas. Estos dos porcentajes responden a los dos horizontes.

Hay también una comparación de retornos a conteos con 4096 réplicas por origen bajo ``\alpha=1``. Partiendo de ``B=(999,1,0,0)``, el 36,52 % volvió en una generación y el 55,86 % volvió alguna vez. Desde ``C=(998,2,0,0)``, las proporciones fueron 26,46 % y 59,25 %. Las medias entre quienes volvieron fueron de 5,84 y 12,92 generaciones. Ambos estados siguen teniendo ``M_{ii}=\infty``. Entre estos dos estados, en ese orden, se estimó

```math
\widehat G_{\{B,C\},\{B,C\}}=
\begin{pmatrix}1{,}2446&0{,}9033\\1{,}5110&1{,}4893\end{pmatrix},
\qquad
\widehat{\mathsf N}_{\{B,C\},\{B,C\}}=
\begin{pmatrix}2{,}2446&0{,}9033\\1{,}5110&2{,}4893\end{pmatrix}.
```

#### 4.2 Diez apellidos con sus incidencias originales

Las 2000 trayectorias de cada escenario con ``\alpha\leq1`` conservaron los diez apellidos hasta la generación 2000. Bajo neutralidad, la frecuencia media de Rodríguez permaneció cerca de su 14,39 % inicial. Con ``\alpha=0{,}99``, bajó al 13,30 % para la generación 25 y se acercó al 10 % al final. Ambas poblaciones pueden conservar los mismos apellidos y, aun así, cambiar su reparto interno.

Con ``\alpha=1{,}01`` todas las réplicas conservaban los diez apellidos en la generación 100 y todas habían fijado Rodríguez en la 500. El tiempo medio de fijación fue 404,15 generaciones. Al elevar ``\alpha`` a ``1{,}1`` y ``1{,}5``, la espera media observada bajó a 43,53 y 10,74 generaciones. Para exponentes finitos, cada apellido presente conserva una probabilidad positiva de fijarse en la cadena teórica.

En el escenario neutral, ningún vector visitado en tiempo positivo coincidió con la composición inicial de diez conteos dentro de la ventana. Como los diez apellidos seguían presentes, esos retornos quedaron censurados. Por otra parte, con ``\alpha=1{,}01``, el vértice de Rodríguez estuvo ocupado desde la fecha de fijación. Como el promedio exacto del lote fue 404,1515, el promedio de visitas hasta la generación 2000 es ``2001-404{,}1515=1596{,}8485``.

!!! tip "Del dato inicial al escenario"
    Las incidencias iniciales anclan el experimento en una población de referencia. Los exponentes son escenarios elegidos para comparar reglas de transmisión. Harían falta observaciones de varias generaciones para estimar ese mecanismo para Colombia o traducir la escala del modelo a años.
"""

# ╔═╡ 3ef6488a-646d-5eb4-9f69-74c08b3ccd03
md"""
### 5. Equilibrio y coexistencia en los apellidos de Colombia

#### 5.1 Qué apellido termina fijado

Empecemos por Rodríguez. Con los diez apellidos, la transmisión uniforme le da probabilidad eventual de fijación ``1/10``. Bajo neutralidad la probabilidad pasa a ``903\,289/6\,276\,781``, cerca del **14,39 %**. Sin embargo, ninguna de las 2000 réplicas neutrales alcanzó un vértice en las primeras 2000 generaciones. En una población de este tamaño, ese horizonte puede ser corto para observar un desenlace cuya probabilidad conocemos exactamente.

Elige la población, el exponente y la generación en la sección 3. Las dos columnas centrales son los pesos **exactos** de los vértices en las leyes límite bajo las dos reglas de referencia. La última columna mide fijaciones **ya ocurridas** en el escenario elegido. Si ``c_i(H)=\mathbb P(\mathbf Z_H=N\mathbf e_i)``, la probabilidad eventual de ganar está entre ``c_i(H)`` y ``c_i(H)+\mathbb P(T_F>H)``. La simulación estima ambas cantidades. Si cambia el exponente, la familia de distribuciones estacionarias sigue siendo la de la sección I.6.1, aunque cambien los pesos seleccionados desde el origen.
"""

# ╔═╡ 79d1745d-1057-4e6d-938d-2e0d652b0979
let caso = poblacion_col_wf, a = alfa_col_wf, h = H_col_wf
    f = only(f for f in resultados_col_wf if f.caso===caso && f.alpha==a && f.H==h)
    z, nombres = caso===:K4 ? (z_cuatro_wf,apellidos4_wf) : (z_colombia_wf,apellidos10_wf)
    escenario, exponente = nombres_col_wf[caso], numero_wf(a)
    tabla = tabla_wf(["Vértice (único apellido)", "Límite α = 0", "Límite α = 1", "Fijado a H en el lote elegido"],
        [(nombres[i], porcentaje_wf(1//length(z)), porcentaje_wf(z[i]//sum(z)),
          porcentaje_wf(f.ganadores[i]/f.B)) for i in eachindex(z)])
    titulo = Markdown.parse("**$escenario · α = $exponente · generación $h**")
    lectura = Markdown.parse("Quedan **$(f.coex) de $(f.B)** réplicas con varios apellidos. Una trayectoria que todavía coexiste puede aportar un ganador en una generación posterior.")
    Markdown.MD(Any[titulo, tabla, lectura])
end

# ╔═╡ f739e9ca-f066-48c4-96e6-4c6d6aef9b99
md"""
#### 5.2 Qué pares encontramos si la coexistencia se prolonga

Pensemos ahora en las poblaciones que llegan a una generación muy tardía sin haberse fijado. En el modelo uniforme, cada uno de los ``\binom K2`` pares accesibles recibe la misma probabilidad condicionada. La razón vista con cuatro apellidos también vale con diez. Para cualquier soporte de tamaño al menos tres, la probabilidad de perder un apellido concreto es al menos ``(2/3)^N``. En ambas poblaciones supera la probabilidad de fijación ``2^{1-N}`` desde un par. La simetría entre etiquetas decide los pesos entre los pares que quedan.

En el modelo neutral, los pesos son proporcionales a ``z_{0,i}z_{0,j}``. La tabla aplica los dos cálculos a las incidencias de la población elegida. Por ejemplo, con los diez apellidos el par Rodríguez–Martínez pasa de **2,22 %** bajo transmisión uniforme a **3,53 %** bajo neutralidad. Son probabilidades de **qué pareja coexiste en esa generación** entre las poblaciones supervivientes. Para obtener la probabilidad de que Rodríguez esté presente con *cualquier* compañero se suman las filas que lo incluyen.
"""

# ╔═╡ 1b9216e3-ad31-4ab8-986b-4ed1714412a4
let caso = poblacion_col_wf
    z, nombres = caso===:K4 ? (z_cuatro_wf,apellidos4_wf) : (z_colombia_wf,apellidos10_wf)
    N, K = sum(z), length(z)
    pares = [(i,j) for i in 1:K for j in (i+1):K]
    productos = [big(z[i])*z[j] for (i,j) in pares]
    pesos = productos .// sum(productos)
    filas = [(nombres[i] * " y " * nombres[j], porcentaje_wf(1//length(pares)), porcentaje_wf(pesos[k]))
             for (k,(i,j)) in enumerate(pares)]
    columnas = ["Par superviviente", "Límite condicionado α = 0", "Límite condicionado α = 1"]
    visibles = min(6, length(filas))
    primeras = filas[1:visibles]
    if visibles < length(filas)
        push!(primeras, ("Otros $(length(filas)-visibles) pares",
            porcentaje_wf((length(filas)-visibles)//length(filas)), porcentaje_wf(sum(pesos[visibles+1:end]))))
    end
    tabla = tabla_wf(columnas, primeras)
    resto = visibles == length(filas) ? md"" : PlutoUI.details(
        "Ver los pesos de los $(length(pares)) pares", tabla_wf(columnas,filas))
    con_primero = sum(pesos[k] for (k,(i,j)) in enumerate(pares) if i==1)
    uniforme, neutral = porcentaje_wf(2//K), porcentaje_wf(con_primero)
    poblacion = caso===:K4 ? "1 000" : "6 276 781"
    escenario = nombres_col_wf[caso]
    titulo = Markdown.parse("**$escenario · pesos teóricos entre supervivientes tardíos**")
    lectura = Markdown.parse("""
    Entre quienes aún coexisten, la probabilidad límite de que Rodríguez forme parte del par es **$uniforme** con transmisión uniforme y **$neutral** bajo neutralidad. En el par uniforme, el reparto de portadores sigue una binomial con ``N`` ensayos y probabilidad ``1/2``, condicionada a que ambos apellidos estén presentes. En el par neutral, ese reparto está determinado por el autovector izquierdo ``v_N`` de la sección II.5.

    Partiendo de cada ley cuasiestacionaria, la espera media restante hasta la fijación es ``2^{$(N-1)}`` generaciones con transmisión uniforme y **$poblacion** bajo neutralidad.
    """)
    Markdown.MD(Any[titulo, tabla, resto, lectura])
end

# ╔═╡ ca44b3ec-ba1b-4abd-8b55-9e3326bd3869
md"""
#### 5.3 Qué se alcanza a ver en las simulaciones

Para los demás exponentes también podemos definir una ley cuasiestacionaria **en un par concreto**. Se usa el bloque binomial de II.5 con probabilidad ``m^\alpha/(m^\alpha+(N-m)^\alpha)``. El bloque es positivo y su autovector izquierdo de Perron normalizado da la ley dentro de ese par. Identificar el límite alcanzado desde los cuatro o diez apellidos exige además estudiar los otros bloques transitorios y las entradas a cada par.

Los cuatro cortes guardados permiten hacer una pregunta para **cada exponente**. ¿Qué diversidad tenían las poblaciones que seguían coexistiendo a esa fecha? Si ``s`` de las ``B`` réplicas siguen con varios apellidos, la riqueza media entre ellas es ``(B\bar L-(B-s))/s``, pues cada réplica fijada aporta exactamente un apellido a la suma total. De igual manera, las fijadas aportan diversidad de Simpson cero. La media condicionada de la diversidad es entonces ``B\bar D/s``.
"""

# ╔═╡ 31088519-ef7e-4b77-bfc3-27112761f0fc
begin
    function entre_supervivientes_wf(f)
        s = f.coex
        iszero(s) && return (; todos=missing, riqueza=missing, diversidad=missing, rodriguez=missing)
        return (; todos=f.todos/s, riqueza=(f.B*f.vivos-(f.B-s))/s,
            diversidad=f.B*f.diversidad/s, rodriguez=(f.B*f.frecuencia-first(f.ganadores))/s)
    end
    nothing
end

# ╔═╡ 87b3919f-39e8-4265-8419-d3ad23ff4d67
let caso = poblacion_col_wf, a = alfa_col_wf
    serie = sort([f for f in resultados_col_wf if f.caso===caso && f.alpha==a]; by=f->f.H)
    escenario, exponente = nombres_col_wf[caso], numero_wf(a)
    filas = map(serie) do f
        c = entre_supervivientes_wf(f)
        (f.H, "$(f.coex) / $(f.B)", porcentaje_wf(c.todos), numero_wf(c.riqueza; digitos=4),
         numero_wf(c.diversidad; digitos=4), porcentaje_wf(c.rodriguez))
    end
    tabla = tabla_wf(["Generación", "Supervivientes", "Conservan todos", "Apellidos vivos (media)",
                      "Simpson (media)", "Cuota de Rodríguez (media)"], filas)
    md"""
    **$(escenario) · α = $(exponente)**. Las cuatro últimas columnas usan como denominador las réplicas supervivientes de esa fila. El guion indica que ninguna llegó en coexistencia.

    $(tabla)

    Con diez apellidos y ``\alpha=1``, las 2000 poblaciones aún conservan los diez en el último corte. Con ``\alpha=1{,}01`` hay 2000 supervivientes en la generación 100 y ninguno en la 500. El primer resultado describe una población todavía lejos de la mezcla límite de pares. El segundo deja el reparto condicionado sin observaciones en ese corte. Con cuatro apellidos bajo neutralidad, en cambio, en la generación 2000 quedan **602** supervivientes, con **2,03** apellidos por población en promedio.
    """
end

# ╔═╡ 8dd465af-be9c-4799-abc8-e06e46c17f3f
md"""
**Una comprobación neutral con una cantidad observable.** Al sumar la identidad de los productos de frecuencias de II.5 sobre todos los pares obtenemos ``\mathbb E[D_n]=(1-1/N)^nD_0`` para la diversidad de Simpson. Esta curva usa toda la población inicial de réplicas. Al retirar las fijadas, que aportaban diversidad cero, la media de quienes todavía coexisten puede ser mucho mayor. El gráfico mantiene ``\alpha=1`` y responde al selector de población.

En la generación 2000, la diversidad media de **todas** las poblaciones de cuatro apellidos fue 0,1019 y la teoría da 0,1006. Entre las 602 que seguían coexistiendo, la media subió a 0,3385. Con diez apellidos las 2000 réplicas seguían en coexistencia, por lo que las dos marcas de Monte Carlo se superponen.
"""

# ╔═╡ abd820a7-f361-4df7-a56d-397911b6bab7
let caso = poblacion_col_wf
    z = caso===:K4 ? z_cuatro_wf : z_colombia_wf
    serie = sort([f for f in resultados_col_wf if f.caso===caso && isone(f.alpha)]; by=f->f.H)
    N = sum(z)
    D0 = 1-sum(abs2,z./N)
    hs = [f.H for f in serie]
    ns = 0:10:maximum(hs)
    p = Plots.plot(ns, [D0*exp(n*log1p(-1/N)) for n in ns];
        label="Teoría · todas", color=paleta_wf[1], linewidth=2.5,
        xlabel="Generación", ylabel="Diversidad media de Simpson",
        title="Diversidad neutral · " * nombres_col_wf[caso],
        ylims=(0,1), legend=:bottomleft, background_color_inside=fondo_wf, size=(790,365),
        left_margin=6Plots.mm, bottom_margin=6Plots.mm, top_margin=3Plots.mm, right_margin=3Plots.mm, fmt=:svg)
    Plots.scatter!(p, hs, [f.diversidad for f in serie]; label="Monte Carlo · todas",
        color=paleta_wf[1], marker=:circle, markersize=6)
    Plots.scatter!(p, hs, [entre_supervivientes_wf(f).diversidad for f in serie];
        label="Monte Carlo · siguen coexistiendo", marker=:xcross, color=paleta_wf[3], markersize=6)
    p
end

# ╔═╡ 1c343c17-3073-419a-8927-fb854dc68695
md"""
### 6. Repetir el escenario seleccionado

El recuadro ejecuta de nuevo las 2000 réplicas con la semilla y los cuatro cortes del archivo de resultados. Es una comprobación de la simulación con los datos incorporados. La ejecución puede tardar unos segundos, especialmente cuando todas las trayectorias llegan a la generación 2000.

$(@bind repetir_col_wf CheckBox(default=false)) Repetir el escenario elegido
"""

# ╔═╡ 9bb1d400-311a-554e-81b0-5f1b42ada8a9
if repetir_col_wf
    let caso = poblacion_col_wf, a = alfa_col_wf
        referencia = sort([f for f in resultados_col_wf if f.caso===caso && f.alpha==a];by=f->f.H)
        inicial = caso===:K4 ? z_cuatro_wf : z_colombia_wf
        B = first(referencia).B
        semilla = first(referencia).semilla
        lote = lote_conteos_wf(inicial,a,B;horizonte=last(cortes_colombia_wf),
            cortes=cortes_colombia_wf,semilla)
        repeticion = resumen_cortes_wf(lote,caso,a,semilla)
        tabla_wf(["Generación", "Coexisten, archivo", "Coexisten, repetición", "Fijaciones por apellido coinciden",
            "Frecuencia media de Rodríguez, repetición"],
            [(ref.H, ref.coex, sim.coex, ref.ganadores==sim.ganadores ? "Sí" : "No",
              porcentaje_wf(sim.frecuencia)) for (ref,sim) in zip(referencia,repeticion)])
    end
end

# ╔═╡ 6230fd2a-db1d-5304-8efc-d6b2bb714acb
md"""
### 7. Qué aprendemos al comparar las dos escalas

La regla de transmisión determina cuánto pesa la composición de hoy en la generación siguiente. Cerca de ``\alpha=1``, cambios de unas centésimas alteraron mucho los horizontes de coexistencia en las dos poblaciones estudiadas. En el modelo finito todos los caminos terminan en un solo apellido casi seguramente. El cálculo exacto dice cuáles son los desenlaces posibles y Monte Carlo muestra cuántas generaciones podemos pasar sin observarlos.

La reducción a soportes nos permitió medir tiempos de fijación que el recorrido generación por generación no alcanzaría. Los conteos completos mostraron cómo cambia el peso de cada apellido mientras coexiste con otros. Con los diez apellidos colombianos y transmisión neutral, Rodríguez tiene **14,39 %** de probabilidad de ser el ganador y **27,46 %** de pertenecer al par en una población que sigue coexistiendo a muy largo plazo. La primera cifra pondera un vértice de la ley estacionaria límite. La segunda suma los pesos de nueve pares de la ley cuasiestacionaria seleccionada por los conteos iniciales.

### Referencias y reproducción

- Roitershtein, A., Rastegar, R., Chapkin, R. S. e Ivanov, I. (2023). *Extinction scenarios in evolutionary processes: a multinomial Wright–Fisher approach*. `Journal of Mathematical Biology`, 87, 63. La sección 2.2 presenta el marco multinomial. [Artículo de acceso abierto](https://pmc.ncbi.nlm.nih.gov/articles/PMC10586398/)
- Kemeny, J. G. y Snell, J. L. (1960). *Finite Markov Chains*, sección 6.3. Criterio de agrupabilidad.
- Darroch, J. N. y Seneta, E. (1965). *On quasi-stationary distributions in absorbing discrete-time finite Markov chains*. `Journal of Applied Probability`, 2, 88–100. La caracterización por autovectores se aplica aquí a los bloques transitorios de nuestro modelo. [Artículo](https://doi.org/10.2307/3211876)
- Departamento de Matemáticas, Universidad Nacional de Colombia. *Clasificación de estados de una Cadena de Markov*. Material del curso para el primer paso positivo, visitas y recurrencia.
- La formulación y los contrastes del proyecto se desarrollan en `Modelo_generalizado_wright_fisher.md`, `INFORME_MODELO_WRIGHT_FISHER.md`, `Calculos_Ejemplo_modelo_Reducido.md`, `Teoria_y_contraste_modelo_reducido.md` y `Aplicacion_y_clasificacion.md`. `wright_fisher_reducido.jl` contiene la primera versión del contraste interactivo de soportes.
- Los scripts de Wright–Fisher reproducen los cálculos y archivos de resultados del proyecto. `run_simulation.jl` y `experimentos_parejas.jl` pertenecen a los modelos de ramificación y por parejas. Sirven como antecedentes del trabajo con trayectorias y experimentos reproducibles.

Este archivo guarda su entorno de Julia y las funciones y datos usados por las celdas. Se puede abrir directamente en Pluto con Julia 1.12. Si los paquetes aún no están instalados, Pluto los prepara al abrirlo. [Entornos incorporados en Pluto](https://plutojl.org/en/docs/packages/)
"""

# ╔═╡ 00000000-0000-0000-0000-000000000001
PLUTO_PROJECT_TOML_CONTENTS = """
[deps]
Distributions = "31c24e10-a181-5473-b8eb-7969acd0382f"
LinearAlgebra = "37e2e46d-f89d-539d-b4ee-838fcccc9c8e"
Plots = "91a5bcdd-55d7-5caf-9e0b-520d859cae80"
PlutoUI = "7f904dfe-b85e-4ff6-b463-dae2292396a8"
Printf = "de0858da-6303-5e67-8744-51eddeeeb8d7"
Random = "9a3f8284-a2c9-5f02-9a11-845980a1fd5c"
Statistics = "10745b16-79ce-11e8-11f9-7d13ad32a3b2"

[compat]
Distributions = "~0.25.134"
Plots = "~1.41.7"
PlutoUI = "~0.7.84"
"""

# ╔═╡ 00000000-0000-0000-0000-000000000002
PLUTO_MANIFEST_TOML_CONTENTS = """
# This file is machine-generated - editing it directly is not advised

julia_version = "1.13.0"
manifest_format = "2.1"
project_hash = "281be4a0ffe8fcd09b7980a72135fce96e426d8d"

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
version = "1.11.103+0"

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
# ╟─68d49678-7984-59ef-9ed4-402bea7bcfbc
# ╟─cc469b20-9772-53fd-adbb-c2e22c6e9038
# ╟─a9c2d47b-732e-5969-8b4c-c0dd20ce3717
# ╟─be993199-433d-5f31-9556-481d76bf2ab4
# ╟─e5edf91b-5497-5936-bffd-c69b73e2a693
# ╟─68309cf5-bd63-54dc-8fc8-32f27990d584
# ╟─a56f1603-f316-5d80-80ac-125803d15d21
# ╟─aba2cb0d-b633-5b0e-894d-ef7f769d2230
# ╟─3f438eab-e3c7-5dc8-b93c-b7ab8c590bdf
# ╟─ecbe051b-2ce0-5d98-b098-4fa4fe9fb391
# ╟─fdd82dea-d4db-4dc0-b837-5512faf37d6b
# ╟─06c34055-7a00-5429-bb5d-7218abef57b9
# ╟─4dbc66cc-2f57-5224-9ba2-76ce0f2018eb
# ╟─f953a783-990f-4932-a697-30c0ee2eb1ce
# ╟─41946f85-2745-43cd-ae73-cd4a175efdcd
# ╟─af0f3c05-9625-4165-8077-c0dd6fee4297
# ╟─f3e8b3bb-7ec3-530d-bb74-56988dd199ad
# ╟─196cb281-d81b-5e8f-81cc-289dc1427c7a
# ╟─af021a10-65f9-5183-b374-e209dad208e5
# ╟─20d749f1-8682-51ee-b2da-60476e866d50
# ╟─7b131608-d0f9-5bc4-b3ae-6ccb33fc47c5
# ╟─13f5455f-38c5-51e3-9d09-026379101990
# ╟─6972cd73-eef7-5998-9c44-0befcb4a8884
# ╟─60df8e79-4bec-51a7-a359-ced12b1cab24
# ╟─15194524-c30f-5990-a365-7bab48b519ec
# ╟─9b4e4dc8-b0c1-5133-b524-f42d1f79102f
# ╟─2b3430d4-49cb-5ca1-af0f-e7554145570d
# ╟─e0e786f5-e557-56d3-89a2-d286c2d14de7
# ╟─c40bced3-c6b1-5441-a73a-0061f710c489
# ╟─83ebfa0d-23f8-5538-8787-b31f996b7403
# ╟─85f4aa34-b970-56b4-af2e-cb8cd2f29f01
# ╟─d6b02638-b772-5a4b-846e-38f3ffca9921
# ╟─02f5a000-0e69-5284-af8f-f3987acbf5b1
# ╟─da7b830c-652e-5f1d-9958-52d9dfa4dff9
# ╟─d95a64d0-3c3c-5308-992a-4ead44f8860b
# ╟─3d3417b5-e815-57ee-82d8-a24ebb4fbb22
# ╟─91135aa3-b8f2-51b4-9d71-5870c4b216dd
# ╟─51d0a81d-5654-554d-95e3-2adbe9976ad4
# ╟─9e591148-68d6-5c2c-8522-a3d2708dd922
# ╟─467ad175-8cf5-5916-ba2f-01ca38d70571
# ╟─da38bd42-2380-577c-bbf3-1c7fd9bdc538
# ╟─d110cc54-5d81-57ef-abbd-77a57d0239e1
# ╟─6cf13190-4aeb-5ad9-b612-18e978beb845
# ╟─805e06c8-bdf6-555f-919b-6541884fe5f5
# ╟─1c19ccc7-09fa-59a9-90bf-b058a07d8912
# ╟─331177ff-ead5-5471-9ee2-4483a02bfe16
# ╟─1dae6622-a09f-5886-bda3-dfd1e1c9a067
# ╟─59d9301b-c777-504d-ab60-adaeb7d47b15
# ╟─e4c8e430-77ff-570a-8471-a7d98b83cff9
# ╟─453fcc9c-a36c-5705-b654-4e9035f094d4
# ╟─59301655-f309-5d35-9f0e-d15fe7874d9f
# ╟─859952da-8b69-5804-a4a1-7c778a9fdb17
# ╟─f62f7874-5ac5-5168-8a93-0879cf33543c
# ╟─5703c867-b7e8-5622-9987-d375a464bc97
# ╟─e92a851d-6f5f-5a68-8663-7cdd9d223603
# ╟─dec13645-760b-5b49-930f-c1f690004268
# ╟─f38c0cde-865c-52f6-ab39-91ac8273f2e4
# ╟─eb93e8ea-02ea-56f3-85fc-6f23478a1ac9
# ╟─e66d277a-4ad0-4370-af02-66ee15c1dad7
# ╟─91b1fe67-aa64-4295-bf97-09f0b62ef428
# ╟─350e21fc-6749-4533-87db-28ea34dcb7d8
# ╟─4a277c64-a005-491b-9b35-9f5bcf8eb1c4
# ╟─e26b7e53-f1b3-4110-9511-4806717eff69
# ╟─401001fc-322b-46a7-be6f-676bb95cffce
# ╟─bf1cdc49-0411-4fcc-94ae-82122408b4f6
# ╟─c4f5d238-3629-44ed-a32a-60fec5edb5fd
# ╟─9c1c46f6-bed8-4171-bd3d-4e4b47f21ee1
# ╟─cb299348-9849-4bab-81a5-eab4d64645fd
# ╟─483825a0-85c7-5192-b661-6e3a23810e01
# ╟─ade3c1a4-a0f0-57d0-af06-12033e7b9ec0
# ╟─ccfdf343-b67d-5b1a-8dac-085f25daff68
# ╟─ca083e29-b71d-5fbc-b73e-8840318b0911
# ╟─b55ff495-8226-5522-97bb-7c3bb58d5a0c
# ╟─146d5a1c-b830-5943-836b-66f1c699452f
# ╟─982f1c9f-ae5a-517e-b01c-4ddffca70ebe
# ╟─c74390d3-cd11-5ed8-94d4-33654158ce76
# ╟─3ad74105-8407-5f74-b6ea-df322d7bee95
# ╟─ad57aeb9-1ab1-5ff5-8079-351e0af95bba
# ╟─3ef6488a-646d-5eb4-9f69-74c08b3ccd03
# ╟─79d1745d-1057-4e6d-938d-2e0d652b0979
# ╟─f739e9ca-f066-48c4-96e6-4c6d6aef9b99
# ╟─1b9216e3-ad31-4ab8-986b-4ed1714412a4
# ╟─ca44b3ec-ba1b-4abd-8b55-9e3326bd3869
# ╟─31088519-ef7e-4b77-bfc3-27112761f0fc
# ╟─87b3919f-39e8-4265-8419-d3ad23ff4d67
# ╟─8dd465af-be9c-4799-abc8-e06e46c17f3f
# ╟─abd820a7-f361-4df7-a56d-397911b6bab7
# ╟─1c343c17-3073-419a-8927-fb854dc68695
# ╟─9bb1d400-311a-554e-81b0-5f1b42ada8a9
# ╟─6230fd2a-db1d-5304-8efc-d6b2bb714acb
# ╟─00000000-0000-0000-0000-000000000001
# ╟─00000000-0000-0000-0000-000000000002
