# Modelo reducido uniforme con 1000 personas y cuatro apellidos

El cálculo exacto y el acelerador concuerdan a la escala del error de Monte Carlo. Se reconstruyeron las matrices completas para los 15 soportes. Con 2048 trayectorias por origen, la mayor discrepancia relativa en el número esperado de visitas fue de −19,33 %, al pasar de los cuatro apellidos al par $\{2,4\}$. En una repetición independiente con 16.384 trayectorias desde ese origen fue de −0,12 %. **Todos los retornos observados ocurrieron en la generación 1.** El tiempo medio de recurrencia de los 11 soportes transitorios es infinito porque la ley teórica asigna probabilidad positiva a que el soporte se pierda en ese primer paso. [Comparación por par de estados](resultados/teoria_reducida/comparacion_por_par.csv) · [Repetición independiente](resultados/teoria_reducida/repeticion_independiente.csv)

## Matriz de transición

La generación tiene $N=1000$ personas. Con $\alpha=0$ cada una elige, independientemente, uno de los apellidos presentes con igual probabilidad. El estado es el soporte $S$ de apellidos vivos. `S1234` designa $\{1,2,3,4\}$, `S123` designa $\{1,2,3\}$, y así sucesivamente. Filas y columnas siguen el orden del ejemplo del proyecto, primero los 11 estados transitorios y después los cuatro absorbentes. Cada fila condiciona en $X_0=S$ y, por ello, es válida para cualquier inicialización que asigne probabilidad positiva a ese soporte. [Formulación del modelo reducido](Modelo-2-Reducido.md)

Si $T\subseteq S$, $j=|T|$ y $k=|S|$, se cuentan las asignaciones de los 1000 individuos que ocupan **todos** los apellidos de ese $T$ específico. Por inclusión-exclusión,

$$
a_j=\sum_{\ell=0}^j(-1)^\ell\binom{j}{\ell}(j-\ell)^{1000},
\qquad P_{ST}=\mathbf 1_{\{T\subseteq S\}}\frac{a_j}{k^{1000}}.
$$

Para este ejemplo, $a_1=1$, $a_2=2^{1000}-2$, $a_3=3^{1000}-3\cdot2^{1000}+3$ y $a_4=4^{1000}-4\cdot3^{1000}+6\cdot2^{1000}-4$. Por ejemplo, la fila de $S=\{1,2\}$ tiene exactamente tres entradas positivas,

$$
P_{S,S}=1-2^{-999},\qquad P_{S,\{1\}}=P_{S,\{2\}}=2^{-1000}.
$$

La matriz de $15\times15$ se calculó con fracciones de enteros de precisión arbitraria (`Rational{BigInt}` en Julia). Esto conserva tanto $4^{-1000}\approx8{,}70981\times10^{-603}$ como la diferencia entre $1$ y $1-2^{-999}$. [Matriz de transición exacta](resultados/teoria_reducida/P.csv)

## Tiempos y probabilidades de primer retorno

La presentación define $T^+_{ij}=\inf\{n\ge1:X_n=j\mid X_0=i\}$ y $F_{ij}=\Pr_i(T^+_{ij}<\infty)$. Al salir de un soporte, se pierde al menos un apellido que ya no puede reaparecer. Escribiendo $\delta_i=1-P_{ii}$, se obtiene **toda la distribución del primer retorno**,

$$
\Pr_i(T^+_{ii}=1)=F_{ii}=1-\delta_i,\qquad
\Pr_i(2\le T^+_{ii}<\infty)=0,\qquad
\Pr_i(T^+_{ii}=\infty)=\delta_i.
$$

| Apellidos vivos | Número de estados | Probabilidad de no retornar $\delta_i$ | $M_{ii}=\mathbb E_i[T^+_{ii}]$ | Espera media hasta **salir** del soporte |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 1 | $4{,}60599416\times10^{-125}$ | $\infty$ | $2{,}17108395\times10^{124}$ |
| 3 | 4 | $2{,}43143240\times10^{-176}$ | $\infty$ | $4{,}11280199\times10^{175}$ |
| 2 | 6 | $1{,}86652724\times10^{-301}$ | $\infty$ | $5{,}35754304\times10^{300}$ |
| 1 | 4 | $0$ | $1$ | $\infty$ |

El promedio del primer retorno **condicionado a retornar** es 1 en los 15 estados. Su promedio incondicional es infinito en los 11 transitorios porque existe masa en $+\infty$. En las 30.720 trayectorias del contraste inicial, la media muestral del primer retorno dio 1 para cada origen. Desde el soporte completo, la probabilidad de observar siquiera un primer paso sin retorno en 2048 réplicas es a lo sumo $2048\,\delta_4<9{,}44\times10^{-122}$. El reloj acelerado sí permite medir $\delta_4$ a partir del tiempo hasta la primera extinción. [Retorno y espera de salida en los 15 estados](resultados/teoria_reducida/retornos_y_reloj.csv) · [Presentación del curso, diapositivas 4–8 y 19–21, copia local](<../../../../Material_de_estudio/Presentaciones/Clasificación de estados de una Cadena de Markov.pdf>)

También se calcularon las primeras llegadas entre estados distintos. Para cualquier $n\ge1$, si $D_j$ es diagonal, con un cero en $j$ y unos en las demás posiciones, el vector de masas es

$$
\big(\Pr_i(T^+_{ij}=n)\big)_i=(P D_j)^{n-1}P_{\cdot j}.
$$

La función `primer_paso_reducido(t,j,n)` evalúa esta expresión para un paso finito dado. Se guardaron para los 225 pares la masa en 1, la masa en infinito, la media condicional a llegar y la media incondicional $M_{ij}$. Para calcular la media condicional se resuelve $x_{ij}=F_{ij}+\sum_{k\ne j}P_{ik}x_{kj}$, con $x_{ij}=\sum_{n\ge1}n\Pr_i(T^+_{ij}=n)$ y valor cero en destinos inaccesibles. Luego se divide $x_{ij}$ entre $F_{ij}$ cuando es positivo. Por ejemplo, cuando se llega desde `S1234` a `S123`, la llegada tarda en promedio $2{,}17108\times10^{124}$ generaciones según la teoría y $2{,}21852\times10^{124}$ entre las réplicas que llegaron. [Primeros pasos y medias exactas](resultados/teoria_reducida/primeros_pasos_exactos.csv) · [Matriz exacta de probabilidades de llegada y retorno](resultados/teoria_reducida/F.csv)

## Ley del número de visitas, $G$ y la fundamental

Para el origen $i$, la entrada aleatoria de visitas se define como $R_{ij}=\sum_{n=1}^{\infty}\mathbf 1_{\{X_n=j\}}$. Su valor cambia entre trayectorias. La matriz teórica especifica la **distribución de cada entrada**. En todos los casos $\Pr_i(R_{ij}=0)=1-F_{ij}$. Si $j$ es transitorio,

$$
\Pr_i(R_{ij}=m)=F_{ij}\,\delta_j(1-\delta_j)^{m-1},\quad m=1,2,\dots,
\qquad \Pr_i(R_{ij}=\infty)=0.
$$

Si $j$ es absorbente, la masa $F_{ij}$ corresponde a infinitas visitas y la masa restante a cero visitas. El archivo de leyes contiene los parámetros racionales exactos para los 225 pares. Un segundo archivo muestra una realización con una trayectoria del acelerador por origen. [Leyes de $R$](resultados/teoria_reducida/R_ley.csv) · [Ejemplo de la matriz de visitas observadas](resultados/teoria_reducida/R_una_trayectoria_por_origen.csv)

La media de cada entrada es $G_{ij}=\mathbb E_i[R_{ij}]$. Para un destino transitorio vale $F_{ij}/\delta_j$. Para un absorbente accesible vale $\infty$, y para un destino inaccesible vale cero. En el bloque transitorio, la matriz fundamental cuenta además el instante inicial. Se escribe $Q=P_{\mathcal T,\mathcal T}$ y $B=P_{\mathcal T,\mathcal A}$. Este último es el bloque de transición en un paso a los absorbentes, llamado $R$ en el Markdown del modelo. Con la notación de la presentación se tiene

$$
(I-Q)\mathcal N=I,\qquad
G_{\mathcal T,\mathcal T}=\mathcal N-I,\qquad
A=\mathcal N B.
$$

El script resuelve el sistema triangular por sustitución con fracciones exactas. Para un destino transitorio $j$ distinto del origen transitorio $i$, $F_{ij}=\mathcal N_{ij}/\mathcal N_{jj}$. Para un apellido absorbente presente inicialmente, su probabilidad de fijación es exactamente $1/|S|$. Así, `S1234` llega a `S1` en el **primer paso** con probabilidad $4^{-1000}$ y **en algún paso** con probabilidad $1/4$. [Matriz $G$ completa](resultados/teoria_reducida/G.csv) · [Fundamental de los 11 transitorios](resultados/teoria_reducida/N_fundamental.csv)

Dos detalles del cálculo permiten interpretar el ejemplo escrito del proyecto. La diagonal de $I-Q$ es $\delta_i$. Además, al sumar una fila de $\mathcal N$ se incluyen las pérdidas simultáneas. Para expresar el tiempo medio de absorción desde cuatro apellidos como una suma por tamaños, cada $1/\delta_k$ se pondera por la probabilidad de llegar a ese tamaño. La suma sin ponderar indicada en el ejemplo excede el resultado exacto en una fracción relativa de apenas $1{,}87\times10^{-301}$. Ambos dan $5{,}35754\times10^{300}$ generaciones a seis cifras significativas. [Ejemplo del modelo reducido](Calculos_Ejemplo_modelo_Reducido.md)

## Discrepancias con el acelerador

La teoría se construye por inclusión-exclusión. El acelerador usa conteos de asignaciones sobreyectivas obtenidos por recurrencia, esperas geométricas enteras y sorteos del siguiente subconjunto. Para comparar ambos métodos se reprodujeron las **2048 trayectorias hasta fijación de cada uno de los 15 orígenes** del ejercicio previo, con las mismas semillas y el reloj medido en generaciones. [Implementación de los saltos](../../src/wrightFisherSaltos.jl) · [Ejercicio de simulación anterior](Aplicacion_y_clasificacion.md)

**Transiciones.** Se estimó $P$ de dos formas. La primera usa el estado en la generación 1. En todos los orígenes se observó el mismo soporte inicial en esa generación. La segunda aprovecha la primera espera $W_b$ de cada réplica $b$ y su destino de salida. Si $C_{ij}$ es el número de primeras salidas hacia $j\ne i$ en $L$ réplicas, entonces

$$
\widehat\delta_i=\frac{L}{\sum_b W_b},\qquad
\widehat P_{ij}^{\rm reloj}=\frac{C_{ij}}{\sum_b W_b},\qquad
\widehat P_{ii}^{\rm reloj}=1-\widehat\delta_i.
$$

Desde `S1234` se obtuvo $\widehat\delta_4=4{,}6230\times10^{-125}$. El paso específico a `S123` tiene probabilidad teórica $1{,}1515\times10^{-125}$ y estimación por reloj $1{,}1670\times10^{-125}$. Para el paso directo a `S12` se observaron cero saltos, mientras que el valor exacto es $9{,}3326\times10^{-302}$. La probabilidad de *visitar* `S12`, incluyendo trayectorias que pasan por un triple, fue 17,29 % en Monte Carlo y aproximadamente 16,67 % en teoría.

**Probabilidades de llegada y ley de visitas.** En los 50 pares de estados distintos con $0<F_{ij}<1$, el valor exacto quedó dentro del intervalo marginal de Wilson del 95 % de cada estimación. La mayor diferencia fue de 2,15 puntos porcentuales. Para comprobar también la forma de la distribución de $R$, se usó el umbral $m_j=\lceil1/\delta_j\rceil$ en destinos transitorios y la masa en $\infty$ para destinos absorbentes. Se comparó la cola teórica $F_{ij}(1-\delta_j)^{m_j-1}$ con la frecuencia de excedencia. De las 61 comparaciones con probabilidades estrictamente entre cero y uno, 59 contuvieron la teoría en su intervalo marginal. Desde `S1234` hacia sí mismo se esperaba 36,79 % por encima o en el umbral y se observó 37,30 % (764/2048). [Contrastes de la ley de $R$](resultados/teoria_reducida/comparacion_ley_R.csv)

**Número esperado de visitas.** Para un destino transitorio la varianza exacta es $F_{ij}(2-\delta_j-F_{ij})/\delta_j^2$. La figura muestra la diferencia $\widehat G_{ij}-G_{ij}$ dividida por su error estándar, calculado con esa varianza y las 2048 réplicas. De las 33 entradas finitas positivas, 29 quedaron a menos de 1,96 errores estándar. Las celdas grises sin número corresponden a destinos inalcanzables. Las entradas de una misma fila comparten trayectorias y estos contrastes son marginales.

![Diferencia en errores estándar entre visitas medias simuladas y exactas para los once estados transitorios](resultados/teoria_reducida/discrepancias_G.png)

| Origen y destino | $G_{ij}$ teórico | $\widehat G_{ij}$ inicial | Diferencia relativa |
| --- | ---: | ---: | ---: |
| `S1234` → `S1234` | $2{,}17108\times10^{124}$ | $2{,}16312\times10^{124}$ | −0,37 % |
| `S1234` → `S123` | $1{,}02820\times10^{175}$ | $1{,}04599\times10^{175}$ | +1,73 % |
| `S1234` → `S12` | $8{,}92924\times10^{299}$ | $9{,}07910\times10^{299}$ | +1,68 % |
| `S1234` → `S24` | $8{,}92924\times10^{299}$ | $7{,}20349\times10^{299}$ | −19,33 % |
| `S12` → `S12` | $5{,}35754\times10^{300}$ | $5{,}02858\times10^{300}$ | −6,14 % |

Para `S12` la ley de visitas al propio soporte es $\Pr_i(R_{ii}=m)=2^{-999}(1-2^{-999})^m$ para $m=0,1,2,\ldots$. El cálculo exacto distingue la visita inicial incluso a esa escala. Se obtiene $\mathcal N_{ii}=2^{999}$ y $G_{ii}=2^{999}-1$. Para `S1234` hacia el absorbente `S1`, 513 de las 2048 trayectorias llegaron y permanecieron allí para siempre. Tanto la media teórica como la media observada de visitas son infinitas. [Todas las entradas con las diferencias y sus errores estándar](resultados/teoria_reducida/comparacion_por_par.csv)

**Repetición independiente.** Se volvieron a simular los tres orígenes que dieron alguna entrada con $|z|>1{,}96$, usando 16.384 trayectorias por origen y nuevas semillas. Las dos columnas de error son diferencias relativas respecto al mismo valor teórico.

| Origen y destino | Error con 2048 | Error con 16.384 | Diferencia final en errores estándar |
| --- | ---: | ---: | ---: |
| `S1234` → `S124` | +13,78 % | +0,12 % | +0,06 |
| `S1234` → `S24` | −19,33 % | −0,12 % | −0,05 |
| `S123` → `S13` | +13,15 % | +2,53 % | +1,45 |
| `S12` → `S12` | −6,14 % | −0,43 % | −0,55 |

Las cuatro discrepancias se redujeron en el lote independiente. Todas quedaron dentro de 1,45 errores estándar en valor absoluto. En este ejemplo la variabilidad de las visitas explica diferencias porcentuales visibles incluso con miles de trayectorias. Los sucesos de probabilidad del orden de $10^{-125}$ o menor precisan el cálculo exacto o información del reloj para distinguir su escala. [Resultados de la repetición](resultados/teoria_reducida/repeticion_independiente.csv)

## Reproducción y lectura de los archivos

Desde la raíz del repositorio se ejecutan el experimento y las pruebas con

```powershell
julia --project=. --threads=auto scripts/teoria_modelo_reducido.jl
julia --project=. --threads=auto test/test_teoria_modelo_reducido.jl
```

El primer comando regenera todos los archivos en `docs/generalizacion_wright_fisher/resultados/teoria_reducida/`. El núcleo teórico puede usarse por separado en Julia con `include("src/wrightFisherTeoriaReducida.jl")` y `t = teoria_soportes_wf(1000, 4)`. Por ejemplo, `t.fundamental[1,1]` devuelve la fracción exacta para el soporte completo. Las pruebas incluyen casos resolubles a mano, la distribución de visitas por saltos, pérdidas simultáneas y las identidades matriciales con $N=1000$. [Script ejecutable](../../scripts/teoria_modelo_reducido.jl) · [Cálculo teórico](../../src/wrightFisherTeoriaReducida.jl) · [Pruebas](../../test/test_teoria_modelo_reducido.jl)

Las matrices teóricas, los parámetros de $R$ y las masas y medias de llegada se guardan como enteros o fracciones `numerador/denominador`. Las tablas comparativas muestran 15 cifras significativas y usan `1-…` para probabilidades que se redondearían a uno. Las diferencias se calculan antes de redondear. Para evaluar las colas a umbrales de hasta $2^{999}$ se usa $\exp((m-1)\log(1-\delta_j))$ con `log1p` y multiprecisión. `Inf` designa el infinito matemático. `NA` aparece si la cantidad carece de definición, por ejemplo una media condicionada a un suceso imposible o un error relativo respecto de cero.
