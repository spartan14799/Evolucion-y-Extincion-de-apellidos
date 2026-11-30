# Wright–Fisher aplicado a los apellidos de Colombia

Con 1000 personas y cuatro apellidos, a las 2000 generaciones aún coexistían dos o más apellidos en 2000 de 2000 réplicas con $\alpha=0{,}99$, en 602 con $\alpha=1$ y en ninguna con $\alpha=1{,}01$. Los retornos dependen también del estado que se observa. Por ejemplo, en el modelo neutral se volvió al vector $(999,1,0,0)$ en el 55,86 % de las réplicas iniciadas allí y seguidas hasta fijación. [Resultados de sensibilidad](resultados/sensibilidad.csv) · [Resultados por par de estados](resultados/clasificacion.csv)

## Poblaciones y diseño

Se tomaron las incidencias estimadas por Forebears para Colombia en 2014. Los cuatro primeros apellidos son Rodríguez (903.289), Martínez (691.617), García (641.560) y Gómez (637.104). Los seis siguientes son López (635.034), González (591.384), Hernández (576.804), Sánchez (560.923), Pérez (535.053) y Ramírez (504.013). Se trata de estimaciones de una fuente genealógica. [Forebears, tabla de Colombia](https://forebears.io/colombia/surnames) · [Conteos utilizados](../../data/forebears_colombia_2014.csv)

| Experimento | Estado inicial y pregunta | Réplicas |
| --- | --- | ---: |
| Colombia, diez apellidos | Se conservan los diez conteos de la fuente. El modelo sigue una población cerrada de $N=6\,276\,781$ portadores de estos apellidos. ¿Cuánto duran la coexistencia y la ventaja inicial de Rodríguez? | 2000 por $\alpha$ y origen |
| Cuatro apellidos | Las proporciones de los cuatro primeros se reescalan a $N=1000$. El redondeo por restos mayores da $I=(314,241,223,222)$. ¿Cómo cambia la dinámica cerca de la neutralidad? | 2000 por $\alpha$ y origen |
| Cuatro apellidos, neutral, hasta fijación | Se sigue el vector de conteos hasta la absorción para estimar las visitas de por vida a estados seleccionados. | 4096 por origen |
| Cuatro apellidos, uniforme, hasta fijación | Se sigue el conjunto de apellidos presentes desde cada uno de los 15 soportes. Se estiman las 225 entradas de $G$ y las 121 de la fundamental transitoria. | 2048 por soporte inicial |

En los dos primeros experimentos se usaron $\alpha\in\{0;\,0{,}5;\,0{,}99;\,1;\,1{,}01;\,1{,}1;\,1{,}5\}$ y cuatro horizontes, $H=25,100,500,2000$. Los cuatro cortes corresponden a las mismas trayectorias de cada lote. La sensibilidad se calcula desde el estado aplicado $I$. Los orígenes auxiliares sirven para estimar otras filas de las matrices. En el caso de cuatro apellidos son $U=(250,250,250,250)$, $B=(999,1,0,0)$, $C=(998,2,0,0)$ y $A=(1000,0,0,0)$. Con diez apellidos se comparan el origen observado y el vértice de Rodríguez. En total se simularon **149.200 trayectorias**. [Diccionario de estados y orígenes](resultados/estados.csv)

Para un estado $z$ y su soporte $S(z)=\{i:z_i>0\}$, el mecanismo de actualización es

$$
p_i(z;\alpha)=
\begin{cases}
z_i^\alpha/\displaystyle\sum_{\ell\in S(z)}z_\ell^\alpha,&i\in S(z),\\
0,&i\notin S(z),
\end{cases}
\qquad Z_{n+1}\mid Z_n=z\sim\operatorname{Multinomial}(N,p(z;\alpha)).
$$

Se utiliza la transición multinomial dependiente de la composición que describen Roitershtein y colaboradores en su ecuación (7). La regla de potencias especifica las probabilidades de transmisión del proyecto de apellidos. [Artículo, sección 2.2](https://doi.org/10.1007/s00285-023-01993-7) · [Formulación del proyecto](Modelo_generalizado_wright_fisher.md)

Con $\alpha=0$ cada apellido presente tiene igual probabilidad de transmisión. Para $0<\alpha<1$ se atenúan las diferencias de frecuencia, con $\alpha=1$ se conservan las proporciones en esperanza y con $\alpha>1$ se amplifican las diferencias. Los valores de $\alpha$ son escenarios elegidos para estudiar el mecanismo. Una tabla de incidencias de un año proporciona el estado inicial. Para estimar $\alpha$ empíricamente harían falta observaciones comparables en más de un momento o datos de transmisión.

## Coexistencia, extinción y fijación

La tabla muestra porcentajes sobre las 2000 trayectorias de cada escenario. *Todos* significa que siguen presentes los cuatro apellidos iniciales. *Coexisten* significa que quedan al menos dos. Esta última proporción mide también la censura del tiempo de fijación al cortar el experimento en $H$.

| $\alpha$ | Todos en $H=2000$ | Coexisten en $H=500$ | Coexisten en $H=2000$ | Rodríguez fijado antes o en $H=2000$ | Media de $\min(T_F,2000)$, generaciones |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 100 % | 100 % | 100 % | 0 % | 2000 |
| 0,5 | 100 % | 100 % | 100 % | 0 % | 2000 |
| 0,99 | 64,55 % | 100 % | 100 % | 0 % | 2000 |
| 1 | 0 % | 96,45 % | 30,10 % | 22,60 % | 1406,33 |
| 1,01 | 0 % | 8,65 % | 0 % | 48,95 % | 327,78 |
| 1,1 | 0 % | 0 % | 0 % | 90,10 % | 40,97 |
| 1,5 | 0 % | 0 % | 0 % | 100 % | 9,04 |

Con $\alpha=0{,}99$, 709 trayectorias perdieron algún apellido sin llegar a la fijación en 2000 generaciones. Con $\alpha=1$ ya se había fijado un apellido en 1398 trayectorias. El intervalo de Wilson del 95 % para la proporción que seguía coexistiendo fue [28,13 %, 32,15 %]. Al prolongar el caso neutral hasta la fijación en un lote independiente, Rodríguez ganó en 1274 de 4096 réplicas (31,10 %), frente al 31,4 % que predice su proporción inicial. Los porcentajes de fijación por apellido en la tabla anterior incluyen a todas las réplicas en el denominador. [Fijaciones de cada apellido](resultados/fijaciones.csv)

**Con los conteos originales**, las 2000 trayectorias de cada escenario con $\alpha=0,\ 0{,}5,\ 0{,}99,\ 1$ conservaron los diez apellidos durante 2000 generaciones. En el caso $\alpha=0{,}99$ la fracción media de Rodríguez pasó del 14,39 % inicial al 13,30 % en la generación 25 y al 10,00 % en la 2000. En el neutral terminó en el 14,39 %. Con $\alpha=1{,}01$ las 2000 trayectorias conservaban los diez apellidos en la generación 100 y todas se habían fijado en Rodríguez en la 500. Los tiempos medios de fijación con $\alpha=1{,}01,\ 1{,}1,\ 1{,}5$ fueron 404,15, 43,53 y 10,74 generaciones. Son resultados del modelo condicionado a estos apellidos. Entre los dos ejercicios cambian el tamaño de población, el número de apellidos y las proporciones iniciales.

![Coexistencia a 25, 100, 500 y 2000 generaciones para los cuatro apellidos reescalados y los diez con los conteos de Forebears](resultados/sensibilidad.png)

El eje horizontal muestra únicamente los siete escenarios ensayados, con separación uniforme para facilitar la lectura cerca de $\alpha=1$. Las tablas incluyen intervalos de Wilson marginales del 95 %, riqueza media (número de apellidos presentes), fracción media de Rodríguez y diversidad media de Simpson $1-\sum_j(Z_{Hj}/N)^2$. [Datos de la figura](resultados/sensibilidad.csv)

## Qué aporta cada trayectoria a la clasificación

Se sigue la convención de **primer paso positivo** de la presentación del curso, diapositivas 4–7, 12–16, 19–21 y 25–27. La notación $R_j$ corresponde al número aleatorio de visitas al estado $j$ desde el primer paso. En el documento del modelo reducido la letra $R$ también designa el bloque de transición hacia estados absorbentes. Aquí se llama $B_{\mathrm{abs}}$ a ese bloque. [Presentación del curso, copia local](<../../../../Material_de_estudio/Presentaciones/Clasificación de estados de una Cadena de Markov.pdf>) · [Modelo reducido](Modelo-2-Reducido.md)

1. Desde $X_0=i$, cada réplica $b$ registra $T_{ij}^{+(b)}=\inf\{n\geq1:X_n^{(b)}=j\}$. Cuando $i=j$ se mide el primer retorno. Permanecer en $i$ en el primer paso da $T_{ii}^+=1$. Una llegada observada tiene un tiempo entero. `Inf` señala que el destino ya es inalcanzable, por ejemplo por la pérdida de un apellido necesario. `NA` señala que terminó la ventana y la llegada sigue siendo posible.
2. Para cada origen se guarda la matriz de observaciones $R_{bj}^{(i,H)}=\sum_{n=1}^H\mathbf 1\{X_n^{(b)}=j\}$, con una fila por trayectoria y una columna por destino. Al fijarse la cadena en $j$ en la generación $t\ge1$, cuenta una visita en cada generación desde $t$ hasta $H$. A horizonte infinito, el total de visitas al vértice alcanzado es infinito.
3. La frecuencia $\widehat f_{ij}^{[H]}=\#\{b:T_{ij}^{+(b)}\le H\}/L$ estima la probabilidad de llegada hasta $H$ en $L$ réplicas. El histograma de los tiempos estima $f_{ii}(n)=\Pr_i(T_{ii}^+=n)$. El informe distingue el promedio entre quienes retornaron y la media restringida $\mathbb E[\min(T_{ii}^+,H)]$. Cuando el seguimiento llega hasta fijación, las trayectorias resuelven también la probabilidad de retorno eventual $f_{ii}$.
4. La media por columna de $R$ estima $G_{ij}^{[H]}=\sum_{n=1}^H(P^n)_{ij}$. Para estados transitorios, añadir la visita inicial en la diagonal estima la matriz fundamental truncada. Con observación hasta fijación se recupera la entrada de vida completa. Los errores estándar de las visitas se calculan entre réplicas.

$$
\widehat G_{ij}^{[H]}=\frac1L\sum_{b=1}^L R_{bj}^{(i,H)},\qquad
\mathcal N_{ij}^{[H]}=\mathbf 1\{i=j\}+G_{ij}^{[H]},\qquad
\mathcal N=\sum_{n=0}^{\infty}Q^n=(I-Q)^{-1}.
$$

La relación para $\mathcal N$ se aplica a pares de estados transitorios. Un vértice absorbente accesible tiene $G_{ij}=\infty$ a horizonte infinito porque existe probabilidad positiva de entrar y permanecer allí para siempre. Si es inaccesible, $G_{ij}=0$. Estos dos valores se asignan por la estructura de la cadena, incluso si una muestra finita omite una llegada rara.

**Tiempo medio de recurrencia.** En este modelo finito cada estado con dos o más apellidos puede pasar en un paso a un vértice y quedar allí. Por tanto, $\Pr_i(T_{ii}^+=\infty)>0$ y $M_{ii}=\mathbb E_i[T_{ii}^+]=\infty$. En un vértice, $T_{ii}^+=M_{ii}=1$. Estos valores se identifican por la ley del modelo. La simulación estima la frecuencia de retorno y cuánto tarda cuando ocurre. Cada estado tiene un bucle con probabilidad positiva y, por ello, período uno.

### Dos estados de conteos cerca de la fijación

Para $N=1000$ y $\alpha=1$ se simularon 4096 réplicas hasta la fijación desde cada origen. $B$ tiene un portador de Martínez y $C$ tiene dos. Los otros portadores son Rodríguez. La probabilidad en el primer paso y la probabilidad eventual cuentan sucesos diferentes.

| Estado inicial | $\widehat{\Pr}(T_{ii}^+=1)$ | Retornos eventuales | $\widehat f_{ii}$ (IC 95 %) | Media de $T_{ii}^+$ entre retornos | $M_{ii}$ |
| --- | ---: | ---: | --- | ---: | ---: |
| $B=(999,1,0,0)$ | 36,52 % | 2288/4096 | 55,86 % [54,33 %, 57,37 %] | 5,84 generaciones | $\infty$ |
| $C=(998,2,0,0)$ | 26,46 % | 2427/4096 | 59,25 % [57,74 %, 60,75 %] | 12,92 generaciones | $\infty$ |
| $A=(1000,0,0,0)$ | 100 % | 4096/4096 | 100 % | 1 generación | 1 |

Por ejemplo, la réplica 3 iniciada en $B$ volvió a $B$ en la generación 1, visitó $C$ en la 2 y se fijó en $A$ en la 3. Sus tiempos hacia $(B,C,A)$ fueron $(1,2,3)$ y su fila de visitas fue $(1,1,\infty)$. La réplica 2 pasó de $B$ a $A$ en el primer paso y aportó $(0,0,\infty)$ visitas. En el lote hubo 1496 primeros retornos a $B$ en la generación 1, 245 en la 2 y 119 en la 3. [Histograma de primer retorno por origen](resultados/primer_retorno.csv)

Las entradas estimadas en orden $(B,C)$ son

$$
\widehat G_{\{B,C\},\{B,C\}}=
\begin{pmatrix}1{,}2446&0{,}9033\\1{,}5110&1{,}4893\end{pmatrix},
\qquad
\widehat{\mathcal N}_{\{B,C\},\{B,C\}}=
\begin{pmatrix}2{,}2446&0{,}9033\\1{,}5110&2{,}4893\end{pmatrix}.
$$

Las trayectorias pueden salir de $\{B,C\}$ y regresar. Las dos matrices incluyen esas excursiones. Desde $C$ se visitó $B$ alguna vez en el 68,51 % de los casos. Desde $B$ se visitó $C$ en el 36,94 %.

**Ejemplo con los diez conteos originales.** En el lote neutral de 2000 trayectorias, ninguna regresó al vector completo inicial antes o en $H=2000$. Las 2000 seguían con los diez apellidos, de modo que el retorno quedó censurado en todas. Para ese plazo se obtiene $\widehat f_{II}^{[2000]}=0$ (límite superior de Wilson del 95 % igual a 0,192 %), $\widehat G_{II}^{[2000]}=0$ y $\widehat{\mathcal N}_{II}^{[2000]}=1$. La ley multinomial sí asigna probabilidad positiva de reproducir el vector exacto en un paso. En cambio, en el estado equilibrado $U$ del ejemplo de cuatro apellidos y con $\alpha=0$, se observaron 118 retornos en 2000 réplicas a ese mismo plazo, $\widehat G_{UU}^{[2000]}=0{,}0635$ y $\widehat{\mathcal N}_{UU}^{[2000]}=1{,}0635$.

Con esos mismos diez conteos y $\alpha=1{,}01$ también se puede leer una entrada fuera de la diagonal. Todas las réplicas llegaron al vértice $A$ de Rodríguez. El promedio de la primera llegada fue 404,15 y el número medio de visitas posteriores al instante inicial fue $\widehat G_{IA}^{[2000]}=1596{,}85$. Una réplica que llega en $t$ aporta $2001-t$ visitas a $A$. Al iniciar en ese vértice, se obtiene exactamente $G_{AA}^{[2000]}=2000$ y $M_{AA}=1$.

## Verificación del acelerador para $\alpha=0$

El cálculo teórico posterior cubre las 225 parejas de soportes y contrasta las distribuciones de retorno, visitas y fijación con estas trayectorias. [Matrices exactas y discrepancias con el acelerador](Teoria_y_contraste_modelo_reducido.md)

En el modelo uniforme basta el soporte para predecir la siguiente extinción. Si tiene tamaño $k$, se genera la espera geométrica hasta que cambia y luego el subconjunto superviviente condicionado al cambio. Un soporte ocupado desde $a$ hasta el salto en $b$ aporta todas las generaciones $a,\ldots,b-1$, excluida la generación cero. Así se obtienen tiempos y visitas en generaciones aunque una trayectoria con cuatro apellidos tenga a lo sumo tres cambios de soporte. Para retornos a un **vector exacto de conteos** se conservó la multinomial directa, también cuando $\alpha=0$. [Algoritmo de saltos](../../src/wrightFisherSaltos.jl)

Con $N=1000$ se comprobó la primera espera desde los soportes de cada tamaño contra un cálculo independiente por inclusión-exclusión. El valor de referencia es $1/\delta_k$, donde

$$
\delta_k=\Pr(\text{se pierde al menos un apellido en un paso}\mid k)
=\frac{1}{k^N}\sum_{\ell=1}^k(-1)^{\ell+1}\binom{k}{\ell}(k-\ell)^N.
$$

| Apellidos vivos | Réplicas, agrupadas por tamaño | Espera media simulada | Espera media exacta | Diferencia en errores estándar de Monte Carlo |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 2048 | $2{,}1631\times10^{124}$ | $2{,}1711\times10^{124}$ | $-0{,}17$ |
| 3 | 8192 | $4{,}1042\times10^{175}$ | $4{,}1128\times10^{175}$ | $-0{,}19$ |
| 2 | 12.288 | $5{,}3083\times10^{300}$ | $5{,}3575\times10^{300}$ | $-1{,}02$ |

En las 2048 trayectorias desde los cuatro apellidos, los ganadores fueron 513 Rodríguez, 514 Martínez, 510 García y 511 Gómez, frente al 25 % por apellido del modelo uniforme. Las 2048 regresaron al soporte inicial en el primer paso. Aun así, su probabilidad exacta de retorno es $1-\delta_4<1$ y $M_{ii}=\infty$. La primera extinción ocurrió, en promedio, en $2{,}1631\times10^{124}$ generaciones y la fijación en $5{,}1212\times10^{300}$. Los tiempos y los totales se guardan como enteros de precisión arbitraria. Las medias de visitas se presentan con 15 cifras significativas. [Contraste del reloj](resultados/verificacion_acelerador.csv) · [Matriz de visitas $G$ de los 15 soportes](resultados/G_soportes.csv) · [Matriz fundamental de los 11 soportes transitorios](resultados/fundamental_soportes.csv)

Como contraste de rendimiento se cronometraron 3000 trayectorias completas desde $(5,4,2,1)$ con $N=12$, un hilo de Julia 1.12.7 y tres lotes después del calentamiento. En el Intel Core Ultra 7 155H del proyecto, la mediana fue 0,7985 s generación por generación y 0,0427 s por saltos, una mejora de **18,7×** en ese experimento. Las pruebas de $N=6$ comparan por separado las visitas de la multinomial proyectada sobre los soportes y las del acelerador contra las mismas probabilidades exactas. [Pruebas de clasificación](../../test/test_clasificacion_wright_fisher.jl)

## Código y reproducción

| Componente | Función en el experimento |
| --- | --- |
| [Modelo](../../src/wrightFisherModel.jl) y [Monte Carlo](../../src/wrightFisherMonteCarlo.jl) | Generan cada paso multinomial, detectan la primera pérdida y fijación, y entregan el estado de cada generación al observador. `Threads.@threads` distribuye réplicas entre núcleos. Cada réplica escribe su propia fila y en Julia 1.12 usa un subflujo `Random.Xoshiro` separado del siguiente por $2^{128}$ pasos. Las generaciones de una misma trayectoria mantienen su dependencia temporal. |
| [Clasificación](../../src/wrightFisherClasificacion.jl) | `clasificar_wright_fisher` mide en línea $T^+$, $R$ y la composición en los cortes. `medir_trayectoria_wf` permite medir trayectorias ya guardadas. `distribucion_primer_paso_wf` tabula los primeros pasos por generación. `resumir_clasificacion_wf` calcula probabilidades, incertidumbre, $G$, $\mathcal N$ y $M_{ii}$. |
| [Ejercicio aplicado](../../scripts/sensibilidad_wright_fisher.jl) y [figura](../../scripts/grafico_sensibilidad_wright_fisher.jl) | Leen los conteos, crean los estados y lotes, guardan las filas individuales, construyen los resúmenes y dibujan la sensibilidad a $\alpha$ y al horizonte. Las tablas de clasificación y primeros retornos identifican la semilla, el origen y el horizonte para reproducir cada fila. |

Para examinar la réplica 3 del ejemplo neutral en la consola de Julia se puede pedir solo el conjunto de destinos de interés.

```julia
include("src/wrightFisherModel.jl")
destinos = [[999,1,0,0], [998,2,0,0], [1000,0,0,0]]
lote = clasificar_wright_fisher(destinos[1], 1, destinos, 4096; horizonte=nothing, semilla=300103)
lote.T_positivo[3, :]                 # Primeros pasos hacia B, C y A
lote.R[3, :]                          # Visitas de la réplica 3
resumir_clasificacion_wf(lote)[1]     # Probabilidad, G, N y M para B desde B
```

Desde la raíz del repositorio, con el entorno de Julia del proyecto instalado, se puede repetir el análisis y sus controles.

```powershell
julia --project=. --threads=auto scripts/sensibilidad_wright_fisher.jl
julia --project=. --threads=auto test/test_clasificacion_wright_fisher.jl
julia --project=. --threads=1 scripts/montecarlo_wright_fisher.jl --medir-saltos
```

El directorio de [resultados](resultados) contiene las tablas y la figura. El script regenera también los cuatro archivos individuales en `output/clasificacion_wright_fisher/`, directorio local de salidas del repositorio. Cada fila contiene la semilla, el origen, el índice de réplica, la primera extinción, la fijación y su ganador, seguidos de `T_*` y `R_*` para cada destino. Los escenarios con horizonte finito incluyen las observaciones en los cuatro cortes. [Cuatro apellidos](../../output/clasificacion_wright_fisher/replicas_K4.csv) · [Diez apellidos](../../output/clasificacion_wright_fisher/replicas_Colombia10.csv) · [Neutral hasta fijación](../../output/clasificacion_wright_fisher/replicas_K4_neutral_vida.csv) · [Soportes hasta fijación](../../output/clasificacion_wright_fisher/replicas_K4_soportes_vida.csv)

**Alcance.** Para cuatro apellidos y 1000 personas hay $\binom{1003}{3}=167\,668\,501$ vectores de conteos. En ese espacio se reconstruyeron entradas de las matrices para los orígenes y destinos especificados. Para la cadena reducida se cubrieron todos los soportes. Las ventanas finitas dejan abiertas las probabilidades y visitas posteriores al horizonte, especialmente con $\alpha<1$ y en el caso neutral con la población original. Las tablas conservan esa censura para que se pueda distinguir de una extinción, una fijación o un retorno observados.
