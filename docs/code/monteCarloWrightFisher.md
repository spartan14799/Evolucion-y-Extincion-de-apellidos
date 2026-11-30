# Monte Carlo de extinción y fijación en Wright–Fisher

El experimento simula réplicas de la cadena con el mismo parámetro $\alpha$. De cada réplica devuelve la generación de la primera extinción, la generación de fijación y el índice del apellido que se fija. Puede conservar la trayectoria de cada réplica. [Simulador de Monte Carlo](../../src/wrightFisherMonteCarlo.jl)

## Ejecutar el experimento

Desde la raíz del proyecto, el primer comando reproduce los contrastes teóricos. El segundo ejecuta las pruebas.

```powershell
julia --project=. --threads=auto scripts/montecarlo_wright_fisher.jl
julia --project=. --threads=auto test/test_montecarlo_wright_fisher.jl
```

Para elegir los parámetros, inicia Julia con `julia --project=. --threads=auto`.

```julia
include("src/wrightFisherModel.jl")

lote = montecarlo_wright_fisher([3, 2, 1, 0], 1, 100;
    horizonte=nothing, semilla=2026, guardar_trayectorias=true)
lote.eventos[1]             # Primera extinción, fijación y apellido de la primera réplica
lote.trayectorias[1]        # Una columna por generación, desde 0 hasta la fijación
lote.resumen                # Fijaciones por apellido, denominador, censura y errores MC

# Inicialización aleatoria del modelo reducido para cada réplica: N=6, K=4.
aleatorio = montecarlo_wright_fisher(6, 4, 0, 1000; metodo=:saltos, horizonte=nothing)

# Cambios de soporte y generaciones enteras para cuatro apellidos con N=1000.
grande = montecarlo_wright_fisher([400, 300, 200, 100], 0, 10;
    metodo=:saltos, horizonte=nothing, guardar_trayectorias=true)
grande.trayectorias[1]      # El primer registro es el soporte inicial en la generación 0
```

### Qué hace cada parte del código

| Parte | Función |
| --- | --- |
| `_paso_wf!` | Actualiza los conteos de una generación. Es el mismo núcleo que usa el simulador de una sola trayectoria. Admite `:multinomial` y `:uniformes`. |
| `eventos_wright_fisher(trayectoria)` | Extrae los tres eventos de una matriz de conteos que ya tengas, incluida la salida de `simular_wright_fisher`. |
| `_replica_conteos_wf` | Reutiliza dos vectores de conteos, vigila las pérdidas de apellidos y para en la fijación o al alcanzar el horizonte. |
| `_tabla_saltos_wf` y `_replica_saltos_wf` | Para $\alpha=0$, calculan una vez por lote las probabilidades de cambio de soporte y saltan directamente entre extinciones. |
| `_flujos_wf` y `_lote_wf` | Asignan un generador a cada réplica, ejecutan el lote y conservan los resultados en el orden de las réplicas. |
| `_resumen_montecarlo_wf` | Cuenta las fijaciones por apellido y las trayectorias censuradas. Calcula la proporción y el error estándar Monte Carlo para cada apellido. |

### Eventos y horizonte de observación

Sea $S_n=\{i:Z_{n,i}>0\}$. Las generaciones de primera extinción y fijación son

$$
T_E=\inf\{n\ge1:|S_n|<|S_0|\},\qquad
T_F=\inf\{n\ge0:|S_n|=1\}.
$$

Si dos o más apellidos se pierden en la primera transición, $T_E=1$. Si queda un único apellido en esa transición, también $T_F=1$. Cuando hay un solo apellido desde el inicio, $T_F=0$, su índice identifica al ganador y `primera_extincion` queda en `missing`.

El horizonte por defecto es 1000 generaciones e incluye los eventos de la generación 1000. Con `horizonte=nothing` se observa hasta la fijación. Si a la generación $H$ sobreviven varios apellidos, `fijacion` y `apellido_fijado` quedan en `missing`. Una primera extinción observada hasta $H$ conserva su fecha. Para poblaciones grandes y $0<\alpha<1$, un horizonte finito permite estudiar la coexistencia aunque la fijación tarde muchas generaciones.

Para $R$ réplicas y un horizonte finito, `probabilidad_observada[i]` estima $\Pr(T_F\le H,I=i)$, donde $I$ es el apellido que se fija. El denominador siempre es $R$. La suma de las proporciones es $1-C/R$, con $C$ igual al número de réplicas censuradas. Al seguir todas las réplicas hasta la fijación se estima $\Pr(I=i)$. El error estándar marginal que devuelve el código es $\sqrt{\widehat p_i(1-\widehat p_i)/R}$.

### Independencia y paralelización

Con $z_0$ fijo, cada trayectoria usa sorteos propios. Dentro de una trayectoria, la distribución de $Z_{n+1}$ depende de $Z_n$ y se calculan las generaciones en orden. Al pasar `N, K`, cada réplica sortea además su propio $Z_0\sim\operatorname{Multinomial}(N,(1/K,\ldots,1/K))$. Pasar un único vector `z0` sorteado de antemano produce el experimento condicionado a ese vector.

En Julia 1.12.7, `Random.Xoshiro` parte de la semilla del experimento. `Random.jump_128!` separa los estados iniciales de dos réplicas sucesivas por $2^{128}$ avances del generador de 64 bits. Estos subflujos están separados para consumos inferiores a esa longitud por réplica. El índice de la réplica determina el subflujo. Las versiones antiguas de Julia que carecen de esta operación usan un `MersenneTwister` por réplica con una semilla que codifica la semilla del lote y su índice. [Implementación de Xoshiro en Julia 1.12.7](https://github.com/JuliaLang/julia/blob/v1.12.7/stdlib/Random/src/Xoshiro.jl)

`Base.Threads.@threads` reparte los índices entre los hilos de CPU. Cada tarea usa los conteos y el generador de su réplica, y escribe en una posición distinta de los vectores de salida. Al terminar el bucle se agregan los resultados. El orden de ejecución puede variar sin alterar las trayectorias para el mismo entorno, parámetros y semilla. Con `paralelo=false` se obtiene la referencia secuencial. Por defecto se guardan los tres eventos por réplica. Con `guardar_trayectorias=true` se conserva también la historia completa hasta el punto de parada. [Guía de multihilos de Julia](https://docs.julialang.org/en/v1/manual/multi-threading/)

## Simulación por saltos cuando $\alpha=0$

Este método aprovecha que el riesgo de extinción es constante mientras persiste el mismo soporte. Con $\alpha>0$ el riesgo depende de los conteos, que pueden variar dentro de ese soporte, y se utiliza el simulador de conteos.

Mientras haya $k\ge2$ apellidos presentes, cada persona de la generación siguiente escoge uno de ellos con probabilidad $1/k$. Sea $A_j$ el número de asignaciones sobreyectivas de $N$ personas a $j$ apellidos específicos. Se calcula en aritmética entera con $A_1=1$ y

$$
A_k=k^N-\sum_{j=1}^{k-1}\binom{k}{j}A_j.
$$

Escribiendo $D_k=k^N-A_k$ y $\delta_k=D_k/k^N$, la espera $G$ hasta una pérdida tiene ley geométrica sobre $1,2,\ldots$. Al salir se escoge $j<k$ con probabilidad $\binom{k}{j}A_j/D_k$ y un subconjunto uniforme de $j$ supervivientes. La espera y el destino son condicionalmente independientes. Así se conservan las fechas y las identidades de los supervivientes, incluso si hay varias extinciones en la misma generación. Cada historia por saltos registra el tiempo y el conjunto activo, con un máximo de $|S_0|-1$ cambios. [Código del método](../../src/wrightFisherSaltos.jl) · [Rosenthal y colaboradores, proposiciones 2 y 3](https://probability.ca/jeff/ftpdir/rejectionfreepub.pdf)

**Cómo se sortean esperas muy grandes.** Con $N=1000$ y dos apellidos presentes, $\mathbb E[G]=2^{999}$. El algoritmo usa `BigInt` tanto para las fechas como para los sorteos enteros. Para generar la geométrica con $p=a/b$, considera bloques de $m=\lfloor b/a\rfloor$ generaciones. Un entero uniforme entre $0$ y $b-1$, dividido por $a$ con división entera, propone cada posición $q=0,\ldots,m-1$ con probabilidad $p$. Si propone una posición válida, se acepta con probabilidad $(1-p)^q$. La posición $q+1$ tiene así la masa geométrica correcta. Cuando el bloque se rechaza, el reloj avanza $m$ y se repite. La probabilidad de rechazarlo es $(1-p)^m$.

Para sortear exactamente la aceptación $(1-p)^q$, se encadenan pruebas enteras con probabilidades de continuación $(q-j+1)a/(jb)$ para $j=1,\ldots,q$. Son válidas porque $qp\le1$. La probabilidad de alcanzar $j$ aciertos consecutivos es $\binom qj p^j$. La probabilidad de terminar con un número par de aciertos es por tanto $\sum_{j=0}^q(-1)^j\binom qj p^j=(1-p)^q$. Esto permite decidir con pocas pruebas en promedio incluso cuando el reloj tiene cientos de dígitos.

## Validación frente a la teoría

Se partió de $z_0=(3,2,1,0)$ y se corrieron 20 000 réplicas hasta la fijación en cada escenario. Se usaron semillas distintas para los tres experimentos. El cuarto apellido estuvo ausente en todas las generaciones. [Script para reproducir el contraste](../../scripts/montecarlo_wright_fisher.jl)

| Escenario | Probabilidades teóricas de los tres apellidos presentes | Proporciones simuladas | Media de $T_E$ | Media de $T_F$ |
| --- | --- | --- | ---: | ---: |
| $\alpha=0$, generación por generación | $(1/3,1/3,1/3)$ | $(0.33075,0.33400,0.33525)$ | 3,8466 | 35,5226 |
| $\alpha=0$, saltos | $(1/3,1/3,1/3)$ | $(0.33700,0.33135,0.33165)$ | 3,8347 | 35,1439 |
| $\alpha=1$, generación por generación | $(1/2,1/3,1/6)$ | $(0.49875,0.33060,0.17065)$ | 2,3422 | 8,1011 |

Para $\alpha=0$ la simetría da probabilidad de fijación $1/|S_0|$ a cada apellido presente. Para $\alpha=1$ la frecuencia de un apellido es una martingala acotada y su probabilidad de fijarse es $z_{0,i}/N$. En el ejemplo, los errores estándar Monte Carlo para los apellidos presentes van aproximadamente de 0,0027 a 0,0035.

Para evaluar el reloj por una vía independiente, con $N=6$ y $\alpha=0$ la matriz del número de apellidos, ordenada por $1,2,3$ vivos, es

$$
R=\begin{pmatrix}
1&0&0\\
1/32&31/32&0\\
3/729&186/729&540/729
\end{pmatrix}.
$$

Partiendo de tres apellidos, $\mathbb E[T_E]=27/7\approx3.8571$ y $\mathbb E[T_F]=2227/63\approx35.3492$. Las pruebas comparan ambas medias y la distribución $\Pr(T_F\le t)=(R^t)_{3,1}$ en cuatro horizontes. También verifican la distribución del primer conjunto superviviente, las pérdidas simultáneas y el comportamiento del reloj cuando supera el rango de `Float64`. [Pruebas de Monte Carlo](../../test/test_montecarlo_wright_fisher.jl)

Con $N=1000$, $z_0=(400,300,200,100)$ y $\alpha=0$, las 2000 réplicas por saltos dieron 508, 516, 487 y 489 fijaciones respectivamente. La media simulada de la primera extinción fue $2.1547\times10^{124}$ generaciones y la de la fijación fue $5.2083\times10^{300}$.

## Rendimiento en el equipo del proyecto

Se midió Julia 1.12.7 en el Intel Core Ultra 7 155H con 22 procesadores lógicos. Para comparar los hilos se usó la multinomial directa con $z_0=(45,30,15,10)$, $\alpha=1$, horizonte 200 y 20 000 réplicas. Cada fila es la mediana de cinco lotes después de compilar, con la generación de los subflujos y el resumen incluidos en el tiempo.

| Hilos de Julia | Segundos por lote | Aceleración frente a un hilo |
| ---: | ---: | ---: |
| 1 | 0,6077 | 1,00× |
| 4 | 0,1674 | 3,63× |
| 8 | 0,1084 | 5,61× |
| 22 | 0,0833 | 7,30× |

Las cuatro ejecuciones devolvieron 5332 trayectorias censuradas y la misma huella SHA-256 de los tres eventos de cada réplica, en orden. Para reproducir la comparación, ejecuta el primer comando cambiando el valor de `--threads` a 1, 4, 8 y 22.

```powershell
julia --project=. --threads=22 scripts/montecarlo_wright_fisher.jl --medir
julia --project=. --threads=1 scripts/montecarlo_wright_fisher.jl --medir-saltos
```

El segundo comando compara los algoritmos con un solo hilo. Para $\alpha=0$, $z_0=(5,4,2,1)$ y 3000 réplicas hasta fijación, la mediana de tres lotes fue de 0,9890 s generación por generación y 0,0576 s por saltos. En ese experimento, acelerar el reloj dio una mejora de 17,2×.
