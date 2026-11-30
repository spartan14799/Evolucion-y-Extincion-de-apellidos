# Simular una trayectoria de Wright–Fisher

El estado $Z_n$ registra cuántas personas llevan cada uno de los $K$ apellidos en la generación $n$. La función `simular_wright_fisher` recibe los conteos iniciales `z0`, el exponente `alpha` y el número de generaciones. [Código del modelo](../../src/wrightFisherModel.jl)

Para extraer la primera extinción, la fijación y el apellido superviviente de una trayectoria existente, usa `eventos_wright_fisher(z)`. Para estimarlos en muchas trayectorias consulta la [guía de Monte Carlo paralelo y simulación por saltos](monteCarloWrightFisher.md).

## Ejecutar el ejemplo

Desde la raíz del repositorio, este comando imprime diez generaciones y el estado inicial. El ejemplo usa $z_0=(400,300,200,100)$, $\alpha=0.5$ y la semilla 2026. [Script del ejemplo](../../scripts/simular_wright_fisher.jl)

```sh
julia --project=. scripts/simular_wright_fisher.jl
```

En una sesión de Julia iniciada con `julia --project=.` puedes cambiar los parámetros y elegir el método.

```julia
using Random, Distributions
include("src/wrightFisherModel.jl")

z0 = [400, 300, 200, 100]
z = simular_wright_fisher(z0, 0.5, 10; rng=MersenneTwister(2026))
z[:, 1]  # generación 0
z[:, 2]  # generación 1
z_uniformes = simular_wright_fisher(z0, 0.5, 10; metodo=:uniformes, rng=MersenneTwister(2026))
```

Fijar `z0` equivale a tomar la función de inicialización constante $\psi(u)=z_0$ del capítulo 3 de Häggström. Para reproducir la inicialización aleatoria del modelo reducido, sortea primero $Z_0\sim\operatorname{Multinomial}(N,(1/K,\ldots,1/K))$. El siguiente ejemplo usa el mismo generador para inicializar y continuar la cadena.

```julia
rng = MersenneTwister(2026)
z0 = rand(rng, Multinomial(1000, fill(1/4, 4)))
z = simular_wright_fisher(z0, 0, 10; rng)
```

## Qué ocurre en cada generación

1. **Determinar las probabilidades.** Dados $Z_n=z$ y $S=\{i:z_i>0\}$, la función `_probabilidades_apellidos_activos!` calcula, para cada $i\in S$,

   $$
   p_i(z;\alpha)=\frac{z_i^\alpha}{\sum_{j\in S}z_j^\alpha}.
   $$

   Con $\alpha=0$ devuelve $1/|S|$ y con $\alpha=1$ devuelve $z_i/N$, donde $N=\sum_i z_i$. Para los demás exponentes divide los conteos por el máximo antes de elevarlos a la potencia. El factor común se cancela al normalizar. Los apellidos ausentes tienen probabilidad cero.

2. **Sortear los nuevos conteos.** Por defecto, `:multinomial` genera directamente

   $$
   Z_{n+1}\mid Z_n=z\sim\operatorname{Multinomial}\bigl(N,p(z;\alpha)\bigr).
   $$

   Esta es la transición de Roitershtein y colaboradores en la sección 2.2, ecuación (7), con nuestra elección de $p$. La biblioteca la muestrea mediante binomiales condicionales, con hasta $|S|-1$ sorteos de conteos. [Artículo de Roitershtein y colaboradores](https://doi.org/10.1007/s00285-023-01993-7) · [Muestreo en Distributions.jl](https://github.com/JuliaStats/Distributions.jl/blob/master/src/samplers/multinomial.jl)

   La opción `:uniformes` adapta por persona la función de actualización de Häggström, capítulo 3, pp. 18–20. Divide $[0,1)$ en intervalos de longitudes $p_i$, genera una uniforme independiente por persona y cuenta las asignaciones. Las $N$ elecciones independientes producen la misma ley multinomial.

3. **Registrar la generación.** La columna `n + 1` contiene $Z_n$. Al quedar un único apellido, se completa el horizonte con ese estado absorbente. Para $G$ generaciones se almacenan $K(G+1)$ conteos. El algoritmo trabaja únicamente con la trayectoria visitada.

## Tiempo por generación

En la implementación inicial se midió una llamada con `generaciones=1` desde un mismo $z_0$, con $K=4$ y $\alpha=0.5$. Cada cifra es la mediana de siete lotes de 10 000 llamadas, en microsegundos por llamada. Se usó Julia 1.12.7 con un hilo y se ejecutaron ambos métodos antes de cronometrarlos.

| Conteos iniciales | Multinomial directa | Uniformes por persona |
| --- | ---: | ---: |
| $(4,3,2,1)$ | 0,36 µs | 0,46 µs |
| $(400,300,200,100)$ | 0,35 µs | 13,33 µs |

Con 1000 personas, la multinomial directa fue unas 38 veces más rápida en esta medición. Ambos métodos avanzan una generación por paso, incluso cuando $\alpha=0$.

## Comprobar la simulación

```sh
julia --project=. test/test_wright_fisher.jl
```

Las pruebas verifican la conservación de $N$, la permanencia de las extinciones y la reproducción de una trayectoria al continuar desde un estado intermedio con el mismo generador. También comparan los 28 resultados posibles de un paso desde $(4,1,0,1)$ con sus probabilidades multinomiales teóricas. Usan 20 000 sorteos por método y por exponente para $\alpha\in\{0,0.5,1,2\}$. [Pruebas del modelo](../../test/test_wright_fisher.jl)
