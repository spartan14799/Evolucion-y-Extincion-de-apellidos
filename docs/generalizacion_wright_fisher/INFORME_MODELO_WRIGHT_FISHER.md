# Estudio y Modelado de la Dinámica de Apellidos: Desde la Herencia Uniforme Reducida hasta el Modelo Multinomial Generalizado de Wright–Fisher

> **Documento Integrador para el Informe Final de Cadenas de Markov y Aplicaciones**  
> **Autores del Módulo:** Módulo desarrollado por el equipo de modelado estocástico (Modelo Reducido y Modelo Generalizado de Wright–Fisher).  
> **Repositorio del Proyecto:** [Evolucion-y-Extincion-de-apellidos](../../README.md)  
> **Rama de referencia:** `modelo_generalizado_wright_fisher`

---

## 1. Resumen

En este trabajo se formula, analiza e implementa computacionalmente una familia de cadenas de Markov en tiempo discreto para modelar la evolución demográfica, la pérdida de diversidad y la extinción de apellidos en poblaciones cerradas de tamaño constante $N$. Se parte de un **modelo reducido** basado en la hipótesis de *herencia uniforme* entre los apellidos presentes, cuyo espacio de estados registra exclusivamente el conjunto de apellidos vivos ($2^K - 1$ estados posibles para $K$ apellidos), y cuyas probabilidades de transición se derivan analíticamente mediante el principio de inclusión–exclusión y conteo de funciones sobreyectivas ($q(k,j)$). 

Posteriormente, se generaliza esta dinámica hacia una formulación multialélica de **Wright–Fisher multinomial generalizado**, donde el estado de la cadena es el vector exacto de conteos poblacionales en el simplex discreto de $\binom{N+K-1}{K-1}$ estados, y la probabilidad de transmisión incorpora un exponente de sesgo $\alpha \in [0, \infty)$ que pondera las abundancias relativas. Se demuestra rigurosamente que el modelo reducido constituye la **proyección agrupable exacta** (*lumped Markov chain*) del modelo generalizado si y solo si $\alpha = 0$ (condición de Kemeny–Snell). 

Se clasifica la totalidad de los estados de la cadena (demostrando aperiodicidad, reducibilidad, presencia de $K$ estados absorbentes recurrentes positivos y $\binom{N+K-1}{K-1}-K$ estados transitorios), y se deducen sus cantidades fundamentales: la forma canónica por bloques, la matriz fundamental $\mathsf{N}_\alpha = (I - Q_\alpha)^{-1}$, el tiempo medio de fijación $\mathbf{t}_\alpha$, las probabilidades de absorción $H_\alpha$, la distribución del primer retorno $f_{ii}^{(n)}$ y la matriz de visitas $G_\alpha$. Computacionalmente, se desarrolla una suite en Julia 1.12 con soporte de aritmética racional exacta (`Rational{BigInt}`), simulación directa multinomial y un algoritmo acelerador de saltos temporales para regímenes con probabilidades de extinción infinitesimales ($\approx 10^{-125}$). Finalmente, se valida el modelo mediante contrastes Monte Carlo y un estudio de sensibilidad con datos empíricos de las frecuencias de apellidos en Colombia (censo Forebears 2014).

---

## 2. Introducción

El estudio de la transmisión de apellidos patrilineales o matrilineales ha constituido un puente histórico fundamental entre la demografía, la sociología y la teoría de probabilidades. Desde los trabajos pioneros de Irénée-Jules Bienaymé (1845) y Francis Galton y Henry William Watson (1874), la extinción de linajes se abordó tradicionalmente mediante procesos de ramificación independientes. Sin embargo, dichos modelos asumen poblaciones no restringidas o con crecimiento exponencial libre. En ecología y genética de poblaciones humanas, el tamaño de una comunidad suele estar regulado por capacidades de carga y restricciones territoriales, lo cual hace indispensable considerar poblaciones de tamaño finito y aproximadamente constante.

Bajo este marco, Sewall Wright (1931) y Ronald Fisher (1930) introdujeron el célebre modelo neutral de deriva genética, en el cual cada generación se forma mediante muestreo aleatorio independiente con reemplazo a partir de las frecuencias alélicas de la generación progenitora. Al trasladar este enfoque a la antroponimia, los alelos corresponden a los apellidos.

En el desarrollo de este proyecto, surgieron dos aproximaciones complementarias que en este informe se unifican y contrastan:
1. **Aproximación por Soportes (Modelo Reducido):** Enfocada exclusivamente en determinar si un apellido existe o no, simplificando drásticamente el espacio de estados a expensas de suponer que los individuos eligen uniformemente entre los apellidos vivos, independientemente de qué tan abundante sea cada uno.
2. **Aproximación por Frecuencias (Modelo Multinomial Generalizado):** Un marco realista y exhaustivo propuesto recientemente en la literatura bio-matemática (Roitershtein et al., 2023), que rastrea el número exacto de portadores de cada apellido e incorpora un parámetro $\alpha$ que permite modelar desde la transmisión uniforme ($\alpha=0$) y neutral-proporcional ($\alpha=1$), hasta dinámicas de protección de minorías ($0 < \alpha < 1$) o monopolización cultural superlineal ($\alpha > 1$).

Este informe detalla la teoría de cadenas de Markov subyacente, resuelve analíticamente sus matrices fundamentales, demuestra cómo ambas perspectivas se integran algebraicamente y expone los resultados de simulaciones computacionales intensivas.

---

## 3. Descripción del Problema y Objetivos

### 3.1. Descripción del problema
En una población aislada de $N$ individuos con un catálogo inicial de $K$ apellidos distintos $\mathcal{A} = \{A_1, \dots, A_K\}$, se desea responder a las siguientes preguntas clave de la dinámica estocástica:
* ¿Cuál es la probabilidad de que un apellido dado sobreviva o se extinga definitivamente?
* ¿Cuánto tiempo (en generaciones discretas) tarda la población en perder su primer apellido y cuánto en alcanzar la fijación (monopolio de un único apellido)?
* ¿Cómo influyen las disparidades de frecuencia inicial cuando la probabilidad de herencia favorece a los apellidos más comunes frente a regímenes neutrales o uniformes?
* ¿Es posible reducir el espacio combinatorio masivo de conteos poblacionales a una representación compacta de presencia/ausencia sin perder la propiedad de Markov?

### 3.2. Objetivos

#### Objetivo General
Formular, analizar teóricamente y evaluar computacionalmente la dinámica de evolución y extinción de apellidos en poblaciones de tamaño constante mediante cadenas de Markov homogéneas en tiempo discreto, integrando la teoría de soportes reducidos y el modelo generalizado de Wright–Fisher.

#### Objetivos Específicos
1. Formular analíticamente el espacio de estados, la regla de transmisión y el núcleo de transición multinomial del modelo generalizado dependiente de abundancias y del parámetro $\alpha$.
2. Deducir las probabilidades de transición combinatorias $q(k,j)$ del modelo reducido mediante inclusión–exclusión y demostrar la condición de agrupabilidad de Kemeny–Snell que hace que el modelo generalizado coincida con el reducido cuando $\alpha = 0$.
3. Clasificar exhaustivamente los estados de la cadena: identificar clases de comunicación, demostrar aperiodicidad, reducibilidad y caracterizar los estados absorbentes y transitorios.
4. Obtener la forma canónica de la matriz de transición y calcular analíticamente la matriz fundamental $\mathsf{N}_\alpha$, las probabilidades de absorción $H_\alpha$, los tiempos medios de fijación y las matrices de esperanzas de visitas $G_\alpha$.
5. Implementar en Julia una arquitectura de simulación exacta, algoritmos acelerados de saltos y validaciones de Monte Carlo contrastadas con datos reales de frecuencias de apellidos en Colombia.

---

## 4. Marco Teórico y Formulación Matemática del Modelo

### 4.1. Supuestos del Modelo Poblacional
1. **Población cerrada y tamaño constante:** En cada generación $n \in \{0, 1, 2, \dots\}$ hay exactamente $N$ individuos ($N \ge 1$).
2. **Unicidad de apellido:** Cada individuo porta exactamente un apellido de un catálogo finito $\mathcal{A} = \{A_1, \dots, A_K\}$ con $K \ge 2$.
3. **Generaciones no superpuestas:** La generación $n$ es completamente reemplazada por la generación $n+1$.
4. **Ausencia de innovación:** No hay inmigración ni mutación. Un apellido cuya frecuencia cae a 0 queda extinguido permanentemente.
5. **Independencia condicional:** Dados los conteos de la generación actual, cada uno de los $N$ descendientes de la siguiente generación recibe su apellido de forma independiente y con una distribución común.

---

### 4.2. El Modelo Multinomial Generalizado de Wright–Fisher

#### 4.2.1. Espacio de estados y cardinalidad
El estado en la generación $n$ es el vector de conteos:
$$\mathbf{Z}_n = (Z_{n,1}, Z_{n,2}, \dots, Z_{n,K}) \in \mathcal{E}_{N,K}, \qquad \sum_{i=1}^K Z_{n,i} = N, \quad Z_{n,i} \in \mathbb{Z}_{\ge 0}$$

El espacio de estados $\mathcal{E}_{N,K}$ corresponde al conjunto de composiciones débiles de $N$ en $K$ partes. Su tamaño exacto viene dado por:
$$|\mathcal{E}_{N,K}| = \binom{N + K - 1}{K - 1}$$
Para una población típica de $N = 1000$ y $K = 4$, $|\mathcal{E}_{1000,4}| = \binom{1003}{3} = 167{,}668{,}501$ estados.

Definimos además el **soporte** de apellidos vivos asociados a una composición $\mathbf{z}$:
$$S(\mathbf{z}) = \{A_i \in \mathcal{A} : z_i > 0\}, \qquad k(\mathbf{z}) = |S(\mathbf{z})|$$

#### 4.2.2. Regla de transmisión y el parámetro $\alpha$
Dada una composición actual $\mathbf{Z}_n = \mathbf{z}$, la probabilidad de que un individuo de la siguiente generación reciba el apellido $A_i$ es:
$$p_i(\mathbf{z}; \alpha) = 
\begin{cases}
\dfrac{z_i^\alpha}{\displaystyle\sum_{j: z_j > 0} z_j^\alpha}, & \text{si } z_i > 0, \\[12pt]
0, & \text{si } z_i = 0.
\end{cases}$$

El exponente $\alpha \in [0, \infty)$ regula la relación entre abundancia y probabilidad de herencia:
* **$\alpha = 1$ (Wright–Fisher neutral clásico):** $p_i = z_i / N$. La transmisión es idéntica a la frecuencia poblacional relativa. Las frecuencias esperadas se conservan generación tras generación ($\mathbb{E}[\mathbf{Z}_{n+1} \mid \mathbf{Z}_n] = \mathbf{Z}_n$).
* **$\alpha = 0$ (Herencia uniforme):** Como $z_i^0 = 1$ para todo $z_i > 0$, se tiene $p_i = 1/k(\mathbf{z})$. La probabilidad es uniforme entre todos los apellidos presentes, independientemente del número de personas que los porten.
* **$0 < \alpha < 1$ (Sublineal):** Las diferencias de frecuencia se suavizan, favoreciendo en términos relativos a los apellidos en peligro de extinción.
* **$\alpha > 1$ (Superlineal):** Las diferencias se amplifican ("ventaja cumulativa"), acelerando la dominancia del apellido mayoritario.
* **$\alpha \to \infty$:** Límite determinista/competitivo; concentra toda la probabilidad en el conjunto de apellidos que ostentan la frecuencia máxima.

#### 4.2.3. Núcleo de transición y propiedad de Markov
Bajo asignaciones independientes de los $N$ hijos, la ley condicional de la siguiente generación es multinomial:
$$\mathbf{Z}_{n+1} \mid \mathbf{Z}_n = \mathbf{z} \sim \operatorname{Multinomial}\big(N; \, \mathbf{p}(\mathbf{z}; \alpha)\big)$$

La probabilidad de transición en un paso de $\mathbf{z}$ a $\mathbf{w}$ es:
$$P_\alpha(\mathbf{z}, \mathbf{w}) = \frac{N!}{\prod_{i=1}^K w_i!} \prod_{i=1}^K p_i(\mathbf{z}; \alpha)^{w_i}$$
Dado que $P_\alpha(\mathbf{z}, \mathbf{w})$ no depende del tiempo $n$ ni del historial previo $Z_0, \dots, Z_{n-1}$, el proceso $(\mathbf{Z}_n)_{n \ge 0}$ es una **cadena de Markov homogénea**.

---

### 4.3. El Modelo Reducido de Apellidos (Cadena de Soportes)

En la formulación del modelo reducido, el estado se restringe al conjunto de apellidos activos $X_n = S(\mathbf{Z}_n) \subseteq \mathcal{A}$.

#### 4.3.1. Espacio de estados reducido
El espacio de estados es el conjunto de partes no vacías de $\mathcal{A}$:
$$\mathcal{E}_X = \{S \subseteq \mathcal{A} : 1 \le |S| \le \min(N,K)\}, \qquad |\mathcal{E}_X| = 2^K - 1 \quad (\text{si } N \ge K)$$
Para $K = 4$, $|\mathcal{E}_X| = 2^4 - 1 = 15$ estados.

#### 4.3.2. Deducción de $q(k,j)$ mediante inclusión–exclusión
Bajo la hipótesis de herencia uniforme, condicionado a que hay $k$ apellidos vivos en $S$, cada uno de los $N$ individuos elige entre ellos con probabilidad $1/k$. La probabilidad de que el nuevo conjunto de apellidos sea exactamente un subconjunto específico $T \subseteq S$ con $|T| = j$ requiere contar las asignaciones de $N$ individuos en $j$ apellidos que sean **sobreyectivas** (ningún apellido de $T$ quede con 0 representantes).

El número total de asignaciones posibles en los $k$ apellidos es $k^N$. Por el principio de inclusión–exclusión, el número de funciones sobreyectivas de $N$ elementos en $j$ elementos es:
$$\operatorname{Sob}(N, j) = \sum_{\ell=0}^j (-1)^{j-\ell} \binom{j}{\ell} \ell^N = \sum_{\ell=0}^j (-1)^\ell \binom{j}{\ell} (j-\ell)^N$$

Por consiguiente, la probabilidad de transición $P^X(S, T)$ para cualquier $T \subseteq S$ viene dada por:
$$q(k,j) = \frac{\operatorname{Sob}(N, j)}{k^N} = \frac{1}{k^N} \sum_{\ell=0}^j (-1)^{j-\ell} \binom{j}{\ell} \ell^N$$
La matriz de transición de la cadena reducida es:
$$P_0^X(S, T) = 
\begin{cases}
q(|S|, |T|), & \text{si } \varnothing \neq T \subseteq S, \\[6pt]
0, & \text{en otro caso.}
\end{cases}$$

---

### 4.4. Teorema de Agrupabilidad (Lumpability): Conexión Rigurosa entre Ambos Modelos

Un problema conceptual fundamental es determinar **por qué y cuándo** el proceso de conteos masivo de $167{,}668{,}501$ estados puede reducirse exactamente a la cadena de $15$ estados.

#### 4.4.1. Condición de Kemeny y Snell (1960)
Sea $\phi: \mathcal{E}_{N,K} \to \mathcal{E}_X$ la proyección dada por $\phi(\mathbf{z}) = S(\mathbf{z})$. La función $\phi$ define una partición de $\mathcal{E}_{N,K}$ en clases $\mathcal{C}_S = \{\mathbf{z} : S(\mathbf{z}) = S\}$. Por el Teorema 6.3.2 de Kemeny y Snell, el proceso proyectado $X_n = \phi(\mathbf{Z}_n)$ es una cadena de Markov para cualquier distribución inicial compatible si y solo si:
$$\sum_{\mathbf{w} \in \mathcal{C}_T} P_\alpha(\mathbf{z}, \mathbf{w}) = \text{constante para todo } \mathbf{z} \in \mathcal{C}_S$$

#### 4.4.2. Demostración para $\alpha = 0$
Cuando $\alpha = 0$, $p_i(\mathbf{z}; 0) = 1/|S|$ para todo $A_i \in S$, valor que no depende de las componentes de $\mathbf{z}$. Al sumar sobre todas las composiciones $\mathbf{w}$ cuyo soporte es exactamente $T$:
$$\sum_{\mathbf{w} \in \mathcal{C}_T} P_0(\mathbf{z}, \mathbf{w}) = \frac{1}{|S|^N} \sum_{\substack{w_1 + \dots + w_j = N \\ w_i \ge 1}} \frac{N!}{w_1! \cdots w_j!} = \frac{\operatorname{Sob}(N, |T|)}{|S|^N} = q(|S|, |T|)$$
Como este resultado es idéntico para cualquier vector $\mathbf{z} \in \mathcal{C}_S$, **la partición es fuertemente agrupable**.

#### 4.4.3. Ruptura de la agrupabilidad para $\alpha > 0$
Si $\alpha = 1$, consideremos la clase $\mathcal{C}_{\{A_1, A_2\}}$ con $N = 1000$ y evaluemos la probabilidad de transición en un paso hacia el absorbente $T = \{A_1\}$:
* Para $\mathbf{z}_A = (999, 1, 0, 0)$: $P_1(\mathbf{z}_A, 1000\mathbf{e}_1) = (999/1000)^{1000} \approx \mathbf{0{,}3677}$.
* Para $\mathbf{z}_B = (500, 500, 0, 0)$: $P_1(\mathbf{z}_B, 1000\mathbf{e}_1) = (500/1000)^{1000} = 2^{-1000} \approx \mathbf{9{,}33 \times 10^{-302}}$.

Dado que la suma depende críticamente del vector interno $\mathbf{z}$, la condición de Kemeny–Snell falla para $\alpha > 0$. Por ende, **el modelo reducido es una cadena de Markov exacta exclusivamente en el régimen $\alpha = 0$**.

---

### 4.5. Análisis Teórico y Clasificación de Estados

Para cualquier $\alpha \in [0, \infty)$ finito:

#### 4.5.1. Comunicación y Reducibilidad
* **Accesibilidad:** $P_\alpha(\mathbf{z}, \mathbf{w}) > 0 \iff S(\mathbf{w}) \subseteq S(\mathbf{z})$. Un estado puede acceder a otro si y solo si su soporte contiene al del destino.
* **Clases de comunicación:** Dos estados se comunican si y solo si comparten exactamente el mismo soporte:
  $$\mathbf{z} \leftrightarrow \mathbf{w} \iff S(\mathbf{z}) = S(\mathbf{w})$$
  Existen exactamente $\sum_{m=1}^K \binom{K}{m} = 2^K - 1$ clases de comunicación.
* **Reducibilidad:** Como existen $K$ clases cerradas distintas (una por cada apellido), la cadena completa es **reducible**.

#### 4.5.2. Periodicidad
Dado que cualquier vector puede reproducirse a sí mismo en el paso siguiente con probabilidad positiva ($P_\alpha(\mathbf{z}, \mathbf{z}) > 0$):
$$d(\mathbf{z}) = \gcd\{n \ge 1 : P_\alpha^n(\mathbf{z}, \mathbf{z}) > 0\} = 1 \implies \text{Todos los estados son \textbf{aperiódicos}}.$$

#### 4.5.3. Estados Absorbentes y Transitorios
* **Estados Absorbentes ($\mathcal{R}$):** Hay exactamente $K$ estados correspondientes a poblaciones mono-apellidos $\mathbf{a}_\ell = N\mathbf{e}_\ell$. Cumplen $P_\alpha(\mathbf{a}_\ell, \mathbf{a}_\ell) = 1$. Son **recurrentes positivos** con tiempo medio de retorno $M_{\mathbf{a}_\ell, \mathbf{a}_\ell} = 1$.
* **Estados Transitorios ($\mathcal{T}$):** Todos los estados $\mathbf{z}$ con $k(\mathbf{z}) \ge 2$. La probabilidad de fijación en un solo paso es $b_\alpha(\mathbf{z}) = \sum_{\ell \in S(\mathbf{z})} p_\ell(\mathbf{z};\alpha)^N > 0$. Al haber probabilidad de absorción irreversible, la probabilidad de retorno eventual cumple $f_{\mathbf{z},\mathbf{z}} \le 1 - b_\alpha(\mathbf{z}) < 1$. Son **transitorios**.

| Tipo de Estado | Cantidad en Modelo Completo ($N=1000, K=4$) | Cantidad en Modelo Reducido ($K=4$) | Clasificación de Recurrencia | Periodo |
| :--- | :---: | :---: | :---: | :---: |
| Monocromático ($N\mathbf{e}_\ell$) | $4$ | $4$ | Absorbente / Recurrente Positivo | $1$ |
| Policromático ($k \ge 2$) | $167{,}668{,}497$ | $11$ | Transitorio ($f_{ii} < 1$) | $1$ |

---

### 4.6. Forma Canónica, Matriz Fundamental y Absorción

Reordenando los estados de modo que los transitorios precedan a los absorbentes:
$$P_\alpha = \begin{pmatrix} Q_\alpha & B_\alpha \\ 0 & I_K \end{pmatrix}$$

#### 4.6.1. Matriz Fundamental $\mathsf{N}_\alpha$
Como la absorción es casi segura y el radio espectral satisface $\rho(Q_\alpha) < 1$:
$$\mathsf{N}_\alpha = (I - Q_\alpha)^{-1} = \sum_{n=0}^\infty Q_\alpha^n$$
Cada entrada $(\mathsf{N}_\alpha)_{ij}$ es el número esperado de visitas al estado transitorio $s_j$ partiendo de $s_i$ antes de la fijación.

#### 4.6.2. Matriz de Esperanzas de Visitas $G_\alpha$ y Primer Retorno
Para la variable aleatoria $R_j = \sum_{n=1}^\infty \mathbf{1}_{\{\mathbf{Z}_n = s_j\}}$ (visitas desde el primer paso):
$$(G_\alpha)_{\mathcal{T}, \mathcal{T}} = \mathsf{N}_\alpha - I$$
$$(G_\alpha)_{i, \text{absorbente}} = \begin{cases} \infty, & \text{si } f_{ij} > 0 \\ 0, & \text{si } f_{ij} = 0 \end{cases}$$
La probabilidad de retorno eventual al estado transitorio $s_i$ es:
$$f_{ii} = 1 - \frac{1}{(\mathsf{N}_\alpha)_{ii}} < 1$$
Y el tiempo medio incondicional de recurrencia es $M_{ii} = \infty$ (debido a la probabilidad positiva de no retornar jamás).

#### 4.6.3. Probabilidades de Absorción ($H_\alpha$) y Tiempo de Fijación ($\mathbf{t}_\alpha$)
* **Probabilidades de fijación:**
  $$H_\alpha = \mathsf{N}_\alpha B_\alpha = (I - Q_\alpha)^{-1} B_\alpha$$
  * Para $\alpha = 1$: $H_1(\mathbf{z}, \ell) = \dfrac{z_\ell}{N}$ (la probabilidad de que un apellido se fije es exactamente su frecuencia inicial relativa).
  * Para $\alpha = 0$: $H_0(\mathbf{z}, \ell) = \dfrac{1}{k(\mathbf{z})}$ para todo $A_\ell \in S(\mathbf{z})$ (todos los apellidos presentes tienen idéntica probabilidad de ganar por simetría).
* **Tiempo medio hasta la fijación:**
  $$\mathbf{t}_\alpha = \mathsf{N}_\alpha \mathbf{1} \implies \mathbb{E}_i[\tau] = \sum_{j \in \mathcal{T}} (\mathsf{N}_\alpha)_{ij}$$

---

## 5. Metodología e Implementación Computacional

### 5.1. Arquitectura de Software en Julia
El proyecto fue implementado en [Julia 1.12](../../Project.toml) bajo un entorno aislado y reproducible:
* [src/wrightFisherModel.jl](../../src/wrightFisherModel.jl): Motor central de simulación multinomial (`simular_wright_fisher`). Normaliza dividiendo por el conteo máximo para evitar desbordamiento numérico en $z_i^\alpha$.
* [src/wrightFisherTeoriaReducida.jl](../../src/wrightFisherTeoriaReducida.jl): Cálculo analítico de matrices $P, Q, \mathsf{N}, F, G, M$ en precisión arbitraria racional (`Rational{BigInt}`).
* [src/wrightFisherSaltos.jl](../../src/wrightFisherSaltos.jl): Acelerador estocástico para $\alpha = 0$. En lugar de avanzar paso a paso durante $10^{124}$ generaciones donde no ocurre nada, muestrea el tiempo de salto como una variable geométrica directa $W \sim \operatorname{Geom}(\delta)$ y pasa instantáneamente al momento de la extinción.
* [src/wrightFisherMonteCarlo.jl](../../src/wrightFisherMonteCarlo.jl): Ejecutor paralelo multihilo para miles de trayectorias.
* [src/wrightFisherClasificacion.jl](../../src/wrightFisherClasificacion.jl): Módulo de medición de tiempos de primer paso positivo y acumulación de visitas $R_j$.

### 5.2. Scripts de Reproducción
1. [`scripts/teoria_modelo_reducido.jl`](../../scripts/teoria_modelo_reducido.jl): Construye y exporta las matrices analíticas exactas a archivos CSV en [`resultados/teoria_reducida/`](resultados/teoria_reducida/).
2. [`scripts/sensibilidad_wright_fisher.jl`](../../scripts/sensibilidad_wright_fisher.jl): Realiza el estudio de sensibilidad demográfica con datos colombianos ([`data/forebears_colombia_2014.csv`](../../data/forebears_colombia_2014.csv)).
3. [`scripts/grafico_sensibilidad_wright_fisher.jl`](../../scripts/grafico_sensibilidad_wright_fisher.jl): Genera los gráficos de trayectorias y diversidad.

### 5.3. Cuaderno Interactivo y Reproducibilidad Computacional (Notebook Pluto.jl)

El proyecto está desarrollado íntegramente en el ecosistema de **Julia 1.12**. En este entorno, el estándar científico de cuadernos computacionales interactivos y reactivos (equivalente funcional y superior en reproducibilidad respecto a Google Colab / Jupyter) es **[Pluto.jl](https://plutojl.org/)**:

* **Cuaderno Principal del Módulo Wright–Fisher y Reducido:**  
  [`notebooks/results/wright_fisher_reducido.jl`](../../notebooks/results/wright_fisher_reducido.jl)
  * **Contenido interactivo:** Reproduce la transición exacta analítica y las 30.720 trayectorias Monte Carlo de la población de $1000$ personas y $4$ apellidos. Muestra lado a lado las matrices teóricas exactas frente a las simuladas ($P, \mathsf{N}, F, G$), el explorador de los 225 pares de estados, el mapa de discrepancias de visitas y el grafo de transiciones entre soportes ([`grafo_estados.svg`](resultados/teoria_reducida/grafo_estados.svg)).
  * **Fijación de semillas y determinismo:** Todas las simulaciones estocásticas fijan semillas explícitas mediante generadores reproducibles (`MersenneTwister(2026)`), asegurando la replicación idéntica de todas las cifras y gráficos.

#### Instrucciones de Ejecución:
Desde la raíz del repositorio, el cuaderno se abre directamente con el lanzador multiplataforma del proyecto:
```bash
julia --project=. --threads=auto scripts/pluto.jl wf-reducido
```
o alternativamente mediante la regla del Makefile:
```bash
make wf-reducido
```

*(Nota metodológica para el informe final: Los cuadernos Pluto registran sus dependencias de forma embebida en el archivo `.jl`. Si el evaluador requiere visualización sin instalar Julia, el cuaderno puede exportarse a HTML interactivo autónomo con todas las celdas y gráficos pre-renderizados, o ejecutarse en Jupyter/Colab mediante el kernel `IJulia`).*

---

## 6. Resultados de las Simulaciones y Análisis

### 6.1. Ejemplo Analítico Didáctico ($N = 3, K = 2$)
Para ilustrar la mecánica sin matrices masivas, se resolvió exactamente el caso con $N = 3$ personas y $K = 2$ apellidos.
* Estados ordenados canónicamente: $s_1 = (2,1)$, $s_2 = (1,2)$ (transitorios); $s_3 = (3,0)$, $s_4 = (0,3)$ (absorbentes).
* Con $u = \dfrac{2^\alpha}{2^\alpha + 1}$, $v = 1 - u$, $a = 3u^2v$, $b = 3uv^2$:
  $$P_\alpha = \begin{pmatrix} a & b & u^3 & v^3 \\ b & a & v^3 & u^3 \\ 0 & 0 & 1 & 0 \\ 0 & 0 & 0 & 1 \end{pmatrix}, \qquad \mathsf{N}_\alpha = \frac{1}{(1-a)^2 - b^2}\begin{pmatrix} 1-a & b \\ b & 1-a \end{pmatrix}$$

#### Comparación por regímenes de $\alpha$ iniciando en $(2,1)$:
| Parámetro $\alpha$ | Probabilidad de Fijación en $A_1$ ($H(1,1)$) | Tiempo Medio de Fijación ($\mathbb{E}[\tau]$) | Probabilidad de Retorno a $(2,1)$ ($f_{11}$) |
| :---: | :---: | :---: | :---: |
| $\alpha = 0$ (Uniforme) | $1/2 = 0{,}5000$ | $4{,}00$ generaciones | $3/5 = 0{,}6000$ |
| $\alpha = 1$ (Neutral) | $2/3 \approx 0{,}6667$ | $3{,}00$ generaciones | $8/15 \approx 0{,}5333$ |
| $\alpha = 2$ (Superlineal) | $76/89 \approx 0{,}8539$ | $1{,}92$ generaciones | $768/1925 \approx 0{,}3990$ |

**Análisis:** Al aumentar $\alpha$, la ventaja inicial de $A_1$ (que comenzó con 2 personas frente a 1) se incrementa drásticamente en su probabilidad de triunfo ($50\% \to 66.7\% \to 85.4\%$) y el tiempo medio de fijación se desploma a la mitad ($4 \to 1.92$), reduciendo también la probabilidad de que el estado vuelva a oscilar ($f_{11}$).

---

### 6.2. Validación Exacta del Modelo Reducido ($N = 1000, K = 4$)
Para el modelo reducido con $1000$ personas y $4$ apellidos, la matriz analítica de $15 \times 15$ calculada con `Rational{BigInt}` arrojó:

#### Probabilidad de no retornar ($\delta_i$) y esperas hasta la primera pérdida:
| Apellidos Vivos ($k$) | Número de Estados | Probabilidad de Salida $\delta_k$ | Tiempo Medio de Retorno $M_{ii}$ | Espera Media hasta Salir ($1/\delta_k$) |
| :---: | :---: | :---: | :---: | :---: |
| $4$ | $1$ (`S1234`) | $4{,}60599 \times 10^{-125}$ | $\infty$ | $2{,}17108 \times 10^{124}$ generaciones |
| $3$ | $4$ (`S123`, etc.) | $2{,}43143 \times 10^{-176}$ | $\infty$ | $4{,}11280 \times 10^{175}$ generaciones |
| $2$ | $6$ (`S12`, etc.) | $1{,}86653 \times 10^{-301}$ | $\infty$ | $5{,}35754 \times 10^{300}$ generaciones |
| $1$ | $4$ (`S1`, etc.) | $0$ | $1$ | $\infty$ (Absorbente) |

* **Contraste con Simulación:** En $2048$ trayectorias generadas con el acelerador de saltos para cada uno de los 15 orígenes, el $100\%$ de los retornos observados ocurrieron en la generación 1 (pues $F_{ii} = 1 - \delta_i \approx 1$). 
* La matriz de visitas esperadas simulada $\widehat{G}$ concordó con la matriz fundamental analítica $G_{\mathcal{T},\mathcal{T}} = \mathsf{N}_0^X - I$ dentro de los intervalos de confianza teóricos (en 29 de las 33 entradas positivas la diferencia fue menor a 1.96 errores estándar).

---

### 6.3. Estudio de Sensibilidad Demográfica con Datos de Colombia (Forebears)
Se tomaron los 10 apellidos más frecuentes de Colombia según el censo Forebears (Rodríguez, Gómez, González, Martínez, García, López, Hernández, Sánchez, Pérez, Ramírez), reescalados a una población cerrada de $N = 1000$, evaluando $\alpha \in \{0, 0.25, 0.5, 0.75, 0.99, 1, 1.25\}$ en horizontes de $H \in \{100, 500, 1000, 2000\}$ generaciones.

#### Hallazgos principales:
1. **Conservación de la diversidad bajo neutralidad y sublinealidad ($\alpha \le 1$):**
   Hasta 2000 generaciones, ninguna de las réplicas experimentó la extinción total de los 10 apellidos. La diversidad genética/antroponímica se mantuvo en niveles altos.
2. **Colapso abrupto bajo regímenes superlineales ($\alpha > 1$):**
   Con $\alpha = 1.25$, el apellido inicialmente mayoritario (*Rodríguez*) capitalizó rápidamente su ventaja. Hacia la generación 400 se observó una pérdida acelerada de apellidos minoritarios, alcanzando la fijación completa en uno solo de los apellidos antes de la generación 1500 en la mayoría de las réplicas.

```
                    DIVERSIDAD ANTRAPONÍMICA (H = 2000 gen)
   Índice de Diversidad (1 - ∑ yᵢ²)
     1.0 ┤  ───────────────────────────  α = 0.5 (Alta diversidad)
         │  ---------------------------  α = 1.0 (Wright-Fisher neutral)
     0.5 │
         │                             \
     0.0 ┼──────────────────────────────\───  α = 1.25 (Monopolio / Fijación)
         └──────┬──────────────┬──────────────┬──────> Generaciones
                0             1000           2000
```

---

## 7. Conclusiones

1. **Unificación formal de modelos:** Se demostró teórica y algebraicamente que el modelo reducido de apellidos de $2^K-1$ estados es la proyección agrupable (*lumped Markov chain*) del modelo generalizado de Wright–Fisher si y solo si el parámetro de transmisión es estrictamente uniforme ($\alpha = 0$). Para cualquier $\alpha > 0$, la agrupabilidad se rompe y es estrictamente indispensable registrar el vector de conteos $\mathbf{Z}_n$.
2. **Clasificación exhaustiva de la dinámica:** Ambas cadenas son aperiódicas y reducibles, compuestas por $K$ estados absorbentes recurrentes positivos y una totalidad de estados restantes transitorios. Aunque el tiempo medio incondicional de recurrencia en cualquier estado transitorio es infinito ($M_{ii} = \infty$), el tiempo esperado hasta la fijación es finito y se calcula exactamente mediante $\mathbf{t}_\alpha = \mathsf{N}_\alpha \mathbf{1}$.
3. **Escalas temporales de la extinción:** En poblaciones de tamaño moderado ($N=1000$), la probabilidad de perder un apellido en un solo paso bajo herencia uniforme es infinitesimal ($\sim 10^{-125}$), demandando tiempos astronómicos de permanencia. En contraste, valores superlineales de transmisión ($\alpha > 1$) aceleran la extinción en órdenes de magnitud, generando fijaciones en cientos de generaciones.
4. **Eficiencia computacional:** La combinación de álgebra simbólica exacta en Julia para espacios reducidos junto con simulación multinomial directa y aceleradores de saltos geométricos demostró ser una metodología robusta para soslayar la explosión combinatoria del espacio de estados ($167$ millones).

---

## 8. Bibliografía

* **Fisher, R. A.** (1930). *The Genetical Theory of Natural Selection*. Clarendon Press, Oxford.
* **Häggström, O.** (2002). *Finite Markov Chains and Algorithmic Applications*. Cambridge University Press.
* **Kemeny, J. G., y Snell, J. L.** (1960). *Finite Markov Chains*. D. Van Nostrand Company, Princeton, NJ. Capítulo 6: *Lumpable Markov Chains*.
* **Norris, J. R.** (1997). *Markov Chains*. Cambridge University Press.
* **Roitershtein, A., Rastegar, R., Chapkin, R. S., e Ivanov, I.** (2023). *Extinction scenarios in evolutionary processes: a multinomial Wright-Fisher approach*. *Journal of Mathematical Biology*, 87(63). [DOI: 10.1007/s00285-023-01993-7](https://doi.org/10.1007/s00285-023-01993-7).
* **Garzón Merchán, M. J.** (2026). *Clasificación de estados de una Cadena de Markov*. Material docente del curso *Cadenas de Markov y Aplicaciones*, Departamento de Matemáticas, Universidad Nacional de Colombia.
* **Wright, S.** (1931). *Evolution in Mendelian populations*. *Genetics*, 16(2), 97–159.
* **Forebears.** (2014). *Most Common Colombian Surnames*. Datos de frecuencias antroponímicas en Colombia.
