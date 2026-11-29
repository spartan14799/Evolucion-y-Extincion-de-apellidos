# Caso particular N = 1000, K = 4
Haremos los cálculos respectivos a la cadena de markov definida sobre un caso particular con 4 apellidos en una población de 1000 personas, con la finalidad de ilustrar y verificar los resultados teóricos.
## Definición Formal de la Cadena de Markov

Consideramos una población de tamaño constante $N = 1000$ personas por generación y un conjunto inicial de $K = 4$ apellidos posibles, denotado por $\mathcal{A} = \{A, B, C, D\}$. El objeto de estudio del proceso no es el conteo numérico de personas por apellido, sino el conjunto exacto de apellidos que permanecen vivos en la generación $n$.

Espacio de Estados ($\mathcal{E}$): Es la familia de todos los subconjuntos no vacíos de $\mathcal{A}$2:
$$\mathcal{E} = \{ S \subseteq \{A, B, C, D\} : S \neq \emptyset \}$$
Contiene exactamente $|\mathcal{E}| = 2^4 - 1 = 15$ estados.
Los 15 estados se clasifican y agrupan según su cardinalidad (número de apellidos vivos $k = |S|$)2:
| Tamaño ($k$) | Estados | Cantidad | Descripción |
| :---: | :--- | :---: | :--- |
| $4$ | $ABCD$ | $1$ | Diversidad genómica completa |
| $3$ | $ABC, ABD, ACD, BCD$ | $4$ | Subconjuntos triples |
| $2$ | $AB, AC, AD, BC, BD, CD$ | $6$ | Subconjuntos pares |
| $1$ | $A, B, C, D$ | $4$ | Estados singletes (linajes únicos) |

(El conjunto vacío $\emptyset$ no pertenece a $\mathcal{E}$ puesto que la población de $N = 1000$ personas nunca se extingue totalmente, garantizando que al menos un apellido sobrevive en cada generación).

Sea $(X_n)_{n \ge 0}$ la secuencia de variables aleatorias donde $X_n \in \mathcal{E}$ denota el conjunto de apellidos presentes en la generación $n$.
Cada una de las $1000$ personas de la generación $n+1$ hereda su apellido de manera independiente y con distribución uniforme entre los $k$ apellidos que continúan vivos en la generación $n$ (estado $X_n = S$, con $|S| = k$).
Gracias a este supuesto de herencia uniforme e independiente, la probabilidad condicional de pasar a cualquier nuevo estado $X_{n+1} = T$ depende únicamente de cuál es el conjunto $X_n$ y no de las proporciones internas de personas por apellido ni del historial de generaciones anteriores:

$$\mathbb{P}(X_{n+1} = T \mid X_n = S, X_{n-1} = S_{n-1}, \dots, X_0 = S_0) = \mathbb{P}(X_{n+1} = T \mid X_n = S)$$

Un apellido que se ha extinguido no puede volver a aparecer en generaciones futuras. Por lo tanto, una transición $X_n = S \to X_{n+1} = T$ solo es posible si $T \subseteq S$.

Estados Absorbentes ($\mathcal{R}$): Los $4$ estados de tamaño $1$ ($\{A\}, \{B\}, \{C\}, \{D\}$) son absorbentes. Si la población queda reducida a un único apellido, dicho apellido se conserva con probabilidad $1$ indefinidamente ($P(\{x\}, \{x\}) = 1$).

Estados Transitorios ($\mathcal{T}$): Los $11$ estados restantes de tamaño $k \ge 2$ son estrictamente transitorios. Desde cualquiera de ellos existe una probabilidad positiva de perder apellidos y es imposible retornar a estados con mayor cardinalidad.

Todas las probabilidades de transición y la distribución inicial del sistema se derivan de una única cantidad combinatoria $q(k, j)$, que representa la probabilidad de que $N = 1000$ personas, al elegir independientemente entre $k$ apellidos disponibles, terminen cubriendo exactamente un subconjunto específico de $j$ apellidos ($j \le k$):

$$q(k, j) = \frac{\operatorname{Sob}(1000, j)}{k^{1000}} \quad \text{donde} \quad \operatorname{Sob}(1000, j) = \sum_{i=0}^{j} (-1)^{j-i} \binom{j}{i} i^{1000}$$

Aquí, $\operatorname{Sob}(1000, j)$ representa el número exacto de funciones sobreyectivas de un conjunto de $1000$ personas sobre un conjunto de $j$ apellidos.

## Cálculo de la Distribución Inicial $\pi^{(0)}$ ($N = 1000, K = 4$)

Dado que en la generación $n = 0$ cada una de las $N = 1000$ personas escoge su apellido de forma independiente y equiprobable entre los $K = 4$ apellidos posibles $\{A, B, C, D\}$, la probabilidad de que la población inicial contenga exactamente las marcas de un conjunto de apellidos $T \subseteq \{A, B, C, D\}$ de cardinalidad $j = |T|$ viene dada por la función combinatoria $q(4, j)$:

$$\pi^{(0)}(T) = \mathbb{P}(X_0 = T) = q(4, |T|) = \frac{\operatorname{Sob}(1000, |T|)}{4^{1000}} = \frac{1}{4^{1000}} \sum_{i=0}^{|T|} (-1)^{|T|-i} \binom{|T|}{i} i^{1000} \tag{1}$$

#### Estado con Diversidad Completa ($j = 4$, $1$ estado: $ABCD$)
Es la probabilidad de que los 4 apellidos aparezcan al menos una vez en las 1000 personas. Aplicando el principio de inclusión-exclusión para $j = 4$:

$$\pi^{(0)}(ABCD) = q(4, 4) = \frac{4^{1000} - \binom{4}{3} 3^{1000} + \binom{4}{2} 2^{1000} - \binom{4}{1} 1^{1000}}{4^{1000}} \tag{2}$$

Dividiendo cada término entre $4^{1000}$:

$$\pi^{(0)}(ABCD) = 1 - 4\left(\frac{3}{4}\right)^{1000} + 6\left(\frac{2}{4}\right)^{1000} - 4\left(\frac{1}{4}\right)^{1000} \tag{3}$$

El término dominante del error es $4 \times (0.75)^{1000} \approx 4 \times 1.151499 \times 10^{-125} = 4.605994 \times 10^{-125}$
Los términos subsecuentes $(0.5)^{1000} \approx 9.33 \times 10^{-302}$ y $(0.25)^{1000} \approx 8.71 \times 10^{-603}$ son despreciables frente al término dominante.
Por lo tanto:
$$\mathbf{\pi^{(0)}(ABCD) \approx 1 - 4.605994 \times 10^{-125}}$$

#### Estados Triples ($j = 3$, $4$ estados: $ABC, ABD, ACD, BCD$)
Probabilidad de que la población inicial esté contenida exactamente en $3$ apellidos específicos:

$$\pi^{(0)}(\text{triple}) = q(4, 3) = \frac{3^{1000} - 3 \cdot 2^{1000} + 3}{4^{1000}} = \left(\frac{3}{4}\right)^{1000} - 3\left(\frac{2}{4}\right)^{1000} + 3\left(\frac{1}{4}\right)^{1000} \tag{4}$$

Sustituyendo los valores numéricos de precisión arbitraria:

$$\mathbf{\pi^{(0)}(\text{triple}) \approx 1.151499 \times 10^{-125}}$$

#### Estados Pares ($j = 2$, $6$ estados: $AB, AC, AD, BC, BD, CD$)

Probabilidad de que la población inicial se distribuya únicamente en $2$ apellidos específicos:

$$\pi^{(0)}(\text{par}) = q(4, 2) = \frac{2^{1000} - 2}{4^{1000}} = \left(\frac{2}{4}\right)^{1000} - 2\left(\frac{1}{4}\right)^{1000} \tag{5}$$

$$\mathbf{\pi^{(0)}(\text{par}) \approx 9.332636 \times 10^{-302}}$$

#### Estados Singletes / Absorbentes ($j = 1$, $4$ estados: $A, B, C, D$)

Probabilidad de que las 1000 personas elijan, por pura coincidencia, el mismo apellido de manera uniforme:

$$\pi^{(0)}(\text{singlete}) = q(4, 1) = \frac{1^{1000}}{4^{1000}} = \left(\frac{1}{4}\right)^{1000} \tag{6}$$

$$\mathbf{\pi^{(0)}(\text{singlete}) \approx 8.709810 \times 10^{-603}}$$

##### Comprobación de la Ley de Probabilidad Total

Sumando las probabilidades sobre los $15$ estados del espacio de estados $\mathcal{E}$:

$$\sum_{T \in \mathcal{E}} \pi^{(0)}(T) = 1 \cdot \pi^{(0)}(ABCD) + 4 \cdot \pi^{(0)}(\text{triple}) + 6 \cdot \pi^{(0)}(\text{par}) + 4 \cdot \pi^{(0)}(\text{singlete}) \tag{7}$$

$$\sum_{T \in \mathcal{E}} \pi^{(0)}(T) = \left(1 - 4.605994 \times 10^{-125}\right) + 4\left(1.151499 \times 10^{-125}\right) + \mathcal{O}(10^{-301}) = 1.0 \tag{8}$$

## Construcción y Cálculo de la Matriz de Transición $P$ ($N = 1000, K = 4$)

Si la población se encuentra en el estado $X_n = S$ (con $|S| = k$ apellidos activos), la probabilidad de pasar en el siguiente paso al estado $X_{n+1} = T$ (con $|T| = j$) depende de si el nuevo subconjunto está estrictamente contenido en el anterior:
$$P(S, T) = \begin{cases} q(k, j) = \dfrac{\operatorname{Sob}(1000, j)}{k^{1000}} & \text{si } T \subseteq S, \\[6pt] 0 & \text{en otro caso.} \end{cases}$$
Dado que la probabilidad de transición depende exclusivamente del tamaño del estado inicial ($k = |S|$) y del tamaño del estado final ($j = |T|$), clasificamos las entradas de la matriz de la siguiente manera:

##### Transiciones desde el estado de 4 apellidos ($k = 4$: $ABCD$)
Permanecer en $ABCD$ ($j = 4$):
$$r_4 = q(4, 4) = 1 - 4\left(\frac{3}{4}\right)^{1000} + 6\left(\frac{2}{4}\right)^{1000} - 4\left(\frac{1}{4}\right)^{1000} \approx \mathbf{1 - 4.605994 \times 10^{-125}}$$
Transición a cada estado triple ($j = 3$): (4 estados: $ABC, ABD, ACD, BCD$)
$$a = q(4, 3) = \frac{3^{1000} - 3 \cdot 2^{1000} + 3}{4^{1000}} \approx \mathbf{1.151499 \times 10^{-125}}$$

Transición a cada estado par ($j = 2$): (6 estados: $AB, AC, AD, BC, BD, CD$)
$$b = q(4, 2) = \frac{2^{1000} - 2}{4^{1000}} \approx \mathbf{9.332636 \times 10^{-302}}$$
Transición a cada estado singlete ($j = 1$): (4 estados: $A, B, C, D$)
$$c = q(4, 1) = \frac{1}{4^{1000}} \approx \mathbf{8.709810 \times 10^{-603}}$$
Verificación de suma por fila:
$$r_4 + 4a + 6b + 4c = (1 - 4.605994 \times 10^{-125}) + 4(1.151499 \times 10^{-125}) + \mathcal{O}(10^{-301}) = 1.0$$
##### Transiciones desde estados triples ($k = 3$: $ABC, ABD, ACD, BCD$)
Tomando como referencia el estado $ABC$:

Permanecer en $ABC$ ($j = 3$):

$$r_3 = q(3, 3) = \frac{3^{1000} - 3 \cdot 2^{1000} + 3}{3^{1000}} = 1 - 3\left(\frac{2}{3}\right)^{1000} + 3\left(\frac{1}{3}\right)^{1000} \approx \mathbf{1 - 2.431432 \times 10^{-176}}$$

Transición a cada par contenido ($j = 2$): (3 pares contenidos: $AB, AC, BC$)

$$d = q(3, 2) = \frac{2^{1000} - 2}{3^{1000}} \approx \mathbf{8.104775 \times 10^{-177}}$$

Transición a cada singlete contenido ($j = 1$): (3 singletes contenidos: $A, B, C$)
$$e = q(3, 1) = \frac{1}{3^{1000}} \approx \mathbf{7.563891 \times 10^{-478}}$$
Verificación de suma por fila:
$$r_3 + 3d + 3e = (1 - 2.431432 \times 10^{-176}) + 3(8.104775 \times 10^{-177}) + \mathcal{O}(10^{-477}) = 1.0$$
##### Transiciones desde estados pares ($k = 2$: $AB, AC, AD, BC, BD, CD$)
Tomando como referencia el estado $AB$:

Permanecer en $AB$ ($j = 2$):

$$r_2 = q(2, 2) = \frac{2^{1000} - 2}{2^{1000}} = 1 - 2\left(\frac{1}{2}\right)^{1000} = 1 - \left(\frac{1}{2}\right)^{999} \approx \mathbf{1 - 1.866527 \times 10^{-301}}$$

Transición a cada singlete contenido ($j = 1$): (2 singletes contenidos: $A, B$)
$$f = q(2, 1) = \frac{1}{2^{1000}} \approx \mathbf{9.332636 \times 10^{-302}}$$
Verificación de suma por fila:
$$r_2 + 2f = (1 - 1.866527 \times 10^{-301}) + 2(9.332636 \times 10^{-302}) = 1.0$$

##### Transiciones desde estados singletes ($k = 1$: $A, B, C, D$)
Para cualquier estado absorbente $\{x\}$: $$P(\{x\}, \{x\}) = q(1, 1) = 1.0$$

Ordenando los 15 estados en el siguiente orden canónico:
Transitorios (11): $ABCD, ABC, ABD, ACD, BCD, AB, AC, AD, BC, BD, CD$
Absorbentes (4): $A, B, C, D$
La matriz $P$ adopta la Forma Canónica por Bloques:
$$P = \begin{pmatrix} Q & R \\[4pt] 0 & I_4 \end{pmatrix}$$
donde la submatriz $Q$ es de $11 \times 11$ (triangular superior por bloques) y $R$ es de $11 \times 4$:

| Salida \ Llegada | ABCD | ABC | ABD | ACD | BCD | AB | AC | AD | BC | BD | CD | A | B | C | D |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| ABCD | $r_4$ | $a$ | $a$ | $a$ | $a$ | $b$ | $b$ | $b$ | $b$ | $b$ | $b$ | $c$ | $c$ | $c$ | $c$ |
| ABC | 0 | $r_3$ | 0 | 0 | 0 | $d$ | $d$ | 0 | $d$ | 0 | 0 | $e$ | $e$ | $e$ | 0 |
| ABD | 0 | 0 | $r_3$ | 0 | 0 | $d$ | 0 | $d$ | 0 | $d$ | 0 | $e$ | $e$ | 0 | $e$ |
| ACD | 0 | 0 | 0 | $r_3$ | 0 | 0 | $d$ | $d$ | 0 | 0 | $d$ | $e$ | 0 | $e$ | $e$ |
| BCD | 0 | 0 | 0 | 0 | $r_3$ | 0 | 0 | 0 | $d$ | $d$ | $d$ | 0 | $e$ | $e$ | $e$ |
| AB | 0 | 0 | 0 | 0 | 0 | $r_2$ | 0 | 0 | 0 | 0 | 0 | $f$ | $f$ | 0 | 0 |
| AC | 0 | 0 | 0 | 0 | 0 | 0 | $r_2$ | 0 | 0 | 0 | 0 | $f$ | 0 | $f$ | 0 |
| AD | 0 | 0 | 0 | 0 | 0 | 0 | 0 | $r_2$ | 0 | 0 | 0 | $f$ | 0 | 0 | $f$ |
| BC | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | $r_2$ | 0 | 0 | 0 | $f$ | $f$ | 0 |
| BD | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | $r_2$ | 0 | 0 | $f$ | 0 | $f$ |
| CD | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | $r_2$ | 0 | 0 | $f$ | $f$ |
| A | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 |
| B | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 |
| C | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 |
| D | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 |

Como observación:
Dado que para $N = 1000$ se tiene $1 - r_4 \approx 4.61 \times 10^{-125}$, $1 - r_3 \approx 2.43 \times 10^{-176}$ y $1 - r_2 \approx 1.87 \times 10^{-301}$, en el estándar flotante de doble precisión de 64 bits (IEEE 754):
$$\text{fl}(r_4) = 1.0, \quad \text{fl}(r_3) = 1.0, \quad \text{fl}(r_2) = 1.0$$
Esto provoca que la submatriz $I - Q$ computada de forma directa en punto flotante parezca la matriz nula por bloques, haciendo que los algoritmos de solución de sistemas lineales estándar fallen por división entre cero.Para resolver el sistema fundamental $(I - Q) N = I$, es imprescindible trabajar con aritmética de precisión extendida (mpmath en Python) o expresar la diagonal de $I - Q$ directamente como los valores exactos $1 - r_k$.


## Cálculo de la Matriz Fundamental $N = (I - Q)^{-1}$

La Matriz Fundamental $N$ de tamaño $11 \times 11$ contiene en su entrada $N_{S, T}$ el número esperado de generaciones que la población pasa en la configuración de apellidos $T$, habiendo comenzado en la configuración $S$.

Como la submatriz $Q$ es triangular superior por bloques (ordenada por tamaños de estados: 4 apellidos, 3 apellidos y 2 apellidos), la matriz $I - Q$ adopta la siguiente forma:
$$
I - Q = \begin{bmatrix}
1 - r_4 & -\mathbf{a}_{1 \times 4} & -\mathbf{b}_{1 \times 6} \\[4pt]
\mathbf{0}_{4 \times 1} & (1 - r_3) I_4 & -D_{4 \times 6} \\[4pt]
\mathbf{0}_{6 \times 1} & \mathbf{0}_{6 \times 4} & (1 - r_2) I_6
\end{bmatrix}
$$
Invertir este sistema por bloques mediante sustitución hacia atrás (back-substitution) produce las fórmulas exactas para cada entrada de $N$:

##### Elementos Diagonales (Tiempo medio en el mismo estado)
Estado $ABCD$ ( Cardinalidad 4): 
$$N_{ABCD, ABCD} = \frac{1}{1 - r_4} = \frac{1}{4a + 6b + 4c}$$
Cualquier estado triple ( Cardinalidad 3, ej. $ABC$): 
$$N_{\text{triple}, \text{triple}} = \frac{1}{1 - r_3} = \frac{1}{3d + 3e}$$
Cualquier estado par ( Cardinalidad 2, ej. $AB$): 
$$N_{\text{par}, \text{par}} = \frac{1}{1 - r_2} = \frac{1}{2f}$$

##### Elementos Fuera de la Diagonal (Transiciones entre tamaños)
De $ABCD$ a un triple específico (ej. $ABC$): 
$$N_{ABCD, \text{triple}} = \frac{a}{(1 - r_4)(1 - r_3)} \approx \frac{1}{4(1 - r_3)}$$
De un triple a un par contenido en él (ej. $ABC \to AB$): 
$$N_{\text{triple}, \text{par}} = \frac{d}{(1 - r_3)(1 - r_2)} \approx \frac{1}{3(1 - r_2)}$$
De $ABCD$ a un par específico (ej. $AB$): 
$$N_{ABCD, \text{par}} = \frac{b}{(1 - r_4)(1 - r_2)} + \frac{2 a d}{(1 - r_4)(1 - r_3)(1 - r_2)} \approx \frac{1}{6(1 - r_2)}$$

Sustituyendo las constantes de tasa de transición halladas previamente para $N = 1000$:
$1 - r_4 = 4a + 6b + 4c \approx 4.605994 \times 10^{-125}$
$1 - r_3 = 3d + 3e \approx 2.431432 \times 10^{-176}$
$1 - r_2 = 2f \approx 1.866527 \times 10^{-301}$

Obtenemos los valores numéricos exactos de la Matriz Fundamental $N$:
| Entrada | Expresión Algorítmica | Valor Numérico Aprox. | Interpretación |
| :--- | :---: | :---: | :--- |
| $N_{ABCD, ABCD}$ | $\frac{1}{1 - r_4}$ | $2.171084 \times 10^{124}$ | Generaciones promedio reteniendo los 4 apellidos. |
| $N_{\text{triple}, \text{triple}}$ | $\frac{1}{1 - r_3}$ | $4.112802 \times 10^{175}$ | Generaciones promedio en un triple específico (ej. $ABC$). |
| $N_{\text{par}, \text{par}}$ | $\frac{1}{1 - r_2}$ | $5.357543 \times 10^{300}$ | Generaciones promedio en un par específico (ej. $AB$). |
| $N_{ABCD, \text{triple}}$ | $\frac{a}{(1-r_4)(1-r_3)}$ | $1.028200 \times 10^{175}$ | Visitas esperadas a un triple saliendo desde $ABCD$. |
| $N_{\text{triple}, \text{par}}$ | $\frac{d}{(1-r_3)(1-r_2)}$ | $1.785848 \times 10^{300}$ | Visitas esperadas a un par saliendo desde un triple. |
| $N_{ABCD, \text{par}}$ | $\frac{b}{(1-r_4)(1-r_2)} + \frac{2ad}{(1-r_4)(1-r_3)(1-r_2)}$ | $8.929238 \times 10^{299}$ | Visitas esperadas a un par saliendo desde $ABCD$. |

$$
N = \begin{bmatrix}
n_{44} & n_{43} & n_{43} & n_{43} & n_{43} & n_{42} & n_{42} & n_{42} & n_{42} & n_{42} & n_{42} \\
0      & n_{33} & 0      & 0      & 0      & n_{32} & n_{32} & 0      & n_{32} & 0      & 0      \\
0      & 0      & n_{33} & 0      & 0      & n_{32} & 0      & n_{32} & 0      & n_{32} & 0      \\
0      & 0      & 0      & n_{33} & 0      & 0      & n_{32} & n_{32} & 0      & 0      & n_{32} \\
0      & 0      & 0      & 0      & n_{33} & 0      & 0      & 0      & n_{32} & n_{32} & n_{32} \\
0      & 0      & 0      & 0      & 0      & n_{22} & 0      & 0      & 0      & 0      & 0      \\
0      & 0      & 0      & 0      & 0      & 0      & n_{22} & 0      & 0      & 0      & 0      \\
0      & 0      & 0      & 0      & 0      & 0      & 0      & n_{22} & 0      & 0      & 0      \\
0      & 0      & 0      & 0      & 0      & 0      & 0      & 0      & n_{22} & 0      & 0      \\
0      & 0      & 0      & 0      & 0      & 0      & 0      & 0      & 0      & n_{22} & 0      \\
0      & 0      & 0      & 0      & 0      & 0      & 0      & 0      & 0      & 0      & n_{22}
\end{bmatrix}
$$
donde los subíndices de cada $n$ son el número de apellidos del estado de salida y llegada respectivamente:
* $n_{44} = N(ABCD, ABCD) \approx \mathbf{2.171 \times 10^{124}}$
* $n_{43} = N(ABCD, \text{triple}) \approx \mathbf{1.028 \times 10^{175}}$
* $n_{42} = N(ABCD, \text{par}) \approx \mathbf{8.929 \times 10^{299}}$
* $n_{33} = N(\text{triple}, \text{mismo triple}) \approx \mathbf{4.113 \times 10^{175}}$
* $n_{32} = N(\text{triple}, \text{par contenido}) \approx \mathbf{1.786 \times 10^{300}}$
* $n_{22} = N(\text{par}, \text{mismo par}) \approx \mathbf{5.358 \times 10^{300}}$
#### Tiempos Esperados hasta la Absorción ($\tau = N \mathbf{1}$)
Sumando los elementos por fila en $N$, obtenemos el tiempo medio total $\tau(S)$ que le toma a la población colapsar a un único apellido:
Por la simetría y las proporciones de paso, el tiempo medio total desde $ABCD$ es exactamente la suma de las esperanzas de permanencia en cada nivel de 
cardinalidad:
$$\tau(ABCD) = \frac{1}{1 - r_4} + \frac{1}{1 - r_3} + \frac{1}{1 - r_2}$$
$$\tau(\text{par}) = \frac{1}{1 - r_2} \approx \mathbf{5.357543 \times 10^{300} \text{ generaciones}}$$
$$\tau(\text{triple}) = \frac{1}{1 - r_3} + \frac{1}{1 - r_2} \approx \mathbf{5.357543 \times 10^{300} \text{ generaciones}}$$
$$\tau(ABCD) = \frac{1}{1 - r_4} + \frac{1}{1 - r_3} + \frac{1}{1 - r_2} \approx \mathbf{5.357543 \times 10^{300} \text{ generaciones}}$$

Entonces, el tiempo esperado hasta la extinción completa está totalmente dominado por el tiempo que la población pasa en la fase de 2 apellidos ($\sim 10^{300}$ generaciones), pues la probabilidad de que una población de 1000 personas reducida a 2 apellidos colapse a 1 solo apellido en un paso es infinitesimal ($f = 2^{-1000} \approx 9.33 \times 10^{-302}$).
Para una población de $N = 1000$, la extinción de apellidos es un fenómeno computacionalmente abstracto pero prácticamente imposible a escala temporal finita.

## Cálculo de la Matriz de Probabilidades de Absorción $A = NR$ 

La Matriz de Absorción $A$ de dimensión $11 \times 4$ determina la probabilidad exacta de que la dinastía colapse eventualmente en el apellido absorbente $\{x\} \in \{A, B, C, D\}$, habiendo comenzado en el estado transitorio $S$.
Matemáticamente se calcula mediante el producto de la matriz fundamental $N = (I - Q)^{-1}$ ($11 \times 11$) por la matriz de transición directa a la absorción $R$ ($11 \times 4$):

A diferencia de la Matriz Fundamental $N$ (cuyas entradas involucran magnitudes extremas del orden de $10^{124}$ a $10^{300}$), el producto $A = NR$ simplifica algebraicamente a fracciones racionales exactas.

Si un apellido no está presente en el estado inicial ($x \notin S$): Como un apellido extinto no puede regenerarse, la probabilidad de que termine siendo el único superviviente es estrictamente nula:
$$A(S, \{x\}) = 0 \quad \text{si } x \notin S$$
Si un apellido sí está presente en el estado inicial ($x \in S$): Al ser las reglas de transmisión idénticas e independientes para los $k = |S|$ apellidos activos, la masa de probabilidad de absorción se distribuye de manera estrictamente uniforme: 
$$A(S, \{x\}) = \frac{1}{|S|} \quad \text{si } x \in S$$

Evaluemos las entradas de $A = NR$ usando las fórmulas de $N$ y $R$:

##### Desde el estado de diversidad completa ($ABCD$, $k=4$)
Para el apellido $A$ (presente en 3 triples y 3 pares): 
$$A(ABCD, \{A\}) = N_{ABCD, ABCD} \cdot c + 3 N_{ABCD, \text{triple}} \cdot e + 3 N_{ABCD, \text{par}} \cdot f$$
Sustituyendo los valores de precisión arbitraria: 
$$A(ABCD, \{A\}) = \frac{c}{4a+6b+4c} + 3 \left(\frac{a}{4a+6b+4c}\right)\left(\frac{e}{3d+3e}\right) + 3 \left(\frac{b}{4a+6b+4c} + \frac{2ad}{(4a+6b+4c)(3d+3e)}\right)\left(\frac{1}{2}\right)$$
$$= \mathbf{\frac{1}{4} = 0.25}$$

##### Desde cualquier estado triple (ej. $ABC$, $k=3$)
Para el apellido $A \in \{A, B, C\}$:
$$A(ABC, \{A\}) = N_{ABC, ABC} \cdot e + 2 N_{ABC, \text{par}} \cdot f = \frac{e}{3d+3e} + 2 \left(\frac{d}{3d+3e}\right)\left(\frac{1}{2}\right) = \frac{d+e}{3(d+e)} = \mathbf{\frac{1}{3} \approx 0.333333}$$
Para el apellido $D \notin \{A, B, C\}$: $A(ABC, \{D\}) = \mathbf{0.0}$.

##### Desde cualquier estado par (ej. $AB$, $k=2$)
Para el apellido $A \in \{A, B\}$:
$$A(AB, \{A\}) = N_{AB, AB} \cdot f = \left(\frac{1}{2f}\right) \cdot f = \mathbf{\frac{1}{2} = 0.5}$$
Para los apellidos $C, D \notin \{A, B\}$: $A(AB, \{C\}) = A(AB, \{D\}) = \mathbf{0.0}$.

$$
A = \begin{bmatrix}
1/4 & 1/4 & 1/4 & 1/4 \\
1/3 & 1/3 & 1/3 & 0   \\
1/3 & 1/3 & 0   & 1/3 \\
1/3 & 0   & 1/3 & 1/3 \\
0   & 1/3 & 1/3 & 1/3 \\
1/2 & 1/2 & 0   & 0   \\
1/2 & 0   & 1/2 & 0   \\
1/2 & 0   & 0   & 1/2 \\
0   & 1/2 & 1/2 & 0   \\
0   & 1/2 & 0   & 1/2 \\
0   & 0   & 1/2 & 1/2
\end{bmatrix}
$$

Las probabilidades de absorción $A(S, \{x\}) = \frac{1}{|S|}$ son independientes de $N$. Aunque una población de $N = 1000$ tarda aproximadamente $\sim 10^{300}$ generaciones en extinguir sus apellidos ($\tau$), las probabilidades finales de victoria de cada apellido dependen únicamente de la geometría inicial del subconjunto.

Cada fila de la matriz $A$ suma exactamente $1.0$, lo que reconfirma formalmente que la absorción en uno de los 4 estados singletes ocurre con probabilidad 1 a largo plazo.

## Cálculo de la Distribución Cuasi-Estacionaria (QSD)

Para el caso de estudio con $N = 1000$ personas y $K = 4$ apellidos, la Distribución Cuasi-Estacionaria $u = (u(S))_{S \in \mathcal{T}}$ es un vector de probabilidad de dimensión $11$ definido sobre los estados transitorios $\mathcal{T}$ ($ABCD$, 4 triples y 6 pares) que satisface la ecuación de autovalores a la izquierda:
$$\mathbf{u Q = \lambda_1 u} \quad \text{con} \quad \sum_{S \in \mathcal{T}} u(S) = 1, \quad u(S) \ge 0$$
donde $\lambda_1 = \rho(Q)$ es el radio espectral (el valor propio dominante) de la submatriz transitoria $Q$.

#### Determinación del Valor Propio Dominante $\lambda_1 = \rho(Q)$

Puesto que la submatriz $Q$ de tamaño $11 \times 11$ es triangular superior por bloques (ordenada por tamaños de estados: 4 apellidos, 3 apellidos y 2 apellidos), sus autovalores coinciden exactamente con las entradas de su diagonal principal:

Autovalor de la fase de 4 apellidos ($ABCD$):
$$r_4 = q(4, 4) = 1 - 4.605994 \times 10^{-125}$$

Autovalor de la fase de 3 apellidos (4 triples):

$$r_3 = q(3, 3) = 1 - 2.431432 \times 10^{-176} \quad \text{(multiplicidad 4)}$$

Autovalor de la fase de 2 apellidos (6 pares):
$$r_2 = q(2, 2) = 1 - 1.866527 \times 10^{-301} \quad \text{(multiplicidad 6)}$$

Al comparar la distancia a $1$ de cada tasa de permanencia: 

$$(1 - r_2 = 1.866527 \times 10^{-301}) < (1 - r_3 = 2.431432 \times 10^{-176}) < (1 - r_4 = 4.605994 \times 10^{-125})$$

obtenemos la desigualdad estricta:
$$r_2 > r_3 > r_4$$
Por lo tanto, el valor propio dominante (radio espectral) de $Q$ es estrictamente el valor correspondiente a la fase de pares:
$$\mathbf{\lambda_1 = r_2 = 1 - 1.866527 \times 10^{-301}}$$

#### Resolución del Autovector a la Izquierda $u$

Sustituyendo $\lambda_1 = r_2$ en la ecuación $u Q = r_2 u$, analizamos las componentes por bloques:
##### Componente para el estado $ABCD$ (Cardinalidad 4)
$$(u Q)_{ABCD} = u(ABCD) \cdot r_4 = r_2 \cdot u(ABCD) \implies u(ABCD)(r_2 - r_4) = 0$$
Puesto que $r_2 \neq r_4$, la única solución posible es:
$$\mathbf{u(ABCD) = 0}$$

##### Componentes para los estados triples (Cardinalidad 3)
Para cualquier triple $T \in \{ABC, ABD, ACD, BCD\}$:
$$(u Q)_T = \underbrace{u(ABCD) \cdot a}_{= 0} + u(T) \cdot r_3 = r_2 \cdot u(T) \implies u(T)(r_2 - r_3) = 0$$
Puesto que $r_2 \neq r_3$, la única solución es:
$$\mathbf{u(\text{triple}) = 0}$$

##### Componentes para los estados pares (Cardinalidad 2)
Para cualquier par $P \in \{AB, AC, AD, BC, BD, CD\}$:
$$(u Q)_P = \underbrace{u(ABCD) \cdot b}_{=0} + \sum_{T \supset P} \underbrace{u(T) \cdot d}_{=0} + u(P) \cdot r_2 = r_2 \cdot u(P)$$
La igualdad $r_2 u(P) = r_2 u(P)$ se satisface trivialmente para cualquier valor real de $u(P)$.D. 

##### Normalización por Simetría
Como la suma total debe ser $1$ y los 6 estados pares son simétricos:
$$\sum_{S \in \mathcal{T}} u(S) = 6 \cdot u(\text{par}) = 1 \implies \mathbf{u(\text{par}) = \frac{1}{6} \approx 0.166667}$$

Los estados de 4 y 3 apellidos abandonan su condición a velocidades astronómicamente más altas ($\sim 10^{-125}$ y $\sim 10^{-176}$) que los estados pares ($\sim 10^{-301}$). Por esta razón, el sistema "olvida" rápidamente haber tenido 4 o 3 apellidos y pasa prácticamente el 100% de su tiempo de vida previo a la extinción estancado en la fase de 2 apellidos.

Si la población ha alcanzado el régimen cuasi-estacionario $u$, el tiempo esperado de vida restante para la diversidad de apellidos es: 

$$\mathbb{E}_u[\tau] = \frac{1}{1 - \lambda_1} = \frac{1}{1 - r_2} = \frac{1}{2f} = 2^{999} \approx \mathbf{5.357543 \times 10^{300} \text{ generaciones}}$$

