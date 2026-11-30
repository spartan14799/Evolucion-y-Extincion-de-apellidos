# Modelo multinomial generalizado de Wright-Fisher para la evolución y extinción de apellidos

Este documento formula una familia de cadenas de Markov para describir la composición de apellidos de una población a través de generaciones discretas. El modelo incorpora un exponente de transmisión $\alpha$ que regula cómo las abundancias actuales determinan las probabilidades de transmisión. El caso $\alpha=1$ corresponde al modelo neutral de Wright-Fisher; cuando $\alpha=0$, la proyección sobre los apellidos presentes recupera el modelo reducido del proyecto.

La construcción sigue el marco multinomial con probabilidades dependientes de la composición poblacional de Roitershtein et al. (2023), sección 2.2, y especializa su regla de actualización mediante potencias de las frecuencias.[^wf2023] La propuesta toma como antecedentes el documento del modelo reducido y la conversación de trabajo sobre su generalización.[^reducido][^chat]

## Formulación General del Modelo

### Supuestos del modelo poblacional

Sean $N\in\mathbb N$, con $N\geq1$, el tamaño de la población, y $K\in\mathbb N$, con $K\geq2$, el número de apellidos considerados. Identificamos estos apellidos mediante el conjunto

$$
\mathcal A=\{A_1,\ldots,A_K\}.
$$

Se adoptan los siguientes supuestos:

1. **Tamaño poblacional constante.** Cada generación contiene exactamente $N$ individuos. La extinción de un apellido significa la desaparición de sus portadores dentro de esta población, mientras que el tamaño total de la población se conserva.
2. **Un apellido por individuo.** Para efectos del modelo, cada persona pertenece a una sola de las categorías $A_1,\ldots,A_K$.
3. **Generaciones discretas y no superpuestas.** El índice $n\in\mathbb N_0=\{0,1,2,\ldots\}$ identifica una generación completa que es reemplazada por la siguiente.
4. **Población cerrada y ausencia de innovación.** No hay migración ni mecanismos que introduzcan apellidos ausentes. Un apellido extinguido no puede reaparecer.
5. **Asignaciones condicionalmente independientes.** Dada la historia de las composiciones poblacionales, los $N$ individuos de la siguiente generación reciben sus apellidos de manera independiente y con una distribución común, determinada únicamente por la composición actual.
6. **Parámetro de transmisión constante.** El exponente $\alpha\in[0,\infty)$ es finito y permanece fijo durante la evolución de cada cadena.

$K$ representa el catálogo de apellidos posibles, no necesariamente el número de apellidos efectivamente presentes en la generación inicial. Si se requiere que los $K$ apellidos estén presentes al inicio, debe cumplirse $N\geq K$ y elegirse una composición inicial con todas sus coordenadas positivas.

### Descripción de la cadena de Markov

#### Estado poblacional y variables de interés

Definimos el proceso de conteos

$$
\mathbf Z=(\mathbf Z_n)_{n\geq0},
\qquad
\mathbf Z_n=(Z_{n,1},\ldots,Z_{n,K}),
$$

donde $Z_{n,i}$ es el número de individuos con apellido $A_i$ en la generación $n$. Por construcción,

$$
Z_{n,i}\in\mathbb Z_{\geq0},
\qquad
\sum_{i=1}^{K}Z_{n,i}=N.
$$

Cada estado describe la composición de una generación completa. También utilizaremos las proporciones poblacionales

$$
\mathbf Y_n=\frac{\mathbf Z_n}{N}
=\left(\frac{Z_{n,1}}{N},\ldots,\frac{Z_{n,K}}{N}\right),
$$

el conjunto de apellidos presentes y su cardinalidad:

$$
X_n=\{A_i\in\mathcal A:Z_{n,i}>0\},
\qquad
L_n=|X_n|.
$$

Para un vector de conteos $\mathbf z$, escribiremos

$$
S(\mathbf z)=\{A_i:z_i>0\},
\qquad
k(\mathbf z)=|S(\mathbf z)|.
$$

Los procesos $\mathbf Z_n$ y $\mathbf Y_n$ contienen la misma información cuando $N$ es fijo. El proceso $X_n$ conserva solamente la presencia de los apellidos. Más adelante se demuestra que, para $\alpha=0$, esta proyección también constituye una cadena de Markov; para otros valores de $\alpha$, eso no ocurre en general.

#### Espacio de estados y cardinalidad

El espacio de estados del proceso de conteos es

$$
\mathcal E_{N,K}
=\left\{
\mathbf z\in\mathbb Z_{\geq0}^{K}:
\sum_{i=1}^{K}z_i=N
\right\}.
$$

Contar sus elementos equivale a contar las soluciones enteras no negativas de $z_1+\cdots+z_K=N$. Por el argumento combinatorio de estrellas y barras,

$$
\boxed{\displaystyle
|\mathcal E_{N,K}|=\binom{N+K-1}{K-1}.
}
$$

Las proporciones pertenecen al simplex discreto

$$
\mathcal E^{\mathrm{rel}}_{N,K}
=\left\{
\mathbf y\in\left\{0,\frac1N,\ldots,1\right\}^{K}:
\sum_{i=1}^{K}y_i=1
\right\}.
$$

La transformación $\mathbf z\mapsto\mathbf z/N$ es biyectiva, con inversa $\mathbf y\mapsto N\mathbf y$. Por tanto, trabajar con proporciones conserva la cardinalidad del espacio de estados.

Por ejemplo, para $N=1000$ y $K=4$,

$$
|\mathcal E_{1000,4}|=\binom{1003}{3}=167\,668\,501.
$$

Este espacio es el mismo para todos los valores finitos de $\alpha$, incluido $\alpha=0$. La reducción disponible en este último caso consiste en agrupar estados según los apellidos presentes, como se desarrolla más adelante.

#### Distribución inicial

La condición inicial se especifica mediante una distribución $\pi^{(0)}$ sobre $\mathcal E_{N,K}$:

$$
\pi^{(0)}(\mathbf z)=\mathbb P(\mathbf Z_0=\mathbf z),
\qquad
\sum_{\mathbf z\in\mathcal E_{N,K}}\pi^{(0)}(\mathbf z)=1.
$$

Dos elecciones relevantes son:

1. **Composición inicial conocida.** Si se dispone de conteos $\mathbf z_0$, se toma $\pi^{(0)}=\delta_{\mathbf z_0}$, es decir, $\mathbf Z_0=\mathbf z_0$ con probabilidad uno.
2. **Asignación inicial uniforme e independiente.** Para reproducir la inicialización del modelo reducido, se toma

   $$
   \mathbf Z_0\sim\operatorname{Multinomial}
   \left(N;\frac1K,\ldots,\frac1K\right),
   $$

   de modo que

   $$
   \pi^{(0)}(\mathbf z)
   =\frac{N!}{\prod_{i=1}^{K}z_i!}\frac{1}{K^N}.
   $$

Esta segunda elección permite que algunos apellidos estén ausentes desde la generación inicial. El mecanismo de transmisión y la distribución inicial son componentes distintos del modelo; al comparar valores de $\alpha$ pueden mantenerse fijos $N$, $K$ y $\pi^{(0)}$.

### Mecanismo de transmisión de apellidos

#### Probabilidades individuales de transmisión

Supongamos que $\mathbf Z_n=\mathbf z$. La probabilidad de asignar el apellido $A_i$ a un individuo de la siguiente generación se define como

$$
\boxed{\displaystyle
p_i(\mathbf z;\alpha)=
\begin{cases}
\dfrac{z_i^\alpha}{\sum_{j:z_j>0}z_j^\alpha},&z_i>0,\\[8pt]
0,&z_i=0.
\end{cases}
}
$$

La suma del denominador se realiza únicamente sobre apellidos presentes. Como $N>0$, existe al menos uno y el denominador es estrictamente positivo. Así,

$$
p_i(\mathbf z;\alpha)\geq0,
\qquad
\sum_{i=1}^{K}p_i(\mathbf z;\alpha)=1.
$$

La definición por casos evita evaluar $0^0$ cuando $\alpha=0$ y garantiza que los apellidos ausentes tengan probabilidad de transmisión cero.

En términos de proporciones, el factor $N^\alpha$ se cancela entre numerador y denominador. Por ello, también podemos escribir

$$
p_i(\mathbf y;\alpha)=
\begin{cases}
\dfrac{y_i^\alpha}{\sum_{j:y_j>0}y_j^\alpha},&y_i>0,\\[8pt]
0,&y_i=0,
\end{cases}
\qquad
\mathbf y=\frac{\mathbf z}{N}.
$$

En particular, $\mathbf p(\mathbf z;\alpha)=\mathbf p(\mathbf z/N;\alpha)$.

Esta regla es una especialización del campo de actualización $\boldsymbol\Gamma$ del artículo: $\boldsymbol\Gamma(\mathbf y)=\mathbf p(\mathbf y;\alpha)$. Para componentes positivas, admite la representación replicadora de su ecuación (10),

$$
p_i(\mathbf y;\alpha)
=\frac{y_i\varphi_i(\mathbf y)}
{\sum_{j:y_j>0}y_j\varphi_j(\mathbf y)},
\qquad
\varphi_i(\mathbf y)=y_i^{\alpha-1},
$$

donde $\varphi_i$ se interpreta aquí como un peso relativo de transmisión asociado a la frecuencia. Además, para $\alpha>0$, la forma $\Gamma_i(\mathbf y)=y_i^\alpha f(\mathbf y)$ aparece en el ejemplo 6 del apéndice A del artículo; nuestra normalización corresponde a $f(\mathbf y)=(\sum_j y_j^\alpha)^{-1}$.[^wf2023]

#### Construcción de la siguiente generación

Sea $\mathcal F_n=\sigma(\mathbf Z_0,\ldots,\mathbf Z_n)$ la filtración natural de los conteos. Para cada individuo $r\in\{1,\ldots,N\}$ de la siguiente generación, introducimos una variable categórica $C_{n+1,r}\in\mathcal A$.

Condicionalmente a $\mathcal F_n$, las variables $C_{n+1,1},\ldots,C_{n+1,N}$ son independientes y satisfacen

$$
\mathbb P(C_{n+1,r}=A_i\mid\mathcal F_n)
=p_i(\mathbf Z_n;\alpha).
$$

Los conteos se obtienen mediante

$$
Z_{n+1,i}
=\sum_{r=1}^{N}\mathbf 1_{\{C_{n+1,r}=A_i\}},
\qquad i=1,\ldots,K.
$$

Esta construcción implica la ley condicional

$$
\boxed{\displaystyle
\mathbf Z_{n+1}\mid\mathcal F_n
\sim\operatorname{Multinomial}
\left(N;\mathbf p(\mathbf Z_n;\alpha)\right).
}
$$

Así, la distribución multinomial se deriva del mecanismo de asignación independiente. Los conteos de apellidos de una misma generación están sujetos a la restricción de sumar $N$ y no son, en general, independientes entre sí.

#### Núcleo de transición y propiedad de Markov

Para $\mathbf z,\mathbf w\in\mathcal E_{N,K}$, la probabilidad de transición es

$$
\boxed{\displaystyle
P_\alpha(\mathbf z,\mathbf w)
=\frac{N!}{\prod_{i=1}^{K}w_i!}
\prod_{i=1}^{K}p_i(\mathbf z;\alpha)^{w_i}.
}
$$

En este producto multinomial se utiliza la convención $0^0=1$: una categoría con probabilidad cero y conteo cero aporta un factor uno. Si $z_i=0$ y $w_i>0$ para algún $i$, el producto es cero. En consecuencia,

$$
X_{n+1}\subseteq X_n
\quad\text{casi seguramente}.
$$

Por el teorema multinomial,

$$
\sum_{\mathbf w\in\mathcal E_{N,K}}P_\alpha(\mathbf z,\mathbf w)
=\left(\sum_{i=1}^{K}p_i(\mathbf z;\alpha)\right)^N=1.
$$

La ley condicional de la siguiente generación depende de la historia únicamente a través de $\mathbf Z_n$:

$$
\mathbb P(\mathbf Z_{n+1}=\mathbf w\mid\mathcal F_n)
=P_\alpha(\mathbf Z_n,\mathbf w).
$$

Esta es la propiedad de Markov. Como $N$, $K$ y $\alpha$ son constantes, el núcleo no depende explícitamente de $n$ y la cadena es homogénea. Su especificación queda resumida por

$$
(\mathbf Z_n)_{n\geq0}
\sim\operatorname{Markov}(\pi^{(0)},P_\alpha).
$$

Equivalentemente, para cualquier sucesión de estados $\mathbf z_0,\ldots,\mathbf z_m$,

$$
\mathbb P_\alpha(\mathbf Z_0=\mathbf z_0,\ldots,\mathbf Z_m=\mathbf z_m)
=\pi^{(0)}(\mathbf z_0)
\prod_{n=0}^{m-1}P_\alpha(\mathbf z_n,\mathbf z_{n+1}).
$$

La matriz $P_\alpha$ tiene dimensión $|\mathcal E_{N,K}|\times|\mathcal E_{N,K}|$. Su definición analítica coincide con la estructura multinomial de la ecuación (7) del artículo, al identificar su número de tipos con nuestro $K$.[^wf2023]

### Interpretación del parámetro $\alpha$

#### Dependencia de la transmisión respecto a la abundancia

Para dos apellidos presentes $A_i$ y $A_j$,

$$
\frac{p_i(\mathbf z;\alpha)}{p_j(\mathbf z;\alpha)}
=\left(\frac{z_i}{z_j}\right)^\alpha.
$$

Por tanto, $\alpha$ controla la intensidad con la que las diferencias de abundancia se traducen en diferencias de probabilidades de transmisión. Si comparamos la probabilidad de transmisión con la proporción actual, obtenemos

$$
\frac{p_i(\mathbf y;\alpha)/y_i}
{p_j(\mathbf y;\alpha)/y_j}
=\left(\frac{y_i}{y_j}\right)^{\alpha-1}.
$$

Esta segunda relación precisa el significado del favorecimiento relativo: para $0<\alpha<1$, los apellidos menos frecuentes reciben un mayor peso de transmisión por unidad de frecuencia; para $\alpha>1$, ocurre lo contrario. Para todo $\alpha>0$, el apellido más abundante sigue teniendo mayor probabilidad individual de transmisión que uno menos abundante, aunque las diferencias se atenúan o se amplifican respecto del caso proporcional.

#### Regímenes de transmisión

| Valor de $\alpha$ | Mecanismo de transmisión | Interpretación |
|---|---|---|
| $\alpha=0$ | Uniforme entre los apellidos presentes. | La transmisión depende solamente de cuáles apellidos existen. |
| $0<\alpha<1$ | Ponderación sublineal de las abundancias. | Se atenúan las diferencias y se favorece relativamente a los apellidos menos frecuentes. |
| $\alpha=1$ | Proporcional a la frecuencia poblacional. | Se recupera Wright-Fisher neutral. |
| $\alpha>1$ | Ponderación superlineal de las abundancias. | Se amplifican las diferencias y se favorece relativamente a los apellidos más frecuentes. |
| $\alpha\to\infty$ | Concentración en los apellidos de abundancia máxima. | El límite reparte la probabilidad uniformemente entre los máximos, si hay empates. |

La última fila describe un límite de las probabilidades, no un valor finito del parámetro. Si

$$
I_{\max}(\mathbf z)
=\left\{i:z_i=\max_{1\leq j\leq K}z_j\right\},
$$

entonces

$$
\lim_{\alpha\to\infty}p_i(\mathbf z;\alpha)
=\begin{cases}
\dfrac{1}{|I_{\max}(\mathbf z)|},&i\in I_{\max}(\mathbf z),\\[6pt]
0,&i\notin I_{\max}(\mathbf z).
\end{cases}
$$

Por ejemplo, para $\mathbf z=(6,3,1)$, con $N=10$ y $K=3$,

$$
\begin{aligned}
\mathbf p(\mathbf z;0)&=(1/3,1/3,1/3),\\
\mathbf p(\mathbf z;1)&=(0.6,0.3,0.1),\\
\mathbf p(\mathbf z;2)&=(36/46,9/46,1/46).
\end{aligned}
$$

Si un apellido ya está ausente, permanece con probabilidad de transmisión cero. Así, para $\mathbf z=(6,4,0)$ se obtiene $\mathbf p(\mathbf z;0)=(1/2,1/2,0)$.

### Casos clásicos

#### Caso $\alpha=1$: modelo neutral de Wright-Fisher

Al tomar $\alpha=1$,

$$
p_i(\mathbf z;1)=\frac{z_i}{\sum_{j=1}^{K}z_j}
=\frac{z_i}{N}.
$$

En consecuencia,

$$
\boxed{\displaystyle
\mathbf Z_{n+1}\mid\mathbf Z_n=\mathbf z
\sim\operatorname{Multinomial}
\left(N;\frac{z_1}{N},\ldots,\frac{z_K}{N}\right).
}
$$

Este es el modelo haploide multialélico neutral de Wright-Fisher, sin mutación ni migración, con los apellidos como categorías. El mecanismo equivale a que cada individuo de la nueva generación elija, de manera independiente y uniforme, un individuo de la generación anterior y reciba su apellido. Las elecciones se realizan con reemplazo, por lo que un mismo individuo puede ser elegido varias veces.

El núcleo correspondiente es

$$
P_1(\mathbf z,\mathbf w)
=\frac{N!}{\prod_{i=1}^{K}w_i!}
\prod_{i=1}^{K}\left(\frac{z_i}{N}\right)^{w_i}.
$$

En particular, las medias condicionales conservan los conteos actuales:

$$
\mathbb E_1[\mathbf Z_{n+1}\mid\mathcal F_n]=\mathbf Z_n.
$$

Esta propiedad expresa la ausencia de un sesgo sistemático en la frecuencia de cada apellido bajo transmisión proporcional. Las fluctuaciones aleatorias permanecen presentes para una población finita.

#### Caso $\alpha=0$: herencia uniforme entre apellidos presentes

Para $z_i>0$ se cumple $z_i^0=1$. Por tanto,

$$
p_i(\mathbf z;0)=
\begin{cases}
\dfrac{1}{k(\mathbf z)},&A_i\in S(\mathbf z),\\[6pt]
0,&A_i\notin S(\mathbf z).
\end{cases}
$$

La nueva generación se obtiene eligiendo uniformemente entre los apellidos presentes. Esto difiere de elegir uniformemente entre individuos: las abundancias de los apellidos dejan de influir en las probabilidades de transmisión.

Si $\mathbf z$ y $\mathbf z'$ contienen los mismos apellidos, entonces

$$
S(\mathbf z)=S(\mathbf z')
\quad\Longrightarrow\quad
\mathbf p(\mathbf z;0)=\mathbf p(\mathbf z';0),
$$

y, por consiguiente, sus distribuciones de transición multinomial son idénticas. Esta independencia respecto de las abundancias permite recuperar exactamente el modelo reducido mediante la proyección $X_n=S(\mathbf Z_n)$.

### Recuperación del modelo reducido y de la función combinatoria $q(k,j)$

#### Agregación del núcleo multinomial

Fijemos un conjunto actual de apellidos $S\subseteq\mathcal A$, con $|S|=k$, y una composición $\mathbf z$ tal que $S(\mathbf z)=S$. Para un conjunto no vacío $T\subseteq S$, con $|T|=j$, definimos

$$
\mathcal C_T
=\{\mathbf w\in\mathcal E_{N,K}:S(\mathbf w)=T\}.
$$

El evento $X_{n+1}=T$ es la unión disjunta de todos los eventos $\{\mathbf Z_{n+1}=\mathbf w\}$ con $\mathbf w\in\mathcal C_T$. Su probabilidad se obtiene sumando las transiciones multinomiales:

$$
\mathbb P_0(X_{n+1}=T\mid\mathbf Z_n=\mathbf z)
=\sum_{\mathbf w\in\mathcal C_T}P_0(\mathbf z,\mathbf w).
$$

Para cada $\mathbf w\in\mathcal C_T$, los $N$ individuos reciben apellidos de $S$ con probabilidad individual $1/k$. Así,

$$
P_0(\mathbf z,\mathbf w)
=\frac{N!}{\prod_{i:A_i\in T}w_i!}\frac{1}{k^N}.
$$

Enumerando $T=\{A_{i_1},\ldots,A_{i_j}\}$ y escribiendo $m_\ell=w_{i_\ell}$, obtenemos

$$
\mathbb P_0(X_{n+1}=T\mid\mathbf Z_n=\mathbf z)
=\frac{1}{k^N}
\sum_{\substack{m_1+\cdots+m_j=N\\m_1,\ldots,m_j\geq1}}
\frac{N!}{m_1!\cdots m_j!}.
$$

La condición $m_\ell\geq1$ garantiza que todos los apellidos de $T$ aparezcan, y restringir los conteos a $T$ garantiza que ningún otro apellido aparezca. Si $j>N$, la suma es vacía y vale cero.

#### Inclusión-exclusión y expresión de $q(k,j)$

Para conteos positivos fijados $(m_1,\ldots,m_j)$, el coeficiente multinomial $N!/(m_1!\cdots m_j!)$ cuenta las asignaciones de los $N$ individuos a los $j$ apellidos con esos conteos. Al sumar sobre todos los conteos positivos se cuentan las funciones sobreyectivas de los $N$ individuos sobre los $j$ apellidos de $T$.

Por inclusión-exclusión, el número de estas asignaciones es

$$
\operatorname{Sob}(N,j)
=\sum_{\ell=0}^{j}
(-1)^{j-\ell}\binom{j}{\ell}\ell^N.
$$

Por tanto, recuperamos la función combinatoria del modelo reducido:[^reducido]

$$
\boxed{\displaystyle
q(k,j)
=\frac{\operatorname{Sob}(N,j)}{k^N}
=\frac{1}{k^N}
\sum_{\ell=0}^{j}
(-1)^{j-\ell}\binom{j}{\ell}\ell^N.
}
$$

La dependencia de $q$ respecto de $N$ se deja implícita, dado que el tamaño poblacional permanece fijo. La expresión vale para $1\leq j\leq k$ y es cero cuando $j>N$.

La suma agregada depende únicamente de $S$ y $T$, a través de sus cardinalidades y de la relación $T\subseteq S$, y no de la composición particular $\mathbf z$ dentro de $S$. Por ello, para $\alpha=0$ el proceso de conjuntos $X_n$ es una cadena de Markov homogénea, con núcleo

$$
\boxed{\displaystyle
P^{X}_0(S,T)=
\begin{cases}
q(|S|,|T|),&\varnothing\neq T\subseteq S,\\[4pt]
0,&\text{en otro caso}.
\end{cases}
}
$$

Esta es una agregación exacta del proceso multinomial para estudiar la presencia y extinción de apellidos.

**La función $q(k,j)$ corresponde a un subconjunto específico $T$ de tamaño $j$.** Si solamente interesa la cantidad de apellidos supervivientes, hay $\binom{k}{j}$ conjuntos posibles y se obtiene

$$
\mathbb P_0(L_{n+1}=j\mid L_n=k)
=\binom{k}{j}q(k,j),
\qquad 1\leq j\leq\min(k,N).
$$

La normalización queda expresada por

$$
\sum_{j=1}^{\min(k,N)}\binom{k}{j}q(k,j)=1.
$$

#### Espacio reducido y recuperación de la distribución inicial

Los conjuntos de apellidos que pueden estar presentes forman el espacio

$$
\mathcal E_X
=\{S\subseteq\mathcal A:1\leq|S|\leq\min(N,K)\},
\qquad
|\mathcal E_X|
=\sum_{j=1}^{\min(N,K)}\binom{K}{j}.
$$

Si $N\geq K$, se recupera la cardinalidad del modelo reducido original:

$$
|\mathcal E_X|=2^K-1.
$$

En particular, con $N=1000$ y $K=4$, la cadena de conteos conserva $167\,668\,501$ estados y su proyección exacta en $\alpha=0$ tiene $15$. Si se conserva únicamente $L_n$, la cadena agregada tiene cuatro estados, $\{1,2,3,4\}$. La reducción se debe a la información que basta para determinar las transiciones, no a un cambio en la definición del espacio de conteos.

Para una distribución inicial general, la ley inicial de la proyección es

$$
\pi_X^{(0)}(T)
=\sum_{\mathbf z\in\mathcal C_T}\pi^{(0)}(\mathbf z).
$$

Si los $N$ individuos iniciales reciben apellidos de manera uniforme e independiente entre los $K$ posibles, el mismo argumento de agregación da

$$
\boxed{\displaystyle
\pi_X^{(0)}(T)
=q(K,|T|)
=\frac{1}{K^N}
\sum_{\ell=0}^{|T|}
(-1)^{|T|-\ell}\binom{|T|}{\ell}\ell^N.
}
$$

Así se recuperan tanto la regla de transición como la distribución inicial del modelo reducido original. Si se parte de una composición conocida $\mathbf z_0$, la proyección inicia de manera determinista en $S(\mathbf z_0)$.

#### Mecanismo formal de reducción a 15 estados: Agrupabilidad de Kemeny y Snell

La reducción del espacio de $167\,668\,501$ vectores de conteos a $15$ estados de soportes cuando $\alpha=0$ no es una aproximación heurística, sino una propiedad algebraica y probabilística exacta conocida en la teoría de procesos estocásticos como **agrupabilidad** (*lumpability* o *condición de agregación exacta* de Kemeny y Snell).[^kemeny] A continuación se detalla formalmente cómo se realiza esta reducción paso a paso.

##### 1. La aplicación de proyección y la partición del espacio

Sea $\phi:\mathcal E_{N,K}\to\mathcal E_X$ la aplicación que asigna a cada vector de conteos $\mathbf z$ su soporte de apellidos presentes:

$$
\phi(\mathbf z)=S(\mathbf z)=\{A_i\in\mathcal A:z_i>0\}.
$$

Esta función induce una partición exhaustiva de $\mathcal E_{N,K}$ en clases de equivalencia $\mathcal P=\{\mathcal C_S\}_{S\in\mathcal E_X}$, donde dos composiciones son equivalentes si poseen exactamente los mismos apellidos vivos:

$$
\mathbf z\sim\mathbf w\iff\phi(\mathbf z)=\phi(\mathbf w)\iff S(\mathbf z)=S(\mathbf w),
$$

$$
\mathcal C_S=\phi^{-1}(\{S\})=\{\mathbf z\in\mathcal E_{N,K}:S(\mathbf z)=S\}.
$$

Para $K=4$ apellidos posibles ($\mathcal A=\{A_1,A_2,A_3,A_4\}$) y $N\geq4$ (en el estudio del proyecto, $N=1000$), el espacio cociente $\mathcal E_X=\mathcal P(\mathcal A)\setminus\{\varnothing\}$ contiene exactamente $2^4-1=15$ clases o estados reducidos, clasificados por su número de apellidos presentes:

1. **Nivel 4 (1 clase con 4 apellidos, transitoria):**
   * $\mathcal C_{\{A_1,A_2,A_3,A_4\}}$: todos los conteos estrictamente positivos ($z_i\geq1$).
   * Número de estados: $\binom{N-1}{4-1}=\binom{999}{3}=165\,668\,499$.
2. **Nivel 3 (4 clases con 3 apellidos, transitorias):**
   * $\mathcal C_{\{A_1,A_2,A_3\}}$, $\mathcal C_{\{A_1,A_2,A_4\}}$, $\mathcal C_{\{A_1,A_3,A_4\}}$, $\mathcal C_{\{A_2,A_3,A_4\}}$.
   * Cada clase contiene $\binom{N-1}{3-1}=\binom{999}{2}=498\,501$ estados.
   * Total en este nivel: $4\times498\,501=1\,994\,004$ estados.
3. **Nivel 2 (6 clases con 2 apellidos, transitorias):**
   * $\mathcal C_{\{A_1,A_2\}}$, $\mathcal C_{\{A_1,A_3\}}$, $\mathcal C_{\{A_1,A_4\}}$, $\mathcal C_{\{A_2,A_3\}}$, $\mathcal C_{\{A_2,A_4\}}$, $\mathcal C_{\{A_3,A_4\}}$.
   * Cada clase contiene $\binom{N-1}{2-1}=\binom{999}{1}=999$ estados.
   * Total en este nivel: $6\times999=5\,994$ estados.
4. **Nivel 1 (4 clases con 1 apellido, absorbentes):**
   * $\mathcal C_{\{A_1\}}$, $\mathcal C_{\{A_2\}}$, $\mathcal C_{\{A_3\}}$, $\mathcal C_{\{A_4\}}$.
   * Cada clase consta de un único estado determinista: $N\mathbf e_\ell=(0,\ldots,N,\ldots,0)$.
   * Total en este nivel: $4\times1=4$ estados.

Sumando todas las clases:

$$
165\,668\,499 + 1\,994\,004 + 5\,994 + 4 = 167\,668\,501 = \binom{1000+4-1}{4-1}.
$$

##### 2. El Teorema de Agrupabilidad (Lumpability) y por qué exige $\alpha=0$

De acuerdo con el Teorema 6.3.2 de Kemeny y Snell (1960), una cadena de Markov homogénea $(\mathbf Z_n)$ con espacio $\mathcal E$ y matriz $P$ es **agrupable** respecto a una partición $\mathcal P=\{\mathcal C_S\}$ (de modo que el proceso proyectado $X_n=\phi(\mathbf Z_n)$ es una cadena de Markov homogénea para toda distribución inicial compatible) si y solo si:

> **Condición de Agrupabilidad:** Para cualesquiera dos conjuntos de la partición $\mathcal C_S$ y $\mathcal C_T$, la probabilidad de transición en un paso desde un estado $\mathbf z\in\mathcal C_S$ hacia el conjunto $\mathcal C_T$,
> 
> $$
> \mathbb P(\mathbf Z_{n+1}\in\mathcal C_T\mid\mathbf Z_n=\mathbf z)=\sum_{\mathbf w\in\mathcal C_T}P(\mathbf z,\mathbf w),
> $$
> 
> es constante e idéntica para **todo** $\mathbf z\in\mathcal C_S$.

Analicemos esta condición bajo los distintos valores de $\alpha$:

* **Caso $\alpha=0$ (Herencia uniforme):**
  Como se demostró en la derivación de $q(k,j)$, la probabilidad de asignación individual es $p_i(\mathbf z;0)=1/|S|$ para todo $A_i\in S$, la cual es completamente insensible a los valores particulares de los conteos $(z_1,\ldots,z_K)$ y depende únicamente de la presencia de los apellidos. Al sumar sobre todos los $\mathbf w\in\mathcal C_T$:
  
  $$
  \sum_{\mathbf w\in\mathcal C_T}P_0(\mathbf z,\mathbf w)=
  \begin{cases}
  \dfrac{\operatorname{Sob}(N,|T|)}{|S|^N}=q(|S|,|T|),&T\subseteq S,\\[8pt]
  0,&T\not\subseteq S.
  \end{cases}
  $$
  
  Como esta suma es **rigurosamente independiente de la elección de $\mathbf z\in\mathcal C_S$**, la condición de Kemeny y Snell se satisface de manera exacta. Por lo tanto, el proceso de soportes $X_n$ es, por derecho propio, una cadena de Markov autónoma con espacio de $15$ estados.

* **Caso $\alpha>0$ (Frecuencia-dependiente, p. ej. Wright–Fisher neutral $\alpha=1$):**
  Para $\alpha=1$, $p_i(\mathbf z;1)=z_i/N$. Consideremos la clase de 2 apellidos $\mathcal C_{\{A_1,A_2\}}$ con $N=1000$ y examinemos la probabilidad de transición hacia la clase absorbente $\mathcal C_{\{A_1\}}=\{1000\mathbf e_1\}$ desde dos composiciones distintas de esa misma clase:
  1. Si $\mathbf z_A=(999,1,0,0)\in\mathcal C_{\{A_1,A_2\}}$, la probabilidad de fijarse en $A_1$ en el paso siguiente es:
     
     $$
     P_1(\mathbf z_A,1000\mathbf e_1)=\left(\frac{999}{1000}\right)^{1000}\approx 0{,}3677.
     $$
  2. Si $\mathbf z_B=(500,500,0,0)\in\mathcal C_{\{A_1,A_2\}}$, la probabilidad de fijarse en $A_1$ es:
     
     $$
     P_1(\mathbf z_B,1000\mathbf e_1)=\left(\frac{500}{1000}\right)^{1000}=2^{-1000}\approx 9{,}33\times 10^{-302}.
     $$
  
  Dado que $0{,}3677\neq 9{,}33\times 10^{-302}$, la probabilidad de transición al conjunto destino cambia según la distribución interna de las personas entre los apellidos. En consecuencia, para $\alpha>0$ la condición de Kemeny y Snell falla drásticamente: conocer el soporte $X_n$ no basta para predecir $X_{n+1}$, y el proceso proyectado no es markoviano.

##### 3. Estructura de la matriz reducida de $15\times15$

Al ordenar los $15$ estados reducidos colocando primero los $11$ estados transitorios en orden de cardinalidad decreciente y finalmente los $4$ absorbentes:

$$
\mathcal E_X=
\underbrace{\{S_{1234},\;S_{123},\;S_{124},\;S_{134},\;S_{234},\;S_{12},\;S_{13},\;S_{14},\;S_{23},\;S_{24},\;S_{34}\}}_{\mathcal T_X\text{ (11 transitorios)}}
\cup
\underbrace{\{S_1,\;S_2,\;S_3,\;S_4\}}_{\mathcal R_X\text{ (4 absorbentes)}},
$$

la matriz de transición reducida $P_0^X$ adopta una forma canónica triangular superior por bloques:

$$
P_0^X=
\begin{pmatrix}
Q_0^X&B_0^X\\
0&I_4
\end{pmatrix},
$$

donde:
* $Q_0^X$ es una matriz de $11\times11$ que rige las transiciones entre soportes transitorios.
* $B_0^X$ es una matriz de $11\times4$ que rige la absorción directa en un paso hacia cada uno de los $4$ apellidos únicos.
* Las entradas están dadas directamente por la regla combinatorial:
  
  $$
  P_0^X(S,T)=
  \begin{cases}
  q(|S|,|T|),&T\subseteq S,\\[4pt]
  0,&\text{en otro caso}.
  \end{cases}
  $$

Debido a que un apellido extinto jamás puede recuperarse, si $T\not\subseteq S$ la probabilidad es cero. Esto hace que la matriz no tenga transiciones hacia soportes de mayor o igual tamaño que difieran en algún elemento, por lo que su diagonal es simplemente $P_0^X(S,S)=q(|S|,|S|)=1-\delta_{|S|}$, y la matriz fundamental reducida:

$$
\mathsf N_0^X=(I_{11}-Q_0^X)^{-1}
$$

es triangular superior y puede resolverse de forma exacta mediante sustitución regresiva con enteros y racionales de precisión arbitraria ([wrightFisherTeoriaReducida.jl](../../src/wrightFisherTeoriaReducida.jl)).


## Análisis Teórico de la Cadena de Markov

El análisis de esta sección se refiere al proceso completo de conteos $(\mathbf Z_n)_{n\geq0}$, con $N\geq1$, $K\geq2$ y cualquier $\alpha\in[0,\infty)$ finito. Las definiciones de llegada, retorno, visitas y recurrencia siguen las diapositivas del curso.[^clasificacion] La estructura de comunicación se deduce del núcleo multinomial y de su patrón de probabilidades positivas, en correspondencia con el apéndice A, ecuación (64), de Roitershtein et al. (2023).[^wf2023]

### Estructura de comunicación y reducibilidad de la cadena

#### Accesibilidad entre estados

Un estado $\mathbf z$ alcanza a otro estado $\mathbf w$, denotado por $\mathbf z\to\mathbf w$, si existe $n\geq0$ tal que $P_\alpha^n(\mathbf z,\mathbf w)>0$. Ambos se comunican, $\mathbf z\leftrightarrow\mathbf w$, si cada uno alcanza al otro.

Para todo $\alpha$ finito, $p_i(\mathbf z;\alpha)>0$ si y solo si $A_i\in S(\mathbf z)$. El coeficiente multinomial es positivo para cualquier composición factible. Por tanto,

$$
\boxed{\displaystyle
P_\alpha(\mathbf z,\mathbf w)>0
\quad\Longleftrightarrow\quad
S(\mathbf w)\subseteq S(\mathbf z).
}
$$

Si $S(\mathbf w)\subseteq S(\mathbf z)$, la transición puede ocurrir en un paso. Si la inclusión falla, alcanzar $\mathbf w$ requeriría reintroducir un apellido ausente, lo cual es imposible en cualquier número de pasos. En consecuencia,

$$
\mathbf z\to\mathbf w
\quad\Longleftrightarrow\quad
S(\mathbf w)\subseteq S(\mathbf z).
$$

#### Clases de comunicación

Aplicando el criterio de acceso en ambas direcciones,

$$
\boxed{\displaystyle
\mathbf z\leftrightarrow\mathbf w
\quad\Longleftrightarrow\quad
S(\mathbf z)=S(\mathbf w).
}
$$

Las clases de comunicación son exactamente los conjuntos $\mathcal C_S$ definidos por un soporte fijo:

$$
\mathcal C_S
=\{\mathbf z\in\mathcal E_{N,K}:S(\mathbf z)=S\},
\qquad
1\leq|S|\leq\min(N,K).
$$

Si $|S|=m$, sus estados corresponden a soluciones enteras positivas de una suma de $m$ conteos igual a $N$. Por ello,

$$
|\mathcal C_S|=\binom{N-1}{m-1},
\qquad
\#\{\text{clases de comunicación}\}
=\sum_{m=1}^{\min(N,K)}\binom Km.
$$

Dentro de una misma clase se puede pasar directamente entre cualesquiera dos composiciones. Entre clases distintas solo se puede avanzar hacia un soporte estrictamente menor por inclusión. Dos soportes distintos de igual tamaño no son accesibles entre sí.

Cuando $S=\{A_\ell\}$, la clase contiene un único estado,

$$
\mathcal C_{\{A_\ell\}}=\{N\mathbf e_\ell\}.
$$

Esta clase es cerrada. Si $|S|\geq2$, desde cualquier estado de $\mathcal C_S$ existe probabilidad positiva de pasar a una población con un único apellido de $S$, por lo que $\mathcal C_S$ no es cerrada.

#### Reducibilidad y relación con el modelo reducido

Como existen $K\geq2$ clases cerradas distintas, la cadena completa es **reducible**. Tener comunicación entre todas las composiciones de un mismo soporte no implica irreducibilidad en todo $\mathcal E_{N,K}$.

Estas clases y sus relaciones de acceso son iguales para todos los valores finitos de $\alpha$. El parámetro modifica sus probabilidades de transición, pero conserva el patrón de transiciones posibles.

Para $N=1000$ y $K=4$, la estructura es:

| Apellidos presentes $m$ | Número de clases | Estados por clase | Total de estados |
|---|---:|---:|---:|
| $4$ | $1$ | $165\,668\,499$ | $165\,668\,499$ |
| $3$ | $4$ | $498\,501$ | $1\,994\,004$ |
| $2$ | $6$ | $999$ | $5\,994$ |
| $1$ | $4$ | $1$ | $4$ |
| **Total** | **$15$** | | **$167\,668\,501$** |

La cadena de conteos tiene, por tanto, $15$ clases de comunicación y $167\,668\,501$ estados. En el modelo reducido con $\alpha=0$, cada conjunto $S$ es un único estado de la proyección $X_n$, mientras que en el modelo completo representa toda la clase $\mathcal C_S$. Para otros valores de $\alpha$, el diagrama de clases sigue siendo válido, aunque la proyección sobre soportes no constituye en general una cadena de Markov.

### Periodicidad de la Cadena de Markov

El periodo de un estado $\mathbf z$ se define por

$$
d(\mathbf z)
=\gcd\{n\geq1:P_\alpha^n(\mathbf z,\mathbf z)>0\}.
$$

El propio vector de conteos $\mathbf z$ es un resultado posible de la siguiente generación: todos sus conteos positivos corresponden a apellidos con probabilidad positiva. Así,

$$
P_\alpha(\mathbf z,\mathbf z)
=\frac{N!}{\prod_{i=1}^{K}z_i!}
\prod_{i=1}^{K}p_i(\mathbf z;\alpha)^{z_i}>0.
$$

El conjunto de tiempos de retorno contiene a $1$ y, por tanto,

$$
\boxed{d(\mathbf z)=1\quad\text{para todo }\mathbf z\in\mathcal E_{N,K}.}
$$

La cadena es **aperiódica**, en el sentido de que todos sus estados tienen periodo uno, aun cuando la cadena completa sea reducible. Esta conclusión también es independiente del valor finito de $\alpha$.

### Clasificación de los estados según la recurrencia

#### Tiempos y probabilidades de primer retorno

Enumeremos los estados como $\mathcal E_{N,K}=\{s_1,\ldots,s_d\}$, donde cada $s_i$ es un vector de conteos y $d=\binom{N+K-1}{K-1}$. Escribimos $\mathbb P_i$ y $\mathbb E_i$ para la probabilidad y la esperanza cuando $\mathbf Z_0=s_i$.

Definimos

$$
T_j^+=\inf\{n\geq1:\mathbf Z_n=s_j\},
\qquad
\inf\varnothing=\infty,
$$

y las probabilidades de primera llegada en tiempo positivo,

$$
f_{ij}^{(n)}=\mathbb P_i(T_j^+=n),
\qquad
f_{ij}=\mathbb P_i(T_j^+<\infty)
=\sum_{n=1}^{\infty}f_{ij}^{(n)}.
$$

Cuando $i=j$, $T_i^+$ es el tiempo de primer retorno y $f_{ii}$ es la probabilidad de retorno eventual. Con esta convención, permanecer en el estado en el primer paso cuenta como un retorno: no se exige haber salido previamente de él.

El estado $s_i$ es recurrente si $f_{ii}=1$ y transitorio si $f_{ii}<1$. Estas son las convenciones de tiempo positivo de las diapositivas.[^clasificacion]

#### Estados absorbentes y recurrentes positivos

Definamos

$$
\mathbf a_\ell=N\mathbf e_\ell,
\qquad
\mathcal R=\{\mathbf a_1,\ldots,\mathbf a_K\}.
$$

En $\mathbf a_\ell$ solo puede transmitirse el apellido $A_\ell$, de modo que

$$
P_\alpha(\mathbf a_\ell,\mathbf a_\ell)=1.
$$

Cada uno de estos $K$ estados es absorbente. Partiendo de él,

$$
T_{\mathbf a_\ell}^+=1\ \text{casi seguramente},
\qquad
f_{\mathbf a_\ell,\mathbf a_\ell}=1,
\qquad
M_{\mathbf a_\ell,\mathbf a_\ell}=1,
$$

donde $M_{ii}=\mathbb E_i[T_i^+]$ es el tiempo medio de recurrencia. Por tanto, todos los estados absorbentes son **recurrentes positivos**.

#### Estados transitorios y absorción eventual

Sea $\mathbf z$ una composición con al menos dos apellidos. La probabilidad de que la siguiente generación quede fijada en algún apellido es

$$
b_\alpha(\mathbf z)
=\sum_{\ell:A_\ell\in S(\mathbf z)}
P_\alpha(\mathbf z,\mathbf a_\ell)
=\sum_{\ell:A_\ell\in S(\mathbf z)}p_\ell(\mathbf z;\alpha)^N>0.
$$

Los eventos de fijación en apellidos distintos son disjuntos. Una fijación en el primer paso impide regresar a $\mathbf z$, por lo que

$$
f_{\mathbf z,\mathbf z}\leq1-b_\alpha(\mathbf z)<1.
$$

Así, todos los estados de

$$
\mathcal T=\mathcal E_{N,K}\setminus\mathcal R
$$

son **transitorios**, y su cantidad es

$$
|\mathcal T|=\binom{N+K-1}{K-1}-K.
$$

Además, la absorción ocurre casi seguramente y tiene esperanza finita. Para comprobarlo, definimos el tiempo de fijación

$$
\tau=\inf\{n\geq0:\mathbf Z_n\in\mathcal R\}.
$$

Si se parte de $s_i\in\mathcal T$, con $k_0=k(s_i)$ apellidos, en todo instante posterior habrá a lo sumo $k_0$. Para una composición con $k$ apellidos, la convexidad de $x\mapsto x^N$ da

$$
b_\alpha(\mathbf z)=\sum_{\ell:A_\ell\in S(\mathbf z)}p_\ell^N
\geq k^{1-N}\geq k_0^{1-N}=:\varepsilon_i>0.
$$

Por condicionamiento sucesivo sobre la historia,

$$
\mathbb P_i(\tau>n)\leq(1-\varepsilon_i)^n,
\qquad
\boxed{\displaystyle
\mathbb E_i[\tau]\leq\varepsilon_i^{-1}=k_0^{N-1}<\infty.
}
$$

La cota es general y puede ser muy poco ajustada; garantiza finitud, sin afirmar que la fijación sea observable rápidamente en una simulación generación por generación.

#### Resumen de la clasificación

| Tipo de composición | Cantidad de estados | Tipo de clase | Clasificación | Periodo |
|---|---:|---|---|---:|
| Un solo apellido: $N\mathbf e_\ell$ | $K$ | Cerrada y unitaria | Absorbente y recurrente positivo | $1$ |
| Dos o más apellidos | $\binom{N+K-1}{K-1}-K$ | No cerrada; agrupa las composiciones de un mismo soporte | Transitorio | $1$ |

No hay estados recurrentes nulos ni recurrentes positivos no absorbentes. Si $N=1$, todos los estados son absorbentes y $\mathcal T$ es vacío. Las fórmulas de bloques transitorios que siguen se aplican cuando $N\geq2$.

### Otras características de la Cadena de Markov

#### Forma canónica de la matriz de transición

Ordenamos primero los estados transitorios y después los $K$ absorbentes. La matriz adopta la forma

$$
P_\alpha=
\begin{pmatrix}
Q_\alpha&B_\alpha\\
0&I_K
\end{pmatrix},
$$

donde $Q_\alpha$ contiene las transiciones entre estados de $\mathcal T$ y

$$
B_\alpha(\mathbf z,\ell)
=P_\alpha(\mathbf z,N\mathbf e_\ell)
=p_\ell(\mathbf z;\alpha)^N.
$$

Se usa $B_\alpha$ para este bloque, siguiendo la notación de las diapositivas y reservando $R_j$ para los conteos de visitas.[^clasificacion]

Si las clases transitorias se ordenan por tamaño de soporte decreciente, $Q_\alpha$ es triangular superior **por bloques de comunicación**. Cada bloque diagonal corresponde a una clase $\mathcal C_S$ y tiene todas sus entradas positivas. Como hay transiciones en ambos sentidos entre sus composiciones, $Q_\alpha$ no es, en general, triangular como matriz escalar. La diagonal de $I-Q_\alpha$ es $1-P_\alpha(s_i,s_i)$, no una diagonal de unos.

#### Matriz fundamental $\mathsf N_\alpha$

Para distinguirla del tamaño poblacional $N$, escribimos la matriz fundamental como $\mathsf N_\alpha$. La absorción casi segura y la finitud demostrada implican $\rho(Q_\alpha)<1$, y por tanto

$$
\boxed{\displaystyle
\mathsf N_\alpha
=(I-Q_\alpha)^{-1}
=\sum_{n=0}^{\infty}Q_\alpha^n.
}
$$

Para estados transitorios $s_i,s_j$,

$$
(\mathsf N_\alpha)_{ij}
=\mathbb E_i\!\left[
\sum_{n=0}^{\tau-1}\mathbf1_{\{\mathbf Z_n=s_j\}}
\right].
$$

Esta cantidad incluye la visita inicial cuando $i=j$. Su cálculo equivale a resolver $(I-Q_\alpha)\mathsf N_\alpha=I$. El tamaño de la matriz es $|\mathcal T|\times|\mathcal T|$; para $N=1000$, $K=4$, es $167\,668\,497\times167\,668\,497$. Las identidades permiten describirla sin construirla explícitamente a esa escala.

La matriz fundamental de conteos y la de conjuntos son matrices distintas. Para $\alpha=0$, si $\mathsf N^X_0$ denota la matriz fundamental del modelo reducido y $s_i\in\mathcal C_S$, sus entradas se relacionan por

$$
(\mathsf N^X_0)_{S,T}
=\sum_{s_j\in\mathcal C_T}(\mathsf N_0)_{ij},
\qquad |S|,|T|\geq2.
$$

La igualdad suma las visitas a todas las composiciones que representan un mismo conjunto de apellidos.

#### Distribución del primer retorno y probabilidades de llegada

Para un estado transitorio $s_i$, sea $\mathcal D_i=\mathcal T\setminus\{s_i\}$ y $U_i=(Q_\alpha)_{\mathcal D_i,\mathcal D_i}$. Una descomposición según la primera transición da

$$
f_{ii}^{(1)}=P_\alpha(s_i,s_i),
$$

$$
f_{ii}^{(n)}
=(Q_\alpha)_{i,\mathcal D_i}
U_i^{n-2}
(Q_\alpha)_{\mathcal D_i,i},
\qquad n\geq2.
$$

La potencia describe trayectorias que evitan $s_i$ hasta el retorno. Si la cadena ya fue absorbida, no puede regresar a un estado transitorio. Cuando $\mathcal D_i$ es vacío, estas contribuciones para $n\geq2$ son cero.

Las probabilidades de llegada a estados transitorios se recuperan de la matriz fundamental:

$$
\boxed{\displaystyle
f_{ij}
=\frac{(\mathsf N_\alpha)_{ij}-\mathbf1_{\{i=j\}}}
{(\mathsf N_\alpha)_{jj}},
\qquad s_i,s_j\in\mathcal T.
}
$$

Para $i\neq j$, se utiliza que el número esperado de visitas a $s_j$ es la probabilidad de llegar a él multiplicada por las visitas esperadas una vez alcanzado. Para $i=j$, la visita inicial debe excluirse y se obtiene

$$
\boxed{\displaystyle
f_{ii}=1-\frac{1}{(\mathsf N_\alpha)_{ii}}<1.
}
$$

En el modelo completo, $f_{ii}$ no coincide en general con $P_\alpha(s_i,s_i)$. Si $\mathcal C_{S(s_i)}$ contiene otro estado $s_j$, entonces

$$
f_{ii}\geq P_\alpha(s_i,s_i)
+P_\alpha(s_i,s_j)P_\alpha(s_j,s_i)
>P_\alpha(s_i,s_i).
$$

En cambio, en la cadena reducida $X_n$ con $\alpha=0$, abandonar un conjunto $S$ implica perder apellidos definitivamente y se cumple $f^X_{S,S}=P^X_0(S,S)=q(|S|,|S|)$. Esta identidad del modelo reducido no debe transferirse al retorno a un vector de conteos.

#### Conteos aleatorios de visitas $R_j$ y matriz de esperanzas $G_\alpha$

Las diapositivas definen el conteo aleatorio desde el primer paso como[^clasificacion]

$$
R_j=\sum_{n=1}^{\infty}\mathbf1_{\{\mathbf Z_n=s_j\}}.
$$

Si se organiza una familia $R=(R_{ij})$, $R_{ij}$ representa ese conteo para una copia de la cadena iniciada en $s_i$. Se trata de variables aleatorias; la matriz determinista de sus esperanzas es

$$
\boxed{\displaystyle
(G_\alpha)_{ij}=\mathbb E_i[R_j]
=\sum_{n=1}^{\infty}P_\alpha^n(s_i,s_j).
}
$$

Para un destino transitorio $s_j$, la distribución de visitas es

$$
\mathbb P_i(R_j=0)=1-f_{ij},
\qquad
\mathbb P_i(R_j=m)
=f_{ij}(1-f_{jj})f_{jj}^{m-1},
\quad m\geq1.
$$

Después de la primera llegada, cada nuevo retorno ocurre con probabilidad $f_{jj}$, por la propiedad fuerte de Markov. En particular,

$$
(G_\alpha)_{ij}=\frac{f_{ij}}{1-f_{jj}},
\qquad
\boxed{\displaystyle
(G_\alpha)_{\mathcal T,\mathcal T}
=\mathsf N_\alpha-I.
}
$$

La diferencia entre $G_\alpha$ y $\mathsf N_\alpha$ en ese bloque es exactamente la observación en el instante inicial. Partiendo de un estado transitorio $s_i$, el número de retornos a ese mismo estado tiene distribución geométrica sobre $\{0,1,2,\ldots\}$:

$$
\mathbb P_i(R_i=m)=(1-f_{ii})f_{ii}^{m},
\qquad
\mathbb E_i[R_i]
=\frac{f_{ii}}{1-f_{ii}}
=(\mathsf N_\alpha)_{ii}-1.
$$

Si el destino $s_j$ es absorbente, $R_j$ vale infinito cuando se alcanza ese estado y cero cuando nunca se alcanza. Por tanto,

$$
(G_\alpha)_{ij}
=\begin{cases}
\infty,&f_{ij}>0,\\
0,&f_{ij}=0,
\end{cases}
\qquad s_j\in\mathcal R.
$$

Así, la matriz completa $G_\alpha$ contiene entradas infinitas. La matriz fundamental conserva únicamente las visitas a estados transitorios, cuyas esperanzas son finitas.

#### Tiempo medio de recurrencia $M_{ii}$

Siguiendo la convención de las diapositivas, el tiempo medio de primera llegada en tiempo positivo es

$$
M_{ij}=\mathbb E_i[T_j^+].
$$

Cuando $f_{ij}<1$, el tiempo $T_j^+$ es infinito con probabilidad positiva y $M_{ij}=\infty$. En particular,

$$
\boxed{\displaystyle
M_{ii}=\begin{cases}
1,&s_i\in\mathcal R,\\
\infty,&s_i\in\mathcal T.
\end{cases}
}
$$

Un tiempo medio de retorno infinito no basta para clasificar un estado como recurrente nulo: también tendría que cumplirse $f_{ii}=1$. En los estados transitorios de este modelo, la infinitud de $M_{ii}$ se debe a la posibilidad de no regresar.

De hecho, para estados distintos $s_i\neq s_j$, todos los $M_{ij}$ de este modelo son infinitos. Desde un origen transitorio existe probabilidad positiva de fijarse en un apellido que impida alcanzar el destino considerado; desde un origen absorbente no se alcanza ningún estado distinto. Esto es compatible con un tiempo esperado finito para alcanzar el conjunto de todos los absorbentes.

Una cantidad diferente y finita es el retorno medio **condicionado a que el retorno ocurra**. Para $s_i\in\mathcal T$,

$$
\mathbb E_i[T_i^+\mid T_i^+<\infty]
=\frac{\sum_{n=1}^{\infty}n f_{ii}^{(n)}}{f_{ii}}
=\frac{(\mathsf N_\alpha^2)_{ii}-(\mathsf N_\alpha)_{ii}}
{(\mathsf N_\alpha)_{ii}\big((\mathsf N_\alpha)_{ii}-1\big)}.
$$

Aquí $\mathsf N_\alpha^2$ denota el producto matricial. La identidad se obtiene de la relación de renovación entre primeras llegadas y visitas sucesivas: si $u_i(s)=[(I-sQ_\alpha)^{-1}]_{ii}$, entonces $\sum_{n\geq1}f_{ii}^{(n)}s^n=1-u_i(s)^{-1}$; al derivar en $s=1$, aparece $\sum_{n\geq1}n(Q_\alpha^n)_{ii}=(\mathsf N_\alpha^2-\mathsf N_\alpha)_{ii}$.

#### Probabilidades de absorción y tiempos de fijación

Sea $H_\alpha$ la matriz que contiene las probabilidades de terminar en cada apellido, partiendo de un estado transitorio:

$$
H_\alpha(i,\ell)
=\mathbb P_i(\mathbf Z_\tau=\mathbf a_\ell).
$$

Como los absorbentes no se abandonan, esta probabilidad coincide con la de llegar a $\mathbf a_\ell$. La distribución de la primera llegada y su suma son

$$
\mathbb P_i(T_{\mathbf a_\ell}^+=n)
=(Q_\alpha^{n-1}B_\alpha)_{i\ell},
\qquad n\geq1,
$$

$$
\boxed{\displaystyle
H_\alpha=\mathsf N_\alpha B_\alpha
=(I-Q_\alpha)^{-1}B_\alpha.
}
$$

Cada fila de $H_\alpha$ suma uno. Su entrada es positiva si y solo si el apellido $A_\ell$ está presente en $s_i$. Para los dos casos clásicos,

$$
H_0(\mathbf z,\ell)
=\begin{cases}
1/k(\mathbf z),&A_\ell\in S(\mathbf z),\\
0,&A_\ell\notin S(\mathbf z),
\end{cases}
\qquad
H_1(\mathbf z,\ell)=\frac{z_\ell}{N}.
$$

La primera identidad se deduce de la simetría del mecanismo uniforme entre los apellidos presentes. La segunda se obtiene de la martingala acotada $Z_{n,\ell}$: aplicando convergencia acotada a $Z_{\tau\wedge n,\ell}$, su esperanza inicial $z_\ell$ coincide con $N$ multiplicado por la probabilidad de fijación en $A_\ell$.

El vector de tiempos medios de fijación es

$$
\boxed{\displaystyle
\mathbf t_\alpha=\mathsf N_\alpha\mathbf1,
\qquad
(\mathbf t_\alpha)_i=\mathbb E_i[\tau].
}
$$

Con $\tau=\inf\{n\geq0:\mathbf Z_n\in\mathcal R\}$, el número de observaciones transitorias en $n=0,\ldots,\tau-1$ es $\tau$. Por ello, la suma de la fila de $\mathsf N_\alpha$ coincide con el número esperado de transiciones hasta la fijación, sin sumar uno. El número de observaciones que incluye también el estado absorbente final es $\tau+1$.

También puede calcularse el tiempo hasta la fijación condicionado al apellido superviviente. Si $H_\alpha(i,\ell)>0$,

$$
\mathbb E_i[\tau\mid\mathbf Z_\tau=\mathbf a_\ell]
=\frac{(\mathsf N_\alpha^2B_\alpha)_{i\ell}}
{H_\alpha(i,\ell)}.
$$

Esta esperanza condicional es distinta de $M_{i,\mathbf a_\ell}$, que es infinito si hay probabilidad positiva de fijación en otro apellido.

### Ejemplo práctico: tres individuos y dos apellidos

#### Estados y clases de comunicación

Tomemos $N=3$, $K=2$ y el orden canónico

$$
s_1=(2,1),\quad s_2=(1,2),\quad
s_3=(3,0),\quad s_4=(0,3).
$$

Las tres clases de comunicación son

$$
\mathcal C_{\{A_1,A_2\}}=\{s_1,s_2\},
\qquad
\mathcal C_{\{A_1\}}=\{s_3\},
\qquad
\mathcal C_{\{A_2\}}=\{s_4\}.
$$

Los dos primeros estados son transitorios y se comunican entre sí; los otros dos son absorbentes y recurrentes positivos. Todos tienen periodo uno. El siguiente es un diagrama de acceso entre clases, sin atribuir a la proyección una propiedad de Markov adicional:

```mermaid
flowchart LR
    CAB["Clase con ambos apellidos: (2,1), (1,2)"] -->|"Pérdida de A2"| CA["Clase absorbente: (3,0)"]
    CAB -->|"Pérdida de A1"| CB["Clase absorbente: (0,3)"]
```

#### Matriz de transición para cualquier $\alpha$ finito

Definamos

$$
u=\frac{2^\alpha}{2^\alpha+1},
\qquad v=1-u,
\qquad a=3u^2v,
\qquad b=3uv^2.
$$

En $s_1$, las probabilidades individuales son $(u,v)$; en $s_2$, son $(v,u)$. El núcleo multinomial produce

$$
P_\alpha=
\begin{pmatrix}
a&b&u^3&v^3\\
b&a&v^3&u^3\\
0&0&1&0\\
0&0&0&1
\end{pmatrix}.
$$

Con $D=(1-a)^2-b^2$, la matriz fundamental es

$$
\mathsf N_\alpha
=\frac{1}{D}
\begin{pmatrix}
1-a&b\\
b&1-a
\end{pmatrix},
\qquad
\mathbb E_{s_1}[\tau]=\mathbb E_{s_2}[\tau]
=\frac{1}{1-a-b}.
$$

#### Cálculo exacto para $\alpha=1$

Para Wright-Fisher neutral, $u=2/3$, $v=1/3$ y

$$
P_1=\frac1{27}
\begin{pmatrix}
12&6&8&1\\
6&12&1&8\\
0&0&27&0\\
0&0&0&27
\end{pmatrix},
\qquad
Q_1=\frac19\begin{pmatrix}4&2\\2&4\end{pmatrix},
\qquad
B_1=\frac1{27}\begin{pmatrix}8&1\\1&8\end{pmatrix}.
$$

La matriz fundamental y el bloque de visitas esperadas desde el primer paso son

$$
\mathsf N_1=\frac17
\begin{pmatrix}15&6\\6&15\end{pmatrix},
\qquad
(G_1)_{\mathcal T,\mathcal T}
=\frac17\begin{pmatrix}8&6\\6&8\end{pmatrix}.
$$

La matriz completa de esperanzas de visitas, incluyendo destinos absorbentes, es

$$
G_1=
\begin{pmatrix}
8/7&6/7&\infty&\infty\\
6/7&8/7&\infty&\infty\\
0&0&\infty&0\\
0&0&0&\infty
\end{pmatrix}.
$$

Las probabilidades de retorno y de llegar al otro estado transitorio son

$$
f_{11}=f_{22}=\frac8{15},
\qquad
f_{12}=f_{21}=\frac25.
$$

En particular, $f_{11}=8/15$ es mayor que $P_1(s_1,s_1)=4/9$, porque también se puede retornar siguiendo $s_1\to s_2\to s_1$. La distribución del primer retorno es

$$
f_{11}^{(1)}=\frac49,
\qquad
f_{11}^{(n)}
=\left(\frac29\right)^2
\left(\frac49\right)^{n-2},\quad n\geq2.
$$

Su suma es $8/15$, por lo que la probabilidad de no regresar es $7/15$. El conteo de retornos verifica

$$
\mathbb P_{s_1}(R_1=m)
=\frac7{15}\left(\frac8{15}\right)^m,
\quad m\geq0,
\qquad
\mathbb E_{s_1}[R_1]=\frac87.
$$

Los tiempos medios de recurrencia son

$$
M_{11}=M_{22}=\infty,
\qquad
M_{33}=M_{44}=1.
$$

Sin embargo, el retorno medio condicionado a regresar es finito:

$$
\mathbb E_{s_1}[T_1^+\mid T_1^+<\infty]=\frac{13}{10}.
$$

Finalmente,

$$
H_1=\mathsf N_1B_1
=\begin{pmatrix}2/3&1/3\\1/3&2/3\end{pmatrix},
\qquad
\mathbf t_1=\begin{pmatrix}3\\3\end{pmatrix}.
$$

Partiendo de $(2,1)$, el apellido $A_1$ se fija con probabilidad $2/3$ y el tiempo medio hasta alguna fijación es de tres generaciones. Una vez alcanzado $(3,0)$, habrá infinitas visitas posteriores a ese estado, lo que explica la entrada infinita de $G_1$ pese a que el primer retorno al absorbente tarda un solo paso.

#### Comparación con otros valores de $\alpha$

Manteniendo $\mathbf Z_0=(2,1)$, se obtienen los siguientes valores exactos:

| $\alpha$ | Probabilidad de fijación en $A_1$ | Tiempo medio de fijación | Probabilidad de retorno a $(2,1)$ |
|---|---:|---:|---:|
| $0$ | $1/2$ | $4$ | $3/5$ |
| $1$ | $2/3$ | $3$ | $8/15$ |
| $2$ | $76/89$ | $25/13$ | $768/1925$ |

Los valores de las probabilidades y de los tiempos cambian con $\alpha$, mientras que las clases, la reducibilidad, la aperiodicidad y la clasificación de los estados permanecen iguales.

Para $\alpha=0$, la matriz fundamental completa del ejemplo es

$$
\mathsf N_0
=\begin{pmatrix}5/2&3/2\\3/2&5/2\end{pmatrix}.
$$

En la cadena reducida $X_n$ solo hay un estado transitorio, $\{A_1,A_2\}$, y

$$
q(2,2)=\frac{2^3-2}{2^3}=\frac34,
\qquad
\mathsf N^X_0=\frac{1}{1-3/4}=4.
$$

La suma $5/2+3/2=4$ recupera el tiempo esperado en el conjunto de ambos apellidos. Pero la probabilidad de retorno a ese conjunto es $3/4$, mientras que la de retorno al vector específico $(2,1)$ es $3/5$. El ejemplo distingue las cantidades asociadas a cada representación del estado.

## Simulación

La implementación del repositorio está escrita en Julia y simula directamente la transición multinomial del modelo. En cada generación se conservan los conteos de los apellidos presentes y se genera la siguiente composición. No es necesario enumerar el espacio de estados ni construir la matriz $P_\alpha$ para producir una trayectoria. Esta distinción permite trabajar con $N=1000$ y $K=4$, aunque la cadena de conteos tenga $167\,668\,501$ estados.

El [simulador de una trayectoria](../../src/wrightFisherModel.jl), el [motor de Monte Carlo](../../src/wrightFisherMonteCarlo.jl), la [medición de retornos y visitas](../../src/wrightFisherClasificacion.jl) y el [simulador por saltos para $\alpha=0$](../../src/wrightFisherSaltos.jl) comparten la misma formulación probabilística. Las siguientes explicaciones corresponden a ese código y a los resultados guardados en el proyecto.

### Explicación del código para generar una trayectoria

La función `simular_wright_fisher(z0, alpha, generaciones)` recibe la composición inicial, el parámetro de transmisión y el número de generaciones. Desde una sesión iniciada en la raíz del repositorio con `julia --project=.`, se puede ejecutar:

```julia
using Random
include("src/wrightFisherModel.jl")

z0 = [314, 241, 223, 222]
z = simular_wright_fisher(z0, 0.99, 2000;
    metodo=:multinomial, rng=MersenneTwister(2026))

z[:, 1]                  # Composición inicial, generación 0.
z[:, 2001]               # Composición de la generación 2000.
eventos_wright_fisher(z) # Primera extinción, fijación y apellido fijado.
```

La salida es una matriz de $K$ filas y $H+1$ columnas, donde la columna $n+1$ contiene $\mathbf Z_n$. El algoritmo realiza las siguientes operaciones:

1. Comprueba que los conteos sean enteros no negativos, que su suma $N$ sea positiva y que $\alpha$ sea finito y no negativo.
2. Identifica los índices activos, correspondientes a los conteos positivos. Los apellidos extintos permanecen en cero.
3. Calcula las probabilidades $p_i(\mathbf z;\alpha)$. Para $\alpha=0$ utiliza directamente $1/k$ entre los $k$ apellidos presentes; para $\alpha=1$ utiliza $z_i/N$.
4. Genera la siguiente composición mediante `Multinomial(N, p)` y actualiza los índices activos.
5. Repite hasta completar el horizonte. Si ocurre fijación, completa las columnas restantes con el estado absorbente.

Para los demás exponentes, las potencias se calculan después de dividir los conteos activos por su máximo. En aritmética exacta esta transformación conserva las probabilidades:

$$
p_i(\mathbf z;\alpha)
=\frac{(z_i/z_{\max})^\alpha}
{\sum_{j:z_j>0}(z_j/z_{\max})^\alpha},
\qquad z_{\max}=\max_j z_j.
$$

Esto evita calcular potencias de conteos grandes antes de normalizar. La opción `metodo=:uniformes` genera una elección de apellido por cada individuo mediante uniformes independientes y acumula sus conteos. Ambos métodos muestrean la ley multinomial; la opción directa evita representar las $N$ elecciones individuales. La [guía del simulador](../code/wrightFisherModel.md) describe ambos procedimientos y sus pruebas.

Los eventos registrados son el tiempo de primera pérdida de un apellido inicialmente presente y el tiempo de fijación:

$$
T_E=\inf\{n\geq1:L_n<L_0\},
\qquad
T_F=\inf\{n\geq0:L_n=1\}.
$$

En la notación teórica anterior, $T_F=\tau$. Si inicialmente hay un solo apellido, $T_F=0$; si el horizonte termina antes de observar un evento, su registro es `missing`.

### Explicación del código para generar múltiples trayectorias usando simulación de Monte Carlo

La función `montecarlo_wright_fisher` repite el mecanismo anterior con un flujo pseudoaleatorio propio para cada réplica. Con el archivo del modelo ya cargado:

```julia
lote = montecarlo_wright_fisher([314, 241, 223, 222], 1, 2000;
    horizonte=2000, semilla=100401, paralelo=true,
    guardar_trayectorias=false)

lote.eventos[1]          # Eventos de la primera réplica.
lote.resumen.fijaciones  # Número de fijaciones por apellido.
lote.resumen.censuradas  # Réplicas sin fijación hasta el horizonte.
lote.resumen.probabilidad_observada
```

El motor reutiliza dos vectores, correspondientes al estado actual y al siguiente. Por defecto guarda los eventos de cada réplica, sin almacenar todas las generaciones. `guardar_trayectorias=true` permite conservar las historias cuando se necesiten gráficas o inspecciones individuales. La [guía de Monte Carlo](../code/monteCarloWrightFisher.md) detalla las salidas.

Pasar un vector `z0` fija la misma composición inicial para todas las réplicas. La llamada alternativa `montecarlo_wright_fisher(N, K, alpha, replicas; ...)` sortea, para cada réplica, su propia composición inicial multinomial uniforme. Son dos experimentos diferentes: uno condicionado a una composición y otro que integra la aleatoriedad de la generación inicial.

Con $B$ réplicas y horizonte $H$, la proporción de fijaciones en $A_\ell$ es

$$
\widehat h_\ell^{[H]}
=\frac1B\sum_{b=1}^B
\mathbf1_{\{T_F^{(b)}\leq H,\ I^{(b)}=\ell\}},
$$

donde $I^{(b)}$ identifica al apellido que se fija. El denominador incluye las réplicas sin fijación observada. Por tanto, esta proporción estima $\mathbb P(T_F\leq H,I=\ell)$. Con `horizonte=nothing`, todas las réplicas se siguen hasta la fijación y la proporción estima la probabilidad eventual $H_\alpha(\mathbf z_0,\ell)$.

El tiempo promedio que se informa con un horizonte finito es

$$
\widehat{\mathbb E}[\min(T_F,H)]
=\frac1B\sum_{b=1}^B\min(T_F^{(b)},H).
$$

Una trayectoria sin fijación observada aporta $H$. Esta media restringida no equivale a $\mathbb E[T_F]$ cuando quedan réplicas censuradas.

#### Optimización del código utilizando paralelización

Las generaciones de una trayectoria se generan en orden, pues cada una depende de la composición anterior. La paralelización se aplica entre réplicas: `Threads.@threads` distribuye sus índices entre los hilos de CPU. Para habilitarlos se inicia Julia con:

```powershell
julia --project=. --threads=auto
```

Cada réplica utiliza sus propios conteos y generador, y escribe en una posición distinta de las estructuras de salida. Los resúmenes se calculan al terminar el lote. Así se evitan actualizaciones simultáneas de un contador compartido y se conserva el orden de las réplicas en los resultados.

En la versión utilizada en los experimentos, Julia 1.12.7, `_flujos_wf` construye generadores `Random.Xoshiro` con estados iniciales separados por $2^{128}$ avances mediante `Random.jump_128!`. El subflujo depende de la semilla del lote y del índice de réplica, no del hilo que la ejecuta. El código incluye una alternativa con `MersenneTwister` para versiones que no disponen de esa operación. La reproducibilidad entre ejecución secuencial y paralela se refiere al mismo entorno, parámetros y semilla.

Además de usar varios hilos, el código reduce trabajo al reutilizar vectores, eliminar de los sorteos los apellidos extintos y detener la generación de conteos al alcanzar un absorbente. En el método por saltos, las probabilidades de salida se precalculan una sola vez por lote. Son optimizaciones que conservan el mecanismo probabilístico correspondiente a cada método; la ganancia de velocidad depende del experimento y del equipo.

### Explicación del código para generar las cantidades de interés de la cadena de Markov

La función `clasificar_wright_fisher` simula desde un origen y observa una lista de destinos. La función `medir_trayectoria_wf` permite medir esas mismas cantidades en una trayectoria ya generada. Para el espacio de conteos, cada destino es un vector completo; con `metodo=:saltos`, cada destino es un conjunto de índices de apellidos y las cantidades se refieren a la cadena reducida $X_n$.

Por ejemplo, con el archivo del modelo cargado:

```julia
destinos = [[999, 1, 0, 0], [998, 2, 0, 0], [1000, 0, 0, 0]]
medidas = clasificar_wright_fisher(destinos[1], 1, destinos, 4096;
    horizonte=nothing, semilla=300103)

medidas.T_positivo[:, 1]  # Primer retorno al origen en cada réplica.
medidas.R[:, 1]           # Visitas al origen desde el primer paso.
distribucion_primer_paso_wf(medidas, 1)
resumen = resumir_clasificacion_wf(medidas)
resumen[1]               # f, intervalos, medias, G, fundamental y M_ii.
```

En estas matrices de salida, las filas son réplicas y las columnas son destinos. Para obtener otras filas de las matrices teóricas se repite el lote desde otros orígenes; no es necesario simular desde todos los estados del espacio.

#### Tiempos de primer retorno y probabilidades de retorno

El observador registra

$$
T_j^{+,(b)}=\inf\{n\geq1:\mathbf Z_n^{(b)}=s_j\}.
$$

Cuando el destino coincide con el origen, este es el primer retorno. Un paso que conserva el mismo estado cuenta como retorno en $n=1$. `distribucion_primer_paso_wf` construye el histograma de tiempos y divide cada frecuencia entre el número total de réplicas, estimando $f_{ij}^{(n)}$.

Con un horizonte finito se calcula

$$
\widehat f_{ij}^{[H]}
=\frac1B\sum_{b=1}^B\mathbf1_{\{T_j^{+,(b)}\leq H\}},
\qquad
f_{ij}^{[H]}=\mathbb P_i(T_j^+\leq H)\leq f_{ij}.
$$

La función `intervalo_mc_wf` construye un intervalo de Wilson marginal del 95 % para esa proporción. Si todas las trayectorias se siguen hasta fijación, las primeras llegadas a estados transitorios y la identidad del absorbente final quedan resueltas, y se estima $f_{ij}$ sin censura por horizonte.

El código distingue `Inf`, que indica que el destino ya es imposible en esa trayectoria por pérdida definitiva de un apellido necesario, de `missing`, que indica que terminó la observación y la llegada todavía era posible. Los archivos CSV representan esta última categoría como `NA`. Ninguna de las dos categorías se incorpora como un tiempo finito en el histograma.

La `media_condicional` utiliza solo las llegadas observadas. Con horizonte finito estima una media condicionada a llegar antes o en $H$; con observación completa estima $\mathbb E_i[T_j^+\mid T_j^+<\infty]$. La `media_restringida` estima $\mathbb E_i[\min(T_j^+,H)]$. Estas cantidades conservan interpretaciones distintas.

#### Conteos de visitas $R$ y estimación de la matriz $G_\alpha$

Para cada réplica y destino se registra

$$
R_{ij}^{(b,H)}
=\sum_{n=1}^H\mathbf1_{\{\mathbf Z_n^{(b)}=s_j\}},
\qquad
\widehat G_{ij}^{[H]}
=\frac1B\sum_{b=1}^B R_{ij}^{(b,H)}.
$$

El arreglo `medidas.R` contiene los conteos aleatorios; el campo `G` del resumen contiene su promedio. Se excluye la visita inicial, de acuerdo con la definición teórica de $R_j$. Para un destino transitorio, seguir hasta fijación permite contar todas sus visitas y estimar $(G_\alpha)_{ij}$.

Si una réplica llega a un absorbente en la generación $t\geq1$, aporta $H-t+1$ visitas a ese estado hasta $H$. Si parte de ese absorbente, aporta $H$. El observador completa estas visitas sin generar de nuevo la población. En horizonte infinito, una trayectoria que alcanza el absorbente aporta infinitas visitas. El resumen asigna $G_{ij}=\infty$ a todo absorbente accesible desde el origen, por la estructura demostrada del modelo, incluso si un lote finito no llegó a observarlo; asigna cero cuando es inaccesible.

Para las entradas finitas se calcula también `ee_G`, el error estándar del promedio de visitas. En los soportes, los conteos se acumulan con enteros grandes, pues pueden superar ampliamente el rango de los enteros de tamaño fijo.

#### Matriz fundamental $\mathsf N_\alpha$ y tiempo medio de recurrencia $M_{ii}$

Para un origen y un destino transitorios, el resumen utiliza

$$
\widehat{(\mathsf N_\alpha)}_{ij}
=\mathbf1_{\{i=j\}}+\widehat G_{ij}.
$$

Con un horizonte finito, la misma operación estima la versión truncada $\sum_{n=0}^H(Q_\alpha^n)_{ij}$. Con trayectorias completas hasta fijación estima la entrada de $\mathsf N_\alpha$. Seleccionar unos pocos destinos produce entradas de la matriz completa, incluyendo las excursiones por estados no registrados. No equivale a invertir una matriz de transición restringida a esos destinos.

El campo `M_ii` incorpora el resultado de la clasificación teórica: vale $\infty$ en un origen transitorio y $1$ en uno absorbente. No se sustituye por el promedio de los retornos observados. En particular, obtener muchos retornos rápidos en Monte Carlo no elimina la probabilidad positiva de no regresar.

Para $\alpha=0$, el [cálculo exacto del modelo reducido](../../src/wrightFisherTeoriaReducida.jl) proporciona, además, $P^X_0$, la matriz de primeras llegadas $F^X$, $G^X_0$ y $\mathsf N^X_0$. El [contraste reproducible](../../scripts/teoria_modelo_reducido.jl) compara estos objetos con las estimaciones del acelerador. Las definiciones de primer paso positivo, visita inicial y recurrencia son las mismas que se usaron en el análisis teórico.[^clasificacion]

### Los casos especiales $\alpha=0$ y $\alpha=1$

#### Caso $\alpha=0$: acelerador por cambios de soporte

La cadena de conteos conserva su espacio de estados cuando se fija $\alpha=0$. La aceleración aprovecha que su proyección $X_n$ sí es una cadena de Markov y que su transición depende únicamente del conjunto de apellidos presentes. Con $K=4$ y $N=1000$ se puede trabajar exactamente con sus 15 soportes, de los cuales 11 son transitorios y cuatro absorbentes.

Sea $a_j=\operatorname{Sob}(N,j)$ el número de asignaciones sobreyectivas a $j$ apellidos específicos. El código calcula estos enteros mediante

$$
a_1=1,
\qquad
a_k=k^N-\sum_{j=1}^{k-1}\binom{k}{j}a_j.
$$

Desde un soporte de tamaño $k\geq2$, la probabilidad de perder al menos un apellido en la siguiente generación es

$$
\delta_k=1-q(k,k)
=\frac{D_k}{k^N},
\qquad
D_k=\sum_{j=1}^{k-1}\binom{k}{j}a_j.
$$

Mientras no cambie el soporte, esta probabilidad permanece constante. Por eso el algoritmo sustituye las generaciones sin pérdida por dos sorteos:

1. Genera la espera $W$ hasta la próxima pérdida, con distribución geométrica sobre los enteros positivos:

   $$
   \mathbb P(W=w)=(1-\delta_k)^{w-1}\delta_k,
   \qquad w=1,2,\ldots.
   $$

2. Genera el siguiente soporte, condicionado a que haya una pérdida:

   $$
   \mathbb P(X_{\mathrm{nuevo}}=T\mid\text{salida de }S)
   =\frac{q(k,|T|)}{\delta_k},
   \qquad \varnothing\neq T\subsetneq S.
   $$

En la implementación, primero se sortea el número $j<k$ de supervivientes con probabilidad $\binom{k}{j}a_j/D_k$ y después se elige uniformemente un subconjunto de $j$ apellidos. El reloj avanza $W$ generaciones y el procedimiento continúa desde ese subconjunto. Se permiten pérdidas simultáneas: no se obliga a pasar por todos los tamaños intermedios.

Esta construcción conserva la ley de la trayectoria de soportes, las identidades supervivientes y las fechas de extinción y fijación. Desde cuatro apellidos hay como máximo tres cambios de soporte. El tiempo de cómputo deja de depender de recorrer una a una las generaciones representadas por esas esperas.

```julia
acelerado = montecarlo_wright_fisher([314, 241, 223, 222], 0, 2048;
    metodo=:saltos, horizonte=nothing, semilla=400101,
    guardar_trayectorias=true)

acelerado.trayectorias[1] # Soportes activos y sus generaciones de entrada.
acelerado.eventos[1]     # Fechas de primera extinción y fijación.
```

Las probabilidades de salida se conservan como `Rational{BigInt}` y las fechas como `BigInt`. La geométrica se genera mediante propuestas por bloques y pruebas con enteros, sin redondear $1-\delta_k$ a uno. Esto es decisivo con $N=1000$: cuando quedan dos apellidos, la espera media es $2^{999}\approx5{,}35754\times10^{300}$ generaciones. El [código del acelerador](../../src/wrightFisherSaltos.jl) y la [explicación del sorteo de esperas](../code/monteCarloWrightFisher.md) detallan ese procedimiento.

El observador de visitas utiliza las longitudes de los intervalos entre saltos. Si el soporte inicial se abandona en la generación $W$, aporta $W-1$ visitas posteriores al instante inicial; un soporte transitorio alcanzado después aporta todas sus generaciones de permanencia. Contar cada salto como una visita produciría cantidades distintas de $R$, $G$ y $\mathsf N$.

La historia comprimida no incluye los conteos internos de cada generación. Es apropiada para presencia de apellidos, retornos a soportes, extinciones y fijación. Para estudiar el retorno a una composición particular, las frecuencias o la diversidad de la población, se utiliza la simulación de conteos, también cuando $\alpha=0$.

#### Caso $\alpha=1$: simulación neutral y contraste con probabilidades exactas

Con $\alpha=1$, el núcleo utiliza directamente $p_i(\mathbf z;1)=z_i/N$. Se conserva la simulación multinomial de conteos, pues dos composiciones con el mismo soporte pueden tener riesgos de extinción diferentes. La opción `:saltos` del código está reservada a $\alpha=0$ y no se activa para el caso neutral ni para otros exponentes positivos.

El contraste principal disponible sin construir matrices es

$$
\mathbb P_{\mathbf z_0}(I=\ell)=\frac{z_{0,\ell}}{N}.
$$

También puede comprobarse que la frecuencia media de un apellido, promediada sobre todas las réplicas, conserva su esperanza inicial. Para contrastar probabilidades de fijación eventual se usa `horizonte=nothing`; con un horizonte finito se informan por separado las fijaciones observadas y las trayectorias aún sin absorber.

La construcción abstracta de una cadena de saltos también puede formularse para un estado de conteos y otros valores de $\alpha$, utilizando su probabilidad de autorretención y su ley de salida. Sin embargo, no proporciona por sí sola la reducción a soportes ni el acelerador anterior: las variaciones de conteos dentro de un mismo soporte siguen siendo relevantes.

### Resultados y análisis para $K=4$ y $N=1000$

#### Diseño del experimento

El [script de sensibilidad](../../scripts/sensibilidad_wright_fisher.jl) utilizó la composición inicial

$$
\mathbf z_0=I=(314,241,223,222),
$$

obtenida de los cuatro primeros apellidos de la aplicación colombiana. Se generaron 2000 réplicas por exponente para $\alpha\in\{0;\,0{,}5;\,0{,}99;\,1;\,1{,}01;\,1{,}1;\,1{,}5\}$, con observaciones en $H=25,100,500,2000$. Los cuatro cortes corresponden a las mismas trayectorias de cada lote.

Se añadieron los orígenes auxiliares $U=(250,250,250,250)$, $B=(999,1,0,0)$, $C=(998,2,0,0)$ y $A=(1000,0,0,0)$ para estudiar retornos y visitas. Un experimento neutral adicional siguió 4096 réplicas desde cada uno de los cinco orígenes hasta la fijación. Finalmente, para $\alpha=0$ se simularon 2048 réplicas desde cada uno de los 15 soportes mediante saltos hasta fijación. Las tablas conservan las semillas, el origen y el horizonte de cada lote.

#### Sensibilidad a $\alpha$ y al horizonte

La siguiente tabla resume el origen $I$. Todos los porcentajes son proporciones empíricas de las 2000 réplicas; la última columna está medida en generaciones. [Sensibilidad](resultados/sensibilidad.csv) · [Fijaciones por apellido](resultados/fijaciones.csv)

| $\alpha$ | Conservan los cuatro en $H=2000$ | Coexisten al menos dos en $H=500$ | Coexisten al menos dos en $H=2000$ | Rodríguez fijado antes o en $2000$ | Media de $\min(T_F,2000)$ |
|---|---:|---:|---:|---:|---:|
| $0$ | 100 % | 100 % | 100 % | 0 % | 2000,00 |
| $0{,}5$ | 100 % | 100 % | 100 % | 0 % | 2000,00 |
| $0{,}99$ | 64,55 % | 100 % | 100 % | 0 % | 2000,00 |
| $1$ | 0 % | 96,45 % | 30,10 % | 22,60 % | 1406,33 |
| $1{,}01$ | 0 % | 8,65 % | 0 % | 48,95 % | 327,78 |
| $1{,}1$ | 0 % | 0 % | 0 % | 90,10 % | 40,97 |
| $1{,}5$ | 0 % | 0 % | 0 % | 100 % | 9,04 |

Con $\alpha=0$ y $0{,}5$ no se observaron pérdidas de apellidos hasta 2000 generaciones. Con $\alpha=0{,}99$, 709 trayectorias perdieron al menos uno, pero ninguna llegó a fijación en ese plazo. Esto distingue conservar todos los apellidos de conservar alguna coexistencia.

En el caso neutral se fijaron 1398 trayectorias y quedaron 602 sin absorber. La coexistencia estimada en $H=2000$ fue del 30,10 %, con intervalo de Wilson marginal del 95 % de [28,13 %, 32,15 %]. La proporción de fijación de Rodríguez del 22,60 % corresponde a ese horizonte. En el lote independiente de 4096 trayectorias neutrales seguidas hasta fijación, Rodríguez ganó en 1274, es decir, el 31,10 %, frente al valor teórico $314/1000=31{,}4\%$; el intervalo marginal [29,70 %, 32,54 %] contiene esa referencia. [Mediciones por origen y destino](resultados/clasificacion.csv)

Los exponentes por encima de uno acentuaron la ventaja del apellido inicialmente más frecuente y redujeron los tiempos de fijación en estos experimentos. Con $\alpha=1{,}5$, todas las réplicas fijaron Rodríguez, lo que representa un resultado del lote y no una probabilidad teórica de uno para ese exponente finito.

#### Retornos, visitas y matriz fundamental en el caso neutral

Los lotes hasta fijación permiten contrastar el retorno a estados específicos. Los siguientes valores proceden de 4096 réplicas por origen. La media de retorno se calcula únicamente entre las trayectorias que regresaron. [Primer retorno](resultados/primer_retorno.csv) · [Clasificación y visitas](resultados/clasificacion.csv)

| Origen | Retorno en el primer paso | Retorno eventual | Media entre retornos | $\widehat G_{ii}$ | $\widehat{(\mathsf N_1)}_{ii}$ | $M_{ii}$ |
|---|---:|---:|---:|---:|---:|---:|
| $B=(999,1,0,0)$ | 36,52 % | 55,86 % | 5,84 | 1,2446 | 2,2446 | $\infty$ |
| $C=(998,2,0,0)$ | 26,46 % | 59,25 % | 12,92 | 1,4893 | 2,4893 | $\infty$ |
| $A=(1000,0,0,0)$ | 100 % | 100 % | 1 | $\infty$ | No aplica | $1$ |

Por ejemplo, una trayectoria guardada desde $B$ pasó por $B$ en la generación 1, por $C$ en la 2 y por $A$ en la 3, donde permaneció. Sus tiempos positivos hacia $(B,C,A)$ fueron $(1,2,3)$ y sus conteos de visitas en horizonte infinito fueron $(1,1,\infty)$. Otra réplica pasó directamente de $B$ a $A$ y aportó $(0,0,\infty)$ visitas a esos destinos.

Las entradas estimadas para los dos destinos transitorios son

$$
\widehat G_{\{B,C\},\{B,C\}}
=\begin{pmatrix}1{,}2446&0{,}9033\\1{,}5110&1{,}4893\end{pmatrix},
\qquad
\widehat{\mathsf N_1}_{\{B,C\},\{B,C\}}
=\begin{pmatrix}2{,}2446&0{,}9033\\1{,}5110&2{,}4893\end{pmatrix}.
$$

Las trayectorias pueden visitar otras composiciones y después regresar a $B$ o $C$. Estas matrices incluyen esas excursiones. Los resultados muestran por qué la probabilidad de autorretención, la probabilidad eventual de retorno, la media condicionada a retornar y el tiempo medio de recurrencia son objetos diferentes.

#### Contraste exacto del acelerador para $\alpha=0$

La teoría reducida se calculó mediante inclusión-exclusión y fracciones de enteros grandes, por una vía distinta de la recurrencia de sobreyecciones utilizada para generar los saltos. El espacio de 15 soportes permite construir las matrices exactas y compararlas con las simuladas. La matriz fundamental tiene dimensión $11\times11$. [Teoría y contraste detallado](Teoria_y_contraste_modelo_reducido.md) · [Matrices y comparaciones](resultados/teoria_reducida)

Las esperas hasta la próxima pérdida desde un soporte de tamaño $k$ tienen las siguientes medias teóricas:

| $k$ | $\delta_k$ | $\mathbb E[W]=1/\delta_k$ |
|---|---:|---:|
| $4$ | $4{,}60599416\times10^{-125}$ | $2{,}17108395\times10^{124}$ |
| $3$ | $2{,}43143240\times10^{-176}$ | $4{,}11280199\times10^{175}$ |
| $2$ | $1{,}86652724\times10^{-301}$ | $5{,}35754304\times10^{300}$ |

Para el soporte completo, las 2048 réplicas dieron una primera extinción media de $2{,}16312\times10^{124}$ y una fijación media de $5{,}12122\times10^{300}$ generaciones. El tiempo medio teórico de fijación es aproximadamente $5{,}35754\times10^{300}$. Se obtiene de $\mathsf N^X_0\mathbf1$ o, si solo se conserva el número de apellidos, de la recurrencia exacta

$$
t_1=0,
\qquad
t_k=\frac{1+\sum_{j=1}^{k-1}\binom{k}{j}q(k,j)t_j}{\delta_k}.
$$

La recurrencia pondera los tamaños que realmente se visitan y contempla pérdidas simultáneas; no supone que todas las trayectorias pasen por $4,3,2,1$. La suma de la fila simulada de la fundamental recupera el promedio simulado de fijación. [Verificación del reloj](resultados/verificacion_acelerador.csv) · [Fundamental estimada](resultados/fundamental_soportes.csv) · [Visitas estimadas](resultados/G_soportes.csv)

Algunas entradas ilustran el contraste de visitas. En la tabla, $S_{1234}$ es el soporte completo, $S_{123}=\{A_1,A_2,A_3\}$ y $S_{24}=\{A_2,A_4\}$; los valores numéricos se muestran redondeados. [Comparación por par](resultados/teoria_reducida/comparacion_por_par.csv)

| Origen y destino | $G^X_0$ teórico | Promedio Monte Carlo | Diferencia relativa |
|---|---:|---:|---:|
| $S_{1234}\to S_{1234}$ | $2{,}17108\times10^{124}$ | $2{,}16312\times10^{124}$ | $-0{,}37\%$ |
| $S_{1234}\to S_{123}$ | $1{,}02820\times10^{175}$ | $1{,}04599\times10^{175}$ | $+1{,}73\%$ |
| $S_{1234}\to S_{24}$ | $8{,}92924\times10^{299}$ | $7{,}20349\times10^{299}$ | $-19{,}33\%$ |

En el primer contraste, las 50 probabilidades de llegada fuera de la diagonal que estaban estrictamente entre cero y uno quedaron dentro de sus intervalos de Wilson marginales del 95 %. Para las visitas, 29 de las 33 entradas positivas finitas quedaron a menos de 1,96 errores estándar teóricos de su esperanza. Son comparaciones marginales, no un intervalo simultáneo para todas las matrices. Una repetición con nuevas semillas y 16 384 réplicas por cada uno de tres orígenes seleccionados redujo las discrepancias de las cuatro entradas examinadas; por ejemplo, la diferencia de $S_{1234}\to S_{24}$ pasó de $-19{,}33\%$ a $-0{,}12\%$. [Repetición independiente](resultados/teoria_reducida/repeticion_independiente.csv)

También se contrastó la ley de los conteos aleatorios $R$, además de sus medias. La [tabla de comparación de esa ley](resultados/teoria_reducida/comparacion_ley_R.csv) incluye masas en cero, visitas positivas y colas de permanencia. La [tabla de primeros pasos](resultados/teoria_reducida/retornos_y_reloj.csv) muestra un resultado especialmente ilustrativo: todas las réplicas desde el soporte completo retornaron en el primer paso, aunque

$$
f^X_{S_{1234},S_{1234}}=1-\delta_4<1,
\qquad M^X_{S_{1234},S_{1234}}=\infty.
$$

La probabilidad de no retornar es tan pequeña que el lote no la detecta mediante el primer paso; la espera hasta abandonar el soporte sí permite contrastar su escala. Esto explica la utilidad del acelerador y la necesidad de conservar la clasificación teórica al interpretar Monte Carlo.

#### Conclusiones del ejercicio simulado

El experimento muestra una sensibilidad fuerte de la coexistencia y de la fijación al exponente, incluso al comparar $0{,}99$, $1$ y $1{,}01$. Para $\alpha<1$ la coexistencia puede durar mucho más que el horizonte observado; para $\alpha>1$, la ventaja de los apellidos abundantes puede producir fijaciones rápidas. Estos resultados corresponden a las composiciones y tamaños utilizados y no establecen un tiempo universal para cada régimen.

En todos los exponentes finitos considerados se mantiene la clasificación teórica: los estados con varios apellidos son transitorios y la fijación ocurre eventualmente con probabilidad uno. La coexistencia observada hasta $H$ describe una escala temporal, no una clase recurrente. Para $\alpha=0$, las esperas enormes explican que no se observe ninguna extinción en 2000 generaciones, mientras que el simulador por saltos permite estudiar el desenlace y contrastarlo con las matrices exactas del modelo reducido.

## Estudio aplicado con los nombres de Colombia

### Datos de apellidos y construcción de la población inicial

El ejercicio aplicado se centra en los **apellidos**. La entrada es el archivo [forebears_colombia_2014.csv](../../data/forebears_colombia_2014.csv), que conserva las incidencias de los diez primeros apellidos de la tabla de Colombia de Forebears.[^datos-colombia] Estos conteos se utilizan como composición inicial del modelo:

| Índice | Apellido | Incidencia utilizada |
|---|---|---:|
| $1$ | Rodríguez | 903 289 |
| $2$ | Martínez | 691 617 |
| $3$ | García | 641 560 |
| $4$ | Gómez | 637 104 |
| $5$ | López | 635 034 |
| $6$ | González | 591 384 |
| $7$ | Hernández | 576 804 |
| $8$ | Sánchez | 560 923 |
| $9$ | Pérez | 535 053 |
| $10$ | Ramírez | 504 013 |

La población modelada se define por la suma de esas incidencias:

$$
N=\sum_{i=1}^{10}z_{0,i}=6\,276\,781,
\qquad K=10.
$$

Se conserva el supuesto de una única categoría de apellido transmitido por individuo. La suma define el tamaño de la población cerrada del ejercicio, no la población total de Colombia ni un modelo de las combinaciones de dos apellidos. Los apellidos ajenos a la selección no intervienen en la dinámica.

Se construyó además una versión de cuatro apellidos y $N=1000$ para comparar los mecanismos a una escala menor y contrastar el caso reducido. Las incidencias de los cuatro primeros suman $2\,873\,570$. Se multiplicaron sus proporciones por 1000, se tomó la parte entera y se distribuyeron las unidades restantes entre los mayores restos fraccionarios. La función `por_restos_mayores` realiza ese reparto mediante cocientes y residuos enteros, obteniendo

$$
\mathbf z_0^{(4)}=(314,241,223,222).
$$

Este reescalamiento conserva aproximadamente las proporciones relativas entre los cuatro apellidos seleccionados, mientras fija exactamente el tamaño poblacional. Los resultados de esa versión corresponden al experimento $K=4$, $N=1000$ presentado en la sección de simulación.

### Implementación del ejercicio aplicado

La función `leer_forebears` del [script de sensibilidad](../../scripts/sensibilidad_wright_fisher.jl) lee los nombres y conteos del CSV. `escenarios_aplicados` construye las dos poblaciones, los orígenes auxiliares y los escenarios de $\alpha$. A continuación se utiliza `clasificar_wright_fisher` para generar las réplicas y observar tanto las composiciones seleccionadas como las características poblacionales en cada corte.

Para la población de diez apellidos se usaron los siete exponentes de la sección anterior, 2000 réplicas por exponente y origen, y los cortes $H=25,100,500,2000$. Se incluyeron dos orígenes: la composición observada y el vértice de Rodríguez, que sirve como referencia absorbente. Las simulaciones avanzaron mediante la multinomial directa y se detuvieron en la fijación o en el horizonte de 2000 generaciones.

En cada corte se registraron la conservación de todos los apellidos iniciales, la coexistencia de al menos dos, el número de apellidos vivos, la frecuencia de Rodríguez y la diversidad de Simpson:

$$
D_n=1-\sum_{i=1}^K\left(\frac{Z_{n,i}}{N}\right)^2.
$$

El observador calculó también primeros tiempos positivos de llegada y visitas a los destinos elegidos. Si una trayectoria se fijó antes de un corte, se prolongó conceptualmente en su vértice para calcular las frecuencias y visitas correspondientes. Los cuatro cortes reutilizan las mismas trayectorias de cada lote.

El diseño principal comprende los siguientes lotes:

| Experimento | Combinaciones y réplicas | Total de trayectorias |
|---|---|---:|
| Cuatro apellidos hasta $H=2000$ | 7 exponentes, 5 orígenes, 2000 réplicas | 70 000 |
| Diez apellidos hasta $H=2000$ | 7 exponentes, 2 orígenes, 2000 réplicas | 28 000 |
| Cuatro apellidos neutrales hasta fijación | 5 orígenes, 4096 réplicas | 20 480 |
| Soportes con $\alpha=0$ hasta fijación | 15 orígenes, 2048 réplicas | 30 720 |
| **Total del diseño principal** | | **149 200** |

La repetición independiente de tres orígenes con 16 384 réplicas cada uno, descrita en el contraste de visitas, es adicional a este total. Los resúmenes del diseño principal están en [sensibilidad](resultados/sensibilidad.csv), [fijaciones](resultados/fijaciones.csv), [clasificación](resultados/clasificacion.csv) y [primer retorno](resultados/primer_retorno.csv). El [diccionario de estados](resultados/estados.csv) identifica las composiciones y sus códigos.

### Resultados con los diez apellidos y sus incidencias originales

La tabla resume las 2000 trayectorias que parten de la composición aplicada, con $N=6\,276\,781$. La frecuencia de Rodríguez se promedia sobre todas las réplicas, incluidas las fijadas. Los tiempos son medias restringidas al horizonte; cuando todas las trayectorias se fijaron antes, coinciden con la media de los tiempos completos observados. [Resultados de sensibilidad](resultados/sensibilidad.csv)

| $\alpha$ | Conservan los diez apellidos en $H=2000$ | Frecuencia media de Rodríguez en $H=2000$ | Media de $\min(T_F,2000)$ |
|---|---:|---:|---:|
| $0$ | 100 % | 10,00 % | 2000,00 |
| $0{,}5$ | 100 % | 10,00 % | 2000,00 |
| $0{,}99$ | 100 % | 10,00 % | 2000,00 |
| $1$ | 100 % | 14,39 % | 2000,00 |
| $1{,}01$ | 0 % | 100 % | 404,15 |
| $1{,}1$ | 0 % | 100 % | 43,53 |
| $1{,}5$ | 0 % | 100 % | 10,74 |

Con $\alpha=0$, las diferencias iniciales de abundancia dejan de determinar la transmisión: mientras estén presentes los diez apellidos, cada uno tiene probabilidad $1/10$. Con $\alpha=0{,}5$ y $0{,}99$ también se observó un acercamiento a frecuencias equilibradas. En particular, con $\alpha=0{,}99$ la frecuencia media de Rodríguez pasó del 14,39 % inicial al 13,30 % en la generación 25 y a aproximadamente el 10 % en la generación 2000. Ninguna réplica de estos escenarios perdió apellidos durante la ventana observada.

Con $\alpha=1$ se conservaron los diez apellidos en todas las réplicas hasta $H=2000$, mientras la frecuencia media de Rodríguez permaneció próxima a su valor inicial, como corresponde a la martingala neutral. La probabilidad teórica de fijación eventual de ese apellido es $903\,289/6\,276\,781\approx14{,}39\%$, aunque el experimento con horizonte finito no observó ese desenlace.

Con $\alpha=1{,}01$ las réplicas aún conservaban los diez apellidos en la generación 100 y todas habían fijado Rodríguez para la generación 500; el tiempo medio fue 404,15 generaciones. Con $\alpha=1{,}1$ y $1{,}5$ las medias bajaron a 43,53 y 10,74, respectivamente, también con Rodríguez como ganador en todas las réplicas. Son resultados empíricos de estos escenarios; para un exponente finito, la teoría sigue asignando probabilidad positiva de fijación a cada apellido inicialmente presente. [Ganadores por escenario y horizonte](resultados/fijaciones.csv)

La figura compara la conservación de todos los apellidos y la coexistencia para ambas poblaciones:

![Conservación de apellidos y coexistencia según el exponente y el horizonte, para cuatro apellidos con N=1000 y diez con las incidencias originales](resultados/sensibilidad.png)

Las curvas corresponden a distintos horizontes; los intervalos de Wilson marginales del 95 % de las proporciones se conservan en la tabla de sensibilidad. Los siete valores de $\alpha$ aparecen como escenarios ordenados con igual separación horizontal; las líneas sirven como guía visual entre esos escenarios. Al comparar los paneles cambian $N$, $K$ y la composición inicial, por lo que las diferencias no aíslan exclusivamente el efecto del tamaño poblacional.

### Retornos y visitas en el ejercicio aplicado

En el escenario neutral de diez apellidos no se observó ningún retorno al vector inicial completo antes o en $H=2000$. Como ninguna trayectoria había perdido apellidos ni llegado a fijación, esos tiempos quedaron censurados. Para ese plazo se obtuvieron $\widehat f_{II}^{[2000]}=0$, $\widehat G_{II}^{[2000]}=0$ y $\widehat{(\mathsf N_1)}_{II}^{[2000]}=1$. El límite superior del intervalo de Wilson del 95 % para la probabilidad de retorno hasta ese horizonte es aproximadamente 0,192 %. La transición multinomial asigna probabilidad positiva de reproducir el vector inicial; el cero observado no demuestra imposibilidad de retorno.

El caso $\alpha=1{,}01$ ilustra las visitas a un absorbente. Todas las réplicas llegaron al vértice $A$ de Rodríguez, con primera llegada media de 404,15 generaciones. Cada llegada en $t$ aporta $2001-t$ visitas entre las generaciones 1 y 2000, por lo que se obtuvo

$$
\widehat G_{IA}^{[2000]}
=2001-404{,}1515=1596{,}8485.
$$

Al iniciar en el vértice, $G_{AA}^{[2000]}=2000$ y $M_{AA}=1$. En horizonte infinito, $G_{IA}=G_{AA}=\infty$. Estas cifras ilustran cómo el mismo código conecta los eventos poblacionales con las cantidades de visitas definidas en el análisis teórico. [Filas de clasificación y visitas](resultados/clasificacion.csv)

### Interpretación y conclusiones del estudio aplicado

La aplicación muestra cómo una composición desigual de apellidos puede alimentar el mismo algoritmo bajo distintos mecanismos de transmisión. Los exponentes menores que uno reducen las diferencias de abundancia en los escenarios estudiados; el caso neutral conserva las frecuencias en esperanza; los exponentes mayores que uno amplifican la ventaja inicial del apellido más frecuente y produjeron fijaciones rápidas en las simulaciones realizadas.

La ausencia de pérdidas en los escenarios con $\alpha\leq1$ para la población de diez apellidos describe el comportamiento hasta 2000 generaciones. No implica conservación perpetua: el modelo finito sigue siendo absorbente. La comparación con la población reescalada de cuatro apellidos destaca que la escala temporal importa tanto como la probabilidad del desenlace final.

El ejercicio es una exploración de escenarios inicializados con incidencias de apellidos. No se estimó $\alpha$ a partir de una serie temporal ni se calibró la duración de una generación en años. Las conclusiones se refieren a la población cerrada y al mecanismo multinomial formulados aquí; una proyección demográfica de Colombia requeriría incorporar y contrastar los mecanismos de transmisión, migración y estructura poblacional pertinentes.

### Reproducción del ejercicio

Desde la raíz del repositorio, los siguientes comandos regeneran el estudio y el contraste exacto del caso reducido:

```powershell
julia --project=. --threads=auto scripts/sensibilidad_wright_fisher.jl
julia --project=. --threads=auto scripts/teoria_modelo_reducido.jl
```

El primer script escribe los resúmenes y la figura en `docs/generalizacion_wright_fisher/resultados/`, y los registros individuales en `output/clasificacion_wright_fisher/`. El segundo escribe las matrices exactas, los contrastes y la repetición independiente en `resultados/teoria_reducida/`. Las [pruebas de clasificación](../../test/test_clasificacion_wright_fisher.jl) y las [pruebas de teoría reducida](../../test/test_teoria_modelo_reducido.jl) verifican las convenciones de visitas, los primeros pasos y la concordancia con casos calculables. El [informe aplicado complementario](Aplicacion_y_clasificacion.md) conserva el detalle de las salidas individuales y su interpretación.

## Referencias y antecedentes

[^wf2023]: Roitershtein, A., Rastegar, R., Chapkin, R. S., e Ivanov, I. (2023). *Extinction scenarios in evolutionary processes: a multinomial Wright-Fisher approach*. *Journal of Mathematical Biology*, 87, artículo 63. [DOI: 10.1007/s00285-023-01993-7](https://doi.org/10.1007/s00285-023-01993-7). [Texto completo en PubMed Central](https://pmc.ncbi.nlm.nih.gov/articles/PMC10586398/). Para esta formulación se utilizan especialmente la sección 2.2, ecuaciones (7)-(10), y el ejemplo 6 del apéndice A. La derivación de $q(k,j)$ se desarrolla aquí para la regla uniforme del proyecto.

[^reducido]: [Descripción del Modelo Reducido de Extinción de Apellidos](Modelo-2-Reducido.md). Antecedente del proyecto para la cadena de conjuntos, la función $q(k,j)$ y la inicialización uniforme.

[^chat]: [Explicación cadena Markov](https://chatgpt.com/g/g-p-6b0bdadda7588191bc19e19bc22e7cdf-proyecto-final-cm/c/6b0c103d-8578-83e9-a884-d879636a2309). Conversación de trabajo de ChatGPT utilizada como antecedente de la propuesta paramétrica y de la distinción entre conteos, proporciones y conjuntos de apellidos presentes.

[^clasificacion]: Departamento de Matemáticas, Universidad Nacional de Colombia. (s.f.). *Clasificación de estados de una Cadena de Markov*. Material del curso *Cadenas de Markov y Aplicaciones*, diapositivas 4-27. [Copia local consultada](<../../../../Material_de_estudio/Presentaciones/Clasificación de estados de una Cadena de Markov.pdf>). Se siguen las definiciones de $T_j^+$, $f_{ij}$, $R_j$, $G_{ij}$ y $M_{ij}$, y la descomposición canónica. El tiempo de fijación y el conteo de la visita inicial se especifican expresamente en este documento.

[^kemeny]: Kemeny, J. G., y Snell, J. L. (1960). *Finite Markov Chains*. D. Van Nostrand Company, Princeton, NJ. Capítulo 6, Sección 6.3 (*Lumpable Markov Chains*, Teorema 6.3.2).

[^datos-colombia]: Forebears. (s.f.). [*Most Common Colombian Surnames*](https://forebears.io/colombia/surnames), primeras diez incidencias de la tabla de Colombia. La entrada reproducible del proyecto es [forebears_colombia_2014.csv](../../data/forebears_colombia_2014.csv); se utiliza esa instantánea de conteos, identificada con el año 2014 en su nombre de archivo.
