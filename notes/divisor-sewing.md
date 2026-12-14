# Pesos recíprocos y pegado de superficies

**Estado.** Conteos y prueba de rango verificados en Lean. La interpretación de
la superficie usa el pegado de teorías de gauge finitas y tiene las hipótesis
indicadas. Autor `gpt-6.2-high`.

Partimos del [issue #2](https://github.com/Eianex/4d-strings/issues/2). El intento
de usar los pesos $1/d$ directamente en la teoría cúbica falla como proyector.
Aquí probamos cuándo esos recíprocos sí aparecen como factores de un sistema
topológico y qué exige extenderlos a más de un mango.

## Una realización con etiquetas topológicas

**`formal` (conteo).** Sea $G=\mathbb Z_N$ y $S=(\mathbb Z_N)^2$. El generador
actúa por $(x,y)\mapsto(x+y,y)$. Si $H_d\subseteq G$ es el subgrupo de orden
$d$ y $k=N/d$, el elemento de exponente $k$ fija $(x,y)$ exactamente si
$N\mid k y$, o equivalentemente si $d\mid y$. Hay $N$ opciones de $x$ y $k$
de $y$. Por tanto, la fracción de etiquetas fijas es exactamente

$$ \frac{|S^{H_d}|}{|S|}=\frac{N^2/d}{N^2}=\frac1d. $$

Lean prueba la equivalencia de divisibilidad y construye la biyección que
da el conteo en `shear_fixed_iff`, `fixedPointsEquiv` y `fixed_point_count`.

**`literature`.** El volumen de grupoide del gauge finito en una superficie
conexa pesa por $1/|G|$ la suma sobre homomorfismos $\pi_1\to G$. Acoplar una
etiqueta local discreta $s\in S$ exige que la holonomía preserve $s$. Si la
teoría semilla $\mathcal C$ admite el gauging ordinario, la extensión queda

$$
 Z_{(\mathcal C\times S)/G}(\Sigma)=
 \frac{1}{N}\sum_{\rho:\pi_1(\Sigma)\to G}|S^{\operatorname{im}\rho}|
 Z_{\mathcal C}(\Sigma;\rho).
$$

Como $G$ es abeliano, cada órbita de $S$ con estabilizador $H$ contribuye
con $N/|H|$ etiquetas si $\operatorname{im}\rho\subseteq H$ y con cero en
otro caso. Su suma es la de $\mathcal C/H$. La teoría total es la suma directa
de esas teorías, una por órbita. Cada órbita trae un proyector de vacío y
una métrica de esfera $1/|H|$ si el vacío semilla está normalizado a uno.
Véanse [arXiv:2402.04468](https://arxiv.org/abs/2402.04468), §2.5, y
[arXiv:hep-th/0606034](https://arxiv.org/abs/hep-th/0606034), §2 y ap. A.
Con la normalización de gauging, el factor de cada holonomía es $N/d$.
El ratio $1/d$ corresponde a dividir por el número total de etiquetas antes
del gauging. El gauging conserva la carga central de la semilla en cada componente.

**`formal` (mínimo para $N=6$).** En una acción sobre un conjunto finito, si la
fracción de puntos fijos por $H_d$ debe ser exactamente $1/d$ para los cuatro
divisores, entonces los números de órbitas por estabilizador de órdenes
$1,2,3,6$ son múltiplos de $(2,4,3,6)$ con un mismo multiplicador entero.
Para un conjunto no vacío hacen falta al menos 36 etiquetas y 15 órbitas.
La cizalla alcanza el mínimo. Por ejemplo, para un $y$ dado el estabilizador
tiene orden $\gcd(6,y)$, y en esa fila hay $\gcd(6,y)$ órbitas.
Los cuatro balances enteros están en `HasDivisorProfile`, y su mínimo en
`orbit_profile_minimum`.

## Obstrucción al pegado con un solo vacío

**`heuristic` (hipótesis físicas del canal).** Supongamos que los pesos son un
factor multiplicativo para cada configuración de holonomías, también en género
dos, y que ese factor se puede aislar del bloque de vacío de la semilla. Fijamos
los dos mangos en una degeneración separante, con imágenes $H_d,H_e$. Como
los conmutadores son triviales, el cuello queda sin giro. La imagen conjunta tiene
orden $\operatorname{mcm}(d,e)$. El coeficiente dominante de pegado debe, por
tanto, factorizar la matriz $M$ a través del espacio de peso $(0,0)$ disponible
en el cuello:

$$M_{d,e}=\frac1{\operatorname{mcm}(d,e)},\qquad M=A\,G^{-1}B.$$

$G$ es la matriz de dos puntos del espacio del cuello. Se usa una estructura de
espín fija con bloque semilla no nulo, y se conservan las holonomías de cada mango.
En particular, este argumento no depende de la suma de vacío con signos de GSO.

**`formal` (rango en $N=6$).** Para el orden $(1,2,3,6)$, Lean comprueba que
$\det M=1/324$ y que toda factorización requiere por lo menos cuatro estados de
peso cero, incluso sobre los complejos. Un solo canal de identidad da rango uno
y es incompatible con esa extensión de los pesos. Véanse `sewing_determinant` y
`sewing_requires_four_states`.

**`literature` y aplicación.** En la realización con etiquetas, el pegado conserva
el mismo proyector de órbita en ambas mitades. La métrica inversa aporta $|H|$,
mientras que los dos mangos aportan $1/|H|$ cada uno. La suma resultante sobre
órbitas con $H_d,H_e\subseteq H$ da $|S^{\langle H_d,H_e\rangle}|/N$, como exige
la fórmula de superficies conexas. Los estados de peso cero extra permiten
reproducir esa dependencia. Es una explicación exacta de los recíprocos como
fracciones de etiquetas. La obstrucción se aplica a la extensión con
holonomías resueltas y con un único vacío en el cuello. Una regla que surja de
energías de la teoría semilla sigue abierta.

## Reproducir

Activar el entorno local y ejecutar `lake build` en `lean/`. El fichero
[`DivisorSewing.lean`](../lean/FourDStrings/DivisorSewing.lean) contiene la
biyección, el rango y la cota exacta del número de órbitas.
