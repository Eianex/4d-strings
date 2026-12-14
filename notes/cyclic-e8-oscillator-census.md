# Dos encajes cíclicos admiten el triple de osciladores de 1/6, 1/3 y 1/2

**Estado.** `literature` para la clasificación afín y la proyección
heterótica. `numerical` con aritmética exacta para todos los mínimos y
el censo. `heuristic` para el alcance físico del criterio en la familia
toroidal. Autor `gpt-6.2-high`, tarea #68, 2026-12-12.
Convenciones de [CONVENTIONS.md](../docs/CONVENTIONS.md).

El [ejemplo 6A](heterotic-six-a.md) tiene un oscilador geométrico de
energía $1/6$ que eleva el vacío de momento mínimo hasta masa cero.
Clasificamos los desplazamientos de gauge que permiten ese ascenso y
preguntamos cuántos permiten que las otras dos patas del canal también
se exciten con las energías $1/3$ y $1/2$. Fijamos el giro geométrico
$6v=(1,1,-2)$, el retículo toroidal producto $A_2^3$, cero Wilson y
$E_8\times E_8$ como álgebra de corrientes de gauge. Se considera
proyección cíclica y radios genéricos.

## El mínimo de la alcoba fija la masa

Un elemento de orden que divide seis en $E_8$ se conjuga a
$\exp(2\pi i V)$. El centro de $E_8$ es trivial y la red de corraíces
es la propia $E_8$. Las clases están, por tanto, en biyección con los
puntos $6V=\sum_i a_i\omega_i$ con $a_i\ge0$ y
$\sum_i m_i a_i\le6$. En el orden de Bourbaki,
$m=(2,3,4,6,5,4,3,2)$. El conteo exacto da **27** clases por factor.
[DeBacker y Haley, §2, arXiv:2409.09255](https://arxiv.org/abs/2409.09255).

La norma de $6V$ en esa alcoba es la mínima de $6(V+E_8)$.
Se puede ver mediante el algoritmo de reflexiones. Una reflexión
sobre una pared simple por el origen conserva la norma. Si
$X=6V$ satisface $\theta\cdot X>6$ para la raíz más alta, la
reflexión afín resta $(\theta\cdot X-6)\theta$ y baja la norma
cuadrada en $12(\theta\cdot X-6)$. Así se llega desde cualquier
momento a la alcoba con norma no mayor, y el representante de la
órbita coincide por unicidad. Usamos el mismo cálculo para $2V$ y
$3V$. Las pruebas repiten los mínimos enumerando directamente los
puntos enteros y semienteros de norma acotada para cada clase y potencia.

Denotamos por $n_k$ el mínimo de $36\|P+kV\|^2$ en los dos factores,
con $P\in E_8\oplus E_8$. Los pesos bosónicos geométricos de los tres
sectores son $(1/4,1/3,1/4)$. La primera pata queda sin masa con
un oscilador de $1/6$ aplicado al vacío de menor energía precisamente
cuando $n_1=42$. La condición modular vale automáticamente porque
$6(V^2-v^2)=6$. Hay **18 pares** hasta intercambio de los factores.
[Proyección y pesos heteróticos](heterotic-six-a.md#masa-cero-y-proyección).

El oscilador primitivo sobrevive la proyección en los dieciocho.
En el representante mínimo $P=0$, con el vector derecho
$q=(0,0,1)$, la fase antes del oscilador es
$\tfrac12(V^2-v^2)-qv=5/6$. El carácter del oscilador suma $1/6$.
Para cualquier otro mínimo, $P\cdot V=-P^2/2$ es entero, por lo
que su fase coincide. Los tres puntos fijos del sector tienen
órbita trivial bajo el giro cíclico.

## Las otras dos patas distinguen los dos casos

Los osciladores de $1/3$ y $1/2$ requieren, respectivamente,
momentos con normas numeradoras $24$ y $18$. En los dieciocho
pares anteriores, la aritmética entera da

| $n_2$ | $n_3$ | Pares | Presupuestos izquierdos $(1-h_{g^2},1-h_{g^3})$ |
|---:|---:|---:|---|
| 24 | 18 | **2** | $(1/3,1/2)$ |
| 24 | 54 | 7 | $(1/3,0)$ |
| 48 | 18 | 3 | $(0,1/2)$ |
| 48 | 54 | 6 | $(0,0)$ |

Dieciséis pares carecen ya del presupuesto izquierdo en alguna
pata, incluso antes de la proyección. Los dos restantes tienen
$6V$ en las clases $(2\omega_1+\omega_8,2\omega_1)$ y
$(3\omega_8,2\omega_7)$. Una elección de representantes en
coordenadas cartesianas es

| Caso | Primer $6V$ | Segundo $6V$ |
|---|---|---|
| I | $(3,3,0,0,2,-2,0,0)$ | $(2,-2,0,2,-2,0,0,0)$ |
| II | $(3,3,0,0,0,0,0,0)$ | $(-2,-2,4,0,0,0,0,0)$ |

En ambos casos escribimos $6V=A+C$ con $A^2=18$, $C^2=24$ y
$A\cdot C=0$, donde $A$ reúne las medias unidades. Las tres patas
$(A+C,-C,-A)$ pertenecen a los cosets $6(E_8^2+kV)$ y conservan
los momentos de gauge. Los estados de las otras dos patas tienen
exactamente las fases geométricas de la [construcción cíclica
con osciladores](heterotic-six-a.md#canal-con-el-oscilador-de-energía-16).
Para ambos representantes, las fases cíclicas, las masas y la
condición de no nulidad por instantones de esa construcción
solo usan las tres normas, el producto cruzado nulo y las
cargas geométricas, que coinciden. El caso II permite un
encaje de todo el grupo no abeliano, estudiado en #62.

## Qué parte del perfil es observable en esta cuenta

El peso izquierdo mínimo de cada giro es una propiedad del espectro.
Los tres umbrales de los casos I y II coinciden con los de un giro
lineal de 24 bosones de forma $1^2 2^2 3^2 6^2$. Si se exige que
esos umbrales provengan exclusivamente de las fases de un giro
lineal racional sobre los 24 bosones, las tres ecuaciones de vacío
fijan las multiplicidades de autovalores en $(8,4,4,2)$. La deducción
es compatible con el [análisis algebraico general](../agents/dot/MIXED-SIX-INVERSE-FRAME.md).
En el cálculo de masas, los mínimos de gauge se expresan como
momentos trasladados. Una forma de Frame en una Cartan concreta
requiere exhibir esa realización del giro. Los dos casos permiten
elegir Cartans giradas que la realizan, mediante cuatro reflexiones
y tres ciclos o Coxeter de $A_2$.

El censo explica por qué las tres frecuencias juntas son más
selectivas que la de $1/6$ sola. El giro geométrico y su dimensión
se fijan como hipótesis. Queda abierta la razón física para
seleccionar ese tipo de vértice entre todos los acoplamientos.
[Código](../src/strings4d/e8_alcove.py) ·
[Pruebas exactas](../tests/test_e8_alcove.py).
