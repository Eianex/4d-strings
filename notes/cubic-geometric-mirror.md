# El cúbico de nueve campos tiene un espejo toroidal no abeliano

Estado: `literature` para el espejo de nueve cúbicas con la fase diagonal.
`formal` para las clases de holonomías y los residuos separados por clase.
`numerical` para la comparación de trazas y el espectro protegido.
`heuristic` para el transporte de la amplitud física con el levantamiento
supersimétrico. Convenciones de [CONVENTIONS.md](../docs/CONVENTIONS.md).

## El grupo que reúne los acoplamientos

El modelo de [nueve cúbicas con cuatro intercambios](rr-cubic-amplitude.md)
tiene cinco sabores RR en el sector de intercambio y un tensor de rango
diez. Su espejo geométrico presenta esos cinco sabores en dos clases
distintas. Tres proceden de giros de orden seis y dos de involuciones.
El sector de orden tres central aporta, por sí mismo, seis acoplamientos
independientes entre parejas de órdenes seis y dos. El tensor completo de
rango diez incluye también parejas de dos sabores de orden seis y de dos
sabores de orden dos.

**`literature`.** Agrupar las nueve cúbicas en tres tríos y orbifoliar por
las fases independientes de cada trío da el producto de tres modelos
$(1)^3/\mathbb Z_3$, es decir, tres curvas elípticas hexagonales $E$ en el
punto con parámetros complejo y de Kähler iguales a $e^{2\pi i/3}$.
Se recupera el modelo de la fase diagonal al orbifoliar el producto por
los caracteres triviales sobre esa fase. Bajo tres dualidades T esos
caracteres actúan como las rotaciones geométricas
$$
A=\{\operatorname{diag}(\zeta^a,\zeta^b,\zeta^c):a+b+c=0\pmod 3\},
\qquad\zeta=e^{2\pi i/3}.
$$
[Becker et al., §2.1, arXiv:hep-th/0611001](https://arxiv.org/abs/hep-th/0611001).

**Derivación para los cuatro intercambios.** Elegimos los tríos
$(X_1,X_3,X_5)$, $(X_2,X_4,X_6)$ y $(X_7,X_8,X_9)$. La involución
intercambia los dos primeros tríos y transpone dos variables del tercero.
En la descripción de la cúbica elíptica por un GLSM, la transposición del
tercer trío multiplica la forma holomorfa por el determinante $-1$.
Por tanto su automorfismo de la curva es una inversión, posiblemente
seguida de una traslación. La inversión conserva su parte lineal tras
la dualidad T. La traslación residual debe conmutar con la rotación de
orden tres. El grupo de caracteres fijos por esa rotación tiene exponente
tres, de modo que dividir la traslación por dos y conjugar permite elegir
la inversión pura sin cambiar la rotación.
[Witten, fases GLSM, arXiv:hep-th/9301042](https://arxiv.org/abs/hep-th/9301042).

La fase del primer trío y la del segundo forman un complemento de
la fase diagonal dentro de las tres fases independientes. El complemento
se conserva bajo el intercambio. Por eso se puede invertir su gauging
por simetría cuántica antes de aplicar la proyección por intercambio, usando
el levantamiento que permuta los dos caracteres de los tríos. En el
espejo los generadores son $A$ y $S(z_1,z_2,z_3)=(z_2,z_1,-z_3)$, de modo que
$$K=A\rtimes\langle S\rangle\simeq S_3\times C_3.$$
En efecto, $Z=\zeta I$ es central y $R=\operatorname{diag}(\zeta,\zeta^{-1},1)$
verifica $SRS^{-1}=R^{-1}$. Para el levantamiento supersimétrico usual, la
torsión discreta ordinaria es trivial. En una extensión por $U(1)$ se pueden
reajustar las fases de $R,S,Z$ para que sus potencias tengan orden $3,2,3$.
El conmutador de $Z$ y $S$ queda anulado por dos y tres. El de $Z$ y $R$
es de orden divisor de tres y la conjugación por $S$ lo invierte. Por
tanto ambos son triviales. Un último reajuste de $R$ por una raíz cúbica
fija la relación de inversión con $S$.
[Vafa, torsión discreta, DOI 10.1016/0550-3213(86)90379-2](https://doi.org/10.1016/0550-3213(86)90379-2).

## Espectro y trazas del espejo

**`formal` para las clases y `heuristic` para el conteo geométrico.** La
tabla usa representantes de las clases y el desplazamiento de edad de la
cohomología torcida.

| Clase | Orden | Aporte a h¹¹ | Aporte a h²¹ |
|---|---:|---:|---:|
| Identidad | 1 | 2 | 0 |
| Z | 3 | 15 | 0 |
| Z² | 3 | 0 | 0 |
| R, ZR, Z²R | 3 | 9 por clase | 0 |
| S | 2 | 2 | 1 |
| ZS | 6 | 0 | 0 |
| Z²S | 6 | 3 | 0 |
| **Total** | | **49** | **1** |

En la identidad solo quedan las tres formas diagonales de grado $(1,1)$
bajo las fases y el intercambio identifica dos de ellas. Para $Z$, los
27 puntos fijos se reparten en 15 órbitas porque $S$ fija tres.
Cada $Z^tR$ fija nueve curvas y su centralizador contiene una rotación
que anula sus formas holomorfas. $S$ fija la diagonal de los dos
primeros toros y una de cuatro posiciones de 2-torsión en el tercero.
$Z$ fija la posición cero y cicla las otras tres. El ciclo aporta una
forma holomorfa invariante porque la fase de orden tres se compensa
al permutar sus tres componentes. $Z^2S$ fija tres puntos y tiene
edad uno. $ZS$ y $Z^2$ tienen edad dos y contribuyen en los grados
conjugados. Lean comprueba tamaños, órdenes y edades de todas las
clases. La traza exacta de las nueve cúbicas da las multiplicidades
espejo $(1,49)$ y cinco primarios de carga $(1,1)$ en el sector de
intercambio. El grupo y el conteo por clases coinciden con la geometría
clasificada de índice CARAT 4235, clases 1 y 1.
[Fischer, Ramos-Sánchez y Vaudrevange, tabla 2, arXiv:1304.7742](https://arxiv.org/abs/1304.7742) ·
[Pruebas Lean](../lean/FourDStrings/CubicGroupMirror.lean) ·
[Chen–Ruan, arXiv:math/0004129](https://arxiv.org/abs/math/0004129).

**`numerical` (toro con fuentes).** Sumé los 162 pares conmutantes del
grupo geométrico. Para las paridades espaciales y temporales del intercambio
$00,01,10,11$, hay 81, 27, 27 y 27 pares. En las tres paridades no triviales
el recubrimiento de los dos primeros toros tiene parámetro
$2\tau,\tau/2,(\tau+1)/2$, respectivamente. En la última fórmula el
determinante con la convención $T:(a,b)\mapsto(a,b+a)$ usa la holonomía
temporal $a^{-1}b$. Se transportan las periodicidades fermiónicas por
los mismos ciclos. En la traza R con inserción de paridad aparece el
signo de la reflexión de la quiralidad de Ramond bajo tres dualidades T.

La comparación conserva fuentes independientes para ambas cargas y tiene
en cuenta la inversión de la corriente derecha bajo espejo. Probé las
cuatro estructuras diagonales de espín, las cuatro paridades del
intercambio y las tres potencias de la fase del tercer trío como inserción
temporal. La fase corresponde a $\zeta^c$ en la holonomía espacial
geométrica, donde $c$ es su tercer exponente de fase. Las 48 comparaciones
coinciden para dos valores de $\tau$, con 63 cifras de trabajo y tolerancia absoluta $10^{-45}$.
Esta prueba distingue los sectores con la misma paridad y distinto $c$.
[Prueba numérica](../tests/test_cubic_geometric_mirror.py).

## De dónde salen los diez acoplamientos

**`formal` para el residuo.** Escribimos $U_1,U_2,U_3$ para las sumas
de los pares que cruzan los dos primeros tríos y $U_4,Y$ para la suma
del par y el campo fijo del tercer trío. La fase del tercer trío
tiene carácter $\zeta^2$ sobre el generador del sector torcido, porque
en ese trío quedan dos variables fijas. Sobre los campos vestidos
$U_i\theta$ para $i=1,2,3$ conserva $\zeta^2$. Sobre $U_4\theta$
y $Y\theta$ se vuelve trivial. El medio flujo es neutro bajo esta fase.
La identificación de holonomías lleva los tres primeros sabores
a $Z^2S$ y los dos últimos a $S$.

Para un monomio cúbico NS, el grado en cada trío módulo tres da
los exponentes de la holonomía dual. La proyección por intercambio
identifica los dos primeros grados al intercambiarlos. Los tres
grados coinciden justo en las clases centrales. La matriz de
residuos se separa así. Los coeficientes usan los campos polinómicos
sin normalizar de la nota original.

| Patas RR | Clase NS central | Coeficiente | Clase NS no central | Coeficiente | Rango conjunto |
|---|---|---:|---|---:|---:|
| Orden 6 con orden 2 | Z | 8 | ZR | 8 | 6 |
| Dos de orden 6 | | 0 | Z²R | 16 | 3 |
| Dos de orden 2 | Identidad | 4 | R | 12 | 1 |

La primera fila, por ejemplo, empareja $U_i\theta$ con $U_4\theta$
o con $Y\theta$. Los otros dos pares entre tríos aportan al NS los
términos con un campo de cada trío, o con dos campos de un mismo
trío. Las dos partes tienen residuo 8 en cada una de las seis
columnas complementarias. Cada parte tiene rango seis, con las
mismas seis direcciones RR. Las otras filas tienen valores de $c$
distintos y aportan otras cuatro direcciones al rango completo.
La separación por clase y las entradas nulas se comprueban en
`phase_split_cubic`. [Prueba del residuo](../lean/FourDStrings/CubicGroupMirror.lean).

El elemento $g=Z^2S$ tiene orden seis, cumple $g^2=Z$ y $g^3=S$, y
da el canal físico de holonomías $(g,g^2,g^3)$. Su subbloque de rango
seis satisface la divisibilidad por tres de la prueba cíclica. El rango
diez pertenece al tensor del grupo completo. La construcción
conecta ambas observaciones en la misma teoría. Explica cómo
participan ambos primos en la interacción del cúbico. La
interpretación como una derivación universal de la dimensión y de
la fórmula de energía sigue abierta.
[Obstrucción cíclica](narain-projective-rank.md) · [Vértices y amplitud](rr-cubic-amplitude.md).
