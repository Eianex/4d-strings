# Orden 6: el Yukawa de tres cuantos sobrevive al reajuste perturbativo del vacío

**12 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** rama de vacío con FI cancelado a acoplamiento débil;
términos F perturbativos excluidos por cargas en el soporte.
Existe un Yukawa físico no nulo entre tres estados sin masa
que se pueden seguir desde la terna marcada \(1/6,1/3,1/2\).
Además quedan al menos 130 pesos quirales de la capa primitiva.
No se afirma que la ocupación de los tres osciladores siga
siendo un buen número cuántico tras dar los valores de vacío.
No se calculan efectos no perturbativos ni se deduce \(D=4\).

La [variante de un ciclo](MIXED-SIX-A24-ONE-CYCLE-YUKAWA.md)
tenía un Yukawa marcado en un punto de simetría ampliada.
Faltaba saber si el término abeliano de Fayet–Iliopoulos (FI)
obligaba a cambiar a un vacío donde ese Yukawa desapareciera.
Encontramos una combinación de cinco campos que cancela el
término. Para conservar las tres patas no basta con ver
qué carga queda tras la ruptura: calculamos qué campos
pueden darles masa y cómo elegir sus valores de vacío.

## 1. Un desplazamiento continuo que conserva las tres patas

En la Cartan de un ciclo de seis, la parte izquierda
y la derecha tienen un plano real con los dos autovalores
primitivos de orden seis. Se pueden emparejar mediante
una isometría **real**, aunque no mediante una racional.
Un boost de Narain sólo en esos dos planos conmuta con
el giro completo. Es un cambio exactamente marginal de
corrientes abelianas a rapidez \(t\), no una cúspide.
Ninguna de las potencias \(g^k\), \(1\le k\le5\),
tiene una dirección fija dentro de los planos deformados.
Por tanto en **todos** esos sectores los términos de
momento fijo, las frecuencias y las fases de proyección
conservan sus valores. Particularmente sobreviven las
tres patas iniciales y el Yukawa es continuo en \(t\).

A \(t\ne0\) suficientemente pequeño las raíces que
tocan el primer ciclo se levantan: las seis proyecciones
sobre el plano primitivo son distintas y no nulas.
Quedan las raíces entre los once sitios de fase cero
del bloque espectador; los otros dos tienen fases
distintas, y las raíces \(P,Q,R\) no pasan la
proyección. Así el álgebra genérica en este camino es
\(SU(11)_1\times U(1)^7\), contabilizando las
corrientes de Cartan. No se usa un término FI
para romper los generadores adicionales presentes
sólo en el punto mejorado.

Sea \(p\) el momento izquierdo original en unidades de
\(1/60\). Son cargas conservadas
\[
 q(p)=\big(\textstyle\sum_{i=0}^5p_i,\ p_6,\ldots,p_{18},\
           p_{19}-p_{20},p_{21}-p_{22},p_{23}-p_{24}\big).
\]
Los 17 rótulos fijan un covector en la Cartan persistente.
Se volvieron a proyectar los sectores no primitivos
\(g^{-2},g^{-3}\) por trazas modulares, además de
por el desplazamiento del lado derecho. Las cuentas
por helicidad son \((185,0),(34,56),(133,133)\)
para \(g^{-1},g^{-2},g^{-3}\), respectivamente.
El cálculo utiliza una lista completa en el punto
mejorado como cota superior para campos a radio
genérico (incluidas las parejas CPT de sectores
distintos y las raíces del sector no torcido).
Una raíz que pierde masa cero contribuye a una pareja
de helicidades opuestas de la misma carga persistente:
el índice y la traza en esa Cartan no se alteran.

La traza de una sola helicidad, antes de restringir, es
\[
 T=(864,-816,-3216,-2016,624,384;\
       864^{11},-816,-3216;\
       -816,384,-816,384,384,-816)
\]
en las mismas unidades. El tensor cúbico abeliano
es exactamente el producto simetrizado de esa traza
y la métrica de Cartan, con la misma normalización
de [la primera variante](MIXED-SIX-A24-PROJECTED-INDEX.md).
Es la forma universal de Green–Schwarz. El término FI
tiene signo de \(q(T)\); se trabaja a acoplamiento
suficientemente débil para que sea pequeño.

## 2. Cinco valores de vacío, sin ninguna fuente F

Se eligen cinco cargas \(X_i\) en \(g^{-1}\). En la tabla,
el primer número es la suma del ciclo, la columna
siguiente repite un valor once veces, y las cinco
últimas coordenadas son \(p_{17},p_{18},P_{\rm dif},
Q_{\rm dif},R_{\rm dif}\).

| Carga | Suma | Repetida | Cinco restantes | Proporción cuadrática |
|---|---:|---:|---|---:|
| \(X_1\) | 18 | −12 | \(38,28,-20,40,20\) | 1 |
| \(X_2\) | 30 | 0 | \(-10,-20,40,40,-40\) | \(1/4\) |
| \(X_3\) | 30 | 0 | \(-10,40,40,-20,-40\) | \(3/4\) |
| \(X_4\) | 78 | −12 | \(-22,28,-20,-20,-40\) | \(1/4\) |
| \(X_5\) | 78 | −12 | \(-22,28,40,-20,20\) | \(1/4\) |

Las multiplicidades son \((1,2,1,1,1)\). Son
singletes de \(SU(11)\): los once momentos son
iguales, y el modo cero de una raíz no puede
conectar esa carga con otra de peso izquierdo uno.
Las cargas son independientes. Su suma con las
proporciones de la tabla es \(-q(T)/48\); una
escala positiva común cancela todos los D,
incluido el término FI, con el signo elegido.
Para una métrica de Kähler regular se pueden ajustar
las cinco amplitudes en un entorno del origen,
pues sus cargas tienen rango cinco. La orientación
en el espacio de las dos copias de \(X_2\) no
cambia la ecuación de cargas; se usa abajo.
Véase [Cleaver et al.](https://arxiv.org/abs/hep-th/9711178)
para las condiciones perturbativas de planitud.

Para excluir términos F de cualquier grado no
necesitamos evaluar correladores de muchos puntos.
El funcional lineal sobre \(q\) con coeficientes
\((-696,T_6,\ldots,T_{18},-600,-600,600)\)
toma en el soporte valores
\(-247632,-20400,-177360,-240432,-240432\),
estrictamente negativos. Ningún monomio que
contenga sólo los cinco campos es neutro.
Una fuente F en otro campo necesitaría
\(Z\prod X_i^{n_i}\). La carga del campo
\(Z\) en la lista original está acotada; ese
funcional reduce la comprobación a finitos
\(n_i\ge0\). Se añade la conservación de sector:
si los \(X_i\) vienen de \(g^{-1}\), el
sector de \(Z\) queda fijado módulo seis.
Ninguna combinación pasa los dos controles.
Se aplica al superpotencial perturbativo de
los campos sin masa, sin factores axiónicos
no perturbativos. Las copias de una misma
carga no cambian el argumento.

## 3. Las tres patas no necesitan volverse masivas

Denotamos por \(P_6,Q_3,A_2\) los tres vértices
marcados. Ninguno tiene carga residual cero
después de romper las cinco direcciones, de modo
que no es un modo de Goldstone de la ruptura.
Un término que dé masa a una de las patas al
condensar el soporte tendría la forma
\(P_6 Z\prod X_i^{n_i}\) o lo mismo con otra
pata. El funcional anterior, aplicado ahora a la
suma de las dos cargas externas, permite enumerar
45 composiciones (incluida la nula). Se descarta
la nula porque las patas son sin masa en el
orbifold antes del FI. De los casos no triviales
sólo quedan **dos** compatibilidades de cargas
y sector:
\[
                 X_2 P_6 Z_P,\qquad X_2 A_2 Z_A .
\]
Cada posible compañera \(Z_P,Z_A\) tiene
multiplicidad uno. \(Q_3\) no tiene compañera
para ninguna potencia. Se incluye aquí la
posibilidad de otra pata de igual carga:
la carga de \(A_2\), en particular, tiene ocho
representantes de su sector.

Podemos elegir el valor de \(X_2\) en el
núcleo de la fila de masa de \(P_6\), que es
una forma lineal sobre sus dos copias. Siempre
queda una dirección no nula; el tamaño fijado
por D se consigue reescalándola. No se presupone
que la fila sea cero a \(t\ne0\).

Para \(A_2\) se calcula la fila en el punto
mejorado antes de elegir una dirección de
\(X_2\). En ese punto el
[correlador toral](MIXED-SIX-A24-ONE-CYCLE-YUKAWA.md)
permite decidir por los momentos en ambos lados
y las cargas de los fermiones. Para cada copia
de \(X_2\) hay **exactamente un** representante
de la carga de \(A_2\) con correlador a \(Z_A\)
no nulo; son dos representantes distintos.
Ninguno es la pata marcada. Las dos formas
lineales así obtenidas tienen soportes disjuntos,
por lo que toda dirección unitaria de \(X_2\)
da una fila de masa no nula para esa carga,
y todas aniquilan a \(A_2\) en \(t=0\).

Al pasar a \(t\) pequeño, esa fila sigue
teniendo norma acotada por debajo, uniformemente
en la orientación unitaria de \(X_2\). Proyectar
\(A_2\) al núcleo da una pata \(A'_2\) que
tiende a \(A_2\) cuando \(t\to0\), incluso
si la orientación de \(X_2\) que anula la masa
de \(P_6\) depende de \(t\).
Así se conservan \(P_6,Q_3,A'_2\) sin masa.
El coeficiente en el punto original era no
nulo y el superpotencial efectivo es regular
para valores pequeños del soporte. Por
continuidad, el cúbico evaluado sobre estas
patas se mantiene no nulo a \(t\) y FI
suficientemente pequeños. Integrar las
patas masivas alrededor del vacío no cambia
ese cúbico: en una base que separa el núcleo
de la matriz cuadrática, la solución de las
patas masivas empieza en grado dos en las
fluctuaciones ligeras. Sus efectos en el
superpotencial empiezan por tanto en grado
cuatro. El argumento **no** necesita ocupar
una excitación nueva después de condensar:
se siguen las tres patas por continuidad.

Finalmente, al proyectar las cargas sobre el
cociente por las cinco cargas del soporte,
los 185 pesos del sector primitivo se agrupan
en 91 rótulos. Frente a todos los posibles
pesos de la otra helicidad del espectro
original quedan al menos **130** contribuciones
quirales no emparejadas. Ninguna de las
contribuciones de esa cota proviene de la
carga residual cero. Es una cota conservadora,
no el espectro completo después de FI; la
álgebra residual en el análisis es
\(SU(11)_1\times U(1)^2\).
No se identifica con el Modelo Estándar.

**Reproducción:** PYTHONPATH=tests python -m unittest
test_mixed_six_a24_one_cycle_fi. Incluye la proyección
no primitiva independiente, el tensor de anomalías,
el certificado D, la exclusión F, las dos filas del
correlador y la cota de quiralidad.
