# Orden 6: el reajuste FI elíptico conserva un Yukawa y retira el otro

**13 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** censo de cargas, proyecciones y ecuaciones D comprobados
con aritmética exacta; selección perturbativa de todos los órdenes
para este soporte; un cúbico de masa no nulo por el argumento
de bloques y cruce del Yukawa elíptico. No se afirma
estabilidad no perturbativa ni se deducen cuatro dimensiones.

En el punto norma 12, \(w=+1/2\), antes de mover el vacío había
[dos acoplamientos de materia](MIXED-SIX-A24-PHI6-ELLIPTIC-YUKAWA.md)
de tres cuantos \(1/6,1/3,1/2\). El punto conserva la corriente
adicional de carga \(q_b\), de modo que no basta reutilizar el
vacío del punto de referencia. Calculamos la traza de esa carga,
hallamos seis valores esperados positivos que cancelan el
término FI y comprobamos qué patas pueden recibir masa.

El resultado distingue los dos repartos de forma física:
el Yukawa con el modo reflejado en Φ2 permanece entre
campos sin masa en este vacío perturbativo; la pata de orden
2 del otro reparto se empareja y recibe masa al primer orden
en uno de los valores esperados.

## 1. Censo en el Cartan elíptico

Trabajamos en el [Cartan nuevo](MIXED-SIX-A24-PHI6-COMPLEMENT.md)
de \(A_2\) izquierdo. Para el sector \(s=(g')^{-k}\)
la fibra de momentos es un traslado de \(E_s\Gamma\);
lo fijamos mediante las patas físicas. La condición \(p_R=0\)
se impone con un núcleo entero sobre la red proyectada.
Está exigida por el nivel derecho: el peso de giro bosónico
y el mínimo del momento fermiónico con GSO ya suman \(1/2\).
A la izquierda, los pesos de vacío son \(17/72,1/9,1/8\)
en \(k=1,2,3\); sumamos los osciladores de 1/2 y 1/3
del Cartan nuevo cuando corresponden.
El certificado enumera las capas positivas exactas, sin
redondeo ni búsqueda a tolerancia.

Antes de la proyección cíclica, el número de estados de
oscilador y momento izquierdo para un rótulo derecho
es \(185,76,408\) en \(k=1,2,3\), respectivamente.
En \(k=1\), el estabilizador es todo el grupo y la traslación
de la cuerda fija el carácter en el nivel físico (calibrado
por la pata física marcada). En \(k=2,3\), los momentos
pueden tener órbitas de longitud \(2,3\) o estar fijos.
Las órbitas largas pasan la proyección para ambos espines
permitidos: basta el carácter de \(g^k\), que es la
traslación en el sector. Para \(k=2\) las dos contribuciones
se cancelan en la traza quiral una vez incluido \(k=4\)
por CPT. Para \(k=3\) las órbitas largas vienen con los
dos signos de \(q_b\) de igual multiplicidad.

Para los momentos individuales fijos, recuperamos la
fase bosónica de \(g\) del punto toral anterior. La
deformación sólo en Φ6 no cambia estos autovalores,
ni la proyección de momento neutral en el bloque
externo a Φ6. Proyectamos a momento de signo (para
\(k=2\)) o de Φ3 (para \(k=3\)) cero, mediante la
traza del cambio de Cartan sobre cada órbita de
pesos. En \(k=3\), las dos fases de cada doblete
se asignan a \(q_b=\pm1/2\) por diferencia relativa
\(1/3\), pues \(g\) rota la raíz de peso +1 del
subgrupo fijo de \(g^3\) por \(e^{2\pi i/3}\).
Se obtienen 36 pares de fases.

En \(k=2\) hay tres momentos externos con dos
repartos posibles. Para distinguirlos sin
adivinar la fase, incluimos la capa auxiliar
izquierda de peso \(2/3\) (norma toral en las
unidades del código 4800, frente a 7200).
A esa capa no física le corresponde \(q_b=+2/3\)
sin oscilador de Φ3. Añadir ese oscilador aumenta
la fase en \(1/3\); quitar la raíz \(b\) en vez
de añadir el oscilador da \(q_b=-4/3\) y resta
\(1/6\) a la fase auxiliar. Así fijamos qué rama
es quiral y cuál aparece por CPT. La capa auxiliar
no se cuenta como materia.

Las raíces genuinas de norma 2, sin momento derecho,
son 168; 164 son linealmente fijas. Excluido \(A_2\)
elíptico, sobreviven 110 raíces por la fase toral,
que dan \(SU(11)\). En \(A_2\), las raíces
\(\pm b\) tienen fase \(\pm1/6\), y las otras cuatro
se agrupan en pares con \(q_b=\pm1\), sin autovalor
1 ni siquiera permitido por \(g^2\). La corriente
\(b\) sí es invariante. Con el Cartan fijo de rango
18, el calibre antes de FI es \(SU(11)\times U(1)^8\).

La traza sobre fermiones quirales, en unidades de
\(6q_b\), queda:

| Sector | Traza |
| --- | ---: |
| No torcido | −12 |
| \(g^{-1}\) (con su CPT) | −101 |
| \(g^{-2}\) y \(g^{-4}\) | −100 |
| \(g^{-3}\) | −27 |
| **Total** | **−240** |

Así \(\operatorname{Tr}q_b=-40\). Como comprobación
independiente, las contribuciones de pesos de color
a \(6q_b\) son \(-99,-88,-33\) en los tres renglones
torcidos. Con índice \(1/2\) por fundamental, dimensión
11 y nivel de calibre 1, se cumple
\(\operatorname{Tr}q_b=24\operatorname{Tr}[T(R)q_b]\),
la relación universal del
[mecanismo de Green–Schwarz heterótico](https://arxiv.org/abs/hep-th/9612066).
El valor no se impuso desde esa relación: sale del
censo directo de fases.

Las primeras 17 cargas fijadas desde el punto de
referencia conservan sus trazas quirales a lo largo
del disco: los campos que cambian de masa al variar
una deformación neutra aparecen en pares de cargas
opuestas respecto de las corrientes que permanecen.
No conservamos como cargas independientes los dos
Cartanes de realce que usó la solución anterior
en el otro punto.

## 2. Seis valores esperados, solución D y F

Tomamos las primeras 17 cargas de los seis singletes
[del soporte anterior](MIXED-SIX-A24-ALT-FI.md), en
el mismo orden. Para cada uno elegimos el estado de
\(g^{-1}\) con el siguiente \(6q_b\):
\[
                    (5,5,-7,5,-1,-1).
\]
Todos existen en el censo físico de \(k=1\);
son singletes del \(SU(11)\) no roto. Para el tercero
se usa la opción \(q_b=-7/6\), no la alternativa
\(-1/6\). Los cuadrados de los valores esperados,
en la convención FI anterior, son
\[
       (4,6,1,7,5,13)/12.
\]
El producto por la matriz de cargas da exactamente
\(-\operatorname{Tr}Q/48\), tanto en las 17 cargas
antiguas como en \(6q_b\). En \(q_b\) sin escalar,
la suma es \(5/6=40/48\). Como las seis filas
tienen rango 6 y los coeficientes son positivos,
el soporte cancela D y deja
\(SU(11)\times U(1)^2\); las seis direcciones
de calibre rotas no comen ninguna de las patas
marcadas.

Para probar F, no hace falta depender de todas las
fases de la proyección. Tomamos un **superconjunto**
de cada sector físico: todos los momentos con el
nivel y oscilador pertinentes antes de la
proyección, con \(k=4\) por CPT de \(k=2\),
más las raíces no torcidas y la carga cero.
El funcional lineal usado para el soporte previo
es estrictamente negativo en los seis campos;
acota las potencias que podrían compensar
la carga de cualquier campo externo. Entre
los 80 exponentes de soporte que cubre la cota,
ninguno puede dar un término que sea lineal en
un campo sin valor esperado. Esto incluye los
términos que sólo contienen valores esperados,
pues su derivada también habría pasado el test.
Es F-plano a todos los órdenes **permitidos
por el superpotencial perturbativo**.
No se afirma una cancelación de efectos
no perturbativos.

## 3. Una sola masa que toca las patas marcadas

El mismo test de potencias, aplicado a las
cinco patas distintas de los dos canales,
deja una sola posibilidad: el primer singlete
\(S_1\) del soporte acopla a \(A_-\), la pata
\(q_b=-3/2\), con un estado \(X\) de \(g^{-2}\)
y \(q_b=+2/3\). En el certificado se conserva
la carga completa de \(X\), sin un mero test de
la componente \(q_b\).
El punto fijo de \(X\) tiene una sola línea
física de momento y oscilador; el censo
proyectado asigna el espín correcto. La órbita
de \(A_-\) tiene tres momentos y una dirección
física. A la inversa, el mismo superconjunto y
la misma cota descartan cualquier otra
entrada de masa para \(X\) en ese soporte.
Así la masa permitida, si no nula, no
puede esconderse en una combinación con otros
campos de las mismas cargas.

Para comprobar que es **no nula**, el cúbico
\(S_1 X A_-\) usa el mismo esquema de bloques
del [punto elíptico](MIXED-SIX-A24-PHI6-ELLIPTIC-YUKAWA.md).
En el Cartan nuevo las tres patas auxiliares de
Heisenberg tienen grado cero, sin creaciones
en \(B_2\) ni \(B_3\). \(X\) es fijo por \(g\)
y no aporta momento en \(B_2\); \(A_-\) tiene
su momento fijo en \(B_3\) y momento derecho
cero allí. En los dos factores derechos de
órdenes 2 y 3 quedan dos formas de dos puntos.
Sus caracteres se aparean por el
[argumento local de monodromía](MIXED-SIX-A24-PHI6-COMPLEMENT.md);
la tercera pata no aporta momento derecho.

En \(N=A_2(2)\), \(X\) lleva el único carácter de
orden 3 fijo por \(g\), el origen relativo de
la [clasificación](MIXED-SIX-A24-PHI6-RIGHT-GROUND.md).
\(A_-\) lleva uno de los caracteres binarios no
triviales. Repetir la
[cota del control diagonal](MIXED-SIX-A24-PHI6-GEOMETRIC-CONTROL.md)
da factor \(2(-1)\), en lugar de \((-1)(-1)\),
para la suma sobre las seis trayectorias
más cortas. Con \(t=1/6\), el resto completo
queda acotado por
\[
 2t+6t^3+6t^4+
    \frac{6t^7(3-2t^4)}{(1-t^4)^2}<\frac25.
\]
Así el bloque derecho sigue siendo único y no
nulo, también con un carácter trivial.
La gráfica de módulos, la multiplicidad uno,
el cruce de cuatro puntos y el transporte
de los momentos izquierdos del cálculo
elíptico se aplican sin cambiar sus hipótesis:
se conserva \(F\) y el producto de sectores
es el mismo. Aquí no hay que añadir al final
un oscilador que pudiera anular la contracción.
Como \(S_1,X\) son fijos físicamente, las tres
copias de \(A_-\) suman con la fase de la
proyección incorporada; el resultado es
\(\sqrt3\) veces la semilla normalizada.

Por tanto \(\langle S_1\rangle\ne0\) da una
masa perturbativa al par \(X,A_-\) al primer
orden. No se ha calculado su escala absoluta.
Los tres campos del reparto con la creación
de signo quedan protegidos de términos de
masa en este soporte y su acoplamiento no
nulo persiste en el régimen de valores
esperados pequeños. El reparto con la
creación de Φ3 ya no es un Yukawa entre
esas tres patas **sin masa** en este
vacío. Esta selección del vacío no se
confunde con la razón de amplitudes
medida antes del reajuste.

**Reproducción:** PYTHONPATH=tests:src python -m unittest
test_mixed_six_a24_phi6_elliptic_fi.
