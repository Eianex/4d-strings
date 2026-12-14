# Orden 6: un Yukawa con los tres cuantos en una variante de \(A_{24}\)

**12 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** correlador físico de árbol explícito en el punto
mejorado, con una ocupación \(1/6,1/3,1/2\) en la misma
Cartan. El componente primitivo se contrasta con una
traza modular independiente. No hay un límite compatible
de seis radios en las Cartan del padre bajo este generador:
el rango nulo racional máximo es tres, y es cero en la
Cartan del Yukawa. No se afirma que falten otros duales,
ni se ha calculado un vacío FI para este desplazamiento.

La [variante anterior](MIXED-SIX-A24-SPECTATOR-SHIFT.md)
usaba dos cuantos. El
[límite de norma por paridades](MIXED-SIX-A24-PARITY-BOUND.md)
descarta \(1/2\) si se conservan suficientes fases
para dos ciclos de seis. Aquí reducimos el bloque que
gira a **un** ciclo de seis: no sólo cambian los nombres
de los osciladores, también cambia el desplazamiento
que selecciona la materia. Los tres estados sin masa
con las vibraciones solicitadas tienen un acoplamiento
no nulo.

## 1. Construcción y controles de los estados

Conservamos \(\Gamma\), el giro derecho y su acción sobre
fermiones de la
[construcción \(A_{24}\)](MIXED-SIX-A24-COLOUR-SHELL.md).
En las 19 plazas ordinarias, seguidas de \(P,Q,R\),
tomamos \(V=b/6\) con
\[
 b=(0,1,2,-3,-2,-1;\ 0^{11},1,2;\
                 1,-1;\ 1,-1;\ 2,-2).
\]
La suma es cero, las sumas por parejas son cero y
\(b^2=36\). Así \(b\in L\), \(V^2=1\), y al
usar la [rotación derecha en su Cartan desplazada](MIXED-SIX-A24-TORAL-YUKAWA.md)
se tiene \(6(V,W)\in\Gamma\), \(6v\) en la red
raíz de espín y
\[
                V^2-W^2-v^2=0 .
\]
El levantamiento derecho es el mismo y no se cambia
su acción sobre las clases pegadas. El algoritmo
de capa elimina el desplazamiento real de la
diferencia en cada par, sin dar por hecho que \(b_i-b_j\)
sea siempre \(-3\).
La proyección de la capa primitiva por desplazamiento
bosónico reproduce la traza modular con el nuevo
\(V^2=1\), momento por momento y para ambas
helicidades.

Una terna física de la misma helicidad tiene
los siguientes momentos izquierdos en unidades \(1/60\)
(el bloque de once ceros es común):

| Sector | Primeras seis entradas | Últimos dos sitios ordinarios | \(P,Q,R\) |
|---|---|---|---|
| \(g^{-1}\) | \(0,-10,40,-30,20,10\) | \(50,-20\) | \((-20,0),(-20,0),(0,-20)\) |
| \(g^{-2}\) | \(0,-20,-40,0,40,-40\) | \(-20,20\) | \((20,0),(20,0),(0,20)\) |
| \(g^{-3}\) | \(0,30,0,30,-60,30\) | \(-30,0\) | \((0,0),(0,0),(0,0)\) |

El código verifica norma izquierda dos, clase pegada,
peso físico y proyección de cada uno. Los momentos
derechos en unidades \(1/6\) (bloques \(A_2;D_4\))
son \((-2,2,0;0,-1,-2,-3)\),
\((2,-2,0;0,-2,2,0)\) y
\((0,0,0;0,3,0,3)\), respectivamente.
Los tres momentos se suman a cero en cada quiralidad.
Las cargas fermiónicas derechas Ramond internas son
\((1/3,1/6,0),(1/6,-1/6,1/2),(0,1/2,0)\).
Pasar la tercera pata a escalar resta media unidad
por componente, con lo que la suma interna es cero.
Con dos vértices en imagen \(-1/2\) y un escalar
en \(-1\), el correlador de los exponentes da un
coeficiente no nulo, como en el cálculo toral
anterior. Cada vértice ya es un autovector invariante
de la proyección; no se supone que una neutralidad
parcial baste para una interacción.

## 2. Los tres cuantos en una sola Cartan

En la izquierda, diagonalizar por Fourier el bloque
inicial de seis convierte la acción lineal en un
ciclo \(C\). Los demás sitios y \(P,Q,R\) quedan
diagonales (no se intercambian). La operación
dentro de \(SU(19)\) es un cambio unitario de
la misma teoría, con sus fases de red heredadas.
En esa **misma** Cartan \(g^{-1},g^{-2},g^{-3}\)
tienen, en el primer bloque, respectivamente
un ciclo de seis, dos ciclos de tres y tres
intercambios. Los tres grados son energías sobre
los respectivos suelos, no espines 4D.

* **Pata \(6\).** La energía relativa del bloque en
  la base diagonal es \(35/144+1/6\), obtenida de
  la varianza de sus seis momentos. Los modos fijos
  del promedio no cambian de energía. Tras Fourier,
  el suelo relativo vale \(35/144\); sólo un cuanto
  de la frecuencia mínima \(1/6\) puede ocupar el
  resto.
* **Pata \(3\).** Los dos promedios de los ciclos de
  tres se leen en la base original diagonalizando
  el intercambio de posiciones opuestas \(C^3\)
  con una matriz de Hadamard en cada pareja.
  Los pares \((0,3),(2,5)\) son singletes de los
  respectivos \(SU(2)\): sus diferencias valen cero
  y sus modos cero de raíz sacarían el estado de
  peso uno. El par \((1,4)\) es un doblete, con
  diferencia \(-1\) en unidades físicas. El estado
  rotado sólo puede tener dos componentes, la
  original y la que intercambia ese par. Para
  **ambas** se suman las varianzas de los tríos
  de índices \((0,1,2),(3,4,5)\) y se restan sus
  suelos \(2/9\); el resto es \(1/3\).
  Por tanto el vértice entero, no sólo una de las
  componentes, tiene un cuanto \(1/3\).
* **Pata \(2\).** Los tres promedios de los pares se
  leen diagonalizando la tercera raíz de unidad
  en los dos tríos de paridad de la Cartan original.
  Las tres posiciones impares tienen momento igual.
  Las pares llevan el peso de un antifundamental
  de \(SU(3)\), por lo que Fourier sólo puede mover
  la entrada baja \(-60\) a una de esas tres
  posiciones. En cada componente hay un par de
  diferencia \(90\) y dos de diferencia \(30\)
  en unidades \(1/60\). Restar los tres suelos
  \(3/16\) de las energías relativas de esos
  pares deja siempre \(1/2\).
  Como la menor frecuencia de sus osciladores
  torcidos es \(1/2\), es un único cuanto.

Los cambios de base de los dos últimos puntos
miden las corrientes fijas de las **potencias**
del mismo \(C\). No se escoge una nueva Cartan
del generador para cada pata. Se puede verificar
por Fourier: en la Cartan de índices originales,
los promedios de \(C^2\) dependen de sumar las
parejas por oposición, y las proyecciones de
\(C^3\) se anulan entre paridades distintas
(\(1+(-1)^{i-j}\)); dentro de cada paridad
son la transformada de Fourier de longitud tres.
La parte relativa de la energía es el tensor
de Sugawara del subbloque a nivel uno, igual al
tensor de sus bosones Cartan. Los tres grados
son así propiedades de los mismos vértices de
la sección 1. No se han sustituido los vértices
por sumas que puedan cancelar el acoplamiento.

## 3. Cúspides: rango cero en el marco marcado y tres como máximo en el padre

El recuento de las fases ordinarias \(0,1,\dots,5\)
es \((12,2,2,1,1,1)\). En \(P,Q,R\), las razones
de las fases nunca valen \(-1\), así que esos
\(A_1\) separados no pueden dar un intercambio
en una Cartan normalizada por el generador.
Tras elegir un ciclo de seis, sólo quedan fases
\(0,1,2\), sin otro ciclo no trivial posible.

En el marco con el ciclo de seis, los dos
componentes de orden \(3\) y \(6\) son cada
uno el doble de las formas derechas respectivas:
los vectores en el ciclo son \((x,x)\) y
\((y,-y)\) frente a una sola copia a la derecha.
La [obstrucción de norma de Eisenstein](MIXED-SIX-A24-PARITY-BOUND.md)
excluye un emparejamiento racional en ambos.
Para el autovalor \(-1\), la forma izquierda
es \(6a^2\) y la derecha \(3u^2+v^2\).
Una igualdad no trivial con enteros primitivos
obliga \(3\mid v\) y, tras dividir por tres,
\(2a^2\equiv u^2\bmod3\). Esto hace que
\(a,u\) y finalmente \(v/3\) sean divisibles
por tres, contradicción. La derecha no tiene
autovalor \(+1\). Por tanto en la Cartan
marcada **no existe** subespacio racional
isotrópico no nulo invariante bajo el giro.

En otras Cartan del mismo padre, sin ciclo
de seis, no se puede emparejar el componente
primitivo derecho. Si se usan dos ciclos de
tres, han de ser uno par y uno impar, y no
queda intercambio: rango a lo sumo dos.
Si no se usa un ciclo de tres, sólo se puede
emparejar la parte de autovalor \(-1\):
también rango a lo sumo dos. Si se usa uno
solo, quedan a lo sumo dos intercambios.
Su forma de determinante 4 no es
racionalmente equivalente a la derecha de
determinante 3. Se empareja a lo sumo una
dirección \(-1\) y las dos de orden tres:
rango a lo sumo tres.

El rango tres se alcanza: un ciclo de tres
en las fases \(0,2,4\) reproduce la forma
de la raíz derecha \(A_2\). Dos intercambios
disjuntos entre fases opuestas dan dos
vectores de norma dos; media suma de ambos
tiene norma uno y se empareja con la cuarta
coordenada de \(D_4\), de autovalor \(-1\).
El código verifica posiciones disjuntas
explícitas. El gráfico racional resultante
se satura en \(\Gamma\) para dar la dirección
de tres radios, como en el
[cálculo de las cúspides](MIXED-SIX-A24-CUSP.md).

Así, **hay** un Yukawa \(6,3,2\) con las tres
ocupaciones y **no hay** una cúspide de seis
radios en las Cartan toroidales de este
padre compatibles con el mismo generador.
No se excluyen dualidades que cambien esa
descripción o fases conectadas por otros
modos exactamente marginales. Tampoco se
demuestra que al ajustar un eventual término
FI sobreviva este Yukawa, ni por qué el número
de dimensiones no compactas sería cuatro.

**Reproducción:** PYTHONPATH=tests python -m unittest
test_mixed_six_a24_one_cycle_yukawa test_mixed_six_a24_parity_bound.
