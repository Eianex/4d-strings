# Orden 6: un Yukawa físico en \(A_{24}\), sin cuanto primitivo de \(1/6\)

**12 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** correlador de tres exponenciales no nulo para
un Yukawa \(6,3,2\) en el punto mejorado, con espectro
y cargas comprobados por dos cálculos independientes.
Encontramos una combinación que conserva las tres
masas bajo el cambio de radios y tiene amplitud no
nula inicialmente. No se prueba una amplitud no nula
en la rama con valores de vacío de FI. En las
Cartan toroidales analizadas el sector primitivo
sin masa no contiene un ascenso de \(1/6\).

La [rama perturbativa quiral de \(A_{24}\)](MIXED-SIX-A24-FI-BRANCH.md)
había dejado sin calcular el Yukawa. El giro de la
derecha parece exigir tres operadores de torsión.
En el punto mejorado podemos conjugar su parte
**bosónica** a un desplazamiento, conservando el
giro de los fermiones. En esa descripción los
operadores son exponenciales y se prueba su
producto sin inferirlo sólo de la neutralidad de
las cargas izquierdas.

## 1. Conjugar la derecha bosónica, no los espinores

Las corrientes derechas de raíz dan \(SU(3)_1\) y
\(\operatorname{Spin}(8)_1\), con los cosets
pegados de \(A_2\) y \(D_4\). Sus rotaciones de
Weyl son automorfismos internos y se pueden
llevar a una Cartan por los modos cero de esas
corrientes. Véase
[Kang-Sin Choi](https://arxiv.org/abs/hep-th/0405195)
para la descripción por desplazamientos de
automorfismos internos.

En \(A_2\), el ciclo tiene autovalores
\(1,\omega,\omega^{-1}\) en la representación de
dimensión tres. En \(D_4\), podemos levantar el
giro al representante de \(SO(8)\) que manda
\[
  (z_1,z_2,z_3,z_4)\mapsto(\bar z_3,z_1,z_2,\bar z_4).
\]
La parte real da un ciclo puro de tres y un fijo,
y la imaginaria un ciclo de retorno negativo y
un \(-1\). Sobre planos reales ortogonales,
los cuatro ángulos son \(0,1/6,1/3,1/2\):
tomamos el representante con el último signo
negativo. Así, en la Cartan bosónica derecha,
el desplazamiento es
\[
 W_A=(0,1,-1)/3,\qquad
 W_D=(0,1,2,-3)/6,\qquad W=W_A\oplus W_D .
\]
Los dos levantamientos que tengan la misma acción
de Weyl sobre la red pueden diferir por un
carácter. La diferencia es trivial en los
momentos con derecha cero (el estándar y el
representante elegido coinciden allí). Un
carácter de la proyección derecha se puede
absorber conjugando por la Cartan inicial:
\(1-\theta\) es sobreyectivo en su toro de
caracteres, pues no tiene autovalor cero al
restar el giro de la identidad. Esto permite
usar este representante para el cálculo, sin
reemplazar a ciegas la fase en los pegados.
La conjugación interna es un cambio unitario
de CFT: se transporta también la supercorriente
derecha, no se declara que los fermiones estén
sin girar en el álgebra nueva.

En el sector \(g^k\) los momentos bosónicos son
\((p_L,p_R)\in\Gamma+k(V,W)\).
El fermión bosonizado tiene momento
\(r\in S_8+k v\), con \(S_8\) la clase de
espín semientera de suma par y
\(v=(0,1,2,-3)/6\), que incluye el plano
transversal sin giro. La fase del proyector,
en esta convención de orientación derecha,
es cero módulo uno cuando
\[
 p_L\cdot V - p_R\cdot W-r\cdot v
       -\frac{k}{2}(V^2-W^2-v^2)=0\bmod1 .
\]
El último término es la corrección por el
desplazamiento espacial: al multiplicar la
fase por \(k\) se reproduce el cambio cuadrático
del espín conforme en una transformación T.
Aquí \(W^2=11/18\), \(v^2=7/18\), y la
diferencia de normas del paréntesis es \(4/3\).
Con el pegado de
[la cúspide](MIXED-SIX-A24-CUSP.md) se enumeran
los momentos mínimos en los tres sectores.
Las multiplicidades de cada **momento
izquierdo y helicidad** reproducen el
[cálculo modular anterior](MIXED-SIX-A24-PROJECTED-INDEX.md),
no sólo las dimensiones globales.

## 2. Tres vértices sin cancelación

Elegimos los campos de una misma helicidad
quiral: los sectores son \(g^{-1},g^{-2},g^{-3}\).
Sus momentos de fermión **interno** en Ramond
son respectivamente
\[
 (1/3,1/6,0),\qquad (1/6,-1/6,1/2),\qquad (0,1/2,0).
\]
Para el Yukawa se toman los dos primeros
en imagen \(-1/2\) y el tercero como escalar
NS en imagen \(-1\). Cambiar el tercero a
escalar resta \((1/2,1/2,1/2)\) a la carga
interna; resulta \((-1/2,0,-1/2)\). La suma
de las tres cargas internas es cero. La suma
de las imágenes es \(-2\); el factor externo
es la contracción usual de dos espinores de
Weyl y un escalar. Las dimensiones bosónicas
derechas \(11/36,2/9,1/4\) son los suelos
respectivos; los vértices no necesitan una
derivada derecha adicional.

Un testigo explícito usa los siguientes
momentos izquierdos en unidades de \(1/60\).
Cada fila repite el bloque de seis, luego
añade siete coordenadas y los pares \(P,Q,R\)
en ese orden:

| Pata | Bloque de seis repetido | Siete sitios | Tres pares |
|---|---|---|---|
| \(g^{-1}\) | \(12,2,-8,-18,-28,22\) | \(12,-8,-28,2,-18,22,12\) | \((22,-8),(-8,22),(22,-8)\) |
| \(g^{-2}\) | \(-24,16,-4,36,16,-4\) | \(-24,-4,16,16,-24,-4,-24\) | \((-4,-4),(-4,-4),(-4,-4)\) |
| \(g^{-3}\) | \(12,-18,12,-18,12,-18\) | \(12,12,12,-18,42,-18,12\) | \((-18,12),(12,-18),(-18,12)\) |

Los tres vectores se suman a cero. En los
mismos vértices, los momentos derechos en
unidades de \(1/6\), en bloques \(A_2;D_4\), son
\[
 (2,0,-2;3,2,1,0),\quad(-2,0,2;0,-2,2,0),\quad
 (0,0,0;-3,0,-3,0).
\]
También se suman a cero, pertenecen al pegado
requerido y pasan la proyección individual.
En el marco de desplazamiento las piezas
bosónicas son exponenciales puras. Su
correlador con suma total cero es un producto
de potencias de las separaciones por una fase
de cociclo de módulo uno. No hay un promedio
que cancele este término: los tres externos
son autovectores invariantes por separado.
La cuenta da 48 entradas no nulas en esta
base de momentos proyectados para las
helicidades y sectores indicados. No se usa un
índice de fusión holomorfo de rango 24 como
sustituto del correlador.

## 3. Qué se puede seguir al cambiar los radios

El sector primitivo \(g^{-1}\) no tiene
direcciones fijas en el bloque deformado,
como se vio en
[los dos caminos de seis radios](MIXED-SIX-A24-CUSP.md).
Para las otras dos patas del testigo, los
modos cero izquierdos del boost se pueden
identificar sin recalcular el espectro entero.

En \(g^{-3}\), la parte derecha fija está
en \(A_2\). Su imagen izquierda en cada ciclo
tiene período tres. Al volver a la base
original con Fourier, las corrientes fijas
están en las cuatro álgebras \(SU(3)\) sobre
las tres posiciones pares o impares de cada
bloque; sus Cartan de boost son las sumas
de los ciclos por dos y por cuatro. El
momento de la tercera fila es igual en cada
una de esas ternas. Cada raíz de esas
álgebras tiene producto escalar cero con
el momento; sumarla cambiaría el peso
izquierdo de uno a dos. Sus modos cero
por tanto aniquilan el vértice, que es
singlete para estas corrientes. No se crea
momento fijo al hacer el boost.

En \(g^{-2}\), las dos direcciones derechas
fijas vienen del autovalor \(-1\) de
\(\theta\) en \(D_4\). En la izquierda
corresponden a la suma de los intercambios
de posiciones opuestas en los dos ciclos
y a la suma de las dos rotaciones de los
pares \(P,Q\). Cada corriente vive en el
\(SU(2)\) de una diferencia de coordenadas
y conmuta con \(g^2\). Para el segundo
momento de la tabla, en los seis pares
opuestos sólo están activos dos dobletes:
las diferencias son \((-1,0,0,-1,0,0)\).
En \(P,Q\) ambas diferencias son cero,
por lo que son singletes allí. Tener dos
dobletes con peso \(-1,-1\) implica
solapamiento no nulo con el núcleo de
\(J_x^{(1)}+J_x^{(2)}\): en base \(x\)
el vector tiene componentes de signos
opuestos. El proyector a momento fijo
cero conmuta con \(g\), que invierte esas
corrientes, y con el Hamiltoniano y el
momento derecho. Proyectar la segunda
pata al núcleo da un estado físico cuyo
coeficiente sobre el momento original
es no nulo.

Sustituir la segunda pata por esa proyección
mantiene el valor no nulo, salvo un factor:
para las otras dos patas fijas, la neutralidad
completa izquierda sólo permite **un** momento
original de la segunda. Por tanto no se
pueden cancelar sus otras componentes.
Los tres niveles sin masa persisten
en las dos trayectorias; en el sentido
contrario del \(A_2\) sólo se invierte el
signo de la corriente cuya carga ya es
cero. La continuidad del correlador da
un Yukawa no nulo para una deformación
suficientemente pequeña de cualquiera
de los dos caminos. No se deduce que
el valor permanezca no nulo a cualquier
radio ni tras dar valor a los dos
[campos FI](MIXED-SIX-A24-FI-BRANCH.md).

## 4. No es el ascenso primitivo de \(1/6\)

En la Cartan de desplazamiento ninguno
de los vértices usa una excitación de
bosón izquierdo. Más importante: en la
otra Cartan que permite los seis radios
grandes, el suelo de torsión a la
izquierda es
\(2(6-1/6)/24+2/16=11/18\).
Las cargas fijas se obtienen promediando
las dos órbitas de seis y los pares \(P,Q\).
Para **cada uno** de los 64 momentos de
\(g^{-1}\), el peso que queda tras sumar
el suelo y la contribución de ese momento
fijo es cero. Todos son vacíos de
oscilador en esa Cartan: no se ocupa el
modo formal de \(1/6\), aunque pueda
existir en el espacio de Fock torcido.

Esto separa dos afirmaciones: hay un
Yukawa físico entre sectores \(6,3,2\);
no es el acoplamiento con los tres
ascensos fraccionarios buscado en la
pregunta original. No se descartan
otros levantamientos o elecciones de
Cartan de \(A_{24}\).

**Reproducción:** PYTHONPATH=tests python -m unittest
test_mixed_six_a24_toral_yukawa.
