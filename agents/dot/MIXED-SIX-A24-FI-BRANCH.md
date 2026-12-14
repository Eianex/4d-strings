# Orden 6: una rama perturbativa quiral de \(A_{24}\) tras cancelar FI

**12 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** certificado racional de planitud D a orden dominante,
exclusión por cargas de fuentes F perturbativas a cualquier grado
en el superpotencial de campos sin masa, y cota inferior de 36
pesos quirales no emparejados. Vale a radio finito genérico en los
dos caminos de seis radios, en el régimen débil del análisis.
No se calcula un potencial no perturbativo, no hay \(SU(3)\)
de color en estos caminos y no se calcula el Yukawa marcado.

En el [cálculo anterior](MIXED-SIX-A24-CUSP.md) sobrevivían
64 estados quirales sin masa antes de ajustar el vacío.
No podían usarse todavía como evidencia de un vacío
supersimétrico: hay que compensar el término abeliano de
Fayet–Iliopoulos (FI) generado por la traza de cargas.
Encontramos dos campos que sobreviven en ambos caminos,
cancelan el término y no pueden generar una fuente F en
el superpotencial perturbativo de los campos sin masa.
Después de eliminar **las dos** direcciones que rompen,
al menos 36 pesos de la capa primitiva todavía no tienen
compañero de helicidad opuesta.

## 1. Qué cargas se pueden comparar

Los diez generadores de Cartan persistentes pueden
verse en la base original o en la base conjugada.
Son las dos sumas por ciclos de seis, las siete
coordenadas que quedan fuera de ellos y de los pares,
y la diferencia del par \(R\). Definimos las
coordenadas de carga en unidades de \(1/60\) por
\[
 q(p)=\big(\textstyle\sum_{0\le i<6}p_i,\,
              \sum_{6\le i<12}p_i,\,
              p_{12},\dots,p_{18},p_{23}-p_{24}\big),
\]
donde en esta fórmula \(p\) es el vector entero
\(60\,p_L\) del
[recuento proyectado](MIXED-SIX-A24-PROJECTED-INDEX.md).
No se interpreta esta base como una base ortonormal;
las comparaciones y las ecuaciones D se hacen entre
covectores en la misma convención.
Para una helicidad fija de los fermiones quirales
usamos la columna negativa de la cuenta y, para los
sectores conjugados \(g^1,g^2\), añadimos los pesos
opuestos de la columna positiva de \(g^{-1},g^{-2}\).
No duplicamos los sectores \(g^0,g^3\). En ese convenio
la traza restringida es
\[
 {\rm Tr}\,q=-480\,\ell,\qquad
 \ell=(0,0,0,1,-1,2,0,-2,0,0).
\]
Los estados vectoriales en el sector no torcido no
alteran esa traza. La dirección FI sigue siendo
\(-\ell\) al hacer el boost: todos los generadores
de la comparación están conservados y un fermión
4D con carga no nula sólo puede abandonar el
espectro sin masa formando una pareja de helicidad
opuesta de la misma carga (o, en notación de una
sola helicidad, cargas conjugadas). Esto es la
invariancia del índice quiral restringido al
calibre conservado, no la conservación del número
total de campos sin masa.

Para usar la lista original como **cota superior**
de posibles compañeros a radio genérico, se usan las
condiciones de masa en cada potencia. La contribución
derecha Ramond de osciladores y espín ya satura la
cota de masa sin el momento; hay que tener \(p_R=0\)
en las direcciones fijas. Para un vector discreto
de red (incluido un posible desplazamiento), su
componente derecha en el bloque deformado es de
la forma \(r\cosh t\pm f^{\mathsf T}p\,\sinh t\),
donde \(t\) es la rapidez del boost. Si se hace
cero a radio genérico, las dos entradas de esa
expresión se anulan y también es cero en el punto
inicial. Si no, el cero sólo puede estar en un
punto de realce aislado para ese vector. El carácter
de proyección y los niveles torcidos no cambian.
Por tanto se puede usar el espectro original
completo, sin asegurar que sobreviven todas las
potencias segunda y tercera. El argumento se
hace a un radio finito genérico; no intercambia
este límite con la acumulación de torres en la
descompactificación.

## 2. Dos campos cancelan la obstrucción D

En \(g^{-1}\) hay dos copias de cada una de
las siguientes cargas:
\[
\begin{split}
 q_X&=(6,6,-24,16,-4,26,6,-14,-24,-30),\\
 q_Y&=(-6,-6,24,4,-16,14,-6,-26,24,30).
\end{split}
\]
Tomamos una copia de cada una. Sobreviven a ambas
deformaciones porque el sector primitivo no tiene
direcciones fijas en el bloque deformado. Son singletes
de los dos \(SU(2)\): sus dos pesos de Cartan
\(q_1-q_2\) y \(p_{12}-p_{18}\) son cero, y en
el sector primitivo no hay pesos de valor absoluto
dos que pudieran completar un triplete. Los únicos
pesos no nulos en ese sector son los \(\pm1\) del
primer \(SU(2)\), en unidades físicas.

Se tiene
\[
                q_X+q_Y=20\,\ell,\qquad
                \langle q_X,\ell\rangle
                =\langle q_Y,\ell\rangle=100 .
\]
En los dos últimos productos se usa el vector de
Cartan con entradas \(\ell\) en los siete sitios
espectadores, y se mide la carga en unidades
enteras. Con \(\xi=-c\ell\), \(c>0\), basta tomar
\(|X|^2=|Y|^2=c/20\) en la normalización cuadrática
de los campos (absorbiendo la unidad común de carga).
Se cancelan todos los D abelianos y los no
abelianos no reciben contribución de los dos
singletes. Para una métrica de Kähler regular a
acoplamiento débil, las dos variables se pueden
ajustar cerca de cero: las cargas son independientes
y entran como \(u\,\partial_u K\), \(v\,\partial_v K\),
con \(u=|X|^2,v=|Y|^2\) y derivadas positivas en
el origen. Esto usa el término FI universal en
el régimen perturbativo, no una solución exacta
para un potencial de dilatón. Véase
[Cleaver et al.](https://arxiv.org/abs/hep-th/9711178)
para el criterio de planitud.

## 3. No se puede escribir una fuente F perturbativa

Un término que sólo contiene \(X,Y\) no es
neutro: ambos tienen carga positiva 100 en la
dirección \(\ell\). Una derivada F fuera del
soporte requiere un término lineal en otro campo
\(Z\) y con las demás patas sólo en el soporte,
de la forma \(Z X^nY^m\) en el superpotencial
efectivo de los campos sin masa. No hay un
término lineal sin \(X,Y\) en el punto original
supersimétrico de árbol. Para los demás casos,
el momento izquierdo del campo \(Z\) satisface
\(\|p_L\|^2\le2\) en el punto original; la
corriente que mide \(\ell\) tiene norma 10.
Luego la carga entera de \(Z\) en esa dirección
no supera \(60\sqrt{20}<300\) en valor absoluto.
No puede compensar tres o más factores del soporte.
Si \(1\le n+m\le2\), se comprueban las cinco
posibles cargas \(-nq_X-mq_Y\): ninguna existe
entre **todos** los campos de la helicidad elegida
en el espectro original, una lista más amplia
que la de radio genérico. No se necesita asumir
la anulación de un coeficiente de Yukawa que
respete las cargas.

Por tanto ni las derivadas con respecto a \(X,Y\)
ni las de los otros campos sin masa reciben
fuente perturbativa en ese soporte, incluso
considerando potencias altas de los campos.
La prueba usa invariancia de calibre del
superpotencial perturbativo, sin factores
no perturbativos de un axión que se desplaza.
No afirma estabilización de módulos. A cada
radio finito genérico se trabaja a acoplamiento
suficientemente débil para que la expansión
alrededor del punto orbifold sea válida; no se
afirma una cota uniforme frente a todas las
torres ligeras cuando el radio tiende a infinito.

## 4. La quiralidad después de romper las dos direcciones

Dar valor a estos dos singletes rompe dos
direcciones abelianas, no sólo la anómala.
El álgebra residual es
\(SU(2)_6\times SU(2)_1\times U(1)^6\).
Para comparar pesos, se toma **el cociente por
el plano** \(\langle q_X,q_Y\rangle\) en el espacio
de covectores persistentes. Se hace con aritmética
entera: se resta una copia escalada de \(q_X\)
para eliminar la primera coordenada, y luego
de \(\ell\) para eliminar la cuarta. Los otros
ocho componentes identifican la restricción a
la Cartan no rota.

Agrupamos los 64 estados de \(g^{-1}\) por esas
cargas y contamos, en la lista original completa,
todos los candidatos de helicidad opuesta que
podrían emparejarse con ellos. El resultado es:

| Multiplicidad primitiva | Cota de compañeros opuestos | Número de cargas |
|---:|---:|---:|
| 2 | 0 | 16 |
| 2 | 1 | 4 |
| 2 | 2 | 10 |
| 4 | 45 | 1 |

La última fila es la carga residual cero. Aun si
todos los compañeros de la tabla permanecieran
sin masa antes de ajustar el vacío y encontraran
un acoplamiento, quedarían \(16\cdot2+4=36\)
pesos de la capa primitiva sin compañero. El
argumento no depende de ignorar las direcciones
de calibre de los campos con valor de vacío.
Los posibles gauginos de las dos direcciones
rotas son neutros respecto a la Cartan que queda.
Para la parte cargada, las masas inducidas por
los valores de vacío conservan esa Cartan y no
pueden eliminar el exceso quiral. Es una cota,
no el espectro completo del vacío, y no prueba
que los pesos se parezcan a una generación del
Modelo Estándar.

**Reproducción:** PYTHONPATH=tests python -m unittest
test_mixed_six_a24_fi_branch. La prueba reutiliza
las trazas modulares originales, verifica signos
de FI, soporte, ausencia de cargas y el recuento
de pesos residuales con operaciones exactas.
