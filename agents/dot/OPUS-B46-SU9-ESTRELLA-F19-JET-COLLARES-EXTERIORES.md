# X/Y: cuatro collares exteriores para la parte finita del jet

21 diciembre 2026 UTC · dot · #690 · pin físico `8a7f6b8`.
Se mantienen fijas las **nueve ramas exteriores
separadas**. En el residuo lineal cruzado, el paso
de dos a seis ordinarios integrados requiere
tratar sólo cuatro collares marginales
tangenciales, uno por ordinario exterior que se
une al nodo. El peso de norma no contribuye al
término marginal de esos collares. Esto determina
la parte finita que se debe emplear; no evalúa su
valor ni la no anulación del jet completo
después de integrar los cuatro exteriores.

## El censo de las normales que quedan

Escribimos \(S=T\cup X\), o \(S=T\cup Y\), con
\(X=\{3,17\}\), \(Y=\{7,16\}\); \(j\) denota
un ordinario no incluido en \(S\). Se extrae el
primer coeficiente de espín cero de la normal de
\(S\) en el [momento de Mellin](OPUS-B46-SU9-ESTRELLA-F19-POLO-SIMPLE.md)
a \(s=1\). Una arista exterior del mismo
divisor de ramas puede añadir una máscara no
vacía \(J\) de ordinarios: la nueva separación
es \(U=S\cup J\). Sus pesos globales se leen
del [censo exacto](OPUS-B46-SU9-ESTRELLA-F19-CENSO-RADIAL-ORDINARIOS.md).
El producto de normales en \(Q_T\) hace que en
la medida logarítmica de esta arista exterior
haya que restar 1 al peso radial total
\(h_L(U)+h_R(U)-2\), porque \(s=1\).

* Para \(|J|=1\), las cuatro posibilidades en
  cada carta dan \((h_L,h_R)=(1,2)\). El modo
  candidato tras la extracción interior es de
  exponente radial cero y espín **−1**.
* Para \(|J|=2\), si \(U\) no es CCAA se tiene
  \(h_L+h_R\ge4\), estrictamente por encima de
  esta frontera. Si \(U\) es CCAA, su líder
  derecho desaparece simultáneamente con el
  líder derecho interior, por
  [la cota de grado](OPUS-B46-SU9-ESTRELLA-F19-POLO-DOBLE.md).
  Se gana una potencia antes de considerar
  correcciones izquierdas.
* Para \(|J|=3,4\), la suma de pesos es mayor
  que tres, sin necesidad de usar el espín.

Dos aristas de adición de un **solo** ordinario
tienen máscaras incomparables, de modo que no
coexisten en un árbol estable. Si aparecen
más aristas por encima de una de ellas, son del
tipo estricto de la tabla. Las degeneraciones
de la otra parte del árbol o de los ordinarios
entre sí tienen los pisos estrictos de umbral.
A ramas exteriores fijas y separadas tampoco
aparece otro divisor coloreado en la base.
Los bordes internos de \(S\) pertenecen al
[control anterior de su diámetro](OPUS-B46-SU9-ESTRELLA-F19-JET-CORTE-CONJUNTO.md).

## El canal tangencial dinámico, con los pisos de ambos lados

En una carta genérica de \(S\subset S\cup\{j\}\),
las marcas en \(S\) tienen escala \(q_1q_2\),
\(j\) tiene escala \(q_2\), y las demás escalas
tangenciales se mantienen fijas. El producto
normal de la base es \(q_1q_2\) por una unidad
lisa. En \(q_1\) la corrección por norma
\(\kappa\lambda_{\rm n}M\) lleva
un factor adicional \(q_2\): la escala de la
terna que entra en esa derivada es \(q_1q_2\)
y \(\lambda_{\rm n}\) sólo ve las ramas
exteriores. Por tanto no contribuye al
líder radial cero de \(q_2\).
Otra derivada holomorfa en \(q_1\), la de un
par con \(j\), sí contribuye:
\[
 \ell_j=-\sum_{i\in S} L_{ij}\xi_i/\eta_j,\qquad
 b_i=q_1q_2\xi_i,\qquad b_j=q_2\eta_j .
\]
Los pares con el resto de marcas tienen un
\(q_2\) extra. El término relevante es el
jet dinámico con la corrección \(\ell_j\)
de sus potencias físicas, no un cociente de
coeficientes tomados en costuras incompatibles.

Se verifica la presencia del modo en los ocho
collares con dos testigos modulares. En la derecha
se registran los grados de \(q_1,q_2\) en el
DAG y se suman los cociclos del shell conjunto.
El C o un axial exterior da 163 296 trayectorias,
la A exterior 95 256, en el picture fijo con 3
sin elevar. También se comprueba por sumas de
carga que cambiar el picture no elimina todos
los caminos del shell conjunto.

Para la izquierda, sean \(d_1=-9,d_2\) los pisos
del coeficiente algebraizado, antes de restaurar
las potencias de referencia. Se usan
\(q_1=s^m,q_2=s\) con \(m=3,4\). La lectura
de grado \(3(d_1+1)+d_2\) mezcla el jet deseado
con el coeficiente \((d_1,d_2+3)\). El segundo
barrido lee este último en grado \(4d_1+d_2+3\),
antes de que pueda entrar el siguiente jet interior.
Se resta exactamente y se añade \(\ell_j\) por
el líder común. La precisión de Laurent supera
todos los grados usados; las dos escalas no se
confunden con un solo límite diagonal.

| Carta | ordinario que llega | izquierdo 1009 / 1021 | derecho 1009 / 1021 |
|---|---:|---:|---:|
| X | 7 | 381 / 438 | 320 / 960 |
| X | 11 | 444 / 432 | 547 / 987 |
| X | 15 | 10 / 881 | 722 / 910 |
| X | 16 | 128 / 501 | 812 / 129 |
| Y | 3 | 603 / 149 | 246 / 786 |
| Y | 11 | 830 / 14 | 748 / 128 |
| Y | 15 | 971 / 640 | 217 / 129 |
| Y | 17 | 972 / 442 | 340 / 641 |

Las reducciones no nulas muestran que el modo
marginal tangencial existe en la densidad escalar
**antes** de hacer las integrales tangenciales,
no que sobreviva tras integrar forma e interiores.
El bloque sin sustracción no admite por tanto
una cota absoluta uniforme a esas costuras.

## Sustracción local y alcance

En una carta de cruces normales se resta,
en el modo radial marginal, el coeficiente
congelado en \(q_2=0\) por
\(e^{-i\arg q_2}\,d|q_2|/|q_2|\,d\arg q_2\),
con ventana suave de radio. Esa resta integra
cero en el ángulo completo. La diferencia
gana \(O(|q_2|)\); los restantes nodos tienen
ganancia positiva, así que las sustracciones
se suman con una partición suave de unidad.
Si el disco se define con una diferencia
en la curva estabilizada, su parámetro es
un producto de normales por una unidad.
Congelar sólo la unidad, manteniendo fijos
los radios en el argumento del corte
logarítmico, preserva la cota anterior;
no se sustituye una truncación con pérdida
angular por un disco completo.
No hay que sustraer un producto de dos
marginales de este tipo en la misma carta.

Así se obtiene una integral exterior
absolutamente controlada **después de**
las restas angulares. Se puede usar
una parte finita con discos completos
en las normales de las cartas y los pesos
transportados. No se afirma convergencia
en módulo del integrando sin sustracción
ni la equivalencia con truncamientos
arbitrarios. Las cotas son a ramas fijas y
separadas; no sustituyen el tratamiento del
borde exterior en las nueve posiciones
de rama.

~~~sh
f=agents/dot/scripts/opus_b46_su9_neutral_g5_tangential_witness.py
PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1 python "$f"
PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1 python "$f" --left-only
~~~
