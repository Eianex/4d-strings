# B46 SU9: borde comparable de la terna desnuda en W18

#690 · pin físico `8a7f6b8`. Extiende el cálculo con
[dos A](OPUS-B46-SU9-ESTRELLA-F19-DOBLE-A-ANGULAR.md)
al resto de los soportes del
[censo angular](OPUS-B46-SU9-ESTRELLA-F19-REGIONES-MODO-ANGULAR.md).
No se calcula la suma W18. Se elimina el logaritmo de
solapamiento con la terna desnuda en un borde concreto.

## Convenciones y pisos

Sea \(T=(0,2,5)\), \(C=(3,7,11,15)\), \(A=(16,17)\).
Escribimos \(S=T\cup U\), con \(m=|U|=2\) o 4.
Se consideran todos los 15 pares y el único soporte de
cuatro ordinarios a este orden, \(U=(3,7,16,17)\).
A la derecha todos tienen \(h_R(S)=3/2\).
A la izquierda, \(h_L(S)=3/2\), salvo los dos pares
cruzados \((3,17),(7,16)\), con \(h_L(S)=1/2\).
Se usa el mismo bloque quiral derecho y los pisos
adaptados del censo (dos Ramond fijos).

La comprobación exacta de momentos, sectores y
monodromía en el pin da lo siguiente para **todos** los
pares pertinentes:

* Rama–rama: \(h_R=7/6\).
* Rama–ordinario \(i\): \(h_R=2-\lambda_i\), con
  \(\lambda_C=5/6\), \(\lambda_A=1/2\).
* Ordinario–ordinario: \(h_R=2\), sin polo.
* \(T+i\): \((h_L,h_R)=(1,2)\) para los seis ordinarios.

## Una potencia de mejora por grado

Se quita del líder derecho de \(S\)
\[
\prod_{j<k\in T}(b_j-b_k)^{-5/6}
\prod_{i\in U,\,j\in T}(a_i-b_j)^{-\lambda_i}.
\]
Resta un polinomio homogéneo \(P\) de grado
\[
D=h_R(S)-|S|+5/2+3\sum_i\lambda_i
  =1-m+3\sum_i\lambda_i .
\]
En efecto, la suma bosonizada finita tiene potencias
con la misma monodromía en cada diagonal; después
de quitar los factores escritos es racional y todos
sus divisores de polos posibles ya fueron excluidos
por los pisos. La homogeneidad es la del líder,
sin necesidad de reconstruir sus coeficientes.

Si \(J\) es un subconjunto propio no vacío de \(U\),
mandamos sus coordenadas a escala \(R\) y conservamos
\(Q=T\cup(U\setminus J)\) fijo. Por homogeneidad se
puede leer como contracción de \(Q\) a escala \(1/R\).
El crecimiento máximo del líder derecho antes de
quitar factores es \(R^{h_R(S)-h_R(Q)-|J|}\).
Cada factor asociado a \(i\in J\) aporta
\(R^{-3\lambda_i}\). Así que cada monomio satisface
\[
\sum_{i\in J}\deg_{a_i}
\le h_R(S)-h_R(Q)-|J|+3\sum_{i\in J}\lambda_i .
\]
La cota aplica grado por grado: los coeficientes de
la potencia máxima de \(R\) son polinomios en las
direcciones independientes y no pueden ocultar un
monomio dominante no nulo.

Basta usar \(J=U\setminus\{i\}\) para cada \(i\).
Sumando las \(m\) desigualdades y recordando
\(h_R(T+i)=2\), se obtiene
\[
\deg_U P\le
\left\lfloor 3\sum_{i\in U}\lambda_i-m-
              \frac{m}{2(m-1)}\right\rfloor
= D-2\quad(m=2,4).
\]
En particular para \(AA,AC,CC\) los grados \(D\)
son 2, 3, 4 y los máximos ordinarios permitidos
son 0, 1, 2; para \(CCAA\) son 5 y a lo sumo 3.
El script comprueba también todas las restricciones
de subconjuntos propios, no sólo las necesarias
para esta demostración.

Con un punto de \(T\) como origen y \(T\) contraído
a escala interna \(p\), hay al menos dos potencias
de diferencias de ramas en \(P\). Frente al prefactor
\(p^{-5/2}\), el líder derecho de \(S\) es como mucho
\(p^{-1/2}\), no el líder derecho \(p^{-3/2}\) de \(T\).
Por tanto el coeficiente conjunto derecho de los
dos líderes es **cero**. Esta afirmación se refiere
a ordinarios comparables entre sí, separados entre
ellos y del nodo en la carta reescalada, y a forma
interna de \(T\) no degenerada.

## Consecuencia en la otra lectura del borde

Equivalentemente, en el coeficiente de \(T\) desnuda,
al acercar \(U\) conjuntamente a escala ordinaria \(r\),
la contribución equivalente
a \(h_R(S)=3/2\) ha desaparecido: el primer peso
derecho posible es \(5/2\) (la separación es entera
por monodromía). Se pueden intercambiar estas
lecturas en la carta de dos escalas: se extraen
las potencias fraccionarias de los dos nodos y el
cociente racional tiene una expansión ordinaria en
cada escala, fuera de las subdiagonales normalizadas.

La densidad, antes del jacobiano de los \(m\)
ordinarios, tiene exponente mínimo
\(h_L(S)+h_R^{\rm eff}(S)-3-2m\).
Con el jacobiano radial da \(O(1)dr\) o mejor si
\(h_L(S)=3/2\). Esto cierra absolutamente el borde
comparable para los 13 pares no cruzados y el
soporte de cuatro ordinarios. En el caso cruzado,
el candidato \(dr/r\) de pesos \((1/2,5/2)\) tiene
espín relativo \(-2\). Su integral es cero en la
rotación **completa** del grupo de ordinarios sobre
un collar invariante bajo dicha rotación; un mero
semigiro no lo elimina. Los sucesores integrables
y el jet escalar no tienen ese logaritmo.
La estimación es uniforme en compactos de la
forma y de las razones ordinarias indicadas.

## Refuerzo: el soporte de cuatro ordinarios

Los cuatro subconjuntos que se obtienen quitando un
solo ordinario de (CCAA) tienen pesos ((1,2)).
Aplicar la desigualdad a cada escape individual da
cotas de grado ((1,1,0,0)), en el orden ((3,7,16,17)).
Por tanto el numerador derecho es a lo sumo bilineal
en los dos C e independiente de los dos A. La
mejora real frente al líder de (T) es de al menos
**dos** potencias: (D-deg_U Pge3), de manera
que (h_R^{
m eff}(S)ge7/2) en la lectura inversa.

También para cada (J) de tamaño 2 o 3, la suma
de las cotas individuales es **una unidad menor**
que la cota del escape conjunto. Para (|J|=2),
(Q) tiene (h_R=3/2); para (|J|=3), tiene
(h_R=2). En ambos casos desaparece el coeficiente
conjunto de los líderes de (Q) y (S) en la
esquina comparable de (J). Esto no asegura
convergencia absoluta de cada término sucesor en
todos los bordes. Para (|J|=1) la cota no mejora:
el coeficiente con ambos pisos tendría exponente
radial (dr/r), pero espín de escape de módulo
uno por ((1,2)) frente a ((3/2,3/2)).
No sobrevive la media circular de ese término
en una carta de collar rotacional.

Esto no empareja escapes separados ni controla
paredes donde dos ordinarios se acercan entre sí.
Tampoco prueba que los restantes líderes
sean no nulos después de integrar ordinarios y
exteriores. Queda por combinar las regiones y controlar sus
transiciones fuera de los límites comparables
calculados aquí.

## Reproducción

```sh
PYTHONPATH=<pin>/src:<pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 \
  python agents/dot/scripts/opus_b46_su9_neutral_g5_comparable.py
```
