# Orden 6: el Yukawa del triplete sobrevive a gran área finita

**12 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** argumento de teoría conforme libre para un componente
físico, con comprobación simbólica de pesos y cubierta afín.
Hay un umbral de área finito por encima del que no se anula
al escalar juntas las tres áreas. No se calcula el umbral ni
se excluyen ceros intermedios. El valor tiende a cero al
descompactificar.

En la [fila II pura](MIXED-SIX-GEPNER-TRIPLET-YUKAWA.md)
se calculó un acoplamiento físico de tres estados con los
modos \(1/6,1/3,1/2\) antes de cambiar de descripción.
El [dual afín](MIXED-SIX-GEPNER-TRIPLET-AFFINE-DUAL.md)
y el [transporte de masas y fases](MIXED-SIX-GEPNER-TRIPLET-AFFINE-PHASE.md)
dejan seguir esos estados al crecer los toros. Para pasar de
masas a interacción no basta con ver que las patas sobreviven.
Aquí agrupamos todos los mapas que contribuyen por su acción.
La amplitud inicial no nula garantiza que al menos un grupo
no se cancela, y el primero de esos grupos domina a gran área.

## 1. Qué se mantiene fijo al escalar las áreas

Tomamos el punto exacto dual del triplete puro como \(t=1\).
Conservamos períodos, razones de áreas, campo \(B\), grupo afín
y elección de fases; multiplicamos toda la métrica por \(t\ge1\).
Las dos primeras áreas siguen iguales. Se transportan las
combinaciones de puntos fijos del componente original en
una base ortonormal de etiquetas geométricas y osciladores de
coordenada. Las etiquetas y las matrices discretas de proyección
no cambian con \(t\). No se vuelven a escoger combinaciones a
cada área. Una fase de la sección geométrica se arrastra desde
el punto inicial, incluido el cambio de cociclo si se usa la
redefinición anterior. No necesitamos sus valores individuales.

Los pesos y cargas parciales del triplete son los mismos que
los de la tabla del
[Yukawa de Hesse](MIXED-SIX-GEPNER-HESSE-YUKAWA.md)
en el par y el tercer toro. Se comprueba a partir de las
cubiertas del triplete: por ejemplo, en el tercero de \(B\)
la cubierta de longitud tres tiene \(m_L=m_R=2\), peso
\(4/18+1/9=1/3\) y carga \(2/3\) antes de reflejar
la derecha. El segundo toro de \(B\) es el vacío NS completo
antes del flujo derecho; ésa es la etiqueta que descarta la
distribución alternativa de la carga izquierda del par.

Con las mismas fases lineales que en aquella tabla, queda
un oscilador del mismo sentido complejo en cada pata del
par: pesos \(1/6,1/3,1/6\) en \(r,B,A\).
En el tercer toro hay tres cuantos idénticos \(1/6\) en \(A\)
y ninguno en las otras dos patas. La derecha tiene sólo
el suelo bosónico; el medio flujo cambia los fermiones,
no las derivadas bosónicas. Estos seis cuantos son de la
base **dual**, no seis nuevos modos exigidos en el modelo
original. En cada bloque, el giro continuo de las
fluctuaciones gaussianas homogéneas obliga a que se anule
la esperanza de un producto con una o más derivadas
cuánticas del mismo sentido y ninguna conjugada. Por
tanto todas las derivadas que quedan evalúan el mapa
clásico. En particular, los mapas constantes no contribuyen.
Usamos la separación habitual de una solución clásica y sus
fluctuaciones en el orbifold toroidal
([Dixon et al.](https://doi.org/10.1016/0550-3213(87)90676-6);
[Kobayashi et al.](https://arxiv.org/abs/1107.2137)).

## 2. La cubierta ve las traslaciones ligadas

Se toman las monodromías afines finitas de las tres
patas. \(B\) tiene dos conjugados y \(A\) nueve
en el grupo de orden 162; \(r\) se fija por el
producto. Las 18 ternas compatibles están en una
órbita de conjugación simultánea. Como representante se
puede usar \(B=(f_1^2;q=(1,0,2))\) y
\(A\) sin traslación, con la parte cuántica diagonal
\((2,2,2)\). El grupo generado por estas monodromías
tiene orden 54. La cubierta regular de la esfera
que deshace **toda** su acción, incluidas las
traslaciones de orden tres, tiene grado 54 y
género 10, por los índices locales \(6,3,6\).
La cubierta que sólo deshace las rotaciones no
tiene por qué hacer monovaluado el mapa al toro.

En la cubierta regular, un mapa clásico de acción
finita es armónico y se extiende por las ramificaciones.
Cada componente se da por una diferencial armónica con
períodos en el retículo del toro de llegada, más una
constante. Las condiciones afines de equivariancia
seleccionan un subconjunto de las clases enteras
de períodos. Para cada clase de períodos no hay una
familia continua de constantes: el giro de \(r\)
no tiene autovalor uno y su condición fija las posibles
constantes hasta un conjunto finito. La energía cinética
es una forma cuadrática positiva en la parte de períodos.
Por ello hay sólo finitos mapas debajo de cualquier
cota de energía, y su recuento en una bola de
energía crece como máximo polinómicamente.
Evaluar los modos locales da un polinomio de grado
finito en los períodos, no un factor que crezca
exponencialmente.

Además, las **derivadas** ven únicamente la parte
lineal de las monodromías. En el par se reduce
al problema de tres giros de \(1/3\) sobre la
esfera doble, y en el tercero al carácter primitivo
\(1/6\) de la cubierta de género dos. En ambos
casos se excluye el diferencial antiholomorfo del
carácter correspondiente, como se comprueba en
[las cubiertas lineales](MIXED-SIX-GEPNER-GEOMETRIC-THETA.md).
La derivada de una aplicación afín equivariante
desciende al cociente que suprime el núcleo de la
acción lineal en el bloque pertinente; la traslación
desaparece al derivar. Por tanto los mapas de la
cubierta regular son holomorfos **también** en el caso
afín. No necesitamos suponer que sus pendientes
tomen las mismas clases de red que en la fila I.

Un mapa que contribuya tiene las tres componentes
no constantes: el producto tiene derivadas en
el par y en el tercero, y las dos primeras
componentes se intercambian por una transformación
de la cubierta, de modo que tienen el mismo grado.
La tercera componente es invariante bajo el
núcleo de orden tres de la acción afín en el
tercer factor. Asimismo, dentro del subgrupo que
no intercambia el par, cada uno de los dos
primeros factores tiene núcleo de orden tres.
Así cada grado \(d_i\) es un entero positivo
múltiplo de tres. En la convención de la fórmula
toroidal \(e^{2\pi i\rho'}\) para un mapa de grado uno,
la acción real en unidades de \(t=1\) satisface
\[
  S=\frac{2\pi}{54}
     \left[d_1\mathcal A_{\rm par}
          +d_2\mathcal A_{\rm par}
          +d_3\mathcal A_3\right]
    \ \ge\ \frac{2\pi}{18}(2\mathcal A_{\rm par}+\mathcal A_3)>0 .
\]
Aquí \(\mathcal A_i=\Im\rho'_i\) son las áreas iniciales
en esa convención. Es una cota por debajo, no una
identificación de la primera acción que sobrevive a
todas las fases.

## 3. El primer término total no nulo domina

El mapa clásico no cambia al multiplicar la métrica,
y su peso es \(e^{-tS}\) por una fase de \(B\) fija.
Al separar las fluctuaciones, su problema homogéneo
depende sólo de las monodromías lineales. Restar un
mapa clásico no cambia ese determinante ni los
factores fermiónicos, de espín o de calibre. Las
ternas son conjugadas; en la base de puntos fijos el
problema homogéneo es el mismo en cada una. Al pasar
a coordenadas ortonormales se extrae \(\sqrt t\)
por cada derivada normalizada; posibles potencias
comunes de normalización de vacío y volumen no
distinguen puntos fijos ni pendientes. Equivalentemente,
reescalar la fluctuación por \(\sqrt t\) devuelve la
acción cuadrática inicial. No aparece un exponente
adicional dependiente de la pendiente en el
determinante. Las combinaciones de las ondas, los
cociclos, las fases de \(B\) y los valores locales
de los seis modos se agrupan en coeficientes fijos.
Así, aparte de un prefactor común no nulo y a lo
sumo de potencia en \(t\), el Yukawa de árbol tiene
la forma
\[
                        W(t)/\mathcal N(t)
                       =\sum_S a_S e^{-tS}.
\]
La suma converge absolutamente para \(t>0\) por la
cota de crecimiento anterior. Se agrupan **todos**
los mapas de una acción \(S\) antes de aplicar el
argumento: muchos \(a_S\) pueden ser cero por
interferencia. La equivalencia de marcos y el
cálculo original de la fila II dan \(W(1)\ne0\)
para la combinación marcada que hemos transportado.
En consecuencia algún \(a_S\ne0\), y existe
un mínimo \(S_*>0\) de ese conjunto, sin
acumulación finita de acciones.

Multiplicar por \(e^{tS_*}\) deja \(a_{S_*}\) más
una cola que tiende a cero. La serie absoluta
evaluada a \(t=1\) domina la cola para \(t\ge1\);
cada término con \(S>S_*\) desaparece en el
límite. Por tanto **para todo \(t\) suficientemente
grande y finito**, el Yukawa marcado es no nulo,
aunque decrece exponencialmente, salvo potencias
de área. No se calcula \(a_{S_*}\), \(S_*\) ni
el punto a partir del que domina. Tampoco se
dice que el acoplamiento siga distinto de cero
en todo el tramo intermedio, ni que haya un
acoplamiento 4D finito al descompactificar.

Esto responde afirmativamente para la existencia de
la interacción a gran volumen finito en **esta**
compactificación convencional. No demuestra que
otros levantamientos tengan ese límite, ni deduce
una regla física que seleccione cuatro dimensiones.

**Comprobación reproducible:** PYTHONPATH=tests python -m unittest
test_mixed_six_gepner_triplet_large_area. El código verifica niveles,
órbitas y cubierta de la cuenta; no aproxima el Yukawa por una
suma truncada.
