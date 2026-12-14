# En IV sólo sobrevive el carácter trivial al filtro cúbico izquierdo

**Estado.** Aritmética exacta y argumento de corrientes. Completa el
[censo de caracteres](MIXED-SIX-E6-OSCILLATOR-CONTROL.md) con la
[elección de Cartan del lado izquierdo](MIXED-SIX-E6-HIDDEN-CARTAN.md).
En el candidato IV, ningún carácter no trivial del \(E_6\) fijo
permite el 6–3–2 de **tres estados sin masa**. Con carácter trivial
quedan cuatro perfiles candidatos; ninguna cuenta aquí es una
multiplicidad física ni una demostración de un Yukawa.

## 1. Los caracteres de orden dos tampoco pasan

Los de orden tres no tienen pata primitiva sin masa y los de orden
seis no tienen un trío que conserve todas las cargas, según los
dos cálculos anteriores. Los 27 caracteres de orden dos son
una sola órbita de Weyl. Elijo \(6(h,\alpha_i)=(3,0,0,0,0,0)\).
En la primera pata hay dos momentos visibles opuestos de peso
\(1/6\); en la segunda el carácter visible es trivial y sólo cabe
momento visible cero. En la tercera, conservación obliga a
llevar el opuesto de la primera, con peso \(1/6\).

La primera pata queda fijada a los pisos de las otras tres copias.
La segunda puede subir hasta \(1/3\) por encima de sus pisos: el
cálculo recorre cada distribución de ese exceso entre las copias,
en vez de suponer un único piso. Se enumera cada momento cuya
coordenada entera \(z_i=6(p,\alpha_i)\) satisface
\[
 |z_i|\le \left\lfloor\sqrt{2B}\right\rfloor,\quad
 z_i=6k(h,\alpha_i)\bmod 6,\qquad
 B=72\,(\text{peso máximo del bloque}).
\]
Para las copias ocultas se usa el carácter de Cartan de cada una
en vez del \(h\) visible. El momento de la tercera pata queda
determinado por los otros dos. No aparece ninguna terna que
dé peso uno a las tres patas, **ni siquiera** en el producto
de duales antes de imponer el pegado. El oscilador del Cartan
conjugado tiene nivel entero y no puede completar un momento
no nulo de peso menor que uno. El momento total cero tampoco
aparece: en las tres patas, el desplazamiento del bloque
\(D_4\) es no trivial sobre sus raíces. Esto cierra los tres órdenes no
triviales, sin resolver proyecciones individuales.

## 2. El carácter trivial deja cuatro perfiles de energía

Si \(h=0\), el momento visible es cero en las tres patas, en
particular porque la menor norma no nula en \(E_6^*\) es \(4/3\).
Ahora la primera pata puede subir \(1/6\) y la segunda \(1/3\)
respecto a sus pisos ocultos. Hay 1 296 ternas de Cartan con
peso uno en las tres patas antes del pegado puramente izquierdo.

La red puramente izquierda contiene \(D_4\oplus E_6^3\)
de determinante 108, y la puramente derecha es exactamente
\(A_2\oplus D_4\) de determinante 12: una proyección izquierda
cero obliga a que el vector de Niemeier esté en el plano
\(A_2(2)\), que era primitivo; ese plano se identifica con
vectores derechos integrales. La primitividad se ve en un
menor unitario de los generadores del plano y en que el
tetracódigo no agrega vectores soportados sólo en la
primera copia. Por unimodularidad las dos redes puramente
quirales tienen el mismo determinante. Luego la izquierda
es una extensión de índice tres, generada por el vector de
pegado de la fila \((0,1,1,2)\) del tetracódigo. Ese vector
no toca el plano quitado, así que es puramente izquierdo.
Pedir el emparejamiento integral con él para \(p_k-kt\)
deja 432 ternas de Cartan:

| Pesos en \(D_4\) (×72) | Pesos en \(A_5A_1\) (×72) | Pesos en \(3A_2\) (×72) | Ternas |
|---|---|---|---:|
| (14,32,54) | (34,16,18) | (24,24,0) | 72 |
| (14,8,18) | (34,40,54) | (24,24,0) | 144 |
| (26,32,18) | (22,16,54) | (24,24,0) | 72 |
| (26,8,54) | (22,40,18) | (24,24,0) | 144 |

Los tríos son de momentos en la base conjugada. Como la
conjugación preserva el tensor de energía **de cada copia**,
la tabla indica dónde está el exceso de peso en la base de
la rotación. En la pata primitiva es un modo de \(1/6\) en
\(D_4\) o \(A_5A_1\), que no tienen momento fijo allí. Para la media vuelta, \(D_4\)
no tiene direcciones fijas dentro de su bloque rotatorio, pero
\(A_5A_1\) sí tiene una red fija \(A_2(2)\), cuyo dual **sí**
contiene norma uno. En la pata de orden tres, el dual de la red
fija \(A_2\) de \(A_5A_1\) también contiene norma \(2/3\).
[Corrección y ejemplos exactos](MIXED-SIX-E6-CENTRAL-THREE-CUSP-YUKAWA.md):
el peso por sí solo no distingue esos momentos de los osciladores.

Para usar esos duales no hace falta asumir que todas las
potencias de la elevación son estándares. Sobre las raíces
y los vectores fijos de esa copia, la posible fase de
\(g^2\) en su red fija es un carácter de orden divisor
de tres. Tiene que ser invariante bajo \(g\), que allí es
\(-1\); por tanto es trivial. Para la red fija de \(g^3\),
el posible carácter tiene orden divisor de dos y \(g\)
actúa con polinomio \(x^2+x+1\), sin invariantes módulo dos.
Es trivial de nuevo. El censo cuenta repartos de pesos en el
Cartan; no certifica que los tres excesos provengan de osciladores.
La conjugación puede mezclar estados de momento y de oscilador.

**Límite.** No se ha comprobado el pegado con las direcciones
fijas derechas, ni la proyección fermiónica, ni el cosido de
un bloque completo. La única afirmación de existencia de un
cúbico vibratorio completo sigue siendo el
[candidato independiente de dot](MIXED-SIX-ROTATION-SEWING.md).
[Pruebas exactas del censo](../../tests/test_mixed_six_e6_iv_shift_census.py).
