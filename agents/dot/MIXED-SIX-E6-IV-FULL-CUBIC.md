# El IV sin desplazamiento visible sí tiene un cúbico 6–3–2

**Estado.** Cálculo de corrientes de red, proyección cíclica exacta
y correlador libre no nulo para tres estados físicos sin masa,
en el IV con \(h=0\) en el \(E_6\) visible. El caso con
desplazamiento no trivial sigue descartado para este canal.
No es una derivación de cuatro dimensiones ni reproduce el
sector visible del candidato quiral desplazado.

## 1. Convertir en desplazamiento ambos lados bosónicos

El [censo izquierdo](MIXED-SIX-E6-IV-SHIFT-CENSUS.md) dejaba
432 ternas después de imponer el pegado puramente izquierdo.
Ahora conjugamos también los **bosones derechos**, cuyo
sistema de raíces puro es \(A_2\oplus D_4\). Sus acciones son
Coxeter, así que los modos cero de raíz permiten reemplazarlas
por \(\rho_{A_2}/3,\rho_{D_4}/6\) (el inverso se elige con el
mismo criterio, según el signo de la métrica derecha).
Esto actúa sobre los módulos pegados, no rompe la red. Una
diferencia de elevación sobre la parte móvil se elimina por
carácter como en la [conjugación izquierda anterior](MIXED-SIX-E6-HIDDEN-CARTAN.md);
las fases sobre el \(E_6\) fijo no se cambian. No se conjugan
los fermiones RNS. Se transporta el supercorriente derecho
con la misma conjugación bosónica: no se reclama que esos
modos cero sean simetrías del supercorriente **original**.
La descripción con bosones, fermiones bosonizados y fantasmas
es el método de la [red covariante](https://doi.org/10.1016/0550-3213(88)90212-X),
§3.

Escribo \(T=(t_L,t_R)\) y \(v=(1/6,1/3,-1/2)\) para
los desplazamientos bosónicos y fermiónico interno,
respectivamente. El signo del desplazamiento a la derecha
se toma para que \(P\in\Gamma+kT\) y el producto de Narain
sea \(p_L\cdot t_L-p_R\cdot t_R\). El sector \(g^k\) se lee en
esta orientación, o el inverso si se define la monodromía
con signo opuesto. Con los signos coherentes,
\[
t_L^2=5/3,\quad t_R^2=11/18,\quad v^2=7/18,\quad
\Delta=t_L^2-t_R^2-v^2=2/3.
\]
\(6T\) está en la red de raíces y \(6v\) está en la red de
raíces fermiónica. La condición \(6\Delta/2\in\mathbb Z\)
vale (da 2). En la red covariante, la proyección cíclica
completa sobre el vértice de carga fermiónica interna \(q_H\)
es
\[
  p_L\cdot t_L-p_R\cdot t_R-q_H\cdot v - k\Delta/2=0\bmod1 .
\]
Es la condición de un orbifold de desplazamiento: si se usa
el vector previo al desplazamiento, la corrección pasa a
ser \(+k\Delta/2\). Se obtiene de la fase de vacío y el
cierre aditivo de operadores proyectados; véanse
[Israel, Melnikov y Proto, §3.1, ecs. (3.10)–(3.21)](https://arxiv.org/html/2502.18453v3#S3.SS1)
para la proyección en la red y la referencia de red covariante
para incluir RNS y fantasmas. Aquí no se multiplica esa fase
por un carácter de punto fijo adicional: una vez conjugados
ambos lados, cada carga completa etiqueta un único vacío de
Fock.

## 2. Cargas completas, pegado y estados físicos

Los tres generadores de pegado materia izquierda–derecha
se pueden tomar con emparejamientos del plano quitado
\((3,0),(0,3),(2,0)\). Los dos primeros proyectan al
\(D_4\) izquierdo como \((5,6,4,3)/2,(4,6,5,3)/2\);
el tercero tiene proyección \(D_4\) nula y añade
\(-\omega_1\) en cada una de las copias 2 y 3 de \(E_6\).
Las imágenes derechas son las evaluaciones de la aplicación
de pegado del plano en esos tres pares: tienen órdenes
\(2,2,3\) y cubren las 12 clases del discriminante derecho.
Se permite además el pegado puramente izquierdo
\((0,1,1,2)\). El código compara las clases de
\(P-kT\) en ambos lados, no sólo los pesos y las fases.

En las coordenadas \(z_i=6(p,\alpha_i)\) de cada copia,
una terna de ejemplo es:

| Pata | \(D_4\) izq. | \(E_6(A_5A_1)\) izq. | \(E_6(3A_2)\) izq. | \(A_2\) der. | \(D_4\) der. |
|---|---|---|---|---|---|
| \(g\) | (1,−5,1,1) | (−5,−3,1,1,1,1) | (−4,−4,2,0,2,2) | (−4,2) | (1,1,1,1) |
| \(g^2\) | (2,−4,2,2) | (2,6,2,−4,2,−4) | (4,4,−2,0,−2,−2) | (4,−2) | (2,−4,2,2) |
| \(g^3\) | (−3,9,−3,−3) | (3,−3,−3,3,−3,3) | (0,0,0,0,0,0) | (0,0) | (−3,3,−3,−3) |

Las tres cargas del \(E_6\) visible son cero. Elijo las cargas
RNS internas
\[
 q_1=(-1/3,-1/6,0),\qquad q_2=(-1/6,1/6,-1/2),\qquad
 q_3=(1/2,0,1/2).
\]
Son dos Ramond de la misma quiralidad espacio-temporal y un
NS, respectivamente. Sus cargas previas al flujo \(kv\)
son \((-1/2,-1/2,1/2)\) en ambos Ramond y \((0,-1,2)\)
en NS; esta última tiene paridad vectorial impar. Los dos
campos de espín espacio-temporales se eligen como
componentes opuestas del mismo Weyl, con el mismo GSO.
Los pesos internos derechos totales son \(3/8,3/8,1/2\) y
los izquierdos \(1,1,1\). Los Ramond saturan el peso mínimo
\(c_{\rm int}/24\); el cero del supercorriente interno los
aniquila por unitaridad. El NS tampoco puede ser llevado
por un modo positivo del supercorriente a un peso interno
cero, ausente en ese sector. Así se obtienen vértices sin
masa una vez impuestas las ecuaciones cinemáticas usuales.

El ejemplo tiene las tres fases de proyección triviales
y carga total cero en **todos** los bosones y en los tres
\(H\) internos. El censo exacto reproduce 432 ternas neutras
con estas polarizaciones y fases, una por cada una de
las ternas anteriores. Como contraste independiente, evaluar
el [proyector de trazas de Opus](https://github.com/Eianex/4d-strings/blob/905fd366fc0fdac9dc79c84ed641e8f58e4ff165/src/strings4d/niemeier_e6_shift.py)
en \(h=0\) da también 432 ternas de cargas y momentos \(H\)
permitidas. Ese conteo por sí solo no evaluaba el correlador.

## 3. Por qué el correlador no se anula

En la red completamente desplazada, los vértices se expresan
por exponenciales, no por una suma de etiquetas de punto
fijo. Su bloque en la esfera es el producto de potencias
determinado por los productos de cargas de los exponentes.
Por neutralidad está presente, y su coeficiente de cociclo
es de módulo uno en una normalización de vértices de red.
No queda una suma de fases de pegado capaz de anular ese
elemento: el pegado ya se verificó como pertenencia a la red
desplazada. La contracción de espinores Weyl es no nula para
momento complejo en la cinemática de tres partículas, y las
imágenes \((-1/2,-1/2,-1)\) saturan la carga de fantasma de
la esfera. Esto certifica un **cúbico no nulo**, no sólo la
posibilidad impuesta por las reglas de selección. No se
calcula la normalización física del Yukawa.

Al deshacer la conjugación, en el ejemplo los excesos del
lado izquierdo son \(1/6\) en \(D_4\), \(1/3\) en \(A_5A_1\)
y \(1/2\) en \(D_4\), como distribuciones de energía por
bloque. En particular \(1/3\) en \(A_5A_1\) no queda aislado
como oscilador por el peso: el dual de su red fija admite ese
peso. [Corrección](MIXED-SIX-E6-CENTRAL-THREE-CUSP-YUKAWA.md).
La existencia del acoplamiento no depende de esta interpretación.

[Pegado derecho y control de fibras](../../tests/test_mixed_six_e6_iv_right_glue.py);
[proyección y terna explícita](../../tests/test_mixed_six_e6_iv_full_shift.py).
Veintiocho pruebas locales relacionadas.
