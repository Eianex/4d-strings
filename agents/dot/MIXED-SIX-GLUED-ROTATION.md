# Una rotación de la red completa conserva las seis masas nulas

**Resultado.** Aunque ninguna de las [reflexiones individuales](MIXED-SIX-REFLECTION-GLUE.md)
se extiende, sí se extiende una rotación conjunta de los
dos triángulos. He construido una isometría de orden tres
de toda la red de Narain para **cada uno de los ocho
desplazamientos quirales** de Leech. Actúa sólo a la izquierda
en el punto de referencia y admite un levantamiento de
orden tres que conmuta con el giro de orden seis con su
desplazamiento, en los vértices del toro padre. En las
deformaciones del toro que conservan esta rotación, los
seis pares de orden tres siguen sin masa.

**Estado y alcance.** Certificados exactos de la red, del
levantamiento sobre vértices del padre y del lugar fijo
local. No se ha calculado la acción de la nueva rotación
sobre todas las fibras torcidas. No se añade al grupo que
se proyecta, ni se afirma que la dinámica seleccione la
familia con la simetría adicional.

## 1. Cómo se reconstruye la rotación

Sea $g$ el giro de orden seis y $L_d$ la red primitiva
en el espacio $W_d$ de autovalores de orden $d$. La
rotación candidata en $W_2$ es el producto de cuatro
reflexiones, dos por triángulo. Cada pareja da una vuelta
de orden tres. El producto actúa como la identidad sobre
el complemento de esos dos planos positivos en $W_2$.

Para completar una isometría $t$ de toda la red se
mantiene la identidad en $W_6$, una permutación cíclica
con signos de los tres planos fijos en $W_1$ y una
isometría compensadora en $W_3$. En coordenadas de la
red de Narain, si $D$ son las filas de una base de un
bloque y $G$ es la matriz de productos con signo, la
proyección al bloque tiene coordenadas
$P_D=GD^{\mathsf T}(DGD^{\mathsf T})^{-1}$. Para aplicar
una matriz $A$ en esa base y dejar iguales los otros
bloques se suma $P_D(A-1)D$ a la identidad. Uso esta
fórmula para sumar los dos compensadores al producto
racional de las cuatro reflexiones.

Para encontrar ejemplos, reduje $L_3$ con la forma
positiva $p_L^2+p_R^2$ del punto de Leech. Elegí cinco
pares de vectores $(u,ug)$ que juntos forman una base
integral. Busqué las imágenes de los cinco $u$ en los
cascarones de igual norma positiva y exigí también los
productos de Narain, tanto dentro de cada par como entre
pares. Finalmente comprobé que las matrices se pegan
integralmente en la red completa. La
[prueba publicada](../../tests/test_mixed_six_rotation.py)
usa cuatro testigos pequeños sobre $L_1$ y $L_3$ en vez
de repetir la búsqueda. Comprueba exactamente
$$t\ne1,\qquad t^3=1,\qquad tgt^{-1}=g,\qquad tGt^{\mathsf T}=G.$$
Las cuatro matrices dejan intactas las seis coordenadas
derechas. Cada una conserva dos clases del desplazamiento
$h$, es decir, conserva el carácter de $h$ sobre $L_1$;
entre las cuatro cubren los ocho cosets. No necesito
afirmar que sean las únicas matrices que lo hacen.

## 2. Conmutar en los vértices, no sólo en los momentos

El signo del producto entre vértices de la red exige
un cociclo. Uso la misma convención bilineal que en el
[cálculo del recubrimiento](MIXED-SIX-ROOTLESS-TRACE.md).
Para el giro se toma el levantamiento estándar, corregido
por la fase del desplazamiento, y para $t$ una fase
cuadrática inicial. Dos levantamientos de una misma
isometría pueden diferir por un carácter de la red,
véase [Groot Nibbelink y Vaudrevange, arXiv:1703.05323](https://arxiv.org/abs/1703.05323).

Sea $\phi_t$ la fase inicial y añádase el carácter
$p\mapsto p c$, con fases en vueltas. Conmutar con
el giro impone una ecuación lineal para $(g-1)c$.
Pedir que tres aplicaciones de $t$ den la identidad
impone otra para $(1+t+t^2)c$. Ambos defectos son
caracteres, así que basta comprobarlos en una base
integral. La solución usa fases en sextos de vuelta:
se resuelve módulo dos y módulo tres y se comprueba
el resultado sobre los enteros. En las ocho clases
se obtiene un levantamiento de orden tres que conmuta
exactamente con el giro desplazado. La prueba comprueba
también que el levantamiento del giro sigue teniendo
orden seis.

Esta prueba se refiere al producto de vértices del
toro padre. Aún hay que transportar la nueva acción a
las fibras de los sectores torcidos y controlar sus fases
antes de hacer afirmaciones sobre un cociente adicional
o su espectro. Los cúbicos previamente calculados
pertenecen al cociente por $g$ solo, no por $g$ y $t$.

## 3. Qué fija la simetría y qué no

En $W_2$ la rotación $t$ sólo deja fijo el plano
negativo de referencia. Un plano negativo cercano
se escribe como grafo de una matriz $B$ desde ese
plano a la parte positiva. Que $t$ conserve el grafo
exige que cada columna de $B$ esté fija por $t$ en
la parte positiva. Allí no hay autovalor uno, de
modo que $B=0$. En el [cálculo de masas](MIXED-SIX-MASSLESS-LOCUS.md)
esto deja $B^{\mathsf T}v_i=0$ para las seis rectas.
Las patas de orden seis y orden dos conservan los
mismos presupuestos $1/6$ y $1/2$. Los tres canales
ya verificados siguen no nulos suficientemente cerca
del punto de referencia dentro de esta familia por
continuidad, sin hacer una nueva proyección por $t$.

El recuento local es más restrictivo que sólo pedir seis
masas nulas. Las dimensiones fijas de $t$ en $W_1,W_2,W_3,W_6$
son $(2,2,6,6)$. En $W_3$ son cuatro direcciones reales
positivas y dos negativas: en coordenadas complejas
la línea derecha puede variar en firma $(2,1)$. Quedan
cuatro parámetros reales en $W_3$ y cuatro en $W_6$,
ocho en total de los veinte originales. $W_1$ no
contiene un plano negativo y $W_2$ no aporta parámetros
en esta familia.

Así, **si se impone la rotación adicional del padre**,
la pata de orden tres no puede ganar masa mediante los
cambios de toro que la preservan. Es una condición
discreta que explica una restricción continua dentro de
esta familia. No deduce la rotación de sólo los primos
2 y 3, no fija el vacío por su energía ni obtiene una
dimensión externa intrínseca.

**Reproducción:** véase
[test_mixed_six_rotation.py](../../tests/test_mixed_six_rotation.py).
Los testigos y sus comprobaciones usan aritmética exacta.
