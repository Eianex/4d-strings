# B46 SU9: primer coeficiente de modo cero en la terna W18

#690 · pin físico 8a7f6b8 · continuación de las
[formas certificadas](OPUS-B46-SU9-ESTRELLA-F19-FORMA-CERTIFICADA.md).
El marginal de espín −1 tiene forma interna no nula, pero
desaparece al promediar el ángulo normal. En su primer
sucesor de espín cero reaparece el núcleo $1/(a-c)$.
Además, las dos colas ordinarias del nuevo coeficiente
son logarítmicas en módulo, aunque sus armónicos permiten
una sustracción angular local. No se evalúa W18 integrado.

## Coordenada de ramas y coeficiente correcto

Fíjense el centro de la terna y las marcas exteriores.
En el testigo se toma centro cero y posiciones locales
$(0,9,\tau,a,c)$, multiplicadas por $q$ en la esfera.
El parámetro de ramas $b_3-b_0=9q$ difiere por una
constante, no por una unidad que dependa de la fibra.
La densidad en esta carta lleva $q^{-3/2}\bar q^{-1/2}d^2q$
por los pesos $(1/2,3/2)$ y el jacobiano holomorfo $q^3$.
El ángulo completo mata el término inicial. En primer orden
sólo el jet holomorfo en $q$ aporta modo cero y queda
una densidad radial $|q|^{-1}d^2q$. No es un polo físico.

La parte racional izquierda en la normalización de hojas
tiene coeficientes $B_0,B_1$ en $q^{-9},q^{-8}$. Para el
modo cero no basta tomar $B_1$ solo. Si $x_i$ es una
posición interior y $z_j$ una exterior, la derivada
logarítmica de todos los pares cruzados de referencia
es

    ℓ = −Σ_(i interior,j exterior) L_ij x_i/z_j.

Aquí $L_{ij}$ es la matriz izquierda de monodromía en la
elección física de hoja. La rama derecha de orden
$\bar q$ sólo da modo −2 y el jacobiano en nuestra carta
es monomial. El numerador correcto se obtiene de
$B_1+\ell B_0$ multiplicando por $a-c$ y por las
diferencias ordinario–rama locales extraídas previamente.

En otra coordenada de costura $Q=u_0 q(1+\kappa q+\cdots)$,
con tangenciales fijas, la potencia $q^{-3/2}dq$ cambia
el primer jet por un múltiplo de $B_1+\ell B_0-(\kappa/2)B_0$,
además de la escala constante y de los factores comunes.
No se identifica un jet de una carta con el valor global.
Los cambios holomorfos regulares al acercar $a=c$ no pueden
crear un residuo desde el líder, que es regular allí.

## La diagonal del numerador es una cúbica

Sea $N_1(a,c)$ el numerador recién obtenido. El mismo
argumento de cruces normales de la
[contracción líder](OPUS-B46-SU9-ESTRELLA-F19-CONTRACCION-TERNA-G5.md)
con $h_L(S)=3/2$ en vez de $1/2$ da grados
$(\deg_a,\deg_c,\deg_{\rm tot})\le(2,3,3)$.
En las dos cuaternas (quitando A o C) sigue usándose
$h_L=1$ como piso y en la terna $h_L=3/2$.
El cero en la rama especial $b_*$, fijado por el
choque C–rama, se conserva. Luego

    N_1(a,c) = (c−b_*) U(a,c),    deg U ≤ 2.

Además, en las seis ternas pequeñas $(b_i,a,c)$,
el censo da $h_L=5/3$. Los factores locales extraídos
pierden $1+1/2+5/6=7/3$ allí. La ganancia del numerador
es al menos $h_L-3+7/3=1$. Al evaluar en la diagonal
$a=c$, las tres ramas son raíces de $N_1(c,c)$.
Por el grado total,

    N_1(c,c) = K P_3(c),    P_3(c)=c(c−9)(c−τ).

La comparación de grados usa coordenadas locales
anidadas y no intercambia integrales. Los polos con
marcas exteriores se expanden en series regulares
a orden fijo; no introducen denominadores en $a,c$.

## Testigos exactos del residuo y las colas

Se reconstruye $U$ con seis muestras racionales,
se verifican cinco puntos fuera de malla por caso
y se coteja la diagonal con el bloque fusionado.
Hay dos formas $\tau=4,3$, dos exteriores y las
dos cartas X/Y. El determinante de Laurent conserva
los dos órdenes necesarios. En la diagonal se calcula
el coeficiente $q^{-7}$ del bloque fusionado, se
multiplica por $-2$ (residuo físico del par en esta
convención) y por los factores ordinario–rama. La
potencia adicional $q^{-1}$ al volver a $a-c$ local
lo sitúa en $q^{-8}$. La derivada de referencia no
contribuye a la diagonal: multiplica el líder nulo allí.

Sean $A_{20},A_{02}$ los coeficientes de $a^2,c^2$ en
$U$ y $\lambda$ la normalización del líder, cuyo
numerador es $\lambda(a-c)(c-b_*)$. Para $\tau=4$,
primer exterior, las reducciones de
$(A_{20},A_{02},K)/\lambda$ módulo 1009 son

| Carta | $A_{20}/\lambda$ | $A_{02}/\lambda$ | $K/\lambda$ |
|---|---:|---:|---:|
| X | 593 | 817 | 574 |
| Y | 563 | 560 | 153 |

Los ocho testigos se calculan sobre $\mathbb Q$, no
se infieren de la aritmética modular. Todas las
reducciones correspondientes son no nulas. Las
24 evaluaciones independientes de fusión comprueban
$U(c,c)=K P_3(c)/(c-b_*)$. El perfil derecho líder
es la recta no nula descrita en la
[separación de la terna](OPUS-B46-SU9-ESTRELLA-F19-CANAL-DERECHO-TERNA.md);
por tanto estos polos no se anulan idénticamente al
multiplicar los bloques. Es una afirmación local,
no una no cancelación entre las dos cartas.

## Parte finita ordinaria a forma y exterior fijos

Escribiendo $P_R(c)=p_0+p_1c$, la densidad ordinaria
del nuevo modo, salvo constantes, es

    W_A(a) W_C(c) (c−b_*) U(a,c) conj(P_R(c))/(a−c),
    W_A=|P_3|^(−1), W_C=|P_3|^(−5/3).

A $c$ fijo, la cola de A tiene término
$A_{20} a (c-b_*)\overline{P_R(c)}|a|^{-3} W_C(c)$.
A $a$ fijo, la cola de C tiene término
$-A_{02}c^2\overline{p_1 c}|c|^{-5}W_A(a)$.
Los testigos garantizan que el módulo tiene las dos
divergencias logarítmicas en abiertos tangenciales
(el coeficiente derecho $p_1$ no es cero en las
formas reales elegidas). Ambas colas tienen
armónico +1 en su ángulo de escape y media nula.

Se puede restar el primer modelo en
$|a|\ge2(1+|c|)$ y el segundo en $|c|\ge2(1+|a|)$.
Las restas tienen integral cero con discos centrados,
con radios independientes. En la primera región
el resto se acota por
$O(|a|^{-3}(1+|c|)^3 W_C(c))$: al integrar la cola
de A queda $O((1+|c|)^2 W_C(c))$, integrable.
En la segunda región el resto se acota por
$O(|c|^{-3}(1+|a|) W_A(a))$, integrable después
de la cola de C. En un anillo diádico comparable
de radio $R$ la densidad se acota por
$O(R^{-4}|a-c|^{-1})$, cuya integral de anillo es
$O(R^{-1})$. En puntos finitos, un choque en una
rama junta pérdidas máximas $1+5/3+1<4$
en dos variables complejas; la diagonal aislada
también es integrable. Esto construye una parte
finita circular a forma y exterior fijos.

La parte finita no es aún el coeficiente de
la integral completa. Falta compatibilizarla con
las caras de escape ordinario en la proyección a
ramas, integrar la forma móvil y controlar los
exteriores. En particular no se puede sustituir
la nueva densidad por los dos Grams absolutos del
líder ni diferenciar esa integral por Fubini.

## Testigo integrado en una terna equilátera

Para $\tau=9(1+s)/2$, $s=i\sqrt3$, el centro es
$o=(9+\tau)/3$. La recta derecha se vuelve constante y
no nula después de extraer el factor exterior, como en
el [control beta equilátero](OPUS-B46-SU9-ESTRELLA-F19-CANAL-DERECHO-TERNA.md).
Dividir $U$ por $a-c$ reescribe el numerador izquierdo
completo como

    N_1/(a−c) = V(a,c) + K P_3(c)/(a−c),
    V=(c−b_*)[A_20 a + (A_20 + A_11)c + A_10].

La rotación simultánea de orden tres alrededor de $o$
preserva ambos pesos, el producto de discos centrados
y $P_3(c)$. El término de Cauchy tiene carácter
no trivial $\omega^{-1}$ y su integral es cero en
esos discos. Como $V$ tiene grado total dos, su media
en la misma rotación queda exactamente en $V(o,o)$.
Al crecer los discos resulta

    parte finita = conjugado(R_0) G_A G_C(0,0) V(o,o),
    V(o,o) = (o−b_*)[A_10 + (2 A_20 + A_11)o].

Se usan aquí discos centrados en $o$; trasladar el
centro de discos grandes no cambia la parte finita,
pues los términos de grado crítico pierden una potencia
en la región de diferencia.

Para comprobar que $V(o,o)$ no es cero se especializa
en $\mathbb Q(s)$ y se reduce en el primo separado 1009,
con $s\mapsto \pm260$. Las diferencias usadas como
denominadores se verifican invertibles en cada
evaluación de Laurent. Se interpola en seis puntos,
más uno externo, y se verifica también el líder.
Para el primer exterior los valores de $V(o,o)/\lambda$
son 590 y 1 (X), 923 y 883 (Y), en las dos reducciones.
El certificado incluye los dos exteriores. Esto prueba
la no anulación de las partes finitas ordinarias
normalizadas en esa forma, no de W18 tras integrar
las variables de ramas. Los factores exteriores y
el emparejamiento con las caras de escape no se
eliminan con esta simetría.

Reproducción (python-flint 0.9.0):

    PYTHONPATH=<pin-Opus>/src:<pin-Opus>/tests OPENBLAS_NUM_THREADS=1 \
      python agents/dot/scripts/opus_b46_su9_neutral_g5_angular_jet.py
