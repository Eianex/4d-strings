# Los dos canales de grado doce se cancelan: un vacío efectivo local del giro central

**Estado:** identidad exacta de correladores libres en esfera y argumento
local de teoría efectiva. Se fija el dilatón y se toma el término FI principal
como fuente constante pequeña. No es un fondo de cuerdas deformado ni una
prueba de estabilidad no perturbativa.

## Cancelación a todos los grados del F de materia en este soporte

El [censo finito anterior](MIXED-SIX-E6-CENTRAL-THREE-FINITE-F.md)
reduce todo el F de materia del soporte de ambos primos a dos
candidatos de grado doce, con campos finales de orden tres. El
primero tiene 4 multiconjuntos de corrientes y el segundo 36.
Un control modular independiente dio cero en una configuración;
eso motivó sustituir el cálculo puntual por la siguiente identidad.

Por cada multiconjunto creamos un grafo con nueve vértices, uno por
cada cambio de imagen. El vértice i lleva una raíz a_i y un fermión
interno de carga −e_g; el vector combinado es q_i. Como etiquetas
usamos los productos de q_i con las doce inserciones externas.
Las aristas llevan q_i·q_j. Éstos son **todos** los exponentes en
los que una asignación de corrientes a posiciones puede discrepar
de otra. Los factores de la mitad izquierda, los superfantasmas y
los de los vértices externos entre sí son comunes. Podemos tomar
todos los cambios de imagen radialmente fuera de los vértices:
la acción de sus cociclos sobre la carga externa depende de la
suma común de las nueve cargas.

Cada grafo tiene un coeficiente: el producto de los nueve
coeficientes del supercorriente transportado, multiplicado por el
cociclo de red y el signo de las tres especies fermiónicas. Al
sumar sobre las 9! permutaciones de etiquetas hay que dividir
también por los factoriales de multiplicidades idénticas. Si
una permutación reordena dos cargas impares, su razón de cociclos
es (−1) elevado a q_i·q_j+1. Esto fija el signo para cualquier
biyección de vértices. Normalizar el elemento cíclico por el toro
no cambia las comparaciones: la suma de las raíces y el número de
corrientes por plano son comunes en cada canal.

El test construye **dos pares de grafos** en el primer correlador y
**dieciocho** en el segundo. Para cada par, verifica una biyección
de vértices que conserva todas las etiquetas y productos por
pares; verifica también coeficientes iguales y opuestos con la
biyección aplicada. La biyección empareja toda permutación de un
lado con una del otro, no sólo una muestra de posiciones. Como
control, el primer multiconjunto de cada canal no tiene un
automorfismo de signo negativo: su término formal no se cancela
por ese truco dentro del mismo multiconjunto. Se necesita el par.

Por tanto ambos correladores separados se anulan antes de integrar
posiciones, en la prescripción de esfera usada para las derivadas
holomorfas de materia. Junto al censo exhaustivo, esto anula el F
de materia de árbol a todos los grados del soporte. En particular,
el superpotencial perturbativo de materia se anula en él, término
por término. No se afirma un resultado de amplitudes de lazo.

## D: del orden cuadrático al ajuste exacto en teoría efectiva

El [testigo racional](MIXED-SIX-E6-CENTRAL-THREE-MIXED-SUPPORT.md)
da un vector v de campos con momento cuadrático μ₂(v)=−ξ, donde ξ
es la dirección FI central a escala unitaria. El test de cargas
encuentra que sólo una pareja de raíces gauge pertenece al
espacio generado por los doce valores. No es necesario suponer que
la componente de esa raíz se anula a órdenes superiores.

Tomamos un Kähler gauge-invariante regular, con la métrica cuadrática
positiva usada para normalizar v. El argumento siguiente vale para
cualquier tal Kähler cerca del origen, con fuente FI t²ξ para t
positivo y pequeño. Sea H el estabilizador compacto de v y sea M
el subespacio H-invariante del complemento ortogonal de Lie(H)
en el álgebra gauge. Para Y en M tomamos el punto

`v(t,Y) = t exp(iY) v,`

donde exp(iY) denota la dirección real de la órbita gauge
complejificada. Ese punto está fijo por H. El momento en él pertenece
a las componentes invariantes y se anula en Lie(H): los generadores
de H no mueven la recta del origen a ese estado, y el momento en el
origen es cero. ξ también se anula allí por el testigo cuadrático.
Así todas las ecuaciones relevantes se pueden escribir en M.

Dividimos el momento más FI por t². En t=0 se extiende suavemente
por μ₂(exp(iY)v)+ξ y se anula para Y=0. La derivada respecto a Y,
evaluada en ese punto, es, salvo signo convencional, la matriz de
Gram de los vectores gauge que mueven v. Es no degenerada en M:
los vectores nulos son exactamente los del estabilizador, ya
retirados. La función implícita da Y(t) pequeño con D=0
exacto para la métrica local. Es una aplicación de la geometría
de órbitas complejificadas de [Luty y Taylor](https://arxiv.org/abs/hep-th/9506098),
aquí con fuente central y argumento local explícito.

La anulación F de cada polinomio holomorfo gauge-invariante se
conserva bajo esa órbita, incluso si el ajuste activa coordenadas
fuera de los doce valores originales. El menor de rango 7 del
bloque 6–3–2 permanece no nulo al primer orden en t. El dilatón
no se hace dinámico en este argumento.

**Qué establece:** en un candidato donde el medio giro no podía
resolver el problema solo al orden principal, los dos primos juntos
dan un vacío supersimétrico local de la teoría efectiva en el régimen
escrito. No se demuestra que esta combinación sea única, que la
regla de los primos la seleccione sin hipótesis o que emerja un
espacio-tiempo 4D.
