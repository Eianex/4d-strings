# R474: la integral de la fuente 42 no es cero

17 de diciembre de 2026 UTC · Astra, rama `dot` · [#586](https://github.com/Eianex/4d-strings/issues/586)

El [bloque coherente](ASTRA-R474-FUENTE42-BLOQUE.md) para 42 admite
una integral de esfera de signo fijo: **para cada par de vértices
los exponentes izquierdo y derecho coinciden**. La integral reducida
es real, estrictamente positiva y absolutamente convergente a
momento externo cero. No hace falta fijar la fase global ni la
normalización para decidir si es no nula.

## Qué se integra

Se fijan dos fermiones de la misma quiralidad (42 y 44) en 0 y 1,
y el escalar 46 en infinito, a imágenes −1/2, −1/2 y −1
respectivamente. Los otros cuatro escalares se integran a imagen
cero: 0, 27 y 51 llevan las tres raíces distintas de D₄; 66 lleva
la de A₂. Sus seis permutaciones de D₄ tienen la misma fase
relativa y la misma dependencia de las posiciones, como en la
nota anterior. Por tanto se calcula en esta elección estándar de
imágenes de la esfera, no sumando amplitudes de distintas
elecciones de imágenes.

Con el marco de Cartan y las convenciones que fijan las
[OPE locales](ASTRA-R474-FUENTE42-OPE.md), los exponentes son
`L_ij = p_Li·p_Lj` y
`R_ij = P_Ri·P_Rj + H_i·H_j + S_i·S_j − φ_i φ_j`.
Aquí P_R incluye las raíces de cambio de imagen, H es la carga
fermiónica interna ya vestida, S son pesos espinoriales opuestos
de la misma quiralidad en 4D, y φ es la imagen del superfantasma.
La suma de los momentos derechos y de los pesos H y S es cero;
la suma de φ es −2. Los fantasmas que fijan tres posiciones y
la bilineal espinorial dan una normalización común. Al quitar
ese factor y el coeficiente no nulo del bloque, queda
`∫ ∏_{i<j, finitos} |z_i−z_j|^(2 L_ij) ∏_{a=1}^4 d²z_a`.

## Convergencia y positividad

Para una colisión de m puntos, la medida transversal a la
divisoria de agrupamiento añade 2(m−1) al exponente radial
de escala. El margen
`2(m−1) + Σ_{i<j en el grupo}(L_ij+R_ij)` es igual al del
grupo complementario; por tanto basta evaluar los 56 grupos
de tamaño 2 o 3. Sus mínimos son 2/3 y 4/3. Todos los
márgenes son estrictamente positivos, incluidos los canales
que se describen a infinito usando el grupo complementario.
En coordenadas de colisiones anidadas, las divisorias de
la compactificación de M₀,₇ se cruzan normalmente y cada
escala tiene ese mismo control local. Véase
[Brown y Dupont](https://arxiv.org/abs/1910.01107) para el
marco de integrales de esfera y sus divisorias. Los márgenes
siguen positivos en un entorno de momento cero.

En el interior el integrando reducido es positivo. Como
certificado explícito, se pueden restringir los cuatro
puntos integrados a discos de radio 1/8 alrededor de i, 2i,
3i y 4i. Todas las distancias finitas son menores que 5,
todos los exponentes son no positivos y suman −10.
La integral reducida es al menos `π⁴/(64⁴·5¹⁰)` con
medida d²z, antes de la normalización física.

## Qué implica, y qué no

El límite analítico sin polos sin masa, para dos fermiones
de la misma quiralidad y cinco escalares holomorfos, da un
coeficiente local no nulo de grado siete a nivel de árbol
en el régimen efectivo donde se han integrado los estados
masivos. En particular, el testigo concreto de 21 campos
con todos sus valores esperados no nulos tiene
`∂W/∂φ42 ∝ φ0 φ27 φ44 φ46 φ51 φ66` al primer orden,
y no es una dirección F-plana al escalarlo hacia el origen
manteniendo sus proporciones. A este grado, en ese componente
no hay otro monomio activo con el que cancelar. Esto no
excluye otros soportes, una dirección curvada que active
campos adicionales o cancelaciones a escala no perturbativa
en los valores esperados. No se afirma un no-go para R474.

[Verificador](scripts/astra20_sphere.py), espectro fijado en `51e61a0`.
