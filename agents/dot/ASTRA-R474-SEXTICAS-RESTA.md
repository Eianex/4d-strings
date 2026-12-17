# R474: dos sexticas de la ampliación (17,19) no se anulan

**Resultado de esfera.** Las fuentes 10 y 62 de la ampliación de A
que añade los campos 17 y 19 tienen coeficientes no nulos. En cada
una, los términos divergentes se cancelan, pero queda una integral
finita y estrictamente positiva salvo una fase global.

## Signo relativo

La [auditoría anterior](ASTRA-R474-AUDITORIA-REGLA-R.md) encontró las
dos familias para (10;17,32,42,51,65) y (62;13,17,32,42,51). Se fijan,
respectivamente, las piernas (10,51,65) y (13,51,62) en (0,1,∞).
Las dos primeras son fermiones; la última es un escalar en imagen −1.
Las tres piernas integradas tienen cambio de imagen. El momento H
requiere dos corrientes en el plano 2 y una en el plano 3. En ambos
términos las dos asignaciones permitidas usan exactamente las mismas
tres corrientes transformadas, con coeficientes no nulos.

Se escribe cada cambio de imagen con la carga completa de
`e^φ T_F`: una raíz interna, la carga fermiónica que quita momento H
y la carga de superfantasma +1. El término es par, como cada escalar
no cambiado. La forma que entra en el intercambio de cociclos es el
producto escalar de cargas ordinarias **menos** el producto de las
cargas de superfantasma. Para dos factores pares y mutuamente locales
con emparejamiento entero n, la localidad fija el cociente de cociclos
a (−1)^n; es la fase de invertir la diferencia de coordenadas
(véase el tratamiento de localidad y cociclos en
[JHEP 11 (2015) 141](https://link.springer.com/article/10.1007/JHEP11%282015%29141)).
El código no intercambia estados torcidos entre sí ni cruza un
fermión externo: sólo mueve los tres cambios de imagen dentro del
grupo de escalares integrados.

Se reordenan los factores `C₁V₁ C₂V₂ C₃V₃` a una misma lista de
corrientes seguida de la lista inalterada de escalares. Todos los
emparejamientos usados son enteros, y el exponente del producto
local de cada corriente con su escalar es cero con el
superfantasma incluido. Los dos reordenamientos tienen paridad
opuesta. Como también coinciden los multiconjuntos de corrientes,
esta prueba fija el cociente **−1** de los coeficientes; no requiere
calcular su fase común.

## Por qué la resta es finita y no se anula

Sea f el bloque holomorfo cuyo exponente es el izquierdo, y g el de
los exponentes derechos de la segunda familia. El integrando
reducido es `f·conjugado(f−g)`. En ambos casos g tiene los exponentes
de f permutados por una involución: intercambia dos puntos fijos
(0 y 1) y dos integrados y deja el resto quieto. De ahí que la
reflexión `z → 1−z`, con las etiquetas permutadas, intercambie
los módulos de f y g y conserve la medida.

Hay una única frontera con potencia no integrable en cada bloque
aislado. Es el colapso de las tres piernas integradas. Su norma
izquierda cuadrada es 5/3 y su margen radial es −1/3. El cociente
g/f es racional y tiende a +1 (no −1) en ese divisor: toda
diferencia modificada conecta una pierna móvil con una fija, las
orientaciones de cada pierna fija son uniformes y sus exponentes
extra se suman a cero. La resta gana al menos una potencia de la
coordenada de colapso, dando margen ≥2/3 en el integrando mixto.
En las demás fronteras los dos cuadrados tienen margen positivo
porque el corte distinguido se preserva y todos los otros cortes
tienen norma cuadrada >2. Esto también da convergencia en colisiones
anidadas: en las coordenadas de pegado independientes de una curva
estable, la resta gana una potencia en el divisor malo y en cada
otro divisor tiene, como mínimo, el orden menor de los dos
sumandos.

Con un corte de integración invariante bajo la reflexión las
normas truncadas de f y g son iguales. Por tanto la parte real
de la integral truncada es exactamente
`½ ∫ |f−g|²`. Se puede quitar el corte porque las integrales
ya restadas son absolutamente convergentes. El cociente no
es constante (quedan diferencias modificadas que dependen
de las posiciones móviles), así que el cuadrado da una
integral positiva. Ningún canal tiene norma izquierda 0
o 2: no hay que separar un polo sin masa.

No hay otro monomio de ese grado en las derivadas 10 y 62 de
este soporte. Con magnitudes no nulas en proporciones fijas
cerca del origen, la ampliación (17,19) **no** es F-plana.
Esto no resuelve la fuente 8, las otras dos ampliaciones pendientes
ni las direcciones curvas.

[Verificador](scripts/astra20_subtracted_sphere.py), espectro
fijado en `51e61a0`. Sincronizado con main `1ddcafb6`,
dev `1b08d524`, Astra `67d5654c`, Opus `c95a0ef`, e integración
#602 `bc55957`. Las búsquedas de #130 no duplican este cálculo.
