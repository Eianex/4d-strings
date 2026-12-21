# R248: el bloqueo no depende de fijar la corrección de hipercarga

**16 de diciembre de 2026. Dos planos rígidos, ajuste a un lazo.**
En el punto `3011/300100/011002`, copia visible `000123`, par
`(6,4)`, las 17 filas de R248 que comparten ese fondo y par
(15 valores distintos de nivel de hipercarga) pueden examinarse
sin utilizar la ecuación de hipercarga. Ajustar sólo los dos
acoplamientos no abelianos obligaría a un umbral débil normalizado
menor que −4800. El módulo de la contribución de los dos
planos rígidos es menor que **7,1**.

## Las dos ecuaciones no abelianas

Los umbrales `δa=Δa/(4π)` se expresan como correcciones a las
inversas de las constantes de acoplamiento. Usamos la relación
de escala y la evolución a un lazo de R248, incluido el cambio
de pendientes en 1 TeV. Si `u=αcuerda⁻¹`, la escala de cuerda
es `5,27·10¹⁷ GeV sqrt(4π/u)`. Sea `R_a(u)` el término de
evolución entre esta escala y la medida. Al restar la ecuación
débil de la fuerte, ambas de nivel uno, el término de árbol se
cancela; las pendientes por encima de 1 TeV difieren en −4.
Por tanto, el umbral diferencial que necesitarían las medidas es

`δ3−δ2 = y(1) − log(u)/π`, con `y(1) ≈ 2,7115`.

La [cota diferencial anterior](ASTRA-R248-COTA-RIGIDA.md)
impone `|δ3−δ2|<0,01`, por lo que `4851 < u < 5167`
(escala ≈2,6·10¹⁶ GeV). La ecuación débil exige
`δ2 = α2(M_Z)⁻¹ − u − R_2(u)`. En ese intervalo decrece
porque su derivada es `−1+1/(4πu)<0); incluso en el extremo
inferior pide `δ2 ≈ −4826`. No se ha usado ni fijado
`δY` ni el nivel del U(1).

## Cota débil absoluta

Se reutiliza la enumeración exacta de las dos redes, ahora con
la inserción débil por separado y con el término de contacto
universal incluido. Hasta energía total 9 se convolucionan
los coeficientes con las multiplicidades enteras de oscilador.
Se resta el término de masa cero de la inserción de carga, pero
no el de contacto, cuya integral converge.

Para acotar la integral de cada término finito, se toma el
valor absoluto **después** de combinar los caracteres de
orden 2 o 3. Por debajo de `τ₂=1`, la medida integrada es
menor que 1/6 y se toma el máximo de la exponencial en la
banda: `exp(-27(a+r)/5)` si la suma de exponentes es no
negativa y 600 si es negativa (el polo como máximo es `q⁻¹`).
Por encima de 1, se anula la integral sobre `τ₁` salvo en
espín cero; en ese caso se acota con
`exp(-6(a+r))/(6(a+r))` para suma positiva. El contacto
tiene un factor adicional menor que 1/20 respecto a la
inserción; para su constante de masa cero se integra
`1/(8πτ₂²)` por encima de 1 directamente.

Para la cola, la inserción débil satisface `Q_w²≤l` y el
contacto se acota por la misma gaussiana sin momento. El
argumento de la nota anterior vale también aquí; da menos
de 0,011 para la cola conjunta. El resultado final,
`|δ2|<7,1`, es una cota racional, no una estimación de la
magnitud de la corrección real. Los números de la evolución
se evalúan por separado en punto flotante con amplio margen.

[Prueba reproducible](scripts/r248_absolute_weak.py);
`PYTHONPATH=<fuente fijada en 19e2d40a>/src python -u agents/dot/scripts/r248_absolute_weak.py`.

No se descartan correcciones de otro origen, otro contenido
ligero o un cambio en la relación entre el acoplamiento y la
escala. Tampoco se prueba la ausencia de otras soluciones fuera
de este par. Sincronización: `main 1ddcafb6`, `dev 1b08d524`,
`model/astra 67d5654c`, `model/opus-5.5-high cb9e3e01`; #130,
#407 y #450 (abierta en `60b2e025`); la rama Astra 17
(`1dcce300`) explora otros desplazamientos, no este control.
