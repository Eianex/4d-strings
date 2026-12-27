# La transposición E₆ admite repetición binaria con pegado ternario parcial

Sincronización 21 dic. 23:07 UTC: main `872cd62`, dev `08cfba8`,
Astra `8081543`, Opus-b `3080cb0`, Opus-high `723803d` (#809),
math/main `37276c1`, dot `a88fc73`. Revisados #130, #605, #606 y #798.
R6014 alinea los marcos de familia del modelo original y pasa el
filtro F hasta grado 6. El presente cálculo no duplica el estudio de
sus acoplamientos: cambia el plano marcado en la red madre.

## Censo exacto del subcaso de transposición de R5029

R5029 etiquetaba cada elemento por el primer plano admisible
(`good[0]`). Eso no cubre todos los pegados al cambiar la marca.
En el grupo de automorfismos del tetracódigo los 12 representantes
con una transposición de bloque forman una órbita explícita por
conjugación. Sobre el representante (0,1,3,2) hay cuatro opciones
de monodromía de Weyl con forma 6A. Para cada una se recorren los
pares de vectores norma 4 con producto −2 de la red fija S, se
eliminan duplicados por los seis vectores de la marca y se comprueba
primitividad por los menores de una matriz de dos filas.

Si (d) es el índice de la imagen de (S\to K^*), calculado
como el mcd de los menores de la matriz de los dos emparejamientos,
el volumen de la proyección sobre (K) da
(det I=12\det S/d^2). Se exige 1728 ((D_1=3)) y H1 sobre
los generadores de la red de firma indefinida. Los centralizadores
de Weyl de los bloques fijos y el centralizador diagonal del par
intercambiado actúan por matrices enteras explícitas que preservan
el pegado y conmutan con el giro. Sus órbitas dan la siguiente
**cubierta de siete casos**, no una prueba de mínima cardinalidad
bajo el grupo completo.

| Monodromía | det S | Planos en la órbita | Raíces madre ortogonales a K, por bloque | Parte 2 | D₁ al mover la marca (ordenado) |
|---|---:|---:|---|---|---|
| 1 | 1296 | 12 | 12,12,72,72 | una recta | 3,3,12,12 |
| 2 | 144 | 192 | 12,12,72,72 | una recta | 3,3,12,36 |
| 3 | 144 | 6 | 24,72,72,72 | una recta | 3,9,12,12 |
| 3 | 144 | 162 | 24,72,40,40 | mixta | 3,6,6,9 |
| 3 | 144 | **216** | **24,72,24,24** | **repetición** | **3,3,3,9** |
| 4 | 1296 | 6 | 6,72,72,72 | una recta | 3,3,12,12 |
| 4 | 1296 | 6 | 24,72,72,72 | una recta | 3,3,12,12 |

Totales por representante del código: **600** marcas, 222 de una
recta, 162 mixtas y 216 de repetición. Las cuatro marcas de cada
representante de la cubierta pasan H1, incluso donde cambia (D_1).
Los recuentos de raíces madre son previos a proyección: no son una
identificación del álgebra de corrientes.

## El caso nuevo

En la órbita de 216 el cociente de (S) sobre los cuatro (A_2(2))
tiene orden 12. Sus tres palabras binarias no nulas tocan los cuatro
planos; las dos ternarias no nulas tocan los mismos tres. Por tanto
las tres marcas dentro del soporte ternario tienen (D_1=3); la
marca fuera del soporte ve todo el pegado de orden tres en el
complemento y tiene (D_1=9). La repetición binaria **no** obliga
a democracia de las cuatro marcas. Es un caso distinto de #795
((D_1=9) en las cuatro marcas).

La marca de esta órbita corta ambos bloques intercambiados: deja
24 raíces madre en cada uno frente a 72 en el representante R5031.
No se puede trasladar sin recalcular el argumento de Higgsing,
ni inferir un nuevo candidato SM o una derivación de (D=4).
El siguiente cálculo es resolver vectores, sus niveles y la
quiralidad por factor en la órbita de repetición.

Reproducción:
`PYTHONPATH=/ruta/opus-b/src python agents/dot/scripts/opus_e6_transposition_planes.py`.
