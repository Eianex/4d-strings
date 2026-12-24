# Auditoría del índice Z6-I: qué esconden los huecos de los resultados negativos

Tarea `index-audit`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Parte de model/opus-5.5-high 3d21d9d5.
Identificadores propuestos: R6410 a R6419.

## Criterio de aceptación (escrito y subido antes de calcular)

«Nivel» es el k de 1/α_a = k_a/α. «Neto» es copias menos anticopias. h es el desplazamiento que acompaña al giro θ. I′ es la red de
rango 14 que θ deja fija. Λ es la red izquierda completa de rango 22 (proyección sin el plano K de la derecha), y ±α_i, i = 1..8, son
las raíces que θ lleva a su opuesta en las 21 redes de det 192. No se repite el recuento de las 81 974 clases ni el hueco `frames`.

**Hueco (c), det 192.** Hipótesis a probar: ahí la parte izquierda de θ es un desplazamiento puro V = h + Σ α_i / 4 de Λ, así que todo
el grupo es de nivel 1 y rango 22, y lo que la búsqueda llamó «nivel 2» son diagonales de dos factores de nivel 1.
1. *Reproducción mínima*: un modelo de det 192 con los bosones que el índice no ve, por dos vías.
2. *Índice nuevo* con las 22 cargas. Vale si: (i) sus cargas proyectadas al rango 14 dan sector a sector lo mismo que el índice viejo
   en al menos 200 modelos, y que el motor exacto en al menos tres; (ii) la identidad de Green–Schwarz se cumple a lo largo de una
   dirección al azar de las 22; (iii) una enumeración directa en rango 22, sin pasar por el rango 14, da lo mismo en al menos cinco.
3. *Repaso*: las 52 946 clases de h de las 21 redes, sin rehacer la lista de redes. Modelos con el mismo espectro de rango 22 se cuentan
   una vez. Color y débil: toda inmersión de índice 1 o 2 en el grupo completo (raíces, o diagonal de dos A2 o dos A1 ortogonales), a
   niveles (2,2), (2,1) y (1,2), una por órbita del grupo de Weyl sin romper. Los niveles (1,1) se añaden si no cuestan más, aparte.
4. *Filtro*, sin suponer hipercarga: contenido neto exacto 3 (3,2) + 6 (3̄,1) y nada más con color; y un escalar sin masa que una cada
   diagonal. En cada acierto: hipercarga con tres familias netas exactas y que deje neutros a esos escalares; k_Y; cargas enteras o no.
5. *Decisión*: el negativo publicado **se mantiene** en det 192 si ningún acierto tiene hipercarga con tres familias fuera de SU(5).
   **Cae** si hay uno, y entonces se comprueba con el motor exacto y con los escalares neutros (qué grupo queda). Si el recorrido no
   cabe, se da una muestra con su tamaño y se llama muestra.

**Hueco (b), raíces en el sector del desplazamiento extra.** Está cerrado si, en las 46 redes, las raíces de `Lattice`/`unbroken` coinciden
con una enumeración directa en I′ que no usa sectores, y si el índice y el motor exacto coinciden en al menos dos modelos con
raíces en ese sector. Si algún negativo usó una lista de raíces recortada, se dice cuál y se rehace solo eso.

**Resultado final**: una tabla con R6187, R6188, R6251 y R6450–R6454: se mantiene, sobre qué conjunto, o qué cambia.
Lo que siga fuera (desplazamientos V generales de Λ, otras clases) se nombra como no cubierto.

**Ampliación (24 de diciembre, escrita y subida antes de calcularla).** El primer trozo de det 192 ya da modelos (2,2) con tres familias, porque
color y débil son diagonales que la búsqueda antigua no miraba. El mismo hueco puede existir en las 25 redes de det 768, donde los
niveles (2,2) solo se buscaron sobre raíces de nivel 2. Ahí el rango es 14 de verdad, así que basta el índice antiguo. Se recorren
las 29 028 clases con color y débil a nivel 2 cuando al menos uno de los dos es diagonal de dos factores de nivel 1, con el mismo
filtro, los mismos escalares que unen las mitades y la misma hipercarga (F entero, F² = 4). Un acierto cuenta como modelo si, además, el
motor exacto coincide y hay vevs con D = 0 (todas las D, con el término de Fayet–Iliopoulos) que dejan solo 12 generadores. F = 0 no se mira.
