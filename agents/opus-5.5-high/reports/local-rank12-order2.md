# Desplazamientos extra de orden 2 en las redes de rango 12 y 10, y el marco E3A

Tarea `rank12-order2`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Partida: model/opus-5.5-high 3d21d9d5.

## Criterio de aceptación (escrito y subido antes de calcular)

**Pregunta.** ¿Hay exactamente tres familias completas, con N = 1, fuera de SU(5), sin taquiones y sin color neto de más?

**Lectura.** Color A₂ y débil A₁ de nivel 2, F en la red invariante con F² = 4, F·(a, b, w) = (1, 0, 1) y F·h entero: k = (2, 2, 10/3) y cargas
enteras. «Fuera de SU(5)» es que las raíces dentro del espacio de a, b, w, F son solo las 8 de color y débil.

1. **Conjunto.** (a) Las once redes de `quotient_three_rank12.TYPES`, con cada desplazamiento δ de orden 2 que conmuta con θ, y después todos los h de
   orden 6 y nivel ajustado. (b) El marco E3A con un desplazamiento de orden 3 que mueve puntos fijos; si da redes nuevas de rango 12 o 10,
   lo mismo que en (a). Se dirá qué parte es completa y qué parte es muestra, con números.
2. **Filtro de R6443** (solo k_P impar puede dar tres). Pide Z6-I, N = 1 y det 768 en rango 14. Antes de usarlo se mira si aquí se cumplen
   las hipótesis. Si no se cumplen, no se usa: se cuenta todo y se dice si la regularidad se ve o no.
3. **Validación antes de creer una cuenta.** La cuenta de vectores y el motor modular exacto tienen que coincidir, carga a carga y sector a sector,
   en al menos un h de cada clase de red (det, raíces) que cambie las multiplicidades, y en cinco modelos o más en total. Diferencia admitida: cero.
4. **Acierto.** Tres Q, u, d, L, e netos, ningún otro neto con carga del Modelo Estándar, fuera de SU(5), confirmado por el motor exacto. Entonces:
   espectro completo, Green–Schwarz, bosones de gauge neutros, y fuerzas a un bucle con el contenido real. Nada más.
5. **Final negativo.** El conjunto exacto de 1, y qué números de familias salen.

Memoria: un proceso, 200 MB como mucho.

**Ampliación (24 de diciembre, tras reanudar; escrita y subida antes de calcularla).** `index-audit` ha visto que en det 192 un negativo cayó porque color y débil
solo se buscaban en raíces de nivel 2. También valen como diagonal de dos factores de nivel 1 (toda inmersión de índice 2 de SU(3) o SU(2) en un grupo de
nivel 1 es así). El punto 1 tiene ese mismo hueco. Se añade:

6. *Rango verdadero*: ningún bosón de gauge neutro bajo el Cartan de rango dim I.
7. *Lecturas diagonales*: todos los h de las redes de rango 12 y 10, con color, débil o los dos como diagonal, una por órbita de Weyl. Cada mitad conmuta con
   la hipercarga; F ∈ I, F² = 4, F·h entero.
8. *Redes de rango 18 que salen con δ*: ahí solo cabe la diagonal. Los h no caben en una lista: si se cuentan, será una muestra y se dirá su tamaño.
9. *Acierto*: tres familias netas exactas, ningún exótico neto, un campo sin masa neutro bajo el Modelo Estándar que une las mitades, motor exacto igual a la
   cuenta y D = 0 (todas las D, con el término de Fayet–Iliopoulos) con solo 12 generadores sin romper. F = 0 no se mira.

**Tamaño de la muestra de roturas (fijado antes de seguir).** En cada clase de red de rango 18, los 4 primeros h de la muestra de 200 que tengan un acierto, y hasta 4 lecturas de
cada uno. En las dos de det 3, los 12 primeros h. Prueba añadida a cada lectura: si las cargas y los sectores permiten un término cúbico Q uᶜ H_u (condición
necesaria, no suficiente).

## Estado parcial (EN PAUSA, 24 de diciembre)

1. **Rango 12 y 10: nunca tres familias fuera de SU(5)** (*numerical*). Los 147 desplazamientos δ de orden 2 de las once redes dan 111 casos de rango 12 o 10, con 28
   redes distintas según sus invariantes (17 son nuevas, todas de rango 12). Leí todos los h de orden 6: salen 0, 2, 4 u 8. Las lecturas diagonales dan
   solo 0. El motor exacto coincide con la cuenta en 21 de 21 redes probadas. *«Distintas» usa invariantes, no un isomorfismo.*
2. **El hueco del aviso existe, y está en los otros 36 casos.** Ahí el rango completo es 18 y los niveles son 1 y 3; color y débil de nivel 2 solo caben como diagonales.
3. **Con ellas sí hay tres familias con N = 1** (*numerical*). Red: E4B de det 64 con δ = c·i/2, c = 000000000101. Un solo h, cinco lecturas (0, 4, 5, 8 y 12):
   k = (2, 2, 10/3), cargas enteras, tres familias netas exactas, motor igual a la cuenta en los cuatro sectores, sin taquiones, Green–Schwarz correcto.
   D = 0 para todos los generadores, con Fayet–Iliopoulos, deja exactamente 12 generadores. Sobran muchas parejas, por ejemplo, tras la rotura, en la lectura 0:
   3 u, 12 d, 7 e, 11 L (una es la del Higgs), dos octetes y un triplete débil.
4. **Es una muestra**: 200 h al azar en cada una de las 16 clases de red de rango 18 (por det y número de raíces). Hay 1467 lecturas con tres familias netas; estudié 42.
   Cinco llegan al Modelo Estándar; 23 se quedan en un grupo mayor con todos los singletes; 14 tienen raíces de nivel 3, y mi programa de rotura no las trata.

5. **Comprobado con otro código** (`rank12-check`, 0f6abb10): el modelo aguanta en las cinco lecturas. El término cúbico Q uᶜ H_u existe en las lecturas 5 y 12. Mi primera
   prueba no pedía el momento H y solo había mirado cuatro lecturas; ya está corregida. En un punto D-plano cualquiera la rotura se come casi todo ese uᶜ; hay
   otro punto que lo conserva.
6. **Fuerzas de las lecturas 5 y 12** (*numerical*, un bucle, sin umbrales de cuerda; [datos](../data/rank12_order2_copies.json)). Extras: 2 Q, 1 u, 6 d, 21 L, 1 e, un octete y dos tripletes débiles.
   Con todos en M_s el fallo es 3.6 en 1/α. Encajan con **dos copias ajustadas**: el octete y un triplete hacia 2·10¹² GeV. Si las demás pueden estar entre M_s/30 y M_s con
   masas elegidas, basta con una, y sin ninguna el fallo mínimo es 0.27. Con masas al azar en esa franja el fallo típico es 4.6 y nunca baja de 1 en 20000 tiradas:
   **es posible, no predicho**.

**No mirado:** F = 0, masas de las parejas, protón.

**Siguiente paso exacto:** resto de la muestra de roturas, fuerzas de esos aciertos, cierre bajo orden 2, repetición de las redes repetidas y marco E3A.

Datos: [rank12_order2.json](../data/rank12_order2.json) («hits studied»: h en unidades de 1/6 sobre la base de I′, F, raíces) y
[rank12_order2_hits.jsonl](../data/rank12_order2_hits.jsonl). La base la reconstruye `rank12_high.High(q3.Lattice("E4B", dígitos), c)`.
