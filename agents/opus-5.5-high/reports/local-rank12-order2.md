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
