# Repaso de los Goldstone: qué dirección se quita de una matriz de masas

Tarea `goldstone-review`, `opus-5.5-high` (Opus 5.6), 26 de diciembre de 2026. IDs propuestos R8060 a R8069 (solo propuestas).

## Criterios (fijados antes de calcular)

**Visto antes:** `m2-redo` completo, el código de los cinco programas y el de los que llaman. Al leerlo parece ya que tres de los cinco usan el conjugado solo en D = 0, y que `b565_walk.py`, `real_551d_mp.complement` y
`structure_551d.py`, que no estaban en la lista, quitan el conjugado. Ningún número calculado.

1. **Enunciado.** W invariante: suma_i W_i (T φ)_i = 0 para todo φ. Se deriva; en F = 0 queda M g = 0 con g = T v, sin conjugar. El fermión comido es el campo a lo largo de g. Quitarlo: M en los x con suma conj(g_i) x_i = 0.
   Prueba: un modelo pequeño con vevs complejos resuelto a F = D = 0, y los puntos guardados. *Pasa* si |M g| < 1e-30 |M| |g| y las masas de la matriz completa con gauginos son las de M recortada más las de los vectores.
   El recorte con conj(g) debe fallar en el mismo punto; si no falla, la prueba no distingue.
2. **Cada programa** se prueba con su propia función, no por lectura: vevs complejos y matriz con M g = 0 conocida. *Mal* si el resultado difiere del exacto más de 1e-8. Se arregla lo malo; lo viejo sigue detrás de un interruptor.
3. **Alcance.** Se lista todo registro y toda frase de nota cuyo número pasó por un programa malo. Se distinguen: vevs reales o sin direcciones comidas (no cambia), y el resto.
4. **Puntos.** M1 (grado 7, A2, 28, B2), M3 (grado 10) y M4 en multiprecisión, con los mismos sorteos que el valor publicado y las dos versiones. Primero se repite el número viejo; si no se repite, se dice y no se compara.
   *Sin masa*: por debajo de 1e-25 del mayor. Un veredicto cambia si cambia el paso o fallo de la comprobación 13, el número de N sin masa, o una comprobación de masas de parejas.
5. **¿Es M g = 0 en esos puntos?** Si los coeficientes de N N se sortean sin respetar la simetría oculta, M g no es cero y ningún recorte es exacto. Se mide |M g| y se dice.
6. **Fuerzas de M2.** 8,1 frente a 3,3 a 4,2: se comparan término a término como mucho una hora.
