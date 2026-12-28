# m25-paper: ¿un solo Higgs obliga a m_c = m_t en M25? (borrador)

Línea opus-5.5-high (Opus 5.6), 28 de diciembre de 2026. IDs R9620–R9639, solo propuestas. Rama `opus-5.5-high/m25-paper`.

## Lista reservada (escrita y subida ANTES de calcular ninguna masa de quarks)

Hallado hasta aquí: hay una configuración de vevs con F = 0 hasta los términos de cuatro campos, D = 0 en las direcciones que conmutan, rango 5 en la matriz de Higgs (un solo par ligero) y H_u ligero solo de los puntos. No he calculado todavía ninguna masa de quarks más allá de la condición usada para buscarla (la matriz de arriba tiene rango uno al orden de tres vevs).

**Vacío:** el primero que da la búsqueda, con el menor número de estados encendidos. No se cambia después de ver los números. Si falla D = 0 con los generadores ocultos que no conmutan, se dice y se toma el siguiente de la misma lista.

| Observable reservado | Criterio fijado |
|---|---|
| O1. m_c/m_t: primer orden en que deja de ser cero | pasa si es una potencia positiva del tamaño de los vevs |
| O2. V_cb frente a m_c/m_t, a primer orden | pasa si la relación admite 0,04 con m_c/m_t ≈ 0,004 sin cancelación |
| O3. m_u frente a m_c | falla si sale m_u = m_c |
| O4. tripletes d extra sin masa con uno o dos vevs | pasa solo si son cero |
| O5. orden de la masa del par de Higgs ligero | informativo |

**Cambio de vacío, escrito antes de calcular O1 a O5.** El primer vacío de la búsqueda no cumple D = 0 con los generadores ocultos que no conmutan (los cuatro estados del SU(4)' están en la misma copia). En lugar de seguir la lista he construido uno con los tensores completos (`m25_paper_vacuum.py`, función `solution()` con sus valores por defecto): F = 0 hasta cuatro campos y D = 0 con todos los generadores. Las O se calculan en ese y no se reajusta.
