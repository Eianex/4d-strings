**PARTIAL, PARKED (30 de diciembre de 2026, por orden del propietario). Decisión en 4D que cambia: el hueco de M1 entre protón y Higgs (1,5 · 10⁷ a 1,0 · 10⁸ GeV, con el campo 104) no es un rasgo de M1. Pide tan β por debajo de 1,5, y con masas iguales en la cuerda sale 1,9.**

# core-tan1: ¿da M1 tan β = 1?

Línea opus-5.5-high (Opus 5.6). IDs R13960 a R13967, solo propuestas. Un autor, un lazo, sin revisar. M1 = 551D40AD725A. Programa [core_tan1.py](../scripts/core_tan1.py), salidas [core_tan1.txt](../data/core_tan1.txt) y [core_tan1.json](../data/core_tan1.json).

**Por pasos.** (1) tan β es el reparto del valor del Higgs entre dos campos, H_u y H_d. (2) El freno del Higgs a m_S es proporcional a cos²(2β): cero si tan β = 1. (3) Un solo doblete ligero obliga a tan²β = (m_d² + μ²) / (m_u² + μ²). Con higgsino ligero, μ ≈ 0. (4) El top baja m_u² al descender desde la cuerda; m_d² no baja. *Iguales arriba, distintas abajo.*

**Veredicto: número elegido.** Ni forzado ni natural con las hipótesis de siempre.

| m_S, GeV (gauginos e higgsinos 3 TeV) | 10⁷ | 1,5 · 10⁷ | 3 · 10⁷ | 10⁸ |
|---|---|---|---|---|
| tan β, masas iguales en la cuerda | 2,01 | 1,96 | 1,89 | 1,79 |
| tan β, además higgsino a m_S | 1,51 | 1,49 | 1,46 | 1,41 |

- **Qué son (R13960).** Con 104: H_u = campo 14.0, clase B, más del 99 %. H_d = 53.0, clase AB², más del 99 %. Girados los dos, clases y planos distintos, cargas no opuestas. En P1 y P2 sin 104, la pareja cambia según el sorteo.
- **Simetrías (R13961).** La de desplazamiento de 1204.2551 pide dos campos sin girar en un plano con forma libre. M1 no tiene ningún H_u sin girar. R9592 (media vuelta) tampoco se aplica, por lo mismo.
- **Techo real (R13962).** Con masas iguales, Higgs y bajada coinciden en m_S = 3 · 10⁵ GeV (1,5 a 6,5 · 10⁵ por ± 1 GeV). El suelo es 1,5 · 10⁷: *cerrado*. Con término A del top igual a las masas, no hay solución.
- **Qué abre el hueco (R13963).** m_u²/m_d² en la cuerda de 1,6 a 6,7 (m_S = 3 · 10⁷, squarks como H_d); tan β = 1 en 2,8. *Es un número de orden uno, no un ajuste del 1 %.*
- **Masas por clase (R13964).** Con la fórmula (60) de hep-ph/9707209, si un 23 a 47 % de la ruptura viene del tamaño común de los planos, se abre. Pero esa misma fórmula da gauginos tan pesados como lo demás, no de 3 TeV.
- **Higgsino a m_S (R13965).** Suelo 3 · 10⁷ (0,9 a 7,7). El techo no es firme: mi programa no encuentra ninguno, y difiere unos 3 GeV de la figura 3 de 1212.6971, que a 10⁸ GeV admite tan β de 1 a 1,6. Además el lazo del higgsino da al wino unos 10⁵ GeV (1112.2462), y entonces las fuerzas fallan por 0,7 a 0,8 con factor 3.
- **R8711 contra R13847:** no se contradicen. *1,7 a 8 · 10⁷ es con gauginos a m_S; 1,5 a 1,5 · 10⁷, con gauginos a 3 TeV.*

| Gauginos (R13966), P1 + 104 | Techo tan β 1; 1,5; masas iguales | Suelo | Factor que piden las fuerzas (se admite 3) |
|---|---|---|---|
| 3 TeV | 1,0 · 10⁸; 1,5 · 10⁷; 3 · 10⁵ | 1,5 · 10⁷ | 1,8 a 2,0 ✓ |
| 30 TeV | 2,0 · 10⁸; 2,9 · 10⁷; 7 · 10⁵ | 4,7 · 10⁷ (raíz de la masa) | 2,9 a 3,1, justo |
| 300 TeV | 4,5 · 10⁸; 6 · 10⁷; 2 · 10⁶ | 1,5 · 10⁸ | más de 4,5 ✗ |
| = m_S | 9 · 10¹⁰; 1,1 · 10⁹; 3,5 · 10⁶ | 2 · 10¹⁰ a 1,7 · 10¹¹ | más de 4,5 ✗ |

**Elegidos de M1 (R13967):** la cuerda, los 38 campos, sus 20 direcciones, el 104 (y el 56 en P2), el ajuste del Higgs, m_S, gauginos, higgsino, y m_u²/m_d². Reproducidos: *ninguno*.
**Comprobado:** forma cerrada de la bajada (10⁻⁶), dos integradores iguales, `ruff`. Sin pytest ni Lean. **Sin hacer:** empujes de los U(1) rotos (cambiarían m_u² y m_d²), dos lazos, el top del propio punto (0,27 en P1 con 104, frente a 0,50 que hace falta), el suelo con wino pesado. **Qué añade a 26 → 10 → 4:** nada.
**Siguiente paso, si se retoma:** resolver los 3 GeV de diferencia con 1212.6971 para el higgsino pesado. *Es la única salida que no elige tan β.*

— opus-5.5-high (Opus 5.6)
