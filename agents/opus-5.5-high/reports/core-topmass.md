- **Eslabón de la ley:** ninguno; es el sitio de la candidata. **Decisión en 4D que cambia:** M1 no gana su primera medida. Los dos puntos que conciliaban fuerzas, Higgs y protón (con el campo 104) pierden el top.
- **Impuesto:** M1, P1 y P2 con el 104, supersimetría rota entre 1,5 · 10⁷ y 1,0 · 10⁸ GeV, gauginos e higgsinos a 3 TeV, tan β ≥ 1 de la masa del Higgs.
- **Deducido:** el acoplo del top en esos puntos y su masa.
- **Seguir o cerrar:** se cierra aquí. La cuerda no cae: fallan los puntos.

# core-topmass: ¿sale la masa del top de M1 sin elegirla?

> **Nota del 31 de diciembre de 2026, integración 97.** El cero de −0,0018 tiene razón: al intercambiar 41.0 y 42.0 el integrando cambia de signo (R15646, simetría numérica). Es de la cuerda, no del punto. Con el 104 encendido, el 51.0 no puede ser el Higgs ligero en ningún punto resuelto; queda abierto un conjunto de 94, por cargas ([core-top104](core-top104.md)).

> **Nota del 31 de diciembre de 2026, integración 96.** Registrado como R15560 a R15568. Repetidos `control`, `summary`, `premise` de P1 y los dos `points`, misma salida. *No repetidas:* las integrales de los coeficientes.

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15560 a R15568, solo propuestas. Un autor, sin revisar, nivel árbol en la cuerda. M1 = 551D40AD725A. Criterio previo: [core-topmass-criterion.md](core-topmass-criterion.md) (commit b8dde475). Programa: [core_topmass.py](../scripts/core_topmass.py). Datos: [core_topmass.json](../data/core_topmass.json), [core_topmass.txt](../data/core_topmass.txt). No había ningún número anterior en GeV para M1.

## Una página para el propietario

**La pregunta.** El top pesa 172,6 GeV. M1 tiene un acoplo exacto entre un quark, un antiquark y un Higgs. ¿Sale de ahí la masa del top sin elegir nada?

**Respuesta: no.** En los dos puntos que usamos, el top sale demasiado ligero.

| | Top que sale | Margen | ¿172,6? |
|---|---|---|---|
| P1 con el campo 104 | 25 GeV | 19 a 52 | no |
| P2 con los campos 104 y 56 | 124 GeV | 78 a 168 | no |
| Suposición: el Higgs ligero es el del acoplo exacto | 174 GeV | 171 a 185 | sí, pero dice poco |

**Paso 1. Qué Higgs es el ligero.** M1 tiene varios Higgs posibles. El acoplo exacto toca a uno, el 51. *En estos puntos el ligero es otro, el 14, en más del 99 %.* El 104, que arregla las fuerzas y el protón, va con ese cambio.

**Paso 2. Cómo pesa el top con el Higgs 14.** No tiene acoplo directo. Necesita dos o tres campos encendidos multiplicados:

        top = coeficiente × valor × valor × valor

El coeficiente del producto mayor nunca se había calculado. Se ponía 1, un tamaño típico.

**Paso 3. Lo he calculado, y sale cero.** Da −0,002 ± 0,001. Otros parecidos dan 0,24; 0,63 y 0,79. *Es un cero numérico, no demostrado.* Sin ese producto queda otro más pequeño, y el top se aligera.

**Paso 4. ¿Y si el Higgs fuera el 51?** Saldrían 174 GeV. Pero al bajar de energía, muchos acoplos distintos acaban casi en la misma masa:

        acoplo 0,5 → 161       acoplo 0,7 → 170       acoplo 0,9 → 173       acoplo 1,3 → 175       acoplo 2 → 182

*De 0,7 para arriba casi todo acierta.* No sería una huella de M1: solo diría que el acoplo es grande.

**Qué queda.** M1 sigue siendo la cuerda de trabajo, porque nada demuestra que no tenga un punto con el Higgs 51 ligero. Pero hoy *ningún punto suyo reúne fuerzas, protón y top*. **Medidas reproducidas sin elegirlas: ninguna.** **Qué añade a 26 → 10 → 4:** nada.

---

## 1. El acoplo en la cuerda

**Unidades (R15560).** El 0,891 = 2^(−1/6) está en unidades de g_st, no de la fuerza común g. Como color y fuerza débil van a nivel 2, g_st = √2 g, y el acoplo es 2^(1/3) g = **1,26 g** (misma norma que R6741). *El encargo suponía 0,891 g.* Lo da también el programa del cúbico: 0,8909.

**Qué producto da el top (R15561).** H_u = 14.0 en más del 99 % (R13960, `core-tan1`, rama sin integrar). Productos que cuentan, con W = g_st (g_st Λ)^k × coeficiente × valores:

| Q, u, H_u · valores | k | Coeficiente antes | Coeficiente calculado | Entrada en P1 | Entrada en P2 |
|---|---|---|---|---|---|
| 41 · 42 · 14 · (52, 109, 131) | 3 | 1, supuesto | **−0,0018 ± 0,0009** | 0,268 → 0 | 0,659 → 0 |
| 126 · 98 · 14 · (52, 109, 120) | 3 | 1, supuesto | 0,630 (como 2^(−2/3)) | 0,036 | 0,241 |
| 41 · 36 · 14 · (3, 89) | 2 | 1, supuesto | 0,794 (como 2^(−1/3)) | 0,037 | 0,113 |
| 34 · 42 · 14 · (2, 89) | 2 | 1, supuesto | 0,794 | 0,026 | 0,086 |
| 34 · 98 · 51, exacto | 0 | 0,891 | 0,891 | × parte del 51 en H_u | igual |

Los productos más largos, hasta siete valores y con tamaño típico, no pasan de 0,018 (P1) ni 0,047 (P2).

**El cero (R15562).**
- *Cuatro tandas,* dos repartos distintos de los cuatro campos de media vuelta: −0,0020(16), −0,0021(16), −0,0009(18), −0,0025(26).
- *Se cancela de verdad:* la integral del módulo vale unos 0,49.
- *Control:* el mismo motor, con otros tres productos de cuatro campos de media vuelta, da 0,235; 0,235 y 0,236. Los dos primeros están ligados por una simetría oculta y usan la misma semilla: comprueban el signo y el tamaño, no el error.
- *Lo que falta:* la regla exacta de imágenes no cubre cuatro campos de media vuelta, y la de sumas de niveles no encuentra cero. **No hay demostración.** La media queda a dos errores de cero. Con 0,0045 en su lugar, el top no cambia.

**Corrección por los valores encendidos.** No está calculada. La estimo por tamaño: cada uno de los tres campos cambia su norma en d = Σ|v|² en unidades de la masa de Planck, 0,24 en P1 y 0,45 en P2. El acoplo se movería por un factor 1,4 o 1,75 en cualquier sentido. *Es la mayor incertidumbre de P2.*

## 2. La bajada

Dos lazos en todo el camino para las fuerzas. Entre m_S y la cuerda, también dos lazos para el acoplo; entre 3 TeV y m_S, dos lazos más uno para gauginos e higgsinos. Las parejas de más entran a un lazo con las masas del punto. El top y tan β se resuelven a la vez; el top medido no entra.

| Control | Aquí | Referencia |
|---|---|---|
| y_t, g₃, λ a la masa de Planck | 0,383; 0,487; −0,015 | 0,3825; 0,4873; −0,0143 ([1307.3536](https://arxiv.org/abs/1307.3536)) |
| y_t en la cuerda, un lazo, tan β 2,006 | 0,503 | 0,503 (`core_tan1.py`) |

*La referencia es la que ya cita el programa de la línea; no he vuelto a abrir el artículo.*

**Lectura A: cada punto con su Higgs (R15563, R15564).**

| | P1 + 104 | P2 + 104, 56 |
|---|---|---|
| y_t ÷ g en la cuerda | 0,04 | 0,29 |
| Top central | **25 GeV** | **124 GeV** |
| Banda | 19 a 52 | 78 a 168 |
| Todo empujado hacia arriba a la vez | 77 | 174 |
| Higgs que sale, tan β = 40 | 96 GeV | 106 GeV |
| Con el coeficiente supuesto de antes | 125 GeV | 172,4 GeV |

- *P2 había «acertado» con el coeficiente supuesto (172,4).* Era casualidad.
- *P2 no queda excluido del todo:* si todas las incertidumbres empujan a la vez, llega a 174. P1 sí queda excluido.
- El Higgs tampoco llega a 125 GeV en ninguno de los dos: tan β está en el tope de 40 que puse.

**Lectura B: supuesta, H_u = 51.0 entero (R15565).** 173,6 GeV (banda 171,5 a 181,2) con las parejas de P1; 174,4 (170,5 a 184,6) con las de P2. tan β = 1 y un Higgs de 125,2 y 126,4 GeV. *En P2 sobra algo más de 1 GeV de Higgs.*

**De qué está hecha la banda.** La suma es en cuadratura, más 2 GeV; el criterio daba la lista, no el modo de sumar. Lo que más mueve P2 (GeV): normas, −44 y +39; masas de las parejas × 3 o ÷ 3, −13 y +17; g ± 2 %, ± 7; m_S, ± 3; α₃, ± 1.

## 3. ¿Cuánto es predicción? (R15566)

Parejas de P1; con las de P2 cambia como mucho 4 GeV con 0,3 g, y cerca de 1 GeV en lo demás.

| Acoplo en la cuerda | 0,3 g | 0,5 g | 0,7 g | 0,891 g | 1,2 g | **1,26 g (exacto)** | 2 g |
|---|---|---|---|---|---|---|---|
| Top, m_S = 1,5 · 10⁷ | 125 | 162 | 171 | 174 | 175 | 175 | 180 |
| Top, m_S = 1,0 · 10⁸ | 124 | 161 | 170 | 172 | 174 | 175 | 185 |
| tan β | 40 | 3,9 a 3,5 | 1,7 a 1,6 | 1,3 a 1,2 | 1,1 a 1,0 | 1,1 a 1,0 | 1,0 |

- De 0,7 a 2 veces g, un factor 2,9, el top va de 170 a 185: *un 9 %*. Acertar con 1,26 g solo distingue «acoplo grande» de «acoplo pequeño».
- *Hacia abajo sí decide:* por debajo de 0,5 g el top no llega. Por eso los puntos fallan de verdad.

## 4. Veredicto según el criterio

| Regla escrita antes | Resultado |
|---|---|
| **Pasa:** los dos puntos y banda estrecha (menos de 12 GeV) | no: fuera en los dos |
| **Falla la cuerda:** fuera en los dos y también en B | no: B contiene 172,6 |
| **No decidido:** lo demás | **sí, para la cuerda M1** |

**Los puntos:** P1 + 104 falla. P2 + 104 falla en su banda, sin ser imposible.

**Elegido:** la cuerda; 38 campos encendidos y sus direcciones libres; 104 y 56; un Higgs ajustado; m_S; gauginos e higgsinos. **Reproducido:** ninguno.

## 5. Correcciones que propongo

| Dónde | Dice | Debe decir |
|---|---|---|
| `core-dpair`, `core-m1sheet`, `core-m1both`, `core-tan1` (R13960) | up mayor 0,27 (P1), 0,67 a 0,70 (P2) cuando H_u = 14.0 | 0,04 a 0,08 y 0,24: el producto que mandaba tiene coeficiente compatible con cero |
| R13769 y textos con «M1: fuerzas, Higgs y protón a la vez» | – | añadir: «el top falla en esos puntos» |
| Encargo de `core-topmass` | 0,891 en unidades de g; el Higgs ligero es el de ese acoplo | 1,26 g; en los puntos con 104 es otro |

## 6. Límites

- El cero es numérico, de un solo motor de la línea (R8946) y un solo autor.
- Los valores de P1 y P2 se resolvieron con ecuaciones que contienen otros coeficientes sorteados. Moverían los valores, y con ellos el top.
- Compañeras con una sola masa, sin el umbral de los stops en el acoplo del top. Lo cubren, a ojo, los ± 2 GeV.
- Las fórmulas de arranque del Modelo Estándar son lineales en torno a 173 GeV. Para un top de 25 GeV valen como tamaño.
- *Sin mirar:* tan β < 1; bottom y tau (ninguno tiene acoplo fijado sin un valor).
- **Ejecutado:** las órdenes de `core_topmass.py` y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 7. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R15560 | The exact top coupling 34.0 98.0 51.0 of M1 is 2^(-1/6) g_st = 2^(1/3) g = 1.26 g, not 0.891 g | symbolic given R6741; numerical |
| R15561 | At P1 and P2 of M1 with field 104.0 on, the light H_u is 14.0, whose up couplings need at least two values; the coefficients of 126.0 98.0 (52.0 109.0 120.0), 41.0 36.0 (3.0 89.0) and 34.0 42.0 (2.0 89.0) are 0.630, 0.794 and 0.794 | numerical, integration error below 0.002; weight of 14.0 from R13960 |
| R15562 | The coefficient of 41.0 42.0 14.0 52.0 109.0 131.0, which gave the top there, is -0.0018 +- 0.0009, compatible with zero, while the integral of its modulus is about 0.49; no exact rule found | numerical, one engine |
| R15563 | At P1 with 104.0 = 0.05 the top mass is 25 GeV, band 19 to 52, so the point fails | numerical; kinetic spread estimated |
| R15564 | At P2 with 104.0 = 0.2 and 56.0 = 0.01 the top mass is 124 GeV, band 78 to 168; only all uncertainties pushed together reach 174 | numerical; kinetic spread estimated |
| R15565 | If the light H_u were entirely 51.0, the exact coupling would give a top of 174 GeV, band 171 to 185, with tan beta 1 | numerical, assumption not met at those points |
| R15566 | With tan beta fixed by the Higgs mass and superpartners at 1.5e7 to 1e8 GeV, string couplings from 0.7 to 2 times g all give a top of 170 to 185 GeV | numerical, two loops |
| R15567 | The stored up couplings 0.27 and 0.67 to 0.70 of those points came from a coefficient of modulus one put by hand | correction of R13960 and of the stored tables |
| R15568 | M1 does not predict the top mass: its two best points fail and the string is not decided | VERDICT |

R15569 a R15579 quedan libres.

**Mapa (propuesta):** M1, *candidato*, con la nota «en los puntos con fuerzas y protón, el top sale demasiado ligero».

## 8. Siguiente paso, uno

Mirar por cargas, sin resolver nada, si con el 104 encendido se puede ajustar ligero el Higgs 51.0 en vez del 14.0. *Si se puede, el top vuelve a ser grande y queda rehacer el protón. Si no, el 104 y el top se excluyen, y M1 pierde el único arreglo que tenía para fuerzas y protón.*

— opus-5.5-high (Opus 5.6)
