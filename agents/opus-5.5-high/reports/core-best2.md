- **Eslabón de la ley:** ninguno; es el sitio de la candidata. **Decisión en 4D que cambia:** cuál es la cuerda de trabajo.
- **Impuesto:** puntos y resultados guardados, supersimetría, campos encendidos, masa de las compañeras (1,5·10⁷ a 10⁸ GeV). Ningún punto nuevo.
- **Deducido:** en ningún punto que siga en pie está calculada la masa del top; donde sí se calculó (M1 con el campo 104), falla.
- **Seguir o cerrar:** se cierra «M1 va primera». Se sigue con una cuenta de cargas en M62 (abajo).

# core-best2: ¿cuál es la cuerda de trabajo, ahora que falla el top de M1?

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. R15740 a R15747. [Criterio](core-best2-criterion.md), escrito antes de la tabla.

> **Nota del 31 de diciembre de 2026, integración 102.** Calculado después el top de M56: 152 GeV, de 118 a 170, contra 172,6 ([core-top56](core-top56.md), R16594). Contaba seis productos y dos integrales; son dos más cinco, y faltaba una sola (R15742). El orden no cambia.

## Para el propietario

**Respuesta: sin primera.** Contando solo lo exacto y lo calculado, las cuatro tienen algún fallo en sus puntos guardados. Ninguna queda descartada como cuerda.

1. El top toma su masa del Higgs ligero. La cuerda fija de forma exacta un acoplo grande para *un* Higgs concreto.
2. Pero cada cuerda trae varios Higgs, y hay que saber *cuál* queda ligero. Lo decide una tabla de masas con coeficientes que en parte están supuestos.
3. Por eso el top es «supuesto» en las cuatro, salvo en M1 con el 104, donde está calculado y sale mal.

✓ pasa y ✗ falla, exacto o calculado · c supuesto · – sin calcular

| | M1 sin 104 | M1 con 104 | M56 | M61 | M62 |
|---|---|---|---|---|---|
| 3 familias / solo 12 fuerzas | ✓ ✓ | ✓ ✓ | ✓ ✓ | ✓ ✓ | ✓ ✓ |
| fuerzas se unen | c | c | ✗ | c | c |
| parejas de más pesadas | c | c | c | ✗ | ✗ |
| protón | ✗ | c | c | c | c |
| **top** (a exacto, b calculado, c supuesto) | **c** | **b ✗** | **c** | **c** | **c** |
| **masa del top, GeV** (medida 172,6) | 175 o 35 a 55 | 25 y 124 | no calculada | 174 a 172 con lo exacto; 158 a 185 con lo supuesto | no calculada |
| charm | c | ✗ | c | c | c |
| strange y muon / neutrinos | c c | c c | c c | – c | – c |
| sin cargas sueltas | ✓ | ✓ | – | ✓ | ✓ |
| equilibrio | ✗ a 10 campos | ✗ a 10 | ✓ a 4 | ✓ a 6 | ✓ a 7 |
| **pasan / fallan** | **3 / 2** | **3 / 3** | **3 / 1** | **4 / 1** | **4 / 1** |

El equilibrio no es comparable: solo M1 se ha mirado hasta diez campos.

**Lo más prometedor para el top es M61:** con sus productos exactos sale cerca del valor medido. No está calculado del todo, y le quedan dos parejas de partículas sin masa.

**La cuenta que decidiría:** en M62, si la pareja de Higgs que queda sin masa recibe algún producto por encima de ocho campos. Es contar cargas, sin integrales. Si lo recibe, M62 pasa a ir primera; si no lo recibe nunca, M62 cae y sigue sin haber primera.

## El top, cuerda por cuerda

g_st es el acoplo de la cuerda; en M1, M61 y M62 el acoplo directo vale 0,891 g_st = 1,26 g, exacto. Mezclas: `core_best2.py higgs`, 8 sorteos de lo supuesto por punto.

| Cuerda | Higgs ligero que acopla al top | Acoplo del top | Por qué esa etiqueta | Integrales que faltan |
|---|---|---|---|---|
| M1 P1, P2 sin 104 | 51.0 o 14.0, casi empatados | 0,891 g_st (51.0) o 0,043 y 0,070 g_st (14.0) | Las dos masas que compiten (14.0·39.1 con seis campos, 51.0·53.0 con siete) son supuestas: 1,1·10⁻³ y 1,3·10⁻³ en P1, iguales en P2 | 2 |
| M1 con 104 | 14.0, más del 99 % | 25 GeV (19 a 52) en P1, 124 (78 a 168) en P2 | (b): un producto exacto con el 104 hace pesado al 51.0 (R15563, R15564) | – |
| M56, 28 valores | 100, de 0,79 a 1 | 0,29 a 0,78 g en los sorteos guardados | El Higgs es firme: el 60 pesa por un producto exacto. El acoplo del top no se ha calculado nunca | 2 (6 productos, iguales por la simetría de copias) |
| M61, 38 valores | 106.0 (80 %) y 11.0 (20 %) | 0,403 g_st solo con lo exacto; 0,337 a 0,519 con lo supuesto a su tamaño; 0,215 a 0,854 a tres veces | Al triplicar lo supuesto, el 106.0 baja hasta 0,25; y hay cuatro quarks Q ligeros sin saber cuál sobra | unas 6 (9 productos) |
| M62 reparada, 34 valores | 21.0, 85.0 o 94.1, según punto y sorteo | 0,001 a 0,86 g_st | De la tabla de masas de Higgs solo 94.0·37.0 es exacto | unas 20 |

Masas con el programa de `core-topmass`, solo con el acoplo del top (sin calcular bottom ni tau):

- **M1:** con el 51.0, 174,7 a 176,8 GeV; con el 14.0, 35 en P1 y 54 a 55 en P2.
- **M61:** 174,3 a 172,2 con lo exacto; 170,6 a 174,7 con lo supuesto a su tamaño; 158 a 185 a tres veces.
- Con un acoplo grande la masa casi no depende de él: por eso acertar cerca de 173 no es una prueba fuerte.

## Correcciones a `core-best`

1. «Primera, M1» se apoyaba en casillas supuestas. En M1, «parejas» usa 8 de 18 coeficientes sorteados (R13660).
2. **Protón.** El techo de M1 depende de tan β, y tan β sale del top. Sin 104 falla aun en el caso más favorable: hace falta al menos 1,0·10⁹ GeV y el techo es 1,5·10⁸ (R13847). Las demás pasan solo si tan β es cercano a 1, así que quedan en (c).
3. **Charm.** En M1 con 104, segundo y primer quark u salen con cociente 1,00 (P1) y 0,47 (P2); el medido es cercano a 0,003.
4. **M56.** El fallo de «fuerzas» es de su punto (4,2 a 4,3 frente a 0,5), no de la cuerda.

## Límites

- Todo es de puntos guardados. Sus ecuaciones se resolvieron con coeficientes en parte sorteados; eso afecta a las cuatro.
- M61 cumple el equilibrio hasta seis campos: a cuatro, una de cinco ecuaciones queda al 2 %.
- En las filas de M56, M61 y M62, varias casillas (fuerzas, charm, neutrinos, equilibrio) vienen de informes anteriores y no se han recalculado.
- Sin comprobar: la normalización de los campos (factor 1,4 a 1,75) en M61 y en M1 sin 104; la regla de ceros exactos en los productos nuevos de M61 y M62; las integrales que mezclan los Q; bottom y tau.

## Propuestas para el registro

| ID | Estado | Enunciado |
|---|---|---|
| R15740 | numerical | M1, P1 y P2 sin 104: 14.0 y 51.0 casi empatan como Higgs ligero y decide un par de coeficientes supuestos |
| R15741 | numerical | M1 sin 104: top 174,7 a 176,8 GeV si es el 51.0; 35 (P1) y 54 a 55 (P2) si es el 14.0 |
| R15742 | numerical | M56, 28 valores: Higgs ligero 100; el acoplo del top espera a 2 integrales independientes |
| R15743 | numerical | M62 reparada: el Higgs ligero cambia entre puntos y sorteos; top sin determinar |
| R15744 | numerical | M61, 38 valores: solo con productos exactos, acoplo 0,403 g_st y top 172,2 a 174,3 GeV; etiqueta (c) |
| R15745 | numerical | M1 con 104: segundo entre primer quark u 1,00 (P1) y 0,47 (P2) |
| R15746 | heuristic | La casilla del protón depende de tan β y por tanto del top; solo M1 sin 104 falla en el caso más favorable |
| R15747 | heuristic | Con solo casillas exactas o calculadas, ninguna de las cuatro va primera |

R15748 a R15759 quedan libres.

## Nota para el mapa

- **M1:** *candidato*. Top supuesto sin el 104; con el 104, calculado y falla. Deja de ir primera.
- **M56:** *candidato*. Higgs ligero firme, top sin calcular (2 integrales).
- **M61:** *candidato*. Top con apoyo exacto, 0,57 g; dos parejas sin masa.
- **M62:** *candidato*. Top sin determinar; una pareja de Higgs sin masa hasta ocho campos.
- Rótulo general: **sin primera**.

**Reproducir:** `core_best2.py` (`higgs`, `needs`, `m56`, `mass`); salidas y preparación en `data/core_best2.txt`, resumen en `data/core_best2.json`.
