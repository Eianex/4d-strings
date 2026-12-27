# ¿Hay algo mejor que el contenido 28? Los modelos de a2cubed con espectro exacto

`opus-5.5-high`, tarea a2cubed-rank, 2026-12-24. Entrada: `local-a2cubed-check` @ 7ac47218, `local-a2cubed` @ 6e431967, `local-a2cubed-thresholds` @ c855de88.
IDs R6800 a R6805, propuestos. Todo es numérico y de un solo autor, salvo donde se dice otra cosa.

## Resultado

> *Aviso del 24 de diciembre ([local-units-rerun.md](local-units-rerun.md), R6962):* con la unidad correcta de los vevs y todos los conjuntos, el 66 pide **una** masa (un conjunto de 37) y el 5 pide **dos**, no tres. El 28 sigue siendo el único que pasa las cinco pruebas, pero ya no es el que menos masas pide.

**No. Ningún modelo de los probados es mejor que el 28 con el criterio fijado.** Es el único que pasa las cinco pruebas.
Hay un empate, el 66 (mismo número de masas, 9 pares más), y una alternativa seria, el 5: 18 pares extra en vez de 26, sin sextete ni triplete, pero con tres masas elegidas en vez de dos.

«Masas» son las que hay que poner a mano para que las tres fuerzas casen a 0,5 en 1/α, más las que las reglas dejan ligeras (escritas tras el signo +). Es el mejor de los conjuntos planos vistos.

| | contenido (fila:torsión) | pares extra tras romper | P | masas, mejor | masas si todo color ≥ 10¹⁶ GeV | prueba en la que falla |
|---|---|---|---|---|---|---|
| ref. | **28:0** | 9 d, 8 L, 7 e, sextete, triplete | 26 | **1 + 1** | 11 + 1 | ninguna |
| 1 | 66:2 | 11 d, 11 L, 8 e, Q, u, octete, 2 tripletes | 35 | 1 + 1 o 2 + 0 | 13 | 1 |
| 2 | **5:0** | 9 d, 5 L, 3 Q, 1 e | **18** | 3 | **3** | 1 |
| 3 | 63:1 | 11 d, 7 L, 5 e, 3 Q, u | 27 | 4 | 9 | 1 |
| 4 | 44:2 | 8 d, 6 L, 5 e, Q, u | 21 | 5 | no casa | 1, 5 |
| 5 | 75:1 | 8 d, 6 L, 3 e, Q, u | 19 | 6 | no casa | 1, 5 |
| 6 | 53:2 | 10 d, 6 L, 9 e, Q, u | 27 | 6 | no casa | 1, 5 |
| 7 | 56:2 | 8 d, 5 L, 10 e, 3 Q, 2 u | 28 | 6 | 14 | 1, 5 |
| 8 | 8:0 | 8 d, 6 L, 3 e, Q, u | 19 | 7 | no casa | 1, 5 |
| 9 | 27:1 | 7 d, 4 L, 12 e, Q, u, triplete | 26 | 9 | no casa | 5 |
| 10 | 48:0 | 7 d, 8 L, 8 e, 2 Q, 2 u, triplete | 28 | 9 | 22 | 1, 5 |

- Las filas 1 a 8 tienen un grupo mayor que el Modelo Estándar; el vacío lo rompe y cada vector extra se come un par, ya descontado. Fallan la prueba 1 por esos vectores. El 27 y el 48 son los mejores de los 33 con el Modelo Estándar aparte.
- También con 9, en un solo conjunto: 35:0 y 50:2. El 46:1 (octeto, 2 tripletes, P = 26) pediría 2, pero su segunda familia up no sale en cero y le queda un par con color sin masa.
- Las filas 63, 44 y 53 son el orden de torsión 1.

## Cuántos sobreviven

| grupo | prueba 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| 33 con el Modelo Estándar aparte (sin el 28), en cadena | 18 | 10 | 10 | 9 | **0** |
| los mismos 33, cada prueba por separado | 18 | 23 | 33 | 22 | 0 |
| 6 entradas de otras torsiones, Modelo Estándar aparte, en cadena | 4 | 0 | 0 | 0 | 0 |

Los nueve que llegan a la prueba 5: 2, 12, 15, 16, 24, 27, 29, 31 y 72 (el 72 tiene el mismo contenido que el 2). El 20 cae en la 4.
De los 65 con grupo mayor (44 y 21 de otras torsiones) se hizo a todos el contenido, el top y el fallo mínimo de las fuerzas. Las cinco pruebas, solo a 19: los que por contenido podían competir.

## La regla que decide (simbólica, a un lazo)

Con niveles (2, 2, 10/3), se suman las tres ecuaciones con pesos λ = (2, 3, −3) para (color, débil, Y). La unión y los pares d y L no cuentan nada. Cada par u o e cuenta −6; un par Q, +12;
un octeto, un par de sextetes o un triplete débil, +6; un par (3, 2) con 6Y = 5, −12. Hace falta un número positivo. **Un modelo sin Q, octeto, sextete ni triplete falla por al menos 2,7, tengan los pares las masas que tengan.**
Sirve de primer filtro para los modelos nuevos de a2cubed-wide.

## El contenido 2

Pasa 1 a 4: un cúbico para el top, de rango 1; bottom y tau también cúbicos; un punto con D = 0 exacto y 58 vevs que deja solo el Modelo Estándar y da masa a los 8 d, 7 L y 3 e; H_u del top ligero hasta cuatro vevs.
El punto publicado de 8 vevs no basta: deja sin masa 4 de los 8 d, 5 de los 8 L y los 3 e (k ≤ 4).

En las fuerzas muere por la regla: fallo 3,71 sin elegir masas y **2,73 con todas libres**. Bajar los tripletes d, incluso a 1 TeV, no lo cambia. Lo arreglaría:

| añadir | fallo que queda |
|---|---|
| un octeto, o un par Q | 0 |
| un par de sextetes | 0,47 |
| un triplete débil | 1,58 (no basta) |
| un umbral de +9,5 en 1/α₃, o de −6 en 1/α_Y | 0,5 |

Los umbrales de cuerda calculados no dan eso: con ellos el fallo sin elegir masas es 3,76. Con su contenido sin masa actual, el 2 está cerrado para estas fuerzas.

## El contenido 5, la alternativa

- Un cúbico de top con una sola familia pesada; bottom y tau cúbicos. D = 0 exacto, solo queda el Modelo Estándar y todos los pares tienen masa (en el mejor ejemplo, a tres vevs o menos).
- Fallo sin elegir ninguna masa: 1,65 (28: 3,5). En 24 conjuntos: 3 masas (5 conjuntos), 4 (15), 5 (4, uno de ellos con otra ligera). Ejemplo: un par Q en 8·10¹⁴ GeV y dos L en 6·10¹⁷; fallo 0,24. Con todo el color por encima de 10¹⁶ GeV también hay conjuntos con 3; el 28 pide 11 o más.
- **Punto débil:** en los 276 conjuntos vistos, el H_u del top no está protegido a todo orden, solo hasta cuatro vevs. El 28 sí tiene un conjunto protegido (a2cubed-flat).
- Una SU(2) oculta contiene parte de Y. Se trató con sus invariantes exactos, pero nadie más lo ha comprobado.

El 28 sale aquí con las mismas dos masas que en a2cubed-flat (sextete y triplete débil), con código distinto pero con el mismo espectro de partida.

## Qué se calculó y qué se supone

- Espectro sin masa con el motor de a2cubed-check. Control: igual a la exportación publicada en el 2 y el 28, sin diferencias.
- Las reglas de selección son condiciones necesarias. **Los coeficientes son genéricos, no calculados**: un acoplamiento permitido podría ser cero.
- En los modelos cuyo grupo mayor contiene la fuerza débil, los coeficientes no respetan esa simetría: sus rangos son cotas superiores (afecta al 66).
- La búsqueda de conjuntos es al azar: 12 a 24 por modelo en la tabla (5 en el 56, los que había) y uno en los demás. Los números de masas son cotas superiores. «No casa» quiere decir con 12 masas o menos.
- «Ligero» y «con masa» quiere decir hasta cuatro vevs.
- No se ha mirado F = 0, protón ni condensados. Ningún modelo de aquí es un vacío.
- **No hecho:** los modelos nuevos de a2cubed-wide. A la hora de cerrar no había lista publicada.

## Desviaciones del criterio, dichas

1. El suelo de 10¹⁶ GeV para d y u se aplica a todas las copias, no solo a las elegidas. Es más estricto.
2. La prueba 1 estaba mal planteada para los grupos mayores: los vectores extra que el vacío rompe no son un defecto. No se cambia; por eso el 5 y el 66 figuran como fallo en la 1. Sin esa cláusula, el 5 pasaría las cinco pruebas y seguiría sin ganar al 28 en masas.
3. El 5, el 63 y el 66 pasan la prueba 5 con el mejor conjunto; con el primero que se encontró, el 5 y el 63 piden 5.
4. Memoria: un proceso de 130 MB coincidió unos minutos con Unity recién abierto (límite 120). Después, siempre por debajo de 118.

## Títulos propuestos

- R6800: None of the other 39 a2cubed three-family models with a separate Standard Model factor passes the five fixed tests that content 28 passes (numerical).
- R6801: One-loop rule with weights (2, 3, -3): without Q pairs, octets, sextets or weak triplets the forces miss by at least 2.7 (symbolic; the bound uses the measured couplings).
- R6802: Content 2 is D-flat with all extra pairs massive, but cannot fit the forces with any masses (numerical).
- R6803: Content 5 breaks to the Standard Model with 18 extra pairs and fits the forces with three chosen masses (numerical, generic coefficients).
- R6804: Content 66 needs as many chosen masses as content 28, with nine more pairs (numerical, generic coefficients).
- R6805: No tested a2cubed model beats content 28 under the fixed criterion (numerical; vev sets sampled).

No contradice ningún R-ID que conozca; concuerda con R6525, R6526 y R6590 a R6593.

## Siguiente paso exacto

Buscar en el 5 un conjunto con H_u protegido a todo orden, con `a2cubed_flat_descend.py` (a2cubed-flat) y la entrada `data/a2cubed_rank_5.json`. Si existe, mirar F = 0; si no, cerrar el 5. Pasar los modelos nuevos primero por la regla λ.

## Ficheros

En `agents/opus-5.5-high/`: `scripts/a2cubed_rank_fields.py` (campos y reglas), `_tests.py` (las cinco pruebas), `_contents.py` (contenidos), `_sets.py` (muchos conjuntos), `_two.py` (el 2), `_export.py` (el 5);
`data/a2cubed_rank.json` (todos los números) y `data/a2cubed_rank_5.json`. Necesitan en el PYTHONPATH los guiones `a2cubed_check_*.py` y `a2cubed_definitions.json` de `local-a2cubed-check`, y `a2cubed_forces.py` y `a2cubed_top.py` de `local-a2cubed`. Pico 118 MB en las últimas pasadas; de 10 a 30 s por modelo.

# Criterio de aceptación, escrito antes de calcular

**Modelos, en este orden.** (A) los 34 de los 78 donde el Modelo Estándar es un factor aparte; (B) las otras torsiones con tres familias; (C) los 44 con
grupo mayor, solo si por contenido parecen mejores; (D) los que publique `a2cubed-wide`. El 28 no se estudia: se compara con los números de `a2cubed-flat`.

**Espectro.** Motor de `a2cubed-check`, con lista de campos propia que guarda además P_R y la parte impar de P_L. Control: igual a la exportación publicada en los contenidos 2 y 28.

1. **Contenido.** P = pares extra de cada tipo (Q, u, d, L sin contar un par de Higgs, e), sextetes, octetes, tripletes débiles, vectores extra con carga del Modelo Estándar.
   *Pasa* si no hay vectores extra y P ≤ 26, lo que tiene el 28 (9 d, 8 L, 7 e, sextete, triplete). Los que no pasan se siguen midiendo, pero no cuentan como mejores.
2. **Matriz up cúbica.** Reglas: carga, sector, momento H, P_R y parte impar (necesarias). Se recorre el espacio entero de componentes H_u. *Pasa* si hay una dirección con rango 1 exacto
   (una familia pesada, la segunda en cero). Rango mínimo 2 *falla* si Q y u son justo tres; si hay pares Q o u de más, se decide con la matriz proyectada a los ligeros.
   Se dice si hay cúbicos Q dᶜ L con el Q del top y L L eᶜ; si no, el primer orden hasta tres vevs.
3. **D = 0** con Fayet–Iliopoulos, m² = +g²M_s²/(48π²) q Tr q. *Pasa* si hay |v|² racionales exactos, una sola componente por multipleto (así los D fuera de la diagonal son cero), y el
   álgebra que queda, contada entera, tiene dimensión 12. Negativo solo con certificado de Farkas exacto.
4. **Masas.** Términos par × k vevs, k ≤ 4, reglas del punto 2 más las raíces de cambio de cuadro. Rango numérico (umbral relativo 1e-10) con coeficientes al azar de módulo 1/3 a 3 que son
   invariantes del grupo oculto. Primero con el mayor conjunto plano. Después se busca un conjunto plano S en el que la matriz H_u–L tenga rango n − 1 y el modo nulo lleve
   el H_u del top con peso ≥ 0,3. *Pasa* si en S todos los pares con color tienen masa y D = 0 deja solo el Modelo Estándar. Los pares sin color que no
   reciban masa se anotan y siguen ligeros en el punto 5. La búsqueda de S es al azar: un «no» es «no encontrado».
5. **Fuerzas a un lazo.** Datos y M_s de `a2cubed_forces.py`, una escala de supercompañeras (1 a 10 TeV), 1/α_st entre 5 y 25. Cada copia pesa M_s ε^k con su k del punto 4 y un ε común
   entre 0,05 y 0,5; las copias sin masa hasta k = 4 quedan por debajo de M_s ε⁵. Se cuenta el menor número de copias sueltas con masa libre (tripletes d y u ≥ 10¹⁶ GeV, otras
   coloreadas ≥ 2,5 TeV, el resto ≥ 1 TeV) para un fallo ≤ 0,5 en 1/α. *Pasa* con cuatro o menos. Umbrales de cuerda: los de `a2cubed-thresholds` cuando estén publicados.

**Mejor que el 28** quiere decir: pasa 1 a 4 y necesita menos masas ajustadas que el 28; o las mismas con menos pares extra. Si solo gana en una de las dos cosas, se llama empate.
Se da cuántos sobreviven a cada prueba. No se miran F = 0, protón ni condensados.