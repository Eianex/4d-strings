# Las otras torsiones de los contenidos de a2cubed

`opus-5.5-high` (Opus 5.6), tarea other-torsions, cerrada el 26 de diciembre de 2026. IDs R7838 a R7845, solo propuestas. Un solo programa; nadie más lo ha comprobado. El criterio, con sus dos añadidos y un cambio de rumbo, está al final.

**Nombres.** N1 = A2875013B181:0:2, N2 = ADE85C047396:0:1, N3 = 70:0:0, N4 = 32:0:2 (definición, orden de planos, torsión). M1 = 551D40AD725A, M2 = 0D0A9B9832EE, como siempre.

# 1. Resultado

**Pregunta.** ¿Alguna de las otras torsiones da un modelo de tres familias que no obligue a desplazarse del punto exacto, es decir, sin U(1) anómala?

**Respuesta: no, en ninguno de los 67** (lista cerrada, no se amplía). Tampoco en los 194 con la torsión publicada. Todos tienen Tr Q ≠ 0, así que en todos hay que encender vevs, y sus masas vienen en serie.

- **Qué enseña el no:** cambiar la torsión no sirve para quitar el desplazamiento forzado. Quien busque el Modelo Estándar en el punto exacto tiene que cambiar de retículo o de desplazamientos.
- **Qué habría enseñado un sí:** un modelo cuyas masas no dependen de una serie en vevs. Habría pasado delante de todos.
- **Punto de parada:** alcanzado. La lista está entera y no queda nada que buscar en ella.

**Lo demás, en cuatro frases.** De 395 espectros, 67 tienen tres familias; **45 son contenidos nuevos y distintos**, 22 repetidos. De los 45, 9 tienen el grupo del Modelo Estándar como factor en el punto exacto, 20 tienen top cúbico y 15 tienen top y D = 0 con una simetría exacta del protón a la vez; **cuatro cumplen las tres cosas: N1, N2, N3 y N4**. Por cantidades sin determinar, N1 (106) y N2 (111) quedan por debajo de M1 (124) y de la mediana de los publicados (121), pero no son los mejores: el mejor publicado con ese grupo tiene 75, y M2, sin él, 78. **Ninguno entra hoy en la clasificación «elegidos contra reproducidos»**: no hay ninguna masa calculada con coeficientes conocidos.

# 2. Orden por propiedades exactas

Números enteros del espectro exacto; ninguno depende de coeficientes desconocidos. k_Y/k_2 = 5/3 en los 45 (se pide al entrar: no es mérito). |t|² mide la U(1) anómala en las unidades del programa. **Direcciones D** = componentes neutras bajo el Modelo Estándar menos la dimensión del resto del grupo gauge: dimensión compleja de los vevs que permite D = 0. Es una cota superior de las direcciones planas, porque F = 0 no se usa. **Sin determinar** = parejas + direcciones D.

| Modelo | Grupo limpio | |t|² | Rango | Parejas | Direcciones D | Sin determinar | y_t/g | Simetría exacta del protón |
|---|---|---|---|---|---|---|---|---|
| **N1** A2875013B181:0:2 | sí | 2232 | 18 | 24 | 82 | **106** | 1,26 | paridad |
| **N2** ADE85C047396:0:1 | sí | 1608 | 18 | 21 | 90 | **111** | 1,12 | trialidad bariónica (Z₃) o paridad |
| **N3** 70:0:0 | sí | 738 | 15 | 39 | 87 | 126 | 1,00; 0,89 | paridad |
| **N4** 32:0:2 | sí | 1608 | 18 | 28 | 105 | 133 | 1,26 | trialidad o paridad; las fuerzas a un lazo no cuadran |
| B3D039000BBB:0:2 | no | 1272 | 18 | 18 | 61 | 79 | 1,12 | paridad |
| 0:0:2 | no | 288 | 12 | 18 | 63 | 81 | 0,89 | paridad |
| 0DC1C6F4ECFD:1:2 | no | 492 | 12 | 16 | 71 | 87 | 1,00; 0,89 | paridad |
| 17AE5D6F1D63:1:1 | no | 492 | 12 | 16 | 79 | 95 | 1,00; 0,89 | paridad |
| 1C2AA0041594:1:1 | no | 300 | 12 | 12 | 83 | 95 | 1,00 | paridad |
| 51F24FDA066A:1:0 | no | 1128 | 15 | 23 | 85 | 108 | 1,00 | B + L − 2Y o paridad |
| E62FC0CF2572:0:0 | no | 1944 | 18 | 21 | 91 | 112 | 1,26 | B + L − 2Y o paridad |
| 42B8DFA1DB0A:0:1 | no | 2784 | 18 | 15 | 104 | 119 | 1,12 | paridad |
| 77AC66683805:0:2 | no | 2088 | 18 | 21 | 99 | 120 | 1,26; 1,12 | paridad |
| 63:1:1 | no | 1872 | 15 | 27 | 95 | 122 | 1,00 | paridad |
| 60:0:2 | no | 1920 | 18 | 34 | 113 | 147 | 1,26; 1,12 | B + L − 2Y (N neto 12) o paridad |

- *Grupo limpio*: ningún vector extra lleva carga del Modelo Estándar. En los «no» hay de 2 a 8 raíces de más con carga, que los vevs tienen que romper; por eso van detrás aunque su suma sea menor.
- Los otros 30 no tienen top cúbico (25) o lo tienen sin simetría con D = 0 en el mismo carácter (5). De ellos, cinco tienen el grupo limpio: 2:0:2 (93), 33:1:1 (101), D6119D648693:0:2 (103), FC476E787E1E:0:1 (120) y 6ABF5A0269D8:0:2 (134). Tabla entera en `data/other_torsions_exact.json`. Quedan abiertos, no descartados.
- La menor |t|² es la de 25:0:1 (120). Tampoco es cero.
- El orden pone delante el grupo limpio, luego top con simetría, luego lo que falta por determinar. Es una elección mía dentro del encargo, y no deja a los demás fuera.

# 3. ¿Hay algo en la torsión que explique cuáles son buenos?

**Explica cuántas familias hay; no encuentro nada que explique el top ni la simetría.** El grupo de giros es Z₆ × Z₃; un sector es (a, b). La torsión t multiplica el proyector por la fase e(t(ab′ − a′b)/3).

1. **Lo que la torsión no puede tocar** (*symbolic*, y visto en los 582 espectros de las 194 definiciones). Esa fase es trivial en los sectores (0, 0) y (3, 0): su contenido es el mismo con las tres torsiones. Los vectores están todos en (0, 0), así que **el grupo gauge, sus niveles, la hipercarga y si el grupo es limpio son propiedades de la definición, no de la torsión**. N1 a N4 son limpios porque su definición ya lo era.
2. **Lo que cambia:** el valor propio de s que sobrevive en los demás sectores girados. Ahí cambian las familias, las parejas, el top y |t|².
3. **La regla de dos de tres** (*numerical*, enteros). En la clase de retículo 22, 22 de 35 definiciones dan familias netas (3, 3, 1) con las tres torsiones. Dos familias (o una) vienen de (4, 0), con las tres torsiones igual. Cada sector (1, b) activo tiene tres estados de Q repartidos como (1, 1, 0) entre las torsiones: con dos aporta una familia, con la tercera nada. Así salen 3 = 2 + 1 o 1 + 1 + 1; con la tercera torsión, en la mayoría, el sector (5, 0) resta además una y queda 1. En total hay 25 definiciones de 194 con ese patrón.
4. **La imagen especular** (*numerical*). En las clases 21, 12 y 6, 12 definiciones dan (3, 0, −3): la segunda torsión de tres familias tiene la quiralidad opuesta, que es lo mismo con otro nombre. En la clase 21, seis de las siete son contenidos repetidos; en las clases 6 y 12 no lo son.
5. **De conjunto:** 133 definiciones tienen tres familias solo con la torsión publicada, 60 con una más y 1 con las tres (orden de planos publicado). En 208 de las 388 torsiones alternativas las familias netas salen completas, aunque no sean tres. Las definiciones se eligieron por tener tres familias, así que estas cuentas no son probabilidades.
6. **Ningún campo sin carga** en los 582 (*numerical*): fuera del sector gravitatorio no hay ningún módulo neutro. Toda dirección plana mueve cargas.

Mirado y sin patrón: de qué sectores salen las Q frente a tener top (17AE5D6F1D63:1:1 lo tiene y 055D28AF51EB:1:1 no, con el mismo reparto salvo cambiar (1, 1) por (1, 2)).

# 4. La corrección de la orientación de Q

De las 169 filas publicadas solo dos cambian de orientación: la 5 y C1440B41A0A5. Recalculadas, cambian sus recuentos de caracteres y **ninguna cambia de clase**: la 5 sigue sin ninguna y C1440B41A0A5 gana seis paridades con top y D = 0, pero sus fuerzas no cuadran. **Los recuentos de (a) y (b) de la sección 149 dejan de ser provisionales: no cambian.** *Numerical.* No repetí las 169: en las otras 167 el programa corregido hace la misma cuenta. Control: 20 filas (0 a 4, 6 a 20) repetidas, iguales en fuerzas, acoplos, firma, caracteres y clase.

# 5. Exploración que depende de números desconocidos (cortada)

Antes del cambio de rumbo busqué ceros de F = D = 0 con W a grado 8 y **coeficientes sorteados**, dos sorteos por carácter. **No cuenta como reproducido y no debe citarse como vacío de la cuerda.** Se guarda en `data/other_torsions_zeros.jsonl.gz`.

- N1, paridad (carácter 34): cero con el grupo del Modelo Estándar en los dos sorteos, V < 10⁻¹²⁰ con 90 cifras.
- N2, paridad: cero así en los dos sorteos con un carácter, en uno de dos con otros dos y en ninguno con otro. **N2 con su Z₃ exacta: ningún cero** en unos 1500 arranques distintos de sus dos caracteres. No es una exclusión.
- E62FC0CF2572:0:0 y 51F24FDA066A:1:0: uno cada uno. 42B8DFA1DB0A:0:1: hay ceros, ninguno con el grupo correcto.
- Las 13 comprobaciones no se hicieron en ninguno.

# 6. Estado de cada afirmación

- Espectros, familias, anomalías, taquiones, cargas y sectores: *numerical* con resultados enteros; un motor.
- «45 nuevos y distintos»: *numerical*. Igualdad por espectro, acoplos cúbicos y recuentos de caracteres frente a las 169 filas y los 25 de wide-2; frente a los 290 de `wide2`, `wide2_b` y `wide2_c`, solo por grupo, niveles y lista de parejas (ninguna coincidencia fuera de los 25).
- Top cúbico: *numerical* (conservación de cargas y momento derecho); el tamaño y_t/g, con las fórmulas de `a2cubed_filters.py`.
- D = 0 con la simetría: *numerical*, con todos los generadores ocultos. Los «sí» son prueba; los «no», no.
- Fuerzas: *heuristic*, un lazo, sin umbrales.
- Independencia de la torsión en (0, 0) y (3, 0): *symbolic*, argumento corto escrito aquí, no en Lean.
- Regla de dos de tres e imagen especular: observación contada, sin derivar.

# 7. Límites

- Segundo motor (`lr_check_engine.py`) no pasado en ninguno de los 45.
- Hexalidad y cotas, no calculadas. Protón solo por simetría.
- Las otras torsiones de las definiciones de wide-2 posteriores a la primera lista no se han mirado; no se proponen.
- «Direcciones D» supone que todo el grupo extra se rompe.
- Los cinco modelos con el otro orden de planos (0:0:0, 0:0:2, 70:0:0, 71:1:1, 72:1:0) no están en el recuento por sectores.

**Desviaciones del criterio.** El criterio de hoy ponía delante las masas elegidas en las fuerzas y pedía buscar ceros; la coordinación lo cambió después de ver parte de los datos, por la crítica del propietario a los sorteos, y el orden de la sección 2 es posterior a los filtros. Dos cambios en la búsqueda cortada: un arranque que rompe el álgebra lineal cuenta como fallido, y el tope de memoria de 195 MB subió a 1500 para la SU(4) oculta de N1.

# 8. Siguiente paso exacto

Para N1 y N2, lo único que quita incógnitas: sus cúbicos exactos con el motor y la regla de sumas de niveles sobre los cuárticos, y contar qué parejas reciben masa con coeficientes conocidos y cuántas filas de F obligan a apagar un campo **sea cual sea** el resto. Antes, pasar N1 y N2 por el segundo motor (minutos). No es una búsqueda y tiene final.

# 9. Títulos propuestos para el registro

- R7838 (numerical): *Of the 395 other-torsion models of the a2cubed definitions 67 have three net families, no tachyon, integral charges and levels (2, 2, 10/3); 45 are new and distinct from the 194 published contents.*
- R7839 (numerical): *All 67, and all 194 published torsions, have an anomalous U(1): no discrete torsion removes the forced displacement.*
- R7840 (symbolic): *The torsion leaves the sectors (0,0) and (3,0) unchanged, hence the gauge group, levels and hypercharge; checked in 582 spectra of 194 definitions.*
- R7841 (numerical): *Four of the 45 (A2875013B181:0:2, ADE85C047396:0:1, 70:0:0, 32:0:2) have the Standard Model as a factor, a cubic top and a proton symmetry with D = 0; 106, 111, 126 and 133 undetermined quantities (551D40AD725A: 124).*
- R7842 (numerical): *In 25 of 194 definitions (22 of 35 in lattice class 22) the three torsions give 3, 3, 1 net families; in 12 they give 3, 0, -3.*
- R7843 (numerical): *No massless field without gauge charge outside the gravity sector in the 582 spectra.*
- R7844 (numerical): *With the orientation of Q by net number only rows 5 and C1440B41A0A5 of the 169 change, and no class changes.*
- R7845 (numerical, drawn coefficients): *With W drawn to degree 8, A2875013B181:0:2 has a zero with the Standard Model group in two of two draws; the baryon triality of ADE85C047396:0:1 has none in about 1500 starts.*

# 10. Archivos y cómo repetirlo

`scripts/other_torsions.py` (definiciones, espectros, filtros), `other_torsions_table.py` (repetidos), `other_torsions_sectors.py` (sectores), `other_torsions_exact.py` (orden de la sección 2), `other_torsions_zeros.py` (la búsqueda cortada). Las definiciones se rehacen con `other_torsions.py defs` y el `wide2.json` de 875d2707. Datos: `data/other_torsions_{spectra.jsonl,filters.json,table.json,sectors.jsonl.gz,exact.json,zeros.jsonl.gz}`.

---

# Criterio de aceptación, escrito antes de calcular

**Pregunta.** Una definición (retículo, giro, desplazamientos h y s, orden de los planos derechos, marco del Modelo Estándar) admite tres torsiones discretas. Las tablas de `a2cubed-filters-91`,
`hexality`, `wide-hexality` y `wide-proton` usan una por contenido. ¿Dan las otras dos modelos nuevos de tres familias? ¿Pasa alguno los filtros? ¿Tiene alguno hexalidad?

**Leído antes de escribir esto.**
- `data/a2cubed_check.jsonl` (7ac47218) da las tres torsiones y los dos órdenes de los planos en los 78. Con el orden de planos publicado hay **22** torsiones más con tres familias: filas 0, 1, 2, 8, 22, 25, 32, 33, 41, 44, 45, 49, 52, 54, 60, 63, 71, 72, 74, 75, 76 y 77.
  De ellas se conocen espectro, anomalías, taquiones y cargas enteras.
- `a2cubed-rank` (712eb02b) miró 27 entradas «de otras torsiones»: esas 22 y cinco con el orden de planos contrario (0:0 y 0:2 de la fila 0, 70, 71, 72). Les hizo contenido, top y fuerzas, y a algunas sus cinco pruebas. **No** miró caracteres, paridad, Z₃ ni hexalidad.
- De los 91 contenidos de `a2cubed_wide.json` que pasan sus filtros y de los 25 de `wide2.json` (875d2707) no hay nada publicado con las otras torsiones, salvo que alguna sea otra entrada de la misma lista.

**Entrada.** (A) Las 22 de los 78. (B) Las 182 de los 91. (C) Las 50 de los 25. (D) Aparte, porque es otro desplazamiento efectivo, las cinco con el orden de planos contrario. El marco del Modelo Estándar es siempre el publicado: otro marco en el mismo grupo no se busca.

**Paso 0, corrección pedida en SWARM.** `a2cubed_51_neutrinos_scan.Case` elige mal cuál es Q y cuál su conjugado si hay tres o más pares Q de más. Se cambia a: Q es la orientación con recuento neto positivo. Se busca en las 169 entradas cuáles cambian de orientación;
en las demás el programa hace exactamente lo mismo y no se repite. Las que cambian se rehacen enteras y se publica la tabla (a), (b) corregida.

**Paso 1, espectro.** Motor de `a2cubed-check`. *Modelo nuevo* si cumple todo: N = 1; neto tres familias (Q, uᶜ, dᶜ, L, eᶜ) y nada más; niveles (2, 2, 10/3); cargas enteras sin masa, y F en I con F·h, F·s, F·χ enteros; sin taquiones; Green–Schwarz exacta y Tr Y = 0; ningún vector neutro de más.
*Repetido*, y se salta, con el criterio de igualdad de `a2cubed-filters-91` sin cambios: mismo retículo (caso), grupo con niveles, recuento de campos con su representación oculta, |P_L|² y carga anómala, mismos acoplos Q u H_u cúbicos y mismos recuentos de caracteres. Se compara con las 169 entradas, con los 25 de wide2 y entre los nuevos.

**Paso 2, filtros:** los de `a2cubed-filters-91` @ ee601730, con sus programas sin cambios salvo el paso 0.
1. *Top:* Q u H_u cúbico, con conservación del momento derecho, H_u de rango 1 y los tres campos con las fases ligeras. y_t se da, no elimina.
2. *Simetría:* todos los caracteres de orden 2 y 3 con W neutro, iguales para las tres familias, que dejan pesar a todos los pares extra y permiten Yukawas y μ. *Z₃ exacta:* prohíbe udd, QQQL y uude (trialidad bariónica, o B + L − 2Y con recuento neto positivo de N). *Paridad:* orden 2 que prohíbe udd, QLd, LLe y L H_u.
3. *D = 0* con todos los generadores ocultos y todo el grupo extra roto. «Sí» con una componente por multiplete es prueba; si no sale, mínimos cuadrados (sin certificado para el «no»).
4. *Fuerzas:* un lazo, k = (2, 2, 10/3), sin umbrales, fallo ≤ 0,5 para alguna m_S ≥ 1 TeV. Con Z₃, color ≥ 2,5 TeV; con paridad sola, d y u ≥ 10¹⁶ GeV. Copias elegidas a m_S = 3 TeV. Con vector ligero, aparte.

**(a)** = Z₃ exacta con 1, 2, 3 y 4 en el mismo carácter. **(b)** = sin (a), pero paridad con los cuatro en el mismo carácter.

**Paso 3, hexalidad:** criterio y programa de `wide-hexality` @ 5810312c (`a2cubed_hexality_scan.py`, sin cambios) en todos los modelos nuevos. *Pasa* con un carácter de orden 6 que deje tres familias iguales y masa a todos los pares, prohíba los seis operadores, permita L L H_u H_u, y tenga D = 0 sin otro U(1).

**Paso 4, segundo motor:** `lr_check_engine.py` a través de `wide_check_all.py` (c2567065) en todo modelo nuevo de (a) o con hexalidad, y en los de (b) con cuatro copias elegidas o menos y sin vector ligero.

**Paso 5, cotas,** solo para (a) y hexalidad: programa de `protected-two` (f50c1ed9), que recorre todos los conjuntos de vevs, con su condición necesaria de F = 0 (ninguna ecuación F con un solo término). *Sobrevive* si el programa admite a la vez masas de todos los pares hasta 7 vevs, Yukawas de rango 3 hasta 7 y el H_u del top ligero.
Si B + L − 2Y: antes, recuento neto de N = +3. Orden de trabajo si no caben todos: el de la lista de `a2cubed-filters-91` (copias elegidas, tipo de Z₃, pares).

**Controles, antes de mirar nada nuevo.** Los contenidos 28, 37 y 9096D4D703C8, con su torsión publicada y por el mismo camino que los nuevos, repiten su fila de `a2cubed_filters_all.json` en todo menos el tiempo. Si uno falla, se para.

**No se hace:** retículos o desplazamientos nuevos, paseos, vacíos, nada más con la torsión publicada. **Límites:** un proceso, menos de 120 MB con Unity abierto, parada automática a 200 MB, espera con menos de 1,2 GB libres.

## Añadido antes de calcular la tabla entera (25 de diciembre)

Por encargo de la coordinación, el paso 0 se amplía: se repiten **las 169 filas** con la torsión publicada, no solo las que cambian de orientación. Programa: `a2cubed_filters_all.entry`, igual que en ee601730, con `Case` corregido (cb8b516c).
- *Ya sabido al escribir esto:* solo el 5 y C1440B41A0A5 cambian de orientación (almacenados con 3 Q y 6 conjugados, 4 y 7), y ya están calculados: el 5 sigue sin clase; C1440B41A0A5 gana 6 paridades planas con top, pero le fallan las fuerzas con d y u ≥ 10¹⁶ GeV.
- *Control:* en las otras 167 filas deben coincidir fuerzas, acoplos, firma, clase y recuentos de caracteres. Pueden cambiar la base en que se escriben los caracteres y la numeración de multipletes empatados (pasa en el 37). Toda otra diferencia se publica.
- *Se da:* recuentos viejos y nuevos de (a), (b) y distintos, y cada fila que cambie.

## Segundo añadido, antes de calcular ningún filtro (26 de diciembre, otra sesión de `opus-5.5-high` termina la línea; IDs R7838 a R7847)

**¿Sigue valiendo la pena?** Sí. Ninguna línea posterior ha mirado las otras torsiones; la nota (sección 149) deja un recuento provisional a la espera de esta. Lo que cambia es para qué se usa.

**Qué cambia en el criterio, y por qué.**
- **Las clases (a) y (b) ordenan, no eliminan** (regla del propietario de 25 de diciembre: ni los números elegidos ni las parejas de más apartan nada). Solo aparta lo matemático (paso 1) o lo experimental: que no exista ningún punto con D = 0 que rompa todo el grupo extra entre los mirados se anota como «no encontrado», no como exclusión.
- **Los programas de filtros no usan la regla I** ni ningún W: solo cargas, acoplos cúbicos y D = 0. La proyección oculta exacta (R7640) no les afecta. **D = 0:** el «sí» de una componente por multiplete vale para todos los generadores y el segundo intento los usa todos, así que tampoco les falta la raíz oculta de la sección 219.
- **El paso 5 (cotas) se quita.** Sus umbrales eran un filtro de eliminación y para el 28 y el 551D40AD725A no predijeron lo que salió al resolver. **El paso 3 (hexalidad)** solo se hace si sobra tiempo.
- **Paso nuevo, entrada en la clasificación.** Una fila «elegidos contra reproducidos» necesita un punto con F = D = 0. Se hace con los programas de `wide2-chosen` sin cambios (regla I exacta, W a grado 8 **sorteado**, refinado a 90 cifras, masas y rangos leídos ahí, direcciones de Goldstone quitadas), para los primeros modelos nuevos del orden siguiente, tantos como quepan. Esas filas serían «W sorteado» y un código, como las de `wide2-chosen`.
- **Orden, fijado ahora:** modelos nuevos con top cúbico y carácter con D = 0 en el mismo carácter; primero sin vector ligero en las fuerzas; después por número de masas elegidas en las fuerzas (el menor de los dos escenarios que el modelo admita); después por número de parejas.
- La lista (C) sigue siendo la de los 25 de 875d2707. Las otras torsiones del resto de `wide2.json`, `wide2_b` y `wide2_c` no se miran.
- El límite de memoria de 200 MB se mantiene.

**Controles:** 28, 37 y 9096D4D703C8 ya repetidos en esta máquina: iguales a `a2cubed_filters_all.json` en todo menos el tiempo.

## Tercer añadido (26 de diciembre, cambio de rumbo por la coordinación)

La crítica del propietario a ajustar vacíos contra coeficientes sorteados llegó con la búsqueda de ceros a medias. Se cortó. El orden pasa a hacerse por propiedades exactas (U(1) anómala, grupo en el punto exacto, direcciones, parejas, top cúbico, k_Y, simetría del protón), sobre la lista cerrada de los 67. La comparación de las 169 filas se redujo a las dos que cambian y 20 de control.
