# Auditoría de la regla I (atajo del espín oculto) y su sustitución exacta

Tarea `rule-i-audit`, `opus-5.5-high` (Fable 5.2), 25 de diciembre de 2026. IDs propuestos R7640 a R7649 (solo propuestas). Sin PR.
Los criterios del final se subieron antes de calcular (ae94a33d) y no se han tocado; las desviaciones están en §8.
Código: `scripts/hidden_exact.py` (regla exacta), `scripts/a2cubed_51_check_rules.py` (bandera `RULE_I`), `scripts/rule_i_audit.py`,
`scripts/rule_i_audit_551d.py`. Datos: `data/rule_i_audit_*`. Un proceso, pico de 1,6 GB.

## Resultado

**La regla I está sustituida por la proyección exacta sobre el grupo oculto entero, en multipletes completos, y pasa todas las
pruebas contra el segundo código con igualdad exacta. El atajo antiguo falla en 20 de los 26 contenidos con lista de campos
(ya en grado 6 o menos; en dos de ellos, en grado 4), y falla en los dos sentidos: quita términos verdaderos y deja pasar
términos que no están en ningún invariante.** Lo que cambia y lo que no:

1. **Los "298" de B565D9970A05 no son un desacuerdo.** Sobre un mismo conjunto las dos cuentas coinciden término a término. El
   segundo código cuenta 9 tensores con todas las patas y llama "neutra" a una pata sin carga bajo las raíces ocultas sin
   hipercarga (4524 = 3384 + 1140); `exact-higher` cuenta los 17 tensores de la tabla del primero con patas neutras bajo todas las
   raíces (4226). **Pero a la tabla "completa" de `exact-higher` le faltan todavía 3880 términos de masa y Yukawa con una pata
   de carga oculta, y conserva 803 que no están en ningún invariante.**
2. **551D40AD725A: nada de lo afirmado cambia de signo.** Las 12 ecuaciones F de un solo término de grado 8 siguen ahí, los 64 + 34
   ceros de grado 8 y 9 siguen siendo ceros de la W completa y ahora están guardados con nombres de campo. La ley de los sorteos
   era 0,5 a 1,5: "11 de 13" sale en el 39,5 % con esa ley y en el **17 %** con módulos entre 1/3 y 3.
3. **Techos.** B565D9970A05 (25 clases): cambian 12 clases, los rangos suben antes y **la clase 4 deja de caer** (10 caídas → 9).
   1D979620E344, 7F5B675CA9CA, 9096D4D703C8 y EE9FA312E5A0: idénticos, fila a fila. 36ABA3070535, C4FEBEC13A70 y FC476E787E1E:
   **no decididos** (bloques de más de 6000 monomios; orden en §6).
4. **zero-scan, mu-nogo y la cadena del contenido 28 no usan esta regla** (ningún import, directo ni indirecto): usan
   `a2cubed_orders` con su propia prueba de invariante. No cambian por esto; esa otra prueba no se ha auditado aquí.

Nada se aparta. Lo que mejora: un "siempre queda un par sin masa" ha caído (clase 4). Lo que empeora: varios ceros guardados lo
son de una W incompleta (B565D9970A05, ya conocido) y hay que volver a mirarlos contenido por contenido (§6).

## 1. La regla nueva

Para un monomio de estados con peso total cero se toma el multiplete completo de cada estado bajo todas las raíces de `c.hroots`
(también las que la paridad deja fuera y la que lleva hipercarga), se forman todos los monomios de peso cero de esos multipletes
(campos que conmutan: las copias repetidas quedan simetrizadas) y se calcula el núcleo de los operadores de subida de las raíces
simples. El monomio se admite si tiene coeficiente no nulo en ese núcleo. Los operadores salen de la lista de campos: la entrada
de E_a es +raíz(u(l+1)) con u y l los pasos que quedan hacia arriba y hacia abajo en la cadena de la raíz; en cada multiplete se
comprueba [E_a, F_b] = δ_ab H_a (pasa en los 26 contenidos, 0 fallos). El núcleo se calcula bloque conexo a bloque conexo.

* `RULE_I=exact` es ahora el valor por defecto; `RULE_I=shortcut` reproduce las tablas antiguas (comprobado: `b565_ceiling.json`
  sale igual en 35 de 35 filas); `RULE_I=off` no aplica nada más que G.
* Dos estados del octete de color tienen el mismo peso: su multiplete se deja fuera de los operadores. En ningún contenido lleva
  carga oculta, así que no afecta (`bad = 0` en los 26).
* Límite: un bloque conexo de más de 6000 monomios de peso cero para el cálculo y lo dice (`HIDDEN_BIG` lo sube; 6000 son 0,3 GB).
  Solo ha ocurrido con los multipletes de 9 componentes, a 8 vevs.
* Variante con color e isospín incluidos (`Group(c, "all")`): construida y comprobada en 24 contenidos; en 40 y 66 la lista de
  campos no cierra una cadena de raíz (aserción). **No se ha usado para ninguna cuenta.**

## 2. Pruebas contra el segundo código (todas con igualdad exacta)

| prueba | segundo código | aquí | ¿igual? |
|---|---|---|---|
| B565D9970A05, seis monomios de grado 6 | "I" con el atajo; un invariante, ±1/√6 | "I"; pasan con la exacta; un invariante, seis coeficientes ±1 (racional) | sí |
| 551D40AD725A, tres ejemplos (Yukawa, masa, W de grado 8) | "I" con el atajo, verdaderos | lo mismo | sí |
| B565D9970A05 clase 18, W por G S H P N, grados 3 a 10 | 21, 62, 10, 248, 732, 2752, 6405, 23 382 | iguales | sí |
| ídem, marcados y dentro de un invariante, grados 6 a 10 | 6, 6, 24, 468, 1740 | 6, 6, 24, 468, 1740 | sí |
| ídem, dentro de un invariante, grados 9 y 10 | 5935, 18 409 | 5935, 18 409 | sí |
| B565D9970A05, sus 9 tensores: términos, marcados, patas "neutras" | 97 888; 13 147; 80 302 | 97 888; 13 147; 80 302 | sí |
| ídem, marcados pero verdaderos | 4524 | 3384 (patas singlete) + 1140 (pata con carga solo bajo la raíz con hipercarga) = 4524 | sí |
| 551D40AD725A carácter 39, W dentro de un invariante | 16, 13, 10, 51, 107, 269, 608, 2780 | iguales | sí |
| ídem, marcados y dentro (grados 8, 9, 10); no marcados y fuera | 6, 2, 34; 0 | 6, 2, 34; 0 | sí |
| 551D40AD725A, sus 9 tensores: términos; marcados y verdaderos hasta grado 10 | 30 819; 1034 | 30 819; 874 + 160 = 1034 | sí |
| ídem hasta grado total 7, por tensor | 28: Md 2, 4; yd 2, 2; ye 4, 4; ML 10 | 28, el mismo reparto | sí |
| ídem, no marcados y fuera de todo invariante | 2 (ye, grado 10) | 2 (ye, grado 10) | sí |

En los grados 6 a 8 de B565D9970A05 su columna "dentro de un invariante" (152, 166, 2370) lleva quitados los 830 ceros de la lista
del primer código; sin quitarlos aquí salen 242, 712, 2584. No es una diferencia de regla.

**Las reglas G, S, H, P, N**: no se han derivado otra vez. Lo que hay es que dos códigos escritos por separado dan los mismos
conjuntos en todos los grados y tensores comparados (arriba). Eso descarta errores de programa, no un error común de enunciado.

## 3. Los 298 de B565D9970A05, resueltos

| conjunto | patas "neutras" si | marcados por el atajo y verdaderos |
|---|---|---|
| 9 tensores del segundo código (masas de pares y tres Yukawas, todas las patas) | sin carga bajo las raíces ocultas sin hipercarga | 4524 (suyo) = 4524 (aquí) |
| los mismos, patas singlete del grupo oculto entero | sin carga bajo todas | 3384 |
| los mismos, cualquier pata, regla exacta con las patas dentro | — | 3384 + 2788 = 6172 |
| 17 tensores de la tabla del primer código (patas elegidas por paridad; además A, A', B, B', F, R, MN, yn) | sin carga bajo todas | 4226 (`exact-higher`) = 4226 (aquí) |
| los mismos, cualquier pata, regla exacta | — | 4226 + 3880 = **8106** |

Las tres comprobaciones cruzadas dan cero: ningún término verdadero con su regla y falso con la mía, ninguno al revés, y los 1140
de patas con carga bajo la raíz con hipercarga están los 1140 en un invariante del grupo entero con las patas dentro.
Consecuencia para `exact-higher` (R7625 propuesto allí): su tabla "completa" es completa en W (2244 monomios, igual) pero no en
los tensores: **faltan 3880 términos** (por ejemplo MN 1022, B 404, Bp 274, Md 602, ML 200, R 624, Me 364) **y sobran 803** que el
atajo dejaba pasar sin estar en ningún invariante (477 con patas singlete, 326 con carga). En W sobran 1092 monomios, inocuos
porque el potencial los proyecta. Estado: numérico, dos códigos en lo comparable.

## 4. Otras formas de fallo del atajo

| forma | ejemplo más pequeño | dónde |
|---|---|---|
| (a) un multiplete de 4 componentes que solo forma singlete en su cuadrado (bidoblete SU(2)×SU(2): determinante) | B565D9970A05, grado 6 | 1D97, 2AD6, 47, 7F5B, 9096, B8CD, EE9F, CAE4, B565, BA98, 65, C4FE (en 1DA6 es el de 12 componentes, a la cuarta potencia) |
| (a') **triplete de SU(2) oculto**: su cuadrado es singlete (nuevo) | contenido 18: (15,0)(74,0)(91,0)(95,0)(95,2)(99,0), grado 6 | 18 y 66 |
| (a'') bitriplete SU(3)×SU(3), 9 componentes: su cubo es singlete (nuevo) | 36ABA3070535: … (83,4)(83,8), grado 6 | 36AB, C4FE, FC47 |
| (b) dos copias antisimétricas en un factor cerradas por otro (multipletes de 6 componentes con carga bajo dos factores; en 551D40AD725A, (3, 2)) | 551D40AD725A, grado 6 en todos los neutros | 0D0A, 40, 55, 551D, 65, C14C, B565, BA98, 36AB, 1DA6, C4FE (no separado de (a) contenido por contenido) |
| (c) **al revés**: el atajo deja pasar monomios fuera de todo invariante (nuevo). Tres parejas de espín 1 con m = (0, 0, 0): el invariante es antisimétrico y ese monomio tiene coeficiente cero | B565D9970A05 clase 18: 1092 en W, 803 en tensores; 18: 23 en grado 6; 66: 4 en grado 5 | todos los que tienen dobletes repetidos |
| (d) copias del mismo multiplete con distinta componente del Modelo Estándar: el atajo no se aplica (`symmetric`) y pasa todo | — | incluido en (c) |

El atajo solo es exacto en el sentido "no quita nada verdadero" cuando todos los multipletes ocultos son dobletes de un solo
SU(2): 37, 51 y ADE85C047396 (y 16, sin grupo oculto). Ahí, con copias simétricas, la condición "ningún multiplete lleva más de
la mitad del espín" es la desigualdad triangular. Aun así puede dejar pasar monomios falsos por (c); hasta grado 6 no hay ninguno.

## 5. Alcance: qué se construyó con el atajo

**Guiones.** 38 importan `a2cubed_51_check_rules` directamente y 81 con los indirectos (lista en `data/rule_i_audit_scope.json`):
familias `a2cubed_51_*`, `a2cubed_16_18_*`, `a2cubed_filters_*`, `a2cubed_alist_*`, `a2cubed_b8_walk`, `b565_*`, `su3_551d_*`,
`tuned_higgs_*`, `lr_protected_*`, `wide2_filters_*`, `wide_tests_*`, `wide_hexality_left`, `light_pairs_scan`, `hidden_condense*`,
`hidden_invariants_b565`, `e62f_set_labels`, `protected_two_second`, `chosen_review_*`, `vacua_recheck*`. Copias del atajo fuera de
ese archivo: ninguna (`z3xz6_units.py` usa una frase parecida para otra cosa, la condición D de dobletes). **No lo usan**:
`zero_scan*`, `mu_nogo*`, `a2cubed_28_*`, `a2cubed_orders`, `a2cubed_solve` (otra prueba de invariante, propia), ni
`e62f_check_rules.py` (segundo código de E62FC0CF2572, invariante por construcción).

**Resultados registrados.** 173 citan alguno de esos guiones como evidencia (lista con título en el mismo archivo). La cita es por
paquete de PR, así que la lista es por exceso. Por contenido nombrado en el título: B565D9970A05 29, B8CDD4279DA2 19, 551D40AD725A 18,
E62FC0CF2572 13, C14C91A0588D 11, 28 seis, 7F5B675CA9CA 5, 51 cuatro, y 55 sin contenido en el título (barridos).

**Contenidos** (`rule_i_audit.py content`, W de TODOS los estados neutros hasta grado 6; no es la tabla de cada resultado):

| contenido | grupo oculto (rangos) | multipletes ocultos | solo forma singlete / carga bajo dos factores | W grado 6: pasan G…N, atajo, exacta | faltaban | sobraban | ¿afectado? |
|---|---|---|---|---|---|---|---|
| 16 | — | — | 0 / 0 | 5117, 5117, 5117 | 0 | 0 | no (sin grupo oculto) |
| 37 | 1, 1 | 44 dobletes | 0 / 0 | 1340, 1340, 1340 | 0 | 0 | no hasta grado 6 |
| 51 | 1 | 26 dobletes | 0 / 0 | 2533, 2520, 2520 | 0 | 0 | no hasta grado 6 |
| ADE85C047396 | 1, 1 | 30 dobletes | 0 / 0 | 1151, 1145, 1145 | 0 | 0 | no hasta grado 6 |
| BA989B046878 | 1, 1, 2 | 27 de 2, 8 de 3, 1 de 4, 3 de 6 | 1 / 4 | 301, 301, 301 | 0 | 0 | sin diferencia hasta grado 6; expuesto |
| C14C91A0588D | 1, 2, 2 | 12 de 2, 28 de 3, 2 de 6 | 0 / 2 | 1745, 1717, 1717 | 0 | 0 | sin diferencia hasta grado 6; expuesto (otro agente) |
| CAE4CEBD2AE1 | 1, 1, 1, 2 | 38, 10, 4 de 4 | 4 / 4 | 626, 618, 618 | 0 (4 en grado 5) | 0 | **sí** |
| 18 | 1 | 28 dobletes, 1 triplete | 1 / 0 | 2180, 2174, 2152 | 1 | 23 | **sí** |
| 66 | 1 | 40 dobletes, 1 triplete | 1 / 0 | 1626, 1612, 1598 | 1 | 15 (4 en grado 5) | **sí** |
| 1D979620E344 | 1, 1, 1, 1 | 54 de 2, 11 de 4 | 11 / 11 | 2901, 2839, 2875 | 36 (14 en grado 5, **2 en grado 4**) | 0 | **sí** |
| 2AD64AE1B09D | 1, 1, 1, 1 | 54 de 2, 9 de 4 | 9 / 9 | 4562, 4480, 4517 | 37 (6 en grado 5) | 0 | **sí** |
| 47 | 1, 1, 1, 1 | 50 de 2, 7 de 4 | 7 / 7 | 495, 453, 489 | 36 | 0 | **sí** |
| 7F5B675CA9CA | 1, 1, 1, 1 | 42 de 2, 4 de 4 | 4 / 4 | 943, 902, 910 | 8 | 0 | **sí** |
| 9096D4D703C8 | 1, 1, 1 | 50 de 2, 3 de 4 | 3 / 3 | 1190, 1180, 1188 | 8 (2 en grado 5) | 0 | **sí** |
| B8CDD4279DA2 | 1, 1, 1, 1 | 62 de 2, 6 de 4, 1 de 8 | 7 / 7 | 3621, 3540, 3586 | 46 (8 en grado 5) | 0 | **sí** |
| EE9FA312E5A0 | 1, 1, 1 | 42 de 2, 2 de 4 | 2 / 2 | 1246, 1218, 1222 | 4 | 0 | **sí** |
| B565D9970A05 | 1, 1, 1, 2 | 36, 10, 2 de 4, 4 de 6 | 2 / 6 | 2202, 2113, 2155 | 42 | 0 | **sí** |
| 551D40AD725A | 1, 2 | 20 de 2, 10 de 3, 2 de 6 | 0 / 2 | 3596, 3528, 3582 | 54 | 0 | **sí** (en la clase 39, desde grado 8) |
| 40 | 1, 2 | 16, 24, 2 de 6 | 0 / 2 | 5715, 5588, 5654 | 66 | 0 | **sí** |
| 55 | 1, 2 | 17, 16, 3 de 6 | 0 / 3 | 692, 614, 674 | 60 (6 en grado 5) | 0 | **sí** |
| 65 | 1, 1, 1, 2 | 50, 28, 2 de 4, 6 de 6 | 2 / 8 | 3821, 3484, 3604 | 120 (18 en grado 5) | 0 | **sí** |
| 0D0A9B9832EE | 1, 1, 2, 2 | 13, 22, 1 de 6 | 0 / 1 | 1216, 1160, 1172 | 12 | 0 | **sí** |
| 1DA63C5D8ADB | 1, 1, 2, 3 | 33, 16, 6 de 4, 6, 8, 12 | 1 / 3 | 1123, 1041, 1045 | 4 | 0 | **sí** |
| 36ABA3070535 | 1, 2, 2 | 9, 24, 1 de 6, 3 de 9 | 3 / 4 | 2054, 1931, 2003 | 72 | 0 | **sí** |
| C4FEBEC13A70 | 1, 1, 2, 2 | 25, 28, 5 de 4, 6, 9, 12 | 6 / 8 | 1507, 1351, 1465 | 114 (**6 en grado 4**) | 0 | **sí** |
| FC476E787E1E | 2, 2 | 34 de 3, 3 de 9 | 3 / 3 | 4243, 4078, 4204 | 126 | 0 | **sí** |

Sin lista de campos en `data/` (no mirados): 27, 28 (cadena propia), E62FC0CF2572, E16B8B00F3E2, F73D172E8E3C, F7127FEAD9A5 y los
demás de wide-2 (se generan desde el árbol extraído con `wide2_filters_run.py`).

**Tablas rehechas enteras, con los topes del resultado:**

| tabla | faltaban en W | faltaban en tensores | sobraban (W / tensores) |
|---|---|---|---|
| B565D9970A05 clase 18 (10 8 7 6 6), 179 720 filas | 2244 (grados 6 a 10: 6, 6, 24, 468, 1740) | 8106 (4226 patas singlete + 3880) | 1092 / 803 |
| 551D40AD725A carácter 39 (10 8 7 6 6), 70 838 filas | 42 (grados 8, 9, 10: 6, 2, 34) | 1624 (1074 + 550) | 0 / 28 |

## 6. Qué puede cambiar de signo, qué se ha recalculado y qué hay que repetir

Términos nuevos solo suben rangos (un "siempre queda un par sin masa" puede caer), pueden romper μ = 0 o F = 0 en un punto
guardado y pueden quitar una obstrucción de un solo término. Los términos que sobraban actúan al revés (rangos demasiado altos),
pero solo en tensores.

**Recalculado aquí:**

| qué | antes (atajo) | con la regla exacta | estado |
|---|---|---|---|
| `b565_ceiling.py`, 35 filas (25 clases), 6 vevs | 10 clases caídas | **9**: la clase 4 ya no cae (leptones de rango 2 → 3 a cinco vevs); en 12 clases suben rangos a órdenes más bajos (clase 18: down de rango 2 ya con un vev; un par d menos sin masa a cuatro vevs). Las clases 33 y 34 siguen caídas | numérico |
| `a2cubed_alist_ceiling.py`, 8 vevs: 1D979620E344 (2 filas), 7F5B675CA9CA (3), 9096D4D703C8 (12), EE9FA312E5A0 (2) | 2, 0, 12, 2 caídas | **idéntico fila a fila** (19 de 19): los términos que faltan no llenan ninguna entrada nueva | numérico |
| ídem 36ABA3070535, C4FEBEC13A70, FC476E787E1E | 27, 36, 72 filas guardadas | **no decidido**: bloques de 7200, 7740 y 16 641 monomios | — |
| 551D40AD725A: 12 ecuaciones F de un solo término de grado 8 en el soporte de 38 campos | 12 | **12, los mismos campos** ((3,0), (4,2), (23,4), (57,0), (61,1), (64,0), (73,0), (92,2), (111,0), (113,0), (115,2), (123,0)); los 6 monomios nuevos de grado 8 no entran en ninguna ecuación del soporte | numérico, exacto para coeficientes no nulos |
| 551D40AD725A: ceros de grado 8 y 9 de `551d-chosen` | 64 y 34 | **siguen siendo ceros de la W completa**: el gradiente de cada monomio nuevo es exactamente 0 en los 98 | numérico |

**Enunciados que pueden cambiar y hay que repetir** (más de diez minutos o falta la tabla; desde `agents/opus-5.5-high/scripts`,
`PYTHONPATH=../../../src:.`; el valor por defecto ya es la regla exacta):

| contenido | enunciado en riesgo | sentido | orden |
|---|---|---|---|
| B565D9970A05 clase 18 | masas con patas de carga oculta (3880 términos), μ y las doce comprobaciones | cualquiera | la tabla de `exact-higher` con `RULE_I=exact b565_walk.py table ../data/b565_classes.json 18 T.pkl 10 8 7 6 6` (unos 25 min) en vez de `exact_higher_table.py raw|finish`; luego su `exact_higher_apply.py` |
| B565D9970A05, 25 clases | "el Q del top no tiene masa hasta seis vevs en las clases 0 a 20", techo a 9 vevs (R7560-R7569), conjuntos (R7510-R7516) | pueden caer obstrucciones | `b565_degree9_classes.py` y `b565_top_rule_sets.py` con sus órdenes de `reports/b565-degree9.md` y `b565-top-rule.md` |
| B8CDD4279DA2 (19 resultados, 316 puntos de R7211) | "siempre queda un par L sin masa", ceros guardados | bueno o malo: 46 monomios de W faltaban ya en grado 6, 8 en grado 5 | `a2cubed_b8_walk.py table …` de `reports/a2cubed-b8*.md`, luego `vacua_recheck.py` sobre `data/a2cubed_b8_walk_vacua.json` |
| 7F5B675CA9CA, 9096D4D703C8, EE9FA312E5A0, 1D979620E344 | vacíos de `a2cubed_alist_vacua.json` y `_degree8.json` (R7220-R7228) | F = 0 puede romperse; el techo no cambia | `a2cubed_alist_walk.py table SOURCE LINE OUT.pkl 8 8 8` y `higher`/`summary` |
| 36ABA3070535, C4FEBEC13A70, FC476E787E1E | techo (135 filas) | puede subir | `HIDDEN_BIG=17000 a2cubed_alist_ceiling.py OUT.jsonl 8 KEY` con 2,4 GB por bloque, o antes factorizar el núcleo por factor simple en `hidden_exact.py` |
| 551D40AD725A | R7520-R7527 (SU(3) oculto conservado, `su3_551d_*`), `tuned_higgs_551d` (R7326, grado 6) | grado 6 y 7 de W sin cambios; masas: 28 términos nuevos hasta grado total 7, cero en el punto guardado (segundo código) | `su3_551d_walk.py table ../data/su3_551d_classes.json CLASS T.pkl` y `scan` |
| 47, 40, 55, 65 (R7103, R7104, R7102, R7204, R7205) | filtros y techos de `a2cubed_filters_*` a 5 vevs | pueden subir rangos | `a2cubed_filters_ceiling.py KEY P 5` |
| 18 y 66 (R7091, `a2cubed_16_18_*`, `a2cubed_filters_ceiling` 66) | μ y pares ligeros | los dos sentidos: 1 término faltaba y 23 (15) sobraban en grado 6 | `a2cubed_16_18_mu.py`, `a2cubed_16_18_light.py` |
| E62FC0CF2572, F73D172E8E3C, F7127FEAD9A5 y wide-2 (R7310-R7316, R7450-R7466) | techos `wide2_filters_ceiling*.jsonl`, conjunto de 37 vevs, "siete términos de grado 9" | sin lista de campos aquí: no se sabe si están afectados | `wide2_filters_run.py run TREE wide2_filters_ceiling OUT.jsonl 6 KEY`; antes `rule_i_audit.py content` sobre su lista de campos |
| lr-protected (R7240-R7246) | techos de 22 + caracteres, "W casi homogéneo hasta grado 8" | pueden subir rangos; la homogeneidad puede romperse antes | `lr_protected_ceiling.py WIDE2.json SURVEY.jsonl OUT.json 8 NAME` |
| barridos (R7200-R7203, R7260-R7267, R7420-R7427) | cuentas sobre 104 a 278 contenidos hechas con términos de hasta 3 o 4 campos | improbable: el atajo no falla por debajo de grado 4 en ningún contenido mirado, y en grado 4 solo en dos | sin orden; revisar solo si una cuenta usa 1D979620E344 o C4FEBEC13A70 a grado 4 |
| 37, 51, ADE85C047396, 16 | todo | **nada cambia hasta grado 6**; por encima solo podrían sobrar términos en tensores | `rule_i_audit.py content FIELDS OUT 8` para subir la comprobación a grado 8 |

**No afectados por construcción:** zero-scan, mu-nogo, la cadena del 28 (R7328, R7530, R7535-R7537) y `e62f_check_rules`.

## 7. 551D40AD725A, añadidos

**Ley de los sorteos.** Está en `a2cubed_b8_walk.Phys.draw` (línea 258), heredada por `b565_walk.Phys`: módulo uniforme entre 0,5 y
1,5 con fase libre para cada término sin valor exacto. Los criterios de `551d-chosen` decían 1/3 a 3; el código nunca usó eso.

| 200 sorteos, semillas 100 a 299, mejor punto de grado 7 | uniforme 0,5 a 1,5 (el código) | log-uniforme 1/3 a 3 |
|---|---|---|
| 11 de 13 o más | **39,5 %** (79 de 200, igual que su histograma) | **17,0 %** |
| 10 de 13 o más | 81,5 % | 66,0 % |
| μ ≤ m_S; protón dim. 6; jerarquía up; tau/bottom | 0,935; 0,635; 0,915; 0,685 | 0,81; 0,56; 0,75; 0,61 |
| las seis que rehízo el segundo código, a la vez | 0,60 (ella 0,61) | 0,375 (ella 0,37) |

Su estimación "unos 24 %" para la segunda ley suponía el protón independiente; con el protón recalculado sale 17 %.

**Ceros de grado 8 y 9.** No hubo que regenerarlos: los archivos originales de la búsqueda seguían en el directorio temporal de
`551d-chosen`. Guardados con nombres de campo, resueltos otra vez a 113 bits con `chosen_551d_descent.store`:
`data/rule_i_audit_551d_cert_degree8.json.gz` (60 puntos; 64 filas con 4 etiquetas repetidas) y `…_degree9.json.gz` (34).
`b565_degree9_check.py check` dice SÍ en los 60 y en los 34. Sus números (primer sorteo) están en
`data/rule_i_audit_551d_zeros.json`:

* Grado 8, los más cercanos: a 0,018 dos pares d sin masa, μ = 0,24 GeV, y_t = 0,89; a 0,029 un par d, μ = 0,21 GeV; a 0,055 un
  par d, μ = 0,19 GeV. Confirma la frase del informe ("pierden un par d, μ cae por debajo de 1 GeV"); su 0,4 GeV no es el de
  estos tres.
* **Uno de los 60 (intento 128, a 0,15 del punto, 37 campos) no tiene ningún par contado sin masa**: y_t = 0,89, peso del top 1,
  μ = 1,4·10⁷ GeV; el d más ligero está justo en el umbral (1,4·10⁻¹² en unidades de cuerda), bottom/top 1,4·10⁻⁵ y el protón
  falla (dimensión 5 pide m_S de 10¹⁴ GeV). El informe decía que a grado 8 ninguno conserva todos los pares: por el umbral hay uno.
* Grado 9: los 34 tienen entre 4 y 10 pares sin masa. Confirmado.

**Tablas de grado 8 a 10 con las reglas completas** (`rule_i_audit_551d.py complete`): W gana 6, 2 y 34 monomios; ninguno toca
el soporte de 38 campos (monomios con todos los campos encendidos: 2, 16, 31, igual en las dos tablas). Ecuaciones de un solo
término al cortar en grado 8, 9, 10: 12, 4, 5 en las dos tablas (ella cuenta 5 y 6 en grado 9 y 10 con otra definición).

## 8. Desviaciones de los criterios

1. Los ceros de grado 8 y 9 no se regeneraron: se guardaron los originales (§7).
2. "Afectado" se decidió con la tabla del resultado solo en B565D9970A05 clase 18 y 551D40AD725A carácter 39. Para los otros 24 se
   da W de todos los neutros hasta grado 6, como preveían los criterios para lo que no cupiera.
3. El gradiente de los términos nuevos en puntos guardados solo se evaluó en 551D40AD725A. Los de B8CDD4279DA2, la lista "alist",
   7F5B675CA9CA y los demás quedan en §6.
4. La regla exacta tiene un límite de tamaño de bloque que no estaba en los criterios (tres techos no decididos).
5. La variante con color e isospín no se usó.

## 9. Estado de cada afirmación (propuestas)

| ID | enunciado | estado |
|---|---|---|
| R7640 | Rule I of `a2cubed_51_check_rules.py` replaced by the exact projection on the whole hidden group on full multiplets; equal to the second code in every published count of B565D9970A05 class 18 and 551D40AD725A character 39 | numerical, two codes; smallest example rational |
| R7641 | The 4524 against 4226 new mass terms of B565D9970A05 are two different sets (9 tensors, legs neutral under the roots without hypercharge; 17 tensors, legs neutral under all): on a common set the codes agree term by term | numerical, two codes |
| R7642 | The class-18 table of `exact-higher` still lacks 3880 mass and Yukawa terms with a hidden-charged leg and keeps 803 terms that lie in no invariant | numerical |
| R7643 | The shortcut also fails for a hidden SU(2) triplet (contents 18, 66), for nine-component multiplets of SU(3) x SU(3), and in the opposite sense (keeps monomials outside every invariant) | numerical; examples symbolic |
| R7644 | The shortcut removes true W terms of the neutral states at degree 6 or below in 20 of 26 contents (degree 4 in 1D979620E344 and C4FEBEC13A70); none in 16, 37, 51, ADE85C047396, BA989B046878, C14C91A0588D up to degree 6 | numerical |
| R7645 | Ceiling of the 25 classes of B565D9970A05 with the exact rule: class 4 no longer falls (9 fallen, not 10); 12 classes change | numerical |
| R7646 | Ceilings of 1D979620E344, 7F5B675CA9CA, 9096D4D703C8, EE9FA312E5A0 at 8 vevs are unchanged by the exact rule | numerical |
| R7647 | 551D40AD725A: the 12 single-term F equations of degree 8 on the 38-field support survive the complete rules; the 60 and 34 stored zeros of degree 8 and 9 are zeros of the complete W | numerical, V < 1e-50 at 113 bits |
| R7648 | 551D40AD725A best degree-7 point: 11 of 13 in 39.5 % of 200 draws with moduli in 0.5 to 1.5 (the law of the code) and in 17 % with moduli log-uniform in 1/3 to 3 | numerical, statistical |
| R7649 | zero-scan, mu-nogo and the content-28 chain do not use rule I (no import, direct or indirect) | by reading the imports |

**Cambios de estado y avisos propuestos al integrador.** (1) Aviso en todos los resultados de §6 cuyo contenido está afectado:
"built with the hidden-spin shortcut (R7640); terms were missing". (2) R7625 (propuesto por `exact-higher`): añadir "complete in W
only; 3880 tensor terms missing (R7642)". (3) El resultado del techo de B565D9970A05 (`b565-walk`, 10 clases caídas): pasa a 9
(R7645). (4) R7615 (propuesto por `551d-chosen`): añadir la ley y el 17 % (R7648). (5) R7614 ("no degree-8 zero with all pairs
massive"): añadir el intento 128. Ningún cambio a `superseded` ni `retracted`: nada de lo recalculado invierte un veredicto
salvo la clase 4.

## 10. Límites

* Un autor. El espectro viene de las mismas listas de campos que el primer código. Solo se decide qué monomios están
  permitidos; no se calcula ningún coeficiente, y un término permitido puede tener coeficiente cero.
* Núcleo en coma flotante por bloques (autovalores de MᵀM; en cada bloque una aserción exige que los nulos estén por debajo de
  10⁻¹¹ del mayor y los demás por encima de 10⁻⁹); aritmética racional solo en el ejemplo más pequeño.
* G, S, H, P, N no auditadas más allá de la coincidencia de dos códigos. La prueba de invariante de `a2cubed_orders` (zero-scan,
  mu-nogo, 28) no se ha comparado con la exacta.
* La simetría del Modelo Estándar sigue tratándose por elección de componentes (`OPS`); no se ha comprobado con la variante "all".
* Los contenidos sin lista de campos en `data/` no se han mirado.

## 11. Cómo comprobarlo

```
cd agents/opus-5.5-high/scripts; export OPENBLAS_NUM_THREADS=1 PYTHONPATH=../../../src:.
python rule_i_audit.py examples                                             # segundos: los ejemplos más pequeños
python rule_i_audit.py content ../data/a2cubed_18_fields.json out.json 6    # segundos por contenido
RULE_I=shortcut python b565_ceiling.py ../data/b565_classes.json old.json 6 # 30 s: reproduce data/b565_ceiling.json
python b565_ceiling.py ../data/b565_classes.json new.json 6                 # 30 s: data/rule_i_audit_b565_ceiling_exact.json
python rule_i_audit.py raw CLASSES.json CLASS RAW.pkl 10 8 7 6 6            # 100 s (551D) a 25 min (B565): tabla sin regla I
python rule_i_audit.py classify RAW.pkl OUT.json                            # 1 a 3 min
python rule_i_audit.py second RAW.pkl OUT.json                              # 2 min: los nueve tensores del segundo código
```
`rule_i_audit_551d.py` necesita además los guiones y datos de `551d-chosen` @ 4dedf6a1 (`PYTHONPATH` y `CHOSEN_DATA`).
Comprobaciones hechas: las órdenes citadas y `ruff check` de los cuatro guiones (pasa). Ni pytest ni Lean.

## 12. Siguiente paso exacto

1. Quien lleve `exact-higher`: rehacer la tabla de la clase 18 con `RULE_I=exact` (sin `finish`), aplicar los ceros y repetir μ y
   las doce comprobaciones con los 3880 términos dentro.
2. Factorizar el núcleo por factor simple en `hidden_exact.py` (el invariante de un producto de grupos es producto de
   invariantes solo para campos distintos: hay que hacerlo por bloques de multipletes repetidos) y cerrar los tres techos no decididos.
3. B8CDD4279DA2: rehacer la tabla y pasar `vacua_recheck.py` por los puntos guardados; es el contenido con más resultados (19)
   después de B565D9970A05 y pierde términos desde grado 5.
4. Comparar `a2cubed_orders`' prueba de invariante con `hidden_exact` en el contenido 51 y en uno con bidobletes.

---

## Criterios fijados antes de calcular

**Qué sustituye a la regla I.** Para un monomio de estados (componentes) con suma de pesos cero: se toma, para cada estado, su
multiplete completo bajo el grupo oculto (todas las raíces de `c.hroots`, también las que el corte de paridad deja fuera), se forma el
espacio de todos los monomios de peso cero con los mismos multipletes (campos que conmutan: las copias repetidas quedan simetrizadas
solas) y se calcula el núcleo de los operadores de subida de las raíces simples. El monomio se admite si y solo si tiene coeficiente no
nulo en algún vector de ese núcleo. Los operadores se construyen de la lista de campos: módulos de la cadena de cada raíz
(raíz(u(l+1))), signos resueltos sobre Z2, y se COMPRUEBA en cada multiplete que [E_a, F_b] = delta_ab H_a; si un peso se repite
dentro de un multiplete el código se para y lo dice (no se supone nada). El comportamiento antiguo queda tras una bandera.
Variante de control: el mismo cálculo con todas las raíces no abelianas (color e isospín incluidos).

**Pruebas contra el segundo código (igualdad exacta; cualquier diferencia se da con el ejemplo más pequeño).**
1. B565D9970A05: los seis monomios (2,0)(61,0) x [(6,0)(82,2), (6,1)(82,1), (6,2)(82,0)] x [(40,0)(40,3), (40,1)(40,2)] dan "I" con el
   atajo y pasan con la regla exacta; forman un solo invariante con seis coeficientes de igual módulo (núcleo calculado también en
   aritmética racional).
2. 551D40AD725A: los tres ejemplos de su informe (Yukawa Q (34,0) d (102,0) L (5,0) con (23,1)(23,2)(31,2); masa db (77,0) d (30,1)
   con (0,0)(0,5)(101,1)(123,0); W de grado 8 (0,0)(0,5)(1,0)(2,0)(28,1)(101,1)(120,0)(123,0)) dan "I" con el atajo y pasan con la exacta.
3. Cuentas de W sobre los campos pares: B565D9970A05 clase 18, marcados por el atajo y dentro de un invariante verdadero, grados 6 a 10:
   6, 6, 24, 468, 1740 (2244). 551D40AD725A carácter 39: totales dentro de un invariante 16, 13, 10, 51, 107, 269, 608, 2780; marcados
   y dentro 6, 2, 34 en grados 8, 9, 10; no marcados y fuera: 0.
4. Tensores de 551D40AD725A: 28 términos (grado total <= 7) y 1034 (<= 10) marcados y dentro de un invariante; 2 no marcados y fuera (ye, grado 10).
5. Los 298 de B565D9970A05 (4524 del segundo código contra 4226 de `exact-higher`): "resuelto" si cada uno de los términos de
   diferencia queda atribuido a una causa con nombre (tope de grado de un tensor, lista de ceros, patas con carga oculta, regla
   distinta) y las cuentas suman; si queda resto, se da el resto y su ejemplo más pequeño.

**Otras formas de fallo que se buscan.** (a) un multiplete que solo forma singlete (bidoblete, triplete de SU(2) oculto, cualquier
representación con singlete en una potencia simétrica); (b) dos copias antisimétricas en un factor cerradas por otro; (c) factores
SU(3) ocultos; (d) el caso contrario: monomios que el atajo deja pasar y no están en ningún invariante. Para G, S, H, P, N: no se
derivan de nuevo; se comparan las cuentas con las del segundo código, que los programó de su enunciado.

**"Afectado".** Un contenido está afectado si la regla exacta y el atajo difieren en al menos un monomio de la tabla que usó el
resultado (mismos campos, mismos topes de grado). Si no se puede rehacer esa tabla en diez minutos, se da el resultado sobre los
campos neutros hasta el grado que quepa y se dice "no rehecho hasta el grado n". Un contenido sin ningún multiplete con carga bajo
dos factores ocultos ni representación no minúscula se espera no afectado: se comprueba rehaciendo, no se supone.

**Qué puede cambiar de signo.** Términos nuevos solo pueden: subir rangos (un "siempre queda un par sin masa" o un techo pueden caer:
se recalculan los techos baratos con rango genérico, mismos sorteos que el original); romper mu = 0 o F = 0 en un punto guardado
(se evalúa el gradiente de los términos nuevos en el punto si el certificado está en el repositorio); quitar una obstrucción de un
solo término. Un enunciado de existencia con cero certificado de la W antigua pasa a "cero de la W incompleta" si algún término nuevo
tiene gradiente no nulo allí. Lo caro (más de diez minutos) no se rehace: se lista con la orden exacta.

**551D40AD725A, añadidos.** Ley de los sorteos: se lee en el código de `551d-chosen` y se da la fracción "11 de 13" con las dos leyes
(módulos 0,5 a 1,5 y 1/3 a 3), mismo número de sorteos que el original. Ceros de grado 8 y 9: se regeneran con sus órdenes y semillas y
se guardan con nombres de campo (multiplete, componente), V < 1e-50 en precisión cuádruple. Tablas de grado 8 a 10 con las reglas
completas. Las 12 ecuaciones F de un solo término de grado 8 sobre el soporte de 38 campos "sobreviven" si los mismos 12 campos siguen
teniendo exactamente un término de grado 8 y ninguno menor.

**Regla de veredicto (dueño, 25 de diciembre).** Solo (E) experimento y (M) consistencia matemática apartan algo. Nada se aparta aquí
por tener números elegidos. No se rehacen B565D9970A05 clase 18 (salvo los 298) ni C14C91A0588D.

**Límites conocidos de antemano.** Un autor. El espectro viene de las mismas listas de campos. No se calculan coeficientes: solo qué
monomios están permitidos. Un proceso, menos de 2,5 GB.
