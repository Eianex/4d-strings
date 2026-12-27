# Repaso de los Goldstone: qué dirección se quita de una matriz de masas

Tarea `goldstone-review`, `opus-5.5-high` (Opus 5.6), 26 de diciembre de 2026. IDs propuestos R8060 a R8069 (solo propuestas).

## Resultado

**La dirección mal quitada era el error pequeño. Había dos más, y el tercero sí cambia cuentas: los coeficientes sorteados de N N, H L y L H_u N no respetaban las raíces ocultas, así que M g ≠ 0 y no había nada exacto que quitar.**

1. **Enunciado correcto** (*symbolic*, probado en un modelo de juguete a 40 cifras): el fermión comido es el campo a lo largo de g = T v, **sin conjugar**, con T de subida y de bajada por separado. En F = 0 cumple M g = 0. Lo que queda son los x con Σ conj(g_i) x_i = 0.
2. **Fallos encontrados.** (a) Complemento conjugado: ocho programas del primer código. (b) Las tablas con acoplos exactos (M1 y M4) no llevaban a g las fases de los operadores de vértice. (c) Coeficientes sorteados sin invariancia oculta: **los dos códigos**. Corregir solo (a) y (b) no cambia ninguna cuenta; corregir (c) sí.
3. **M1 (551D40AD725A): 7 N sin masa a grado 7, no 5**, en el punto principal, en A2 y en B2; en «28» son 6 y un séptimo de 1e-7 a 1e-4 GeV. Los N «ligeros con masa» que se publicaron (0,004 GeV a 1 TeV) eran ficticios.
4. **M3 (B565D9970A05): cambia de naturaleza.** Se publicó que los 52 N tienen masa y los neutrinos son de Majorana. Con coeficientes invariantes hay **2 N sin masa y un tercero por debajo de 200 eV, y un neutrino de Dirac de 2 a 5,5 keV**. Los 31 a 960 GeV del N más ligero eran ficticios.
5. **Cambia un veredicto: B2 deja de pasar la comprobación 13.** Con su propio relleno, repetido exactamente (5 N, Dirac 0,46649 eV), al hacerlo invariante quedan 7 N y Dirac 6,8 eV (tope 0,5). Con la cuenta de su informe pasa de 12 a **11 de 13** (3 elegidos y 20 posiciones ajustadas). Con 12 rellenos más: 3 a 11 eV, nunca por debajo de 0,5.
6. **M4 (C14C91A0588D) no cambia:** 3 N extra sin masa y Dirac de keV, antes y después.
7. **Fuerzas de M2 (0D0A9B9832EE): explicado.** 8,08 frente a 3,3 a 4,2 es sobre todo el suelo de m_S: el primer código exige m_S ≥ 3,1e10 GeV por el protón de dimensión 5 y el segundo la deja libre (2,5 TeV). Con la misma regla quedan a 0,2 (m_S libre) y a 0,7 a 1,3 (con suelo). Falla en todos los casos.

Ningún otro veredicto cambia: los neutrinos ya fallaban en M1, M3 y M4, y siguen fallando. Todo es *numerical* salvo donde se diga. Un autor. Nada de esto prueba ni refuta un modelo: son masas a orden finito con coeficientes sorteados.

## 1. Enunciado y prueba

W es invariante bajo el grupo oculto complexificado: Σ_i W_i (T φ)_i = 0 para todo φ. Se deriva respecto a φ_j y se pone F = 0: **Σ_i M_ji g_i = 0, g = T v**. El término del gaugino es √2 g_acoplo λ Σ conj(g_i) ψ_i, es decir, el gaugino se empareja con el campo a lo largo de g. En una matriz de Yukawa con índice N a la derecha: Y (1 − g g†/|g|²).

Juguete (`goldstone_review.py toy`: dos tripletes de SU(2), vevs complejos, F = 0, |D| = 1e-34, 40 cifras):

| | g | conj(g) |
|---|---|---|
| \|M x\| / \|M\| \|x\| | 2e-43, 2e-43, 0 | 0,019, 0,019, 0,23 |
| matriz recortada y vectores contra la matriz completa con gauginos | 3e-15 | 1,13 |

**Por qué el conjugado casi no cambiaba las cuentas** (*symbolic*): si M g = 0 de verdad, quitar conj(g) en vez de g deja el mismo rango salvo si g·g = 0 (caso no genérico). Estropea los valores de las masas, no el número de estados sin masa.

**Cómo se hacen invariantes los coeficientes sorteados.** Se exige que la variación de W bajo cada raíz oculta se anule monomio a monomio, incluidos los términos de W con solo vevs, y se mueve el sorteo lo mínimo (113 bits, resto 3e-34). Después |M g| baja de 1e-3 a 1e-32 o menos.

- Los términos exactos (grado 3 y 4) ya eran invariantes: ninguno se mueve más de 7,5e-9, que es su redondeo. Es la prueba de que las fases están bien.
- 27 términos sorteados de M1, 42 de M3 y 1063 de M4 pasan a cero. Mirados uno a uno (en M4, 129 de ellos): todos son cero por la simetría o porque comparten invariante con términos que la regla de ceros ya había quitado. Ninguno sin explicar (`data/goldstone_review_forced.txt`). Dependen, pues, de esa regla.
- **Los dos N de más de M1 no salen de este método:** la matriz sorteada sin recortar, en el punto principal, ya tiene esos dos ceros exactos. Se les daba masa al recortar una dirección que M no anulaba.

## 2. Los programas

| Programa | Veredicto |
|---|---|
| `e62f_set_full.py`, `hidden_invariants_check.py` (de la lista del encargo) | mal (conjugado); arreglados. Sus coeficientes sí son invariantes: las cuentas de parejas sin masa valen, las masas del bloque no |
| `a2cubed_alist_walk.py` (de la lista) | complemento bien; g sin fases con la tabla exacta de M4; arreglado |
| `b565_top_rule_true.py`, `su3_551d_walk.py` (de la lista) | falsa alarma: el conjugado es el de v†Tv. El segundo hereda «nu3 eV» de `b565_walk.numbers` |
| `b565_walk.py`, `real_551d_mp.complement`, `structure_551d.py`, `allorders_point.py`, `e62f_set_point.py`, `real_w_point.py`, `real_w_second_masses.py` (fuera de la lista) | mal (conjugado); arreglados. `rsym_551d_levers.py` lo heredaba |
| `wide2_chosen_neutrinos.py` (fuera de la lista) | faltaba el factor 2 de la diagonal N N; puesto. No cambia el rango de un sorteo genérico |
| `s551d_checks.py`, `s551d_levers.py`, `joint_551d.py` | dirección y fases bien; **coeficientes sorteados sin invariancia**. No se han tocado: el cambio corresponde hacerlo con `goldstone_review.Tie` |

La función única es `scripts/goldstone.py`. `GOLDSTONE=old` recupera el comportamiento anterior. Probado con cada función: error nuevo ≤ 2e-15, viejo 0,4 a 0,8. No tienen prueba propia aquí `real_w_point`, `real_w_second_masses` (comprobados en `m2-redo`) ni `e62f_set_point`.

## 3. Puntos recalculados

«Antes» es el número publicado, repetido aquí con los mismos sorteos. 50 cifras. La comprobación 13 pide el neutrino más pesado entre 0,03 y 0,5 eV y ningún otro estado neutro ligero mezclado; la regla de la segunda sesión para B2 mira solo la ventana.

| Punto | sorteos | N sin masa: antes → después | Dirac mayor: antes → después | N más ligero con masa: antes → después | ¿cambia el veredicto? |
|---|---|---|---|---|---|
| M1 grado 7, principal | 12 | 5 → **7** | 1,2–6,6 keV → 1,7–10 keV (y otros dos, de 1–6 eV y 0,4–4 keV) | 6 GeV–1,1 TeV → 2,4e12 GeV | no, falla |
| M1 A2 | 12 | 5 → **7** | 1,7–9,1 MeV → igual (y otro de 0,4–10 eV) | 0,004–0,8 GeV → ≥ 2,7e7 GeV | no, falla |
| M1 «28» | 12 | 5 (6 con corte 1e-25) → 6 y un séptimo de 1e-7–1e-4 GeV | 1,6–8,8 MeV → igual | 1e-9 GeV → el séptimo | no, falla |
| **M1 B2, su relleno** | 1 | 5 → **7** | 0,466 eV → **6,77 eV** | 3,8 GeV → 2,7e9 GeV | **sí: 13 pasa → falla** |
| M1 B2, otros rellenos | 12 | 5 → 7 | 0,5–2,8 eV → 3,2–11 eV | < 10 GeV → ≥ 6e7 GeV | falla con cualquiera |
| M1 grado 8 | 6 | 4 → 4 y un quinto de menos de 100 eV | 0 → **1,4–5,6 eV** con el quinto | 2e4–2e5 GeV → 3e11 GeV | no, falla |
| M1 punto antiguo, W sorteado | 12 | 2 → **4** | 120–640 eV → 20–160 MeV | 1 GeV–80 TeV → ≥ 3e6 GeV | no, falla |
| M1 rama (112,0) | 6 | 2 → 4 (en un sorteo, el cuarto pesa 3e-7 GeV) | 8–41 keV → 0,2–230 MeV | 20–250 GeV → ≥ 3e6 GeV | no, falla |
| M1 lista 0, E1, E0 (W y masas a grado 9) | 2 | 5, 7, 15 → **7, 8, 14** | ≈ 0, ≈ 0, 16–27 eV → ≈ 0, ≈ 0, 6–7 eV | — | no, fallan |
| **M3 grado 10** | 4 | 0 → **2, y un tercero por debajo de 200 eV** | no había → **2,1–5,5 keV** | 31–960 GeV → 100 GeV–1,1 TeV | falla igual; **deja de ser Majorana** |
| M4 grado 10 | 4 | 3 → 3 | 4,0–15 keV → 1,7–9,5 keV | 20–600 TeV → 0,8–200 TeV | no, falla |
| M4 grado 7 | 3 | 5 → 5 | 2,0–3,1 GeV → 3,3–3,4 GeV | ≈ 5e6–1,2e7 GeV, igual | no, falla |

- **M1 grado 7:** los cuatro N protegidos por la U(1) oculta siguen (R7827). Los otros tres son neutros bajo ella y están sin masa solo a este orden.
- **M1 grado 8, observación abierta:** el quinto N pesa entre 45 y 90 eV y se mezcla, y el balancín con él deja el neutrino más pesado entre 0,03 y 0,4 eV en 4 de 6 sorteos (en los otros dos el quinto quedó bajo el corte). La comprobación 13 falla por ese N ligero, que es una pregunta abierta y no un defecto. Las otras comprobaciones de ese punto no mejoran.
- **Bloque e:** M3, los dos pares pesan 1,71e17 y 2,12e17 GeV antes y después; aquí sí hay una pareja comida (|M g| de 5e-8 a 5e-34). M4: sin cambio en el número (3 pares sin masa).
- La masa minúscula del séptimo N de «28» y del quinto de grado 8 es estable si se mueven los coeficientes hasta 1e-29 relativo: no es redondeo.
- M3: la clase 18 no tiene raíces ocultas impares, luego ningún N es un Goldstone. El cambio viene solo de la invariancia bajo las raíces pares.
- **M2, no repetido aquí:** `m2-redo` ya lo rehízo con las direcciones bien puestas (R8045). **M7 (0EF54B38C4FD) y M5 (E62FC0CF2572), no recalculados.**

## 4. Registros y notas afectados

Solo propuestas: no se ha tocado el registro ni la nota.

| Registro | Qué pasa | Corrección propuesta |
|---|---|---|
| R7683, R7831, R7905 | «cinco N sin masa» | siete a grado 7 (seis y uno ligerísimo en «28»); siguen fallando |
| R7828 | el Dirac «pertenece a un quinto N» | hay tres N neutros sin masa a grado 7 y tres estados de Dirac |
| R7687 | grado 8: «acoplo de Dirac exactamente cero» | cierto para los cuatro protegidos; hay un quinto N de menos de 100 eV con Dirac de 1,4–5,6 eV |
| R7686 y, en el mismo punto antiguo, R7656, R7743 | «exactamente 2 N», Dirac 110–830 eV, «un tercero de GeV» | cuatro N y Dirac de 20–160 MeV; el tercero de GeV era ficticio. Ya eran de un W sorteado y sustituido |
| **R7933** | B2 pasa 3 a 13 | **con su relleno hecho invariante falla la 13.** «Sin conflicto estructural» queda **sin probar**, no refutado: no se ha buscado otro punto |
| R7934, R7935 | octeto, W3 y masa N N de un mismo monomio; B2 a grado 8 | el monomio no cambia; la frase «tres estados neutros» hay que recontarla con siete. R7935, no recalculado |
| **R7666, R7762** | M3: 52 N con masa, Majorana | **2 N sin masa, un tercero casi, y Dirac de keV**; R7762 lleva ya el aviso de R7811 |
| R7657, R7744 | tendencia con términos de más orden, todos los N pesan | no recalculados; mismo defecto (c) |
| R7638 | M4 | sin cambio |
| R7736, R7784 (M7, y M2 a grado 5) | 20 de 59 y 11 de 43 N sin masa | contados sin quitar direcciones comidas y con coeficientes no invariantes: en suspenso |
| R7782, R7810, R7811, R7812 (M2) | sector neutro y fuerzas | lo neutro lo sustituye `m2-redo`; las fuerzas, sección 5 |
| R7451, R7547 (M5) | parejas d y e sin masa | las cuentas valen (coeficientes invariantes, sección 1); no se ha repetido |
| R7615, R7682, R7715, R7745, R7824, R7834, R7836 | cuentas «x de 13» | sin cambio por los neutrinos: ya fallaban |

En `notes/e6-transposition-331.md`, las frases de esos registros: «Neutrinos, siempre, en los dos códigos», «Neutrino: misma naturaleza en los dos códigos», «Neutrinos del punto de grado 7 en 50 cifras», «El neutrino del punto antiguo era real», «Sector neutro, contado por sectores», «Cinco N sin masa», «No hay conflicto estructural», y la fila «M1, B2: 12 de 13» de la tabla (pasa a 11 de 13 con su misma forma de contar). Informes: `551d-real` §3, `551d-rsym`, `551d-joint` §5, `local-551d-levers`, `b565-redo` §3. Las clases 1, 12, 14, 16, 17 y 19 de M3 sí tienen N comidos y pasaron por `b565_walk.numbers`; no se han recalculado.

## 5. Fuerzas de M2

Mismas masas y las mismas tres masas elegidas (u, d, e) en los dos programas (`data/goldstone_review_forces.json`):

| Fallo en 1/α | segundo programa | primer programa | guardado |
|---|---|---|---|
| punto viejo, tres sorteos, m_S libre | 3,19 a 3,26 | 3,34 a 3,48 | 3,41 a 3,54 (segundo) |
| punto viejo, m_S ≥ 3,1e10 GeV | 5,81 a 5,87 | 6,49 a 6,62 | — |
| punto nuevo, m_S libre | 2,85 | 2,96 | — |
| punto nuevo, m_S ≥ 3,1e10 GeV | 6,79 | **8,08** | **8,08** (primero) |

- **La causa principal es el suelo de m_S.** El resto, 0,1 a 1,3, está en la ecuación de evolución y la rejilla de masas elegidas; no se ha separado.
- No influyen los vectores masivos con carga de e (pesan 6,7e17 GeV) ni exigir que las masas elegidas superen m_S.
- El suelo del primero es una cota superior del protón de dimensión 5; el segundo pide para el mismo punto viejo solo unos 250 GeV. Cuál es el bueno decide entre 3 y 8, pero **M2 falla las fuerzas en los dos casos** (tope 0,5).

## 6. Límites

- Un autor. Los números viejos se reproducen, y el de B2 con el relleno exacto del otro código, pero el método de invariancia no tiene segundo programa.
- Se elige el coeficiente invariante **más cercano** al sorteo. El número de N sin masa es el mismo en todos los sorteos; los valores de Dirac dependen de esa elección.
- Solo son invariantes los N N, H L, L H_u N y e e. **Las masas de Q, d, u, octeto y W3 y los Yukawas u, d, e siguen sorteados sin esa condición**: sus parejas «con masa» y las demás comprobaciones, también las otras nueve de B2, están sin revisar.
- En M3 los N N llegan a 6 vevs con W de grado 10; en M1, a 7 vevs. Términos de más orden pueden dar masa a los N no protegidos.
- «Sin masa» es por debajo de 1e-25 del mayor (1e-20 en M3 y en los controles de «28» y grado 8). En M4 el tercer par vale unos 1e-9 a 1e-8 GeV, bajo el corte.
- Para la lista 0, E1 y E0 a grado 10 las condiciones no tienen solución, porque la tabla no contiene los N N de 8 vevs; por eso se cuentan a grado 9, donde F también se anula.
- Las direcciones comidas de M5 y las de `real_w_point` no se han revisado por las fases.
- No se recalculó el recuento completo de ninguna lista de 13; solo la 13 y, en M2, las fuerzas.

## 7. Registros propuestos

- R8060 (symbolic): The chiral fermion eaten by a broken complexified generator T is the field along T v, not conjugated; it is annihilated by the mass matrix at F = 0; the conjugated removal keeps the number of massless states but not the masses.
- R8061 (numerical): Eight programs of the first code removed the conjugate; exact tables also lacked the vertex-operator phases in the eaten directions; one helper replaces them, old behaviour under GOLDSTONE=old.
- R8062 (numerical): Mass coefficients drawn without the hidden symmetry give M g different from zero and false masses to massless neutral states, in both codes; projection on the invariants in 113 bits repairs it and leaves the exact terms unmoved to 7.5e-9.
- R8063 (numerical): 551D40AD725A at degree 7: seven massless N at the main point, A2 and B2 instead of five; end point 28 has six and one below 1e-4 GeV.
- R8064 (numerical): 551D40AD725A, B2: with its own filling made invariant the Dirac neutrino goes from 0.466 to 6.8 eV and check 13 fails; the claim that checks 3 to 13 are jointly satisfied is unproven.
- R8065 (numerical): 551D40AD725A at degree 8: a fifth N below 100 eV with Dirac masses of 1.4 to 5.6 eV, not an exactly vanishing coupling.
- R8066 (numerical): B565D9970A05 class 18 at degree 10: two massless N, a third below 200 eV and a Dirac neutrino of 2 to 5.5 keV; not 52 massive N and Majorana neutrinos.
- R8067 (numerical): C14C91A0588D: three extra massless N at degree 10, five at degree 7 and the keV Dirac neutrino at degree 10 survive the correction.
- R8068 (numerical): 0D0A9B9832EE: the force misses 8.1 and 3.3 to 4.2 differ mainly by the lower bound on m_S from proton dimension 5; with one rule the codes agree to 0.2 (free) and 0.7 to 1.3 (bounded), and both fail.
- R8069 (numerical): Every drawn N N, H L and L H_u N term set to zero by invariance and examined (all 69 in 551D40AD725A and B565D9970A05, 129 of 1063 in C14C91A0588D) is zero by symmetry or by zeros already removed from W.

## 8. Siguiente paso

Aplicar la misma condición de invariancia a las masas de Q, u, d, octeto y W3 y a los Yukawas en B2, A2 y M3, y rehacer las 13 comprobaciones. Es lo que decide si B2 conserva las otras nueve (4 y 5 cuentan como una). Después, buscar otro punto del mismo soporte con el Dirac por debajo de 0,5 eV.

## 9. Reproducir

En `agents/opus-5.5-high/scripts`, con `PYTHONPATH=../../../src:.`; tablas según las cabeceras de `real_551d.py`, `b565_redo.py` y `c14c_chosen.py`:

```
python goldstone_review.py toy ; python goldstone_review.py programs
python goldstone_review.py m1 X.pkl CERT NOMBRE OUT.json 6 AB            # CUT=9 para lista0, E1, E0; ZERO=1e-20 para los controles
python goldstone_review.py filling CERT DIR B 2 fill.json.gz             # el relleno de B2 (DIR: términos de s551d_checks)
python goldstone_review.py m1 X.pkl CERT NOMBRE OUT.json 1 fill.json.gz ../data/joint_551d_point_B2.json
ZERO=1e-20 python goldstone_review.py pairs ZC.pkl ../data/b565_redo_cert_draw2000_lawU.json.gz "" OUT.json 4
python goldstone_review.py pairs CZ177.pkl ../data/c14c_chosen_cert_degree10_high1001.json.gz "" OUT.json 4
python goldstone_review.py forced CODE T.pkl BEFORE.pkl ; python goldstone_review_forces.py
```

Datos: `data/goldstone_review_m1.json`, `_m3_m4.json`, `_forces.json`, `_forced.txt`.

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
