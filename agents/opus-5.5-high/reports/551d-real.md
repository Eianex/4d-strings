# 551D40AD725A, carácter 39: el vacío con el W real hasta donde se conoce

> **Nota de integración (26 de diciembre de 2026).** Los N sin masa a grado 7 son siete, no cinco (R8063, `goldstone-review.md`). La comprobación 13 falla igual; las demás masas sorteadas son provisionales.

Tarea `551d-real`, `opus-5.5-high` (Fable 5.2), 26 de diciembre de 2026. IDs propuestos R7680 a R7689 (solo propuestas). Sin PR.
Este archivo se sube primero solo con los criterios; los resultados se escriben encima después, sin tocar los criterios.

---

## Resultado

**En una frase.** Con el W real hasta grado 5 existe un cero certificado a grado 7 y a grado 8, pero es otro vacío que el antiguo: obliga a
apagar (69,0) y, por las ecuaciones D, también (27,2), (59,2) y (76,2); deja una U(1) oculta sin romper; reproduce **11 de 13 con 5
números elegidos** en el 5 % (ley A) o 15 % (ley B) de los sorteos de masas a grado 7, baja a **8 de 13** a grado 8 sin descenso propio, y
el neutrino falla siempre. A grado 9 y 10 el mismo vacío no se ha encontrado. Estado del modelo: **abierto**.

### Fallos y desviaciones primero

- **Dos errores de proceso.** Un barrido y un descenso corrieron a la vez unos minutos (parado por PID). Un `pgrep -f … | kill` mío mató mi
  propia cadena en espera (ningún proceso ajeno); desde entonces solo PID explícitos. Varios guiones de análisis de pocos segundos corrieron
  junto a la cadena.
- **Primer barrido inservible en la rama (69,0).** Tres entradas del xi guardado son ruido de 1e-17 y los D obligan a tres campos a cero:
  los «ceros» con vevs de 1e-9 y 16/16 generadores eran artefactos. Arreglado (términos D con cargas enteras exactas, proyección del
  ruido, Newton en mpmath sin corte). Los «ceros» de las variantes N con «(69,0) apagado» y desajuste 4e-9 en `real_551d_seven_variants.jsonl`
  son de ese tipo: no se cuentan.
- **El código de 113 bits (`fine`/`sharp`) no sirve en la rama con U(1) sin romper** (exige 16/16 generadores). El certificado es solo el
  de mpmath (80 dígitos); no hay segundo código.
- **Recortes respecto a los criterios:** umbral de «sin masa» 1e-40 (no 1e-35); puntos secundarios con 8 a 12 sorteos en multiprecisión y
  60 a 100 en doble (no 20/200); los umbrales de cuerda solo en los dos puntos principales de grado 7; el descenso a grado 8 se cortó al
  acabar (coste 22,8 → 15,6 en 600 s, **sin certificar, solo registro**); los otros sorteos de W tienen cero en doble precisión, sin
  descenso ni certificado; los soportes con simetría R exacta no se probaron; el mapa de la hermana (`s551d_unify.py all`) **no se
  ejecutó** sobre mi certificado (solo se guarda en su formato). Los 200 sorteos en doble no usan el coeficiente de grado 6 calculado.
- La orden `support` fallaba en silencio en esta rama (el generador de puntos D-planos no admite una U(1) sin romper): las primeras
  salidas «no zero in N tries» de grado 7, 8 y 10 no eran pruebas. Corregido y repetido; lo que se cita es la repetición.

### 1. El W real y qué obliga (no depende de ningún sorteo) — `symbolic`/`numerical`

W_R a grado 7: 185 monomios (16, 13, 9, 46, 101), 12 quitados, 9 puestos con su valor calculado; invariancia oculta 2,5e-16. Ley del
sorteo antiguo comprobada: A (uniforme 0,5 a 1,5).

| Hecho | De qué depende |
|---|---|
| El punto antiguo (38 campos) no es cero de W_R: hay que apagar (112,0) **o** (69,0) | grados 3 a 5 y los 76 ceros |
| Con (69,0) apagado, D = 0 obliga a (27,2), (59,2), (76,2) = 0 exactos (programas lineales; rango entero 13) → soporte de 34 | cargas enteras |
| En ese soporte queda **una U(1) oculta sin romper**; ningún estado con carga del Modelo Estándar la lleva; 14 singletes pares cargados, todos apagados | cargas enteras |
| 14 singletes impares N cargados (5 con +1, 9 con −1) → **4 N sin masa exactos a todo orden** mientras la U(1) siga | cargas enteras |
| De los cinco monomios de grado 8 que daban ecuaciones de un término, solo A sobrevive (C a F se anulan por esa U(1); B es cero) | tabla |
| Soporte de 34: todos los bloques de parejas de rango completo con ≤ 5 vevs; ecuaciones de un término: ninguna a grado 7, las 8 de A a grado 8 | tabla (rango genérico, tres semillas) |
| Rama (112,0) apagado (37 campos): el bloque d par tiene rango 5 de 6 con ≤ 5 vevs → **una pareja d sin masa exacta a orden 7** | tabla; confirmado en multiprecisión |
| Apagando ≤ 3 campos más del soporte de 34: 194 conjuntos sin ecuación de un término a grado 8, 76 con cono D; solo 3 pasan la condición necesaria («toro») hasta grado 10, todos con (33,1) y (48,0) apagados y W3, octete y Higgs sin rango completo | tabla; coeficientes genéricos |
| Masa de W3 y del octete: un único término con ≤ 8 vevs, (3,0)(35,1)(48,0)(111,0); **coeficiente de grado 6 calculado: μ = −7,040 ± 0,031 para los dos, iguales muestra a muestra (diferencia 1e-15)** → coeficiente de tabla −9,89 (el sorteo daba módulo 0,5 a 1,5) | Monte Carlo, 2 semillas, 1e6 muestras |

Respuesta a R7775 de la hermana: **los dos coeficientes son iguales** (mismo integrando; `numerical`). Luego m_W3/m_octete = 1 exacto hasta
8 vevs en estos soportes, y la salida por «coeficientes distintos» queda cerrada a ese orden.

### 2. Los ceros certificados (mpmath 80 dígitos, V < 1e-150, D con cargas enteras) — `numerical`

| Punto | grado | campos | V | 16 gen. | mayor vev | nota |
|---|---|---|---|---|---|---|
| «69+3 off, joint descent» (principal) | 7 | 34 | 1,7e-156 | 15 (U(1)) | 0,357 | descenso 900 s, 20 direcciones planas no gauge, coste 2,0 |
| «112 off, joint descent» | 7 | 37 | 2,6e-163 | 16 | — | descenso atascado en coste 22,8 |
| «climbed to degree 8» | 8 | 32 | 3,4e-155 | 15 | 0,191 | movido 0,217 (> 0,1): no cuenta como el mismo |
| soporte de 34 sin (64,0) y (113,0) | 8 | 32 | 2,9e-161 | 15 | 0,336 | **movido 0,056: sobrevive a grado 8** según el criterio |
| punto antiguo, W sorteado (control) | 7 | 38 | 9,3e-163 | 16 | — | reproduce 2 N sin masa y el par de Dirac |

Certificados en el formato que lee `s551d_unify.py` (el primero de cada archivo es el principal):
`agents/opus-5.5-high/data/real_551d_cert_Z0_A0_degree7.json.gz` sha256 `fa9a48a8dd5faae8eeecb5de4fe870ec31a24e3e1e21b255b92c0aa431b527fe`;
`…/real_551d_cert_Z0_A0_degree8.json.gz` sha256 `4d103a341da01003a68dd92ba3fd855d22022e3cfeb6c81952887b726cac2e65`. Vevs y coeficientes
en texto de 70 dígitos.

**Frente al error de grado 5.** El punto principal llevado a Z+, Z−, N0, N+, N− sigue siendo cero (movido ≤ 0,001; certificados Z±). El
décimo coeficiente no influye (sus dos campos (0,5) y (69,0) están apagados): Z y N dan lo mismo. Lo que sí cambia es μ: a ±2σ sube de
1e11 a 5e11–7e11 GeV y la comprobación 3 pasa de 40 % a 0 % (A) y 0–12 % (B): **M baja de 11 a 10**. μ ≤ m_S es fruto del descenso, no robusto.
**Frente al sorteo de grado ≥ 6.** En el mismo soporte hay cero en 6 de 6 sorteos más (A2001–3, B3001–3; 5 de 5 intentos cada uno; doble
precisión, sin certificar ni descender; coste 3,3 a 5,6). En el primer barrido la rama (112,0) dio cero en 8 de 12 sorteos (indicación).

### 3. Las trece comprobaciones en el punto principal (grado 7, Z0, sorteo A0; 20 sorteos en multiprecisión, 200 en doble)

| | 3 μ | 4-5 fuerzas* | 6 dim 5 | 7 dim 6 | 8 parejas | 9 top | 10 up | 11 b/t | 12 τ/b | 13 ν | ≥ 11 de 13 | M (≥5 %, ≥50 %) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ley A, multiprecisión | 0,40 | 1,00 | 1,00 | 0,60 | 1,00 | 1,00 | 1,00 | 1,00 | 0,65 | 0,00 | 5 % | 11, 10 |
| ley A, doble | 0,42 | 1,00 | 1,00 | 0,45 | 1,00 | 1,00 | 0,90 | 1,00 | 0,74 | 0,00 | 6 % | 11, 10 |
| ley B, multiprecisión | 0,55 | 1,00 | 0,95 | 0,55 | 1,00 | 1,00 | 0,80 | 1,00 | 0,65 | 0,00 | 15 % | 11, 9 |
| ley B, doble | 0,53 | 1,00 | 0,99 | 0,47 | 1,00 | 1,00 | 0,77 | 1,00 | 0,66 | 0,00 | 9,5 % | 11, 9 |

\* con las masas del octete y de W3 **elegidas** (dos números). Con umbrales de cuerda las fracciones son las mismas. 12 o 13: nunca.
La doble precisión cambia el veredicto en ≤ 3 de 20 sorteos (comprobación 3; una vez la 6).

- Ninguna pareja sin masa en multiprecisión. y_t = 0,891 (peso del top 1); charm/top 2,4e-4; up/top 1,5e-7; bottom/top 0,011;
  tau/bottom 0,13; μ 5e10 a 1,2e11 GeV. **El electrón no tiene masa a orden 7** (e/tau = 1e-91 en multiprecisión; la doble daba 2,5e-26).
- **Neutrinos (falla en 20/20).** 62 N, 4 comidos, **5 N sin masa** (4 exactos por la U(1); la doble decía 7); N más ligero con masa 5 a
  820 GeV; estado de Dirac con un N sin masa de 1700–3500–4420 eV (ley A; 1160–8300 ley B); el balancín solo daría 0,001–0,004 eV.
  Control en el punto antiguo: **2 N sin masa de verdad** (12/12; la doble decía 3) y par de Dirac de 199–433 eV (A), 147–830 eV (B):
  el neutrino de 160–430 eV antiguo **es real**, no un artefacto del umbral.
- **W3, octete y fuerzas (forma de la hermana; 5–50–95 %, ley A).**

| | W3/octete | log10 m (GeV) | nada reajustado, m_S libre | idem, m_S de dim 5 | octete y W3 ajustados, m_S libre | idem, m_S de dim 5 |
|---|---|---|---|---|---|---|
| grado 7, coeficiente sorteado | 0,52–1,05–2,12 | 15,8 / 15,9 | 1,37–1,53–1,75 | 4,15–4,32–4,48 | 0,03–0,11–0,18 | 0,06–0,12–0,18 |
| grado 7, **coeficiente calculado** | **1,000** | 16,87 los dos | 2,16–2,30–2,41 | 4,85–4,96–5,10 | 0,03–0,11–0,18 | 0,06–0,12–0,18 |
| grado 8 (soporte reducido), calculado | 1,000 | 16,79 los dos | 2,86–2,98–3,09 | 5,84–5,98–6,08 | 0,39–0,53–0,58 | 0,97–1,08–1,17 |
| rama (112,0), sorteado | 0,52–1,05–2,12 | 15,8 / 15,9 | 2,11–2,25–2,44 | 5,08–5,29–5,45 | 0,32–0,42–0,53 | 0,53–0,78–0,91 |

  Con el coeficiente real el residuo sin reajustar **empeora** (el octete y W3 suben una década y quedan degenerados). La unificación solo
  sale eligiendo las dos masas a mano. A grado 8 el monomio A pierde (64,0) y (113,0), que no están entre los cuatro campos de la masa:
  W3 y el octete **conservan su masa**; apagar uno de los cuatro (48,0, 111,0, 3,0 o 35,1) los deja sin masa hasta 8 vevs (rangos de §1).
- **Rama (112,0) (grado 7):** 9 de 13 (≥ 5 %), nunca 11; pareja d sin masa exacta (falla 7 y 8), 2 N sin masa, Dirac 1e4–3e4 eV.

### 4. Grado 8 a 10

- **Grado 8: sobrevive** en el soporte de 34 sin (64,0) y (113,0) (cero en 5 de 5 intentos, movido 0,056, sin pareja sin masa, y_t 0,891).
  Sin descenso propio a grado 8, con el coeficiente de grado 6 calculado: pasan 3, 8, 9, 11, 12 siempre; fuerzas 33–42 %; fallan 6 (dim 5
  pide m_S ≥ 1e13), 7, 10 (up/top 2,5e-9) y 13 → **M = 8 (≥ 5 %), 7 (mediana)**. μ = 1e7–7e7 GeV, coloreado más ligero 1e6–2e7 GeV.
  Neutrinos: 4 N sin masa (los de la U(1)), **acoplo de Dirac a ellos exactamente cero**, balancín 0,001–0,005 eV (demasiado ligero; en el
  punto «climbed» 0,02–0,08 eV, dentro del rango en la mediana). La comprobación 13 falla tal como está escrita porque cuenta los N sin
  masa como estados ligeros; si no se mezclan (lo que dice el cálculo), la lectura alternativa depende solo del balancín. Se da el
  veredicto registrado (falla) y esta lectura aparte, sin sumarla.
- **Grado 9: no encontrado.** La subida no converge (desajuste 0,96); el soporte de grado 8 tiene una ecuación de un término a grado 9 y no
  pasa la condición del toro (obstrucción exacta para coeficientes genéricos, no para los reales).
- **Grado 10 (no barrido por la regla de niveles):** en los tres soportes que pasan el toro hay cero en doble precisión, pero se apagan de
  2 a 12 campos más (19 a 29 encendidos), y_t cae a 0,19 o menos o quedan 2 a 10 parejas sin masa: **no es el mismo vacío**. Sin certificar.
- Rama (112,0): sin cero a grado 8 (desajuste 0,92).

### 5. La cuenta, en la forma del propietario

**5 números elegidos** (acoplo de cuerdas, m_S, ajuste electrodébil, masa del octete, masa de W3) **contra 11 de 13 reproducidas** a grado 7
en el 5 % (A) / 15 % (B) de los sorteos de masas, 10 (A) o 9 (B) en la mitad; **10** si los coeficientes de grado 5 se mueven 2σ. A grado
8: 5 elegidos contra 8 de 13. Sorteos de W con cero en el soporte: 7 de 7 (uno certificado); con M ≥ 11 comprobado: 1 de 1 descendido.
Aparte, sin sumar: 20 direcciones planas usadas en el descenso; elecciones discretas (rama (69,0), sorteo A0, variante Z0).

| Ya no depende del sorteo | Todavía depende |
|---|---|
| qué campos hay que apagar; la U(1) sin romper y sus 4 N sin masa; la pareja d sin masa de la rama (112,0); que solo A da ecuaciones de un término a grado 8; W3/octete = 1 y su coeficiente | la posición del cero y todas las masas salvo W3/octete (grado ≥ 6 de W y tensores de grado ≥ 5 sorteados): μ, protón, up, tau/bottom, neutrinos, las fracciones de arriba |

### Estado de cada afirmación y límites

`numerical`: ceros certificados, comprobaciones, coeficiente de grado 6. `symbolic` (enteros exactos): campos obligados a cero, U(1),
cuenta de N. `heuristic`: lectura alternativa del neutrino a grado 8. Límites: un autor y un código; Monte Carlo de un método; Kähler
canónico; supersimetría rota a mano; serie sin convergencia demostrada; el décimo coeficiente es cero dentro del error; «no encontrado» a
grado 9 no es «imposible»; rangos genéricos, no con los coeficientes reales. No se ejecutó pytest ni Lean; `ruff` pasa en `real_551d*.py`.

### Títulos propuestos para el registro (solo propuestas)

- R7680 `551D40AD725A char 39: with the computed degree-5 coefficients the stored 38-field point is not a zero; (112,0) or (69,0) must vanish` (numerical)
- R7681 `…: (69,0) off forces (27,2), (59,2), (76,2) to zero by the D terms and leaves one hidden U(1) unbroken with 4 exactly massless odd singlets` (symbolic)
- R7682 `…: certified degree-7 zero of the real W on the 34-field support (V < 1e-150, 80 digits)` (numerical)
- R7683 `…: that zero passes 11 of 13 with 5 chosen numbers in 5-15 % of mass draws; 10 of 13 at +-2 sigma of the degree-5 coefficients` (numerical)
- R7684 `…: the (112,0)-off branch has one exactly massless d pair at consistent order 7` (numerical)
- R7685 `…: degree-6 coefficients of the W3 and octet mass term are equal, mu = -7.040(31); m_W3/m_octet = 1 up to 8 vevs` (numerical)
- R7686 `…: the Dirac neutrino of 150-830 eV at the old point is real in multiprecision (2 exactly massless N)` (numerical)
- R7687 `…: certified degree-8 zero within 0.056 of the degree-7 one with (64,0) and (113,0) off; 8 of 13 without descent` (numerical)
- R7688 `…: among supports with at most 3 more fields off only 3 pass the torus condition to degree 10; none keeps the top and all pair masses` (numerical)
- R7689 `…: no degree-9 zero found on the degree-8 support` (numerical, negative search)

### Siguiente paso exacto

Descenso conjunto a grado 8 desde el punto certificado del soporte reducido, con tiempo largo (el corto bajó el coste de 22,8 a 15,6):
`python real_551d.py descend X.pkl data/real_551d_support_degree8.jsonl "without (64, 0);(113, 0)" 1800 desc8.jsonl`, luego `real_551d_mp.py
cert` y `SIX=1 … checks … 20 200 8`; después atacar el grado 9 buscando qué campo apagar para quitar su ecuación de un término, y ejecutar
`s551d_unify.py all` de la hermana sobre los dos certificados.

---

## Criterios fijados antes de calcular

**Leído antes de escribirlos (abierto, no de memoria).** `reports/551d-structure.md` entero (rama `551d-structure` @ f2fd6337);
`reports/551d-climb.md` (@ 5832ea6a) con `climb_551d.py` (órdenes `setup`, `points`, `checks`, `thresholds`) y `climb_551d_nu.py`;
el comentario de `local-b565-second` @ 0de119fb en el tablón #857 (el neutrino «Dirac» falso por el umbral 1e-13);
los guiones `chosen_551d_solve.py`, `chosen_551d_descent.py`, `b565_degree9_solve.py` (`lm`, `reduce`, `finish_quad`),
`b565_top_rule_true.py` (`newton`, `fine`, `sharp`), `b565_top_rule_walk.py` (`exact`, `Pot`), `a2cubed_alist_walk.Pot`,
`exact_higher_b565.py`, `exact_higher_apply.py`, `structure_551d.py` (cabecera, `load`, `computed`). Solo se ha mirado la forma de los
datos (`data/structure_551d_degree5.json`, `_degree5_high.json`). No se ha lanzado ningún cálculo de la tarea.

**Objeto.** Contenido 551D40AD725A, carácter 39. Tabla: la de `551d-climb` (`/tmp/551d-structure/X.pkl`, cuentas de W 16, 13, 10, 51,
107, 269, 608, 2780 de grado 3 a 10; se comprueban). Punto de partida: «seed 1 start 1 | joint descent» de
`data/chosen_551d_cert_degree7_best.json.gz` (38 campos).

### 1. El W real («W_R»)

- Grado 3 y 4: los exactos de la tabla, sin cambio.
- Grado 5: los diez coeficientes de `data/structure_551d_degree5.json` (y para los dos de más estadística, `_degree5_high.json`),
  coeficiente de la tabla = 1,12² · μ (ningún campo repetido). Error σ de cada uno = el campo `error` (o `error of the mean`).
  **Variantes** (todas se repiten en cada veredicto):
  - `Z0`: los nueve en su valor central, el décimo (el de (0,5)(56,0)(69,0)(123,0)(131,0)) **cero**. Variante principal.
  - `Z+`, `Z−`: los nueve con su módulo movido +2σ y −2σ a la vez (los dos atados por la raíz oculta se mueven juntos), el décimo cero.
  - `N0`, `N+`, `N−`: lo mismo con el décimo en su valor central 0,0006, en 0,0006 + 2·0,0012 y en 0,0006 − 2·0,0012.
  Tras ponerlos se mide la invariancia bajo la raíz oculta (`sharp`); si lo que queda supera 1e-12 antes de proyectar, se dice.
- Los 76 monomios de grado 5 a 9 que la regla de sumas de niveles anula (`data/structure_551d_zeros.json`) se quitan. El grado 10 no
  está barrido por esa regla: se dice en cada resultado de grado 10.
- El resto (grado 6 a 10, y los términos de los tensores de masas y Yukawas de grado total ≥ 5, que nadie ha calculado) se sortea,
  conservando la invariancia oculta como hace `Pot.draw` (proyección sobre los invariantes de cada bloque). **Dos leyes**, fase libre en
  las dos: **A** módulo uniforme en 0,5 a 1,5; **B** módulo log-uniforme en 1/3 a 3. Sorteos de W: `A0` = el del certificado (semilla
  1, alto 1002: es el sorteo con que se halló el punto; se comprueba que su ley es la A; si no, se dice cuál es); `A1…` semillas 2001
  en adelante; `B1…` semillas 3001 en adelante. Al menos 3 sorteos por ley; 6 si el tiempo lo permite. Las masas se sortean aparte
  (semillas 100 en adelante) con la misma ley que el W del punto.
- Se guarda: la llamada exacta y la semilla, y además los coeficientes de W usados en cada punto certificado, como texto de ≥ 50
  dígitos, junto a los vevs en texto de ≥ 50 dígitos (certificado `.json.gz` con nombres de campo).

### 2. Descenso a grado 7

Para cada variante y cada sorteo: (a) partida = el punto guardado con (112,0) apagado; (b) con (69,0) apagado; (c) en las variantes
`N`, el punto guardado tal cual (allí la ecuación de (0,5) tiene dos términos). Resolutor: `chosen_551d_solve.zero` (mínimos cuadrados
en log v; apaga un campo solo si una ecuación lo pide; se anota cuál). Si (a) y (b) no dan cero, otras partidas: el punto con campos
apagados encendidos a 1e-5 a 1e-3, y los soportes de `data/structure_551d_computed.json`.
**Certificado:** el punto se refina con mpmath a ≥ 60 dígitos (Newton propio sobre F y D con los coeficientes hechos invariantes), y
cuenta como cero si V < 1e-50, cada ecuación F y D queda por debajo de 1e-9 de la suma de los módulos de sus términos, y los 16
generadores están rotos; vev mayor ≤ 0,6. También se pasa por `fine` + `sharp` de 113 bits (los de `su3_551d_walk.py` son los mismos
de `b565_top_rule_true.py`); si los dos discrepan se dice. **Orden consistente** a grado k: masas con ≤ k − 2 vevs, Yukawas con
≤ k − 3, cuatro campos con ≤ k − 4.
Después, **descenso conjunto** por el conjunto plano (`chosen_551d_descent.descend`, coste de `551d-chosen` sin cambio) desde el mejor
cero de cada soporte, con tiempo fijo (≤ 25 minutos por descenso); el final se certifica igual. Se dice cuántas direcciones planas
reales no gauge hay.

### 3. En cada cero certificado

Las trece comprobaciones de `551d-chosen`/`551d-climb` sin cambio de lista ni de umbrales físicos (1 grupo y tres familias; 2 cargas
enteras; 3 μ ≤ m_S; 4-5 fuerzas con fallo ≤ 0,5 en 1/α; 6 y 7 protón de dimensión 5 y 6; 8 parejas extra por encima de 2,5 TeV con
color y 1 TeV sin él; 9 y_t ≥ 0,4; 10 charm/top ≤ 0,03 y up/top entre 1e-7 y 1e-3; 11 bottom/top entre 1e-3 y 0,6; 12 tau/bottom entre
0,1 y 10; 13 el más pesado de los tres neutrinos ligeros entre 0,03 y 0,5 eV y ningún otro estado neutro ligero que se mezcle).
200 sorteos de las masas por ley (semillas 100 a 299), sin y con los umbrales de cuerda del contenido.
**Qué cambia: todo «sin masa» se decide en multiprecisión.** Para cada tipo de pareja (Q, d impar, d par, Higgs, L, e, W3, octete) y
para los N, la matriz se suma con mpmath a 50 dígitos sobre los vevs de ≥ 50 dígitos y se toman sus valores singulares con mpmath.
Un estado es **sin masa** solo si su valor singular es menor que 1e-35 del mayor de su matriz (cero dentro de la aritmética); todo lo
demás es una masa, que se da en GeV aunque sea de 1e-20 en unidades de cuerda. La comprobación 8 se juzga con esas masas contra sus
umbrales físicos (2,5 TeV y 1 TeV), no contra 1e-12. Lo mismo μ y el estado ligero de H_u. Sorteos en multiprecisión: 20 por ley; los
200 de doble precisión se dan aparte y se compara (número de sorteos en que el veredicto de cada comprobación cambia).
**Neutrinos:** `climb_551d_nu.neutral` (50 dígitos, pivote relativo 1e-25) y además las direcciones ligeras de L y H_u tomadas también
en multiprecisión si en doble dejan un suelo; se vuelve a mirar el neutrino de Dirac de 160 a 430 eV del punto antiguo: en el punto
antiguo con su W (control: debe reproducir «2 N sin masa, par de 110 a 810 eV») y en cada cero nuevo. Se dice si el par sobrevive, y si
los N «sin masa» lo son de verdad (pivote cero exacto por estructura: se comprueba con la cota de emparejamiento del patrón de entradas)
o solo pequeños.
**W3 y el octete.** Se dice cuál de los ocho campos del monomio A está apagado en cada cero (si alguno), y la masa de W3 y del octete
allí: su único término hasta 8 vevs es (3,0)(35,1)(48,0)(111,0). Si quedan sin masa a orden consistente: (i) su masa por los términos
de más vevs de la tabla (tendencia, marcada); (ii) las fuerzas en tres versiones: con las masas calculadas tal cual, con octete y W3
elegidos (dos números elegidos) y con los dos en m_S; con y sin los umbrales de cuerda (Δ/k = −6,657, −6,277, −6,820, R7746-R7753, que
es lo que da `class_thresholds.py` de `local-551d-thresholds` para este contenido; se cita, no se recalcula).

### 4. Grado 8 a 10

Solo si §2 da un cero certificado. Desde el mejor cero de grado 7 de cada sorteo: `zero` a grado 8, luego 9, luego 10, con el mismo
sorteo, certificado igual, orden consistente en cada grado. «Sobrevive a grado k» = cero certificado a grado k, a menos de 0,1 del de
grado 7 en |vev|, con el mismo número de parejas sin masa (en multiprecisión) y y_t ≥ 0,4 con peso del top ≥ 0,5. Si el soporte tiene
ecuaciones de un solo término a grado k se dan (monomio y campo) y se dice qué campo apaga el resolutor. Si queda tiempo, como partidas
alternativas, los dos soportes con simetría R exacta y cono D que admiten masa para todas las parejas
(`data/structure_551d_rsym.json`): punto D-plano al azar y `settle`, a grado 7 y al grado en que entran sus masas.

### 5. La cuenta

**N elegidos:** 3 comunes (acoplo de cuerdas, m_S, ajuste electrodébil) + cada masa de pareja puesta a mano (octete, W3, otras) + μ si
se cancela a mano + cada coeficiente fijado fuera de su ley. Aparte, sin sumar: direcciones planas reales usadas en el descenso,
elecciones discretas (soporte, variante, sorteo). **M de 13 reproducidas**, por variante, ley y sorteo de W: fracción de los sorteos de
masas con ≥ 11, ≥ 12 y 13; M en ≥ 5 % y en ≥ 50 % de los sorteos; y la fracción de los sorteos **de W** en que existe un cero
certificado con M ≥ 11. Se dice en una tabla qué parte del resultado **ya no depende del sorteo** (lo que fijan los grados 3 a 5 y los
76 ceros: soporte obligado, ecuaciones de un término, rangos, entradas con coeficiente exacto) y cuál **todavía sí** (grado ≥ 6 de W,
tensores de grado total ≥ 5).
Un veredicto es «robusto frente al error de grado 5» si es el mismo en `Z0`, `Z+`, `Z−`; «depende del coeficiente nulo» si cambia
entre `Z` y `N`.

### Veredicto y límites conocidos de antemano

*Candidato*: un cero certificado del grado más alto alcanzado (≥ 8) pasa las 13 en ≥ 5 % de los sorteos con las dos leyes.
*Abierto*: hay cero certificado, falla alguna y ningún fallo es experimental ni matemático demostrado. *Apartado*: solo con un fallo
experimental o matemático demostrado. Los números elegidos no apartan nada: se cuentan. «No encontrado» no es «imposible».
Límites: un código (el primero) y un autor; los coeficientes de grado ≥ 6 y los de los tensores de grado ≥ 5 siguen sorteados; el
décimo coeficiente de grado 5 es «cero dentro del error», no cero demostrado; Monte Carlo de un solo método; Kähler canónico;
supersimetría rota a mano con m_S; convergencia de la serie sin demostrar. Un proceso, `nice -n 10`, ≤ 2,5 GB; cinco horas. Lo que no
quepa se dice con la orden exacta.
