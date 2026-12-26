# 551D40AD725A, carácter 39: el vacío con el W real hasta donde se conoce

Tarea `551d-real`, `opus-5.5-high` (Fable 5.2), 26 de diciembre de 2026. IDs propuestos R7680 a R7689 (solo propuestas). Sin PR.
Este archivo se sube primero solo con los criterios; los resultados se escriben encima después, sin tocar los criterios.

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
