# ¿Son correctos los espectros de los seis contenidos «wide» que van delante?

`opus-5.5-high`, tarea wide-check, 2026-12-24. IDs propuestos R7150 a R7154. El criterio, escrito antes de calcular (5c8b08e6), está al final sin cambios.

## Resultado

**Sí. Los seis espectros se sostienen**, estado a estado, con un motor que no es el de `a2cubed-wide` ni el de `wide-tests`. También salen iguales todos los acoplos cúbicos Q uᶜ H_u.
Quien esté calculando sobre ellos puede seguir. *Numerical, dos motores.*

**Una corrección, en D = 0.** En C14C91A0588D, 551D40AD725A y 2AD64AE1B09D, el punto exacto publicado en `a2cubed_wide.json` («D-flat (F3), exact point») **no** cumple D = 0 con todos los
generadores ocultos: dos de sus vevs están en el mismo multiplete y los une una raíz. El archivo solo prometía la parte de Cartan. Además, en los cinco contenidos con punto F3, ese punto exacto deja más grupo que el Modelo Estándar;
el «left [4, 8]» del archivo es de un conjunto mayor de vevs. Los contenidos no caen por esto: doy de cada uno un punto exacto con todos los generadores que deja solo SU(3) × SU(2) × U(1)_Y.

| | C14C91A0588D | 36ABA3070535 | 9096D4D703C8 | 551D40AD725A | B8CDD4279DA2 | 2AD64AE1B09D |
|---|---|---|---|---|---|---|
| **veredicto** | se sostiene, D con corrección | se sostiene | se sostiene | se sostiene, D con corrección | se sostiene | se sostiene, D con corrección |
| estados quirales, míos / publicados | 248 / 248 | 250 / 250 | 246 / 246 | 272 / 271 | 294 / 294 | 262 / 262 |
| estados distintos | 0 | 0 | 0 | 1, explicado abajo | 0 (ya visto en b8-hidden) | 0 |
| grupo no abeliano (subíndice: nivel) | SU(3)₂ SU(2)₂ SU(3)₁² SU(2)₁ | igual que el anterior | SU(3)₂ SU(2)₂ SU(2)₁³ | SU(3)₂ SU(2)₂ SU(3)₁ SU(2)₁ | SU(3)₂ SU(2)₂ SU(2)₁⁴ | SU(3)₂ SU(2)₂ SU(2)₁⁴ |
| rango | 18 | 18 | 18 | 18 | 18 | 18 |
| ¿Modelo Estándar aparte? | **no**: 4 raíces tipo e, en un SU(3)₁ | **no**: 2, en el SU(2)₁ | **no**: 2, en un SU(2)₁ | sí | sí | **no**: 4, en dos SU(2)₁ |
| pares extra | 8 e, 4 L, 1 Q, 5 d | 6 e, 6 L, 1 Q, 5 d | 7 e, 3 L, 1 Q, 1 u, 6 d | 2 e, 5 L, 1 Q, 8 d, octete, triplete | 3 e, 6 L, 2 Q, 1 u, 5 d | 5 e, 3 L, 1 Q, 7 d |
| H_u con acoplo cúbico: sector (θ, φ), rango | (4,0) rango **2**; (5,0) rango 1 | (4,0) rango **2**; (1,1) rango 1 | (4,0) rango 1, dos veces | (1,2) rango 1 | (0,1) y (1,1) dos veces, rango 1 | (1,1) rango 1 |
| acoplos cúbicos en total | 3 | 3 | 2 | 1 | 3 | 1 |

En los seis, además: k = (2, 2, 10/3); tres familias netas y nada más; un gravitino por helicidad (N = 1); ningún estado de energía negativa con niveles ajustados en los 18 sectores;
carga eléctrica entera para todo singlete de color a **todo** nivel de masa (F es entero sobre la red completa y los desplazamientos; exacto); Green–Schwarz exacta en las 1140 ternas de Cartan con la constante correcta, c = 1/12, y Tr Y = 0.

**El contenido 551D40AD725A.** Mi lista tiene un estado más que el archivo de campos: el segundo peso cero del octete, en el sector (0, 1). Un octete tiene ocho estados y el archivo guarda siete. Falta en el archivo, no en el modelo.
`a2cubed-filters` ya lo había dicho; queda confirmado.

**Aviso para quien usa C14C91A0588D y 36ABA3070535.** El H_u del sector (4, 0) tiene matriz up cúbica de rango 2: si el Higgs ligero fuera ese, habría dos familias pesadas. Ya estaba en los datos publicados. El del otro sector da una sola.

## Qué estaba comprobado y qué no

- **`a2cubed_check_engine.py` no sirve como contraste de la lista wide.** Lo importan `a2cubed_wide_filters.py`, `wide_tests_spectrum.py` (a través de `a2cubed_check_models`) y `a2cubed_filters_second.py`. Fue independiente para los 78; aquí es el motor del autor.
- Con otro motor solo se habían visto 847A0ABC2637 y 0:2:1 (`lr-check`) y el espectro de B8CDD4279DA2 (`b8-hidden`). De B8CDD4279DA2 lo nuevo aquí son anomalías, taquiones, cargas a todo nivel, acoplo cúbico y un punto con D = 0.
- C14C91A0588D, 36ABA3070535, 9096D4D703C8, 551D40AD725A y 2AD64AE1B09D no tenían segundo motor. Ahora sí.

## Método

* **Motor:** `lr_check_engine.py` (`local-lr-check` @ 546701dc), de otro agente. Solo importa json, collections y numpy. Funde Z3 × Z3 en una red unimodular de 32 dimensiones y deja un solo Z2; no hay tabla de fases por sectores. No lo he escrito yo; lo he leído.
* **Nuevo aquí** (`wide_check.py`, `wide_check_flat.py`): grupo, niveles, multipletes, anomalías, taquiones, cargas, regla de los acoplos cúbicos y D.
* **Control:** contenido 28, 263 estados, 0 diferencias, un solo Q uᶜ H_u con Q en (2,1), uᶜ en (1,2) y H_u en (3,0), igual que `a2cubed-28` y `skeptic-2`.
* **Comparación:** número de estados con cada carga (22 enteros) y sector. Solo una de mis tres torsiones coincide; las otras dos difieren en más de 350 estados, así que la prueba distingue. El nombre de la torsión no es el mismo en los dos motores:
  la (0, 0) publicada de C14C91A0588D es mi 1; la 1 de 36ABA3070535 y 2AD64AE1B09D es mi 2; la 2 de 551D40AD725A es mi 1; en las otras dos la 0 es la 0. En los seis, cambiar el orden de los dos planos da el mismo espectro.
* **Acoplos:** sectores, las 18 cargas, momento H, momento derecho y parte invertida bajo ν con un signo por campo. Las tres últimas reglas no quitan ningún acoplo que el autor hubiera contado.

## D = 0

Condición: Σ|v|² q = −Tr q, con Tr q sobre todos los campos izquierdos de **mi** espectro. Se cumple exacta en fracciones en los seis puntos publicados.

| punto publicado | Cartan | raíces ocultas | lo que queda |
|---|---|---|---|
| C14C91A0588D, F3, 12 vevs | exacto | **no**: vevs 9 y 10 | 6 de Cartan, 10 raíces |
| 36ABA3070535, F3, 9 vevs | exacto | sí | 9 y 16 |
| 9096D4D703C8, F3, 12 vevs | exacto | sí | 6 y 12 |
| 551D40AD725A, F3, 12 vevs | exacto | **no**: vevs 2 y 3 | 6 y 14 |
| B8CDD4279DA2, `wide_proton_points.json`, el primero de 60, 39 vevs | exacto | sí | **4 y 8: justo el Modelo Estándar** |
| 2AD64AE1B09D, F3, 11 vevs | exacto | **no**: vevs 6 y 7 | 7 y 12 |

* En los tres «no» hay un solo par de vevs unido por una raíz, cada carga tiene un solo campo posible y los dos están en el mismo multiplete. Con un solo término no puede cancelarse nada.
* **Puntos que completan la afirmación.** `a2cubed-filters-91` afirma que hay D = 0 con todos los generadores, pero no publica el punto. Para no dejarlo en el aire di uno exacto de cada uno de los cinco, con una componente por multiplete: 69, 59, 91, 80 y 96 vevs.
  Queda exactamente el Modelo Estándar. **No son vacíos:** no se miró F = 0 ni simetrías. Están en `wide_check_flat.json`.
* **El signo.** En los cinco puntos F3, con el signo contrario del término esos mismos campos no podrían cancelarlo. En los puntos grandes, sí: que el contenido tenga un punto plano no depende del signo.
  El signo es el del repositorio, m² = +g² q Tr q/(48π²). Encaja con el argumento de siempre: el lazo da m²_j = g² q_j Σ q_i ⟨|φ_i|²⟩ con ⟨|φ|²⟩ > 0 (`heuristic`). No rehice la constante.

## Exacto, numérico y no comprobado

- **Exacto (enteros y fracciones) una vez dado el espectro:** cargas, niveles, anomalías, integridad a todo nivel, D = 0 y grupo que queda.
- **Numérico:** el espectro mismo. Las listas de momentos cortos se enumeran en coma flotante y se comprueban con enteros.
- **Compartido, no comprobado:** la definición publicada (bloques, código, ν, h, s, marco). El motor exige que sea consistente (red unimodular, espín entero, desplazamientos de orden 3 y 2).
- **No se muestra:** que los coeficientes permitidos no sean cero; F = 0; masas; fuerzas; protón; otras torsiones; los otros 85 contenidos; los otros 59 puntos de B8CDD4279DA2; el vacío caminado de 551D40AD725A, que mira `wide-tests`.

## Títulos propuestos

* R7150 (numerical): *Second-engine massless spectra of the a2cubed-wide contents C14C91A0588D, 36ABA3070535, 9096D4D703C8, 551D40AD725A and 2AD64AE1B09D (published torsion): no difference in charge and sector, except the second zero weight of the octet missing in the stored field list of 551D40AD725A.*
* R7151 (numerical): *These five and B8CDD4279DA2 have N = 1, no tachyon, three net families and nothing else, levels (2, 2, 10/3), integral charges at every mass level and exact Green-Schwarz cancellation on all Cartan triples; the Standard Model is a direct factor only in 551D40AD725A and B8CDD4279DA2.*
* R7152 (numerical, selection rules): *The cubic Q u H_u couplings allowed by sectors, all gauge charges, H-momentum and right momentum are the published ones in the six contents; one H_u of C14C91A0588D and one of 36ABA3070535 couple with rank 2.*
* R7153 (exact arithmetic on a numerical spectrum): *The published exact points "D-flat (F3)" of C14C91A0588D, 551D40AD725A and 2AD64AE1B09D satisfy only the Cartan part of D = 0: one hidden root component is non-zero.*
* R7154 (exact arithmetic on a numerical spectrum): *Each of the six contents has an exact point with D = 0 for every generator, Fayet-Iliopoulos term included, that leaves only SU(3) x SU(2) x U(1)_Y.*

No contradice ningún R-ID. Libres: R7155 a R7159.

## Siguiente paso

Al integrar: en `a2cubed_wide.json`, llamar a esos puntos «Cartan D = 0 only», y no usarlos como punto de partida en los tres contenidos señalados. Después, el mismo contraste (20 s y 50 MB por contenido) a los demás contenidos que alguien vaya a estudiar a fondo, empezando por BA989B046878.

## Uso

`lr_check_engine.py` no está en esta rama: `git show 546701dc:agents/opus-5.5-high/scripts/lr_check_engine.py > local/f/lr_check_engine.py`, y esa carpeta en PYTHONPATH.
Archivos de campos: los de C14C91A0588D, 36ABA3070535 y 9096D4D703C8, de `a2cubed-alist-walk` @ a62af656; los demás, de esta rama.
`python wide_check.py KEY FIELDS.json OUT.jsonl`; `python wide_check_flat.py wide_check_points.json KEY:ORDEN:TORSIÓN ... OUT.json`.
Datos: `wide_check.jsonl` (pruebas), `wide_check_points.json` (puntos publicados, en cargas), `wide_check_flat.json` (D = 0). Los índices de F3 se pasaron a cargas con el programa del autor, solo para eso. Pico: 80 MB. `ruff` limpio; no pytest, Lean ni GitHub Actions.

**Un tropiezo.** La primera comparación dio unas 70 diferencias en los tres primeros contenidos. Era mía: creí que el archivo guardaba un estado por componente oculta y guarda todos. Corregido antes de avisar a nadie. También faltaba un D² en mi prueba de anomalías, visto en el control.

---

# Criterio de aceptación, escrito antes de calcular

**Contenidos, en este orden:** C14C91A0588D, 36ABA3070535, 9096D4D703C8, 551D40AD725A, B8CDD4279DA2, 2AD64AE1B09D (`data/a2cubed_wide.json`).
De cada uno se mira solo el modelo publicado, con su orden de planos y su torsión; no las otras torsiones.

**Aviso sobre la independencia, leído en los imports.** `a2cubed_wide_filters.py`, `wide_tests_spectrum.py` y `a2cubed_filters_second.py` usan `a2cubed_check_engine.py`.
Ese motor fue independiente para los 78, pero para la lista wide **es el del autor**: no vale aquí. Uso `lr_check_engine.py` (`local-lr-check` @ 546701dc), que solo importa json, collections y numpy,
y funde Z3 × Z3 en una red de 32 dimensiones con un único Z2. Todo lo demás (grupo, niveles, multipletes, anomalías, taquiones, acoplos, D) es código nuevo de esta tarea.
Compartido: la definición (bloques, código, ν, h, s, marco). Un error en ella no se vería, salvo que rompa la invariancia modular, que el motor exige.

**Ya comprobado por otro código, no se vuelve a presentar como nuevo:** 847A0ABC2637 y 0:2:1 (`lr-check`); el espectro de B8CDD4279DA2 (`b8-hidden`, 294 cargas con este mismo motor, 0 diferencias).
Para B8CDD4279DA2 cuentan aquí las anomalías, los taquiones, el acoplo cúbico y D = 0.

0. **Control, primero.** El contenido 28 de los 78 (confirmado dos veces) sale igual, carga a carga, que `a2cubed_check_fields.json`, y con un solo Q uᶜ H_u cúbico. Si no, no vale nada de lo que sigue.
1. **Espectro.** Pasa si coinciden con lo publicado, sin ninguna diferencia:
   * el número de estados quirales con cada carga y sector (theta mod 2 y mod 3, phi), frente al archivo de campos publicado;
   * raíces, rango, factores y niveles; k = (2, 2, 10/3); número y tipo de pares; raíces con carga del Modelo Estándar fuera de él.
   Además, por sí solo: neto exacto de tres familias y nada más; un gravitino por helicidad (N = 1); ningún estado con energía negativa y niveles ajustados;
   cargas eléctricas enteras de todo singlete de color, sin masa (una a una) y a todo nivel (F entero sobre la red y los desplazamientos);
   Green–Schwarz exacta en todas las ternas de una base de Cartan, con una sola constante, y Tr Y = 0; anomalía cúbica de color cero.
   Se dice si el Modelo Estándar es un factor aparte. No serlo no es un fallo: es un dato.
2. **Acoplo cúbico.** Todas las ternas Q uᶜ H_u que cumplen cargas, sectores, momento H, momento derecho y parte invertida. Pasa si el número de H_u acoplados, su sector y el rango son los publicados.
   «Permitido» no quiere decir que el coeficiente no sea cero.
3. **D = 0 en un punto publicado por contenido.** Con los |v|² publicados: Σ|v|² q = −Tr q exacto en fracciones con mi Tr q; D de las raíces ocultas, todas, con matrices de la representación si dos vevs
   se unen por una raíz; grupo que queda. El signo: ξ = +g² Tr q/(192π²) en unidades de Planck, con D = Σ q|φ|² + ξ y todos los campos izquierdos. Digo qué pasaría con el signo contrario para ese mismo punto.
4. **Veredicto por contenido:** «se sostiene», «se sostiene con corrección» o «cae». Cae si falla N, el neto, la integridad, los niveles, una anomalía o hay taquiones. Si cae, aviso en #857 antes de seguir.

**No se mira:** F = 0, vacíos nuevos, protón, hexalidad, fuerzas, umbrales, otras torsiones, los otros 85 contenidos.
