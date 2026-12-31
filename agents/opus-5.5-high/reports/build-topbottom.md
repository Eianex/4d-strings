**Qué se ha construido:** la predicción de la regla 3 − 1 − 1 = 1 para la familia pesada entera. Un programa baja a la vez top, bottom y tau desde la cuerda hasta nuestra energía, y compara con dos masas medidas.
**Qué elección cambia:** en una cuerda con dos copias (√2 g) el bottom **no** puede nacer a primer orden junto al top. Hay que pedir que nazca más tarde, unas cien veces más débil. Además la regla pide supercompañeras pesadas, por encima de unos 10⁶ GeV. Sin supercompañeras, la regla con √2 g queda fuera.
**Qué es nuevo y qué es comprobación:** nuevo aquí, el descarte del «top = bottom» con el valor que da la regla, 190 a 202 GeV, y el acoplo que sí acertaría, 0,75 g. Conocidas, las dos ideas de fondo: que un acoplo grande cae a un valor casi fijo ([hep-ph/9309293](https://arxiv.org/abs/hep-ph/9309293), [hep-ph/9407208](https://arxiv.org/abs/hep-ph/9407208)) y que top y bottom iguales piden un reparto muy desigual de los Higgs ([hep-ph/9306309](https://arxiv.org/abs/hep-ph/9306309)).

# build-topbottom: la regla del top solo, frente a dos masas medidas

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17377 a R17386, solo propuestas. Un autor, un programa, sin lector. Programa: [build_topbottom.py](../scripts/build_topbottom.py). Salida: [build_topbottom.txt](../data/build_topbottom.txt), [build_topbottom.json](../data/build_topbottom.json). Viene de `build-onetop`, `build-17` (rama `build-planefam` @ d3c4505d) y [build-nosusytop](build-nosusytop.md). Sin sorteos y sin más ajuste que un número.

## 1. Una página para el propietario

**Paso 1. Qué fija la regla.** Un quark pesa porque toca al Higgs. Su masa es

  masa = acoplo × valor del Higgs.

La regla da el acoplo del top en la cuerda: √2 veces nuestra fuerza g. Si los dos Higgs viven en el plano gastado, el bottom sale con *el mismo* acoplo.

**Paso 2. El único número libre.** Hay dos Higgs, uno para el top y otro para el bottom. Sus valores se reparten un total conocido, 174 GeV. Llamo *reparto* al cociente

  reparto = valor del Higgs del top ÷ valor del Higgs del bottom.

Un número libre y dos masas medidas. Sobra una medida, y por eso la regla puede fallar.

**Paso 3. La prueba.** Bajo los acoplos desde la cuerda hasta nuestra energía. Elijo el reparto para que el bottom pese lo medido, 4,19 GeV. Sale un reparto entre 64 y 76, y el top queda fijado:

| Masa de las supercompañeras | Top que sale | Con errores | Medido |
|---|---:|---:|---:|
| 3 × 10³ GeV | 190 | 186 a 195 | 172,6 |
| 10⁵ GeV | 195 | 191 a 200 | 172,6 |
| 10⁸ GeV | 202 | 197 a 208 | 172,6 |

**Falla en los tres casos.** Al revés es peor: si el reparto acierta el top, el bottom pesa de 130 a 240 GeV.

**Paso 4. El bottom más tarde.** Ahora solo el top nace a primer orden. El reparto lo fija la masa del Higgs, 125 GeV:

| Supercompañeras | Reparto | Top que sale | Con errores |
|---|---:|---:|---:|
| 3 × 10³ GeV | 3,4 | 193 | 185 a 196 |
| 10⁵ GeV | 1,7 | 183 | 179 a 186 |
| 10⁶ GeV | 1,4 | 180 | – |
| 10⁸ GeV | 1,1 | 176 | 173 a 178 |
| 10⁹ GeV | 1,0 | 174 | – |

**Cuanto más pesadas, mejor.** Es la misma dirección que pedía el protón de M64, más de 4 × 10⁷ GeV. Son dos razones distintas, pero el top aún sale un 1 a 2 % alto.

**Paso 5. Cuánto es la regla y cuánto la caída.** Un acoplo grande olvida de dónde salió. Con supercompañeras en 10⁸ GeV y el reparto del Higgs:

| Acoplo inicial | 0,7 g | 1 g | **1,41 g** | 2 g |
|---|---:|---:|---:|---:|
| Top (GeV) | 167 | 174 | **176** | 180 |

El acoplo se multiplica por casi tres y el top sube un 8 %. *El top no distingue √2 de 1.* No es una prueba de la regla. Solo dice que el acoplo es grande.

![Masa del top según el acoplo inicial](../../../progress/build-topbottom.png)

**Paso 6. Sin supercompañeras.** La caída es más débil y el √2 se nota: el top sale a 209 GeV. Con dos Higgs ligeros y top = bottom, 202. Haría falta 0,78 g.

**Veredicto en una línea: la regla quiere el bottom más tarde (B); a primer orden junto al top (A) queda descartada con √2 g.**

| | |
|---|---|
| **Elegido** | un número, el reparto; y la masa de las supercompañeras, tres valores |
| **Calculado** | el acoplo √2 g (regla y norma); la bajada; la masa del top |
| **Medido y usado** | tres fuerzas, bottom, tau, Higgs |
| **Medido y contrastado** | el top. A falla por 14 GeV o más con los errores dentro; B queda a 3 GeV, con supercompañeras en 10⁸ GeV |

**Qué la tumbaría.**
- Encontrar supercompañeras cerca de los aceleradores: con √2 g el top saldría a 185 GeV o más.
- Una cuerda de la regla cuyo bottom no pueda nacer después, unas cien veces más débil que el top.

*Confianza: pasos 1 y 2, regla de una cuerda con un solo programa. Pasos 3 a 6, por código, con las ecuaciones publicadas.*

---

## 2. Qué fija la regla en la cuerda

| Caso | y_t | y_b | y_τ |
|---|---|---|---|
| A, los dos Higgs en el plano gastado | √2 g | √2 g, misma Q | no lo fija |
| B, el Higgs del bottom en otro sitio | √2 g | 0 a primer orden | no lo fija |
| C, sin supercompañeras | √2 g (dos copias) o g (una) | igual al top: H_u y H_d son un doblete de la SU(2) derecha (R17288) | no lo fija |

- *Heuristic:* el √2 es la norma de R9680 más la fusión de dos copias iguales (R17216).
- **El tau no es predicción.** Con un Higgs de plano, la regla deja *dos leptones iguales*. Eso es un fallo, no un acierto. En M64 sale uno porque se eligieron los campos encendidos.
- Por eso A tiene un segundo problema: su Higgs del bottom daría también muon = tau, salvo elección.
- En el vacío de M64 el Higgs del mismo plano deja el bottom para tres valores (R17274). Ya estaba en B.

**Aviso sobre C.** Las cuerdas con dos copias y sin supercompañeras tienen todas un taquión (R17292). Las 18 sin taquión tienen una copia, acoplo g, y k_Y = 17/3.

## 3. La bajada

- **De la cuerda a m_S:** modelo supersimétrico mínimo, dos lazos en fuerzas y en los tres acoplos ([hep-ph/9311340](https://arxiv.org/abs/hep-ph/9311340), ecuaciones leídas).
- **De m_S a M_t:** Modelo Estándar a dos lazos, con el bottom ([1307.3536](https://arxiv.org/abs/1307.3536), apéndice A, leído). El tau, a un lazo.
- **Dos Higgs ligeros sin supercompañeras:** un lazo.
- **g:** media de la fuerza débil y del color en la escala de la cuerda, 5,27 × 10¹⁷ GeV × g_st.
- **Medidas, abiertas en las tablas del PDG 2026:** M_t = 172,60 ± 0,27; m_b(m_b) = 4,186 ± 0,006 (90 %); m_τ = 1,77693; M_h = 125,13 ± 0,11 GeV. α₃ = 0,1180 ± 0,0009 en la tabla de constantes de 2025.
- El bottom sube de 4,186 a 2,72 GeV en 173 GeV, con tres lazos de color.

| Control | Aquí | Referencia |
|---|---|---|
| y_t, g₃, λ a la masa de Planck | 0,3832; 0,4873; −0,0151 | 0,3825; 0,4873; −0,0143 (1307.3536) |
| Caso B, m_S = 10⁵, 10⁶, 10⁷ GeV | 183, 180, 177 | 182, 178, 175 (`build-17`, con gauginos en 3 TeV) |
| Bajar y volver a subir | diferencia 3 × 10⁻⁶ | 0 |

*Los programas que ya había no bajaban el bottom a dos lazos junto al top desde la cuerda.* Reutilizo de ellos la condición de la masa del Higgs.

## 4. Caso A (R17378 a R17381)

*Numerical, dado el acoplo.* Con y_t = y_b = √2 g:

| m_S (GeV) | Reparto | Top | Higgs que saldría | Bottom si acierta el top |
|---|---:|---:|---:|---:|
| 3 × 10³ | 64 | 190,5 | 131 | 131 |
| 10⁴ | 65 | 192,4 | 142 | 145 |
| 10⁵ | 68 | 195,5 | 159 | 170 |
| 4 × 10⁷ | 75 | 201,0 | 187 | 231 |
| 10⁸ | 76 | 201,7 | 190 | 240 |

**Por qué no lo salva el umbral del bottom.** Las supercompañeras corrigen el bottom en D_b = ε × reparto. Con masas iguales, ε = 0,011 a 3 TeV y 0,006 a 10⁸ GeV: hasta un 70 % (`literature`, hep-ph/9306309, ec. de δm_b).

- Con signo menos, el reparto baja a 38 o 54, y el top solo se mueve 1 GeV.
- Con signo más y tamaño entero no hay solución: el bottom siempre sale pesado.
- *La razón:* con reparto por encima de 5 el top ya no depende de él. Bajar a 172,6 pide un reparto de 1,2 a 2, y ahí top y bottom pesan casi lo mismo.

**Segunda razón, independiente: el Higgs.** Con reparto grande y el top medido, un Higgs de 125 GeV pide m_S cerca de 1,6 × 10⁴ GeV, entre 3 × 10³ y 3 × 10⁴. M64 pedía más de 4 × 10⁷ por el protón. *A y ese protón no caben juntos.*

**Qué acoplo sí acertaría.** Con y_t = y_b = **0,74 a 0,75 g** salen bien las dos masas, a cualquier m_S. Es la mitad de √2 g. Tampoco vale el de una copia, 1 g: da 183 a 188 GeV. La mitad pediría mezclar el Higgs con campos pesados. *Eso es un segundo número elegido, y la regla deja de predecir.*

**Con el tau igual también** (y_τ = √2 g): sale a 1,28 a 1,56 GeV en vez de 1,78. Falla del 12 al 28 %.

## 5. Caso B (R17382, R17383)

- El Higgs fija el reparto. El top baja de 193 a 174 GeV al subir m_S de 3 × 10³ a 10⁹ GeV.
- El medido queda *justo por debajo* de la banda en 10⁸ GeV (173,0 a 177,9), y muy por debajo en 10⁵ y 3 × 10³ GeV.
- **Lo que se le pide al bottom en la cuerda:** y_b / y_t = 0,010 a 0,020. Con uno, dos o tres valores encendidos, eso es un factor 0,01, 0,1 o 0,2 por valor. *Existe la vía; el tamaño se elige.*
- El tau, en la cuerda, 1,2 a 1,4 veces el bottom.

**Errores, uno a uno (GeV sobre el top).** Suma en cuadratura más 2 GeV de teoría, que pongo a ojo.

| Qué muevo | A, 3 × 10³ | A, 10⁸ | B, 3 × 10³ | B, 10⁸ |
|---|---|---|---|---|
| Umbral del top (mezcla de stops en el acoplo) | ±3 | ±1 | ±2 | 0 |
| α₃ ± 0,0009 | ±0,5 | ±0,6 | ±0,4 | ±0,3 |
| Cuerda en 2 × 10¹⁶ o 10¹⁸ GeV | +0,8, −0,1 | +1,1, −0,2 | +0,4, −0,1 | +0,1, 0 |
| 1/α = 24 en la cuerda | +0,8 | +4,6 | +0,5 | +0,1 |
| Umbral del bottom | −0,9 a +1,3 | −0,5 a +0,4 | – | – |
| Teoría del Higgs ± 2 GeV | – | – | ±1 | ±1 |
| Mezcla de stops máxima en el Higgs | – | – | −7 | −1 |
| Acoplo ± 10 % | −1,9, +1,5 | −3,5, +2,7 | −1,2, +0,9 | −0,2, +0,1 |

La escala de las supercompañeras no va en la suma: es la que más mueve, y por eso va por filas.

## 6. ¿Regla o atracción? (R17384)

| m_S | Caso | 0,7 g | 1,0 g | √2 g | 2 g |
|---|---|---:|---:|---:|---:|
| 3 × 10³ | A | 170 | 183 | 190 | 195 |
| 10⁵ | A | 170 | 186 | 195 | 201 |
| 10⁸ | A | 168 | 188 | 202 | 210 |
| 10⁵ | B, reparto del Higgs | 172 | 180 | 183 | 185 |
| 10⁸ | B, reparto del Higgs | 167 | 174 | 176 | 180 |
| – | C, un Higgs | 164 | 190 | 209 | 221 |

*Avisos:* en B a 10⁸ GeV y 2 g, el Higgs sale 7 GeV pesado aun con reparto 1. A 3 × 10³ GeV y 0,7 g no llega a 125; por eso no pongo esa fila.

- **En B el top no prueba la regla:** de 1 g a 2 g se mueve entre 5 y 8 GeV, y menos de 3 entre 1 g y √2 g con m_S = 10⁸.
- **En A sí la prueba, y la regla falla.** Lo que decide es que el bottom ata el reparto a un valor grande.

## 7. Caso C (R17385)

| Acoplo | Un Higgs, solo top | Dos Higgs, el segundo pesado | Dos ligeros, top = bottom |
|---|---:|---:|---:|
| g (una copia) | 190 | 190 | 184 |
| √2 g (dos copias) | 209 | 209 | 202 |

- Con un solo Higgs para los dos quarks, top y bottom pesarían casi igual. Fuera sin más cuenta.
- Lo medido, llevado a 5 × 10¹⁷ GeV, es y_t = 0,78 g y un bottom 73 veces menor.
- *Consecuencia para `build-nosusytop`:* sus 18 lecturas, con acoplo g, salen 11 a 18 GeV altas si el Higgs ligero no se mezcla. Se suma al fallo de las fuerzas.

## 8. Qué pedir a la próxima cuerda

1. El Higgs del top en el plano gastado.
2. El Higgs del bottom **no** en ese plano, o sin término a primer orden con la Q del top. *Es contar cargas, antes de buscar vacío.*
3. Un término para el bottom con uno a tres valores.
4. Supercompañeras por encima de unos 10⁶ GeV.

## 9. Límites

- Un autor, un programa. La regla y el √2 vienen de una sola línea de trabajo, a nivel árbol.
- **Sin parejas de más.** En las cuerdas de la regla las hay, y las fuerzas de M64 no se juntan. Con más materia, g crece en la cuerda y el valor casi fijo puede moverse. No lo he calculado para el bottom.
- Sin corrección de la cuerda ni norma de los campos en presencia de valores encendidos. Una bajada del 47 % del acoplo salvaría A; ese tamaño no lo descarto con un cálculo, solo digo que ya no sería la predicción de la regla.
- Todas las supercompañeras y el segundo Higgs en una sola masa. Con masas muy distintas, D_b puede ser mayor; el top en A seguiría sin bajar, porque no depende del reparto cuando es grande.
- La masa del Higgs en A no incluye los sbottoms. La primera razón contra A no la usa.
- Los umbrales electrodébiles del bottom, cerca del 1 %, no están.
- *Nuevo* quiere decir nuevo en este repositorio.

**Ejecutado:** `control`, `both`, `bare`, `later`, `pull`, `band` (tres masas) y `plot`. `ruff` limpio. Ni pytest ni Lean. De la lista de 32 frases no se rompe ninguna que yo haya comprobado: no la he usado.

## 10. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R17377 | With both Higgses in the spent plane the one-top rule gives y_t = y_b = sqrt(2) g at the string scale, with tau not fixed; two equal leptons come out unless fields are chosen | heuristic, from R17210 to R17216 |
| R17378 | With y_t = y_b = sqrt(2) g and tan beta from the measured bottom, the top comes out at 190, 195 and 202 GeV for superpartners at 3e3, 1e5 and 1e8 GeV; bands 186 to 195, 191 to 200, 197 to 208 | numerical, two loops, minimal content |
| R17379 | With the same start and tan beta from the measured top, the bottom comes out at 130 to 240 GeV | numerical |
| R17380 | Bottom thresholds of full size with equal masses move that top by about 1 GeV when negative and leave no solution when positive | numerical, one-loop threshold |
| R17381 | A common start of 0.74 to 0.75 g gives both masses for superpartners from 3e3 to 1e8 GeV; sqrt(2) g would have to be halved | numerical |
| R17382 | With only the top at first order and tan beta from the Higgs mass, the top goes from 193 to 174 GeV as superpartners go from 3e3 to 1e9 GeV; the rule asks for more than about 1e6 GeV | numerical, two loops; one-loop Higgs matching |
| R17383 | In that case the bottom must start at 0.010 to 0.020 of the top coupling at the string scale | numerical |
| R17384 | With superpartners at 1e8 GeV and tan beta from the Higgs mass, starts from 0.7 g to 2 g give 167 to 180 GeV: the top alone does not test sqrt(2) | numerical |
| R17385 | Without superpartners, sqrt(2) g gives 209 GeV with one Higgs and 202 with two light ones and equal top and bottom; g gives 190 and 184; the data ask for 0.78 g | numerical, two loops; one loop with two Higgses |
| R17386 | A string of the one-top rule with two copies should have the Higgs of the bottom outside the spent plane, or no first-order bottom | judgement from R17378 to R17383 |

R17387 a R17396 quedan libres. **Mapa:** regla del top solo, *viva*, con el bottom más tarde. «Top y bottom a primer orden con √2 g», *descartada*. Regla con √2 g sin supercompañeras, *descartada* si el Higgs no se mezcla.

## 11. Siguiente paso

Uno: en los 14 contenidos con vacío de `build-onetop`, **mirar qué doblete puede ser el Higgs del bottom fuera del plano gastado y con cuántos valores nace el bottom**. Es contar cargas. Los que solo permitan un bottom de primer orden se apartan sin buscar más.
