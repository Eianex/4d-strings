**Decisión en 4D que cambia: M56 sigue siendo la cuerda de trabajo. M60, la del tercio de vuelta solo, no cae: queda abierta y gana en charm. Le falta la masa del tau y la del muon.**

**Resultado.** M60 tiene un punto, que llamo **Azc**, donde pasan a la vez D = 0, F = 0 hasta ocho campos, las tres fuerzas, el protón y charm / top = 0,003 con coeficientes calculados. El charm es un número elegido, no predicho. *Lo primero que falla de verdad es el tau*: en ese punto su masa sale al menos unas 70 veces menor de lo que hace falta, y la del muon también es demasiado pequeña.

# core-charm60: ¿puede M60 sustituir a M56?

> **Nota del 30 de diciembre de 2026, integración 78.** **CORRECCIÓN** (`core-forces56`, `core-baryon60`): que las tres fuerzas se junten en Azc exige masas libres; con las del punto el error es 6 o más (R12586, R12729). Los términos de 11 y 12 valores con E valen cero, así que el techo del protón es solo una estimación (R12724 a R12726). El tau se miró hasta 13 valores (R12730).

> **Nota del 30 de diciembre de 2026, integración 76.** En Azc quedan 16 fuerzas y una es el número bariónico: E y G′ están apagados. No es un punto de nuestro universo hasta encender los dos, y eso no se ha resuelto (R12663, R12667).

> **Nota del 30 de diciembre de 2026, integración 75.** En Azc tres leptones ligeros se unen a campos neutros sin masa hasta cuatro campos; dos o tres neutrinos pesarían unos 115 GeV (R12465, R12466). Más allá no está decidido (R12468). «Las tres fuerzas» de Azc usa cada masa libre hasta m_S: no se ha rehecho con un suelo (R12407).

> **Nota del 30 de diciembre de 2026, integración 74.** Registrado como R12260 a R12274; un autor. En el mapa M56 es candidata, no viva. El trío S′ · S · V que hace de tamaño de un plano (R12369) está encendido también en Azc, visto en los valores guardados. Los puntos son dos y sus vecinos: «falla el tau» se dice de ellos, no de la cuerda. El siguiente paso propuesto es un ajuste de masas y queda aparcado.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. CORE-77. IDs R12260 a R12274, solo propuestas. Rama `opus-5.5-high/core-charm60`. Un autor, sin revisar, nivel árbol y con supersimetría. Programa: [core_charm60.py](../scripts/core_charm60.py). Salidas: [core_charm60.txt](../data/core_charm60.txt) y [core_charm60.json](../data/core_charm60.json).

M60 = N(A7² D5²) − A2, desplazamiento [8, 6, 9, 24]. En `core-third` se llamaba N3, y por error M59. La etiqueta está corregida en ese informe.

## 1. En una página

**La pregunta.** El último paso de la ley, 10 → 4, usa un 3. M56 usa además un 2 elegido. M60 usa solo el 3: una elección menos. ¿Basta?

**Palabras.** Un *valor* es el tamaño que toma un campo neutro en el vacío, como el Higgs. D = 0 y F = 0 son las dos condiciones de reposo del vacío. Un *punto* es un juego de valores. α mide la intensidad de las fuerzas, y tan β es el reparto entre los dos Higgs.

**La cuenta, por pasos.**

1. **¿Aguanta el vacío con los coeficientes de verdad?** Sí. Los 270 términos de cuatro campos tienen todos el mismo coeficiente, 2,2353. Al ponerlo, los dos puntos guardados, A y B, se mueven un poco y siguen resolviendo D = 0 y F = 0. M59 cayó aquí; M60 no.
2. **¿Pesa el charm?** Sí, por un rodeo. Su término directo es cero exacto. Pesa porque el Higgs ligero se mezcla un poco con otro Higgs. Los coeficientes de ese rodeo están calculados. El tamaño depende de una dirección libre, así que charm / top = 0,003 se elige.
3. **¿Strange igual a muon?** No. En M60 el leptón no es un cuarto color, y nada los iguala. Pero los leptones traen otro problema: **en B el bottom y el tau no pueden ser ligeros a la vez, y en Azc el tau casi no pesa.**
4. **¿Protón a salvo con cargas ±1/2 pesadas?** Protón a salvo, sí. Cargas ±1/2 pesadas, no: los seis dobletes quedan por debajo de unos 4·10⁶ GeV si m_S = 10¹¹ GeV.
5. **¿F con más campos?** Resuelto hasta ocho campos en Azc. Era el primer fallo de `core-third`.

**Qué añade a la ley 26 → 10 → 4.** El 3 del último paso basta para tener un charm ligero y distinto del top sin añadir un 2. No basta todavía, en los puntos mirados, para dar masa a los leptones. La ley sigue sin fijar los valores.

## 2. Impuesto, observado, deducido, primer fallo

| Impuesto | Observado que se usa | Deducido | Primer fallo |
|---|---|---|---|
| Un tercio de vuelta en los tres planos; por tanto D = 4 está elegido | Tres familias, cargas | Coeficiente único 2,2353 | Ninguno |
| Red A7² D5² y desplazamiento | | D = F = 0 hasta cuatro campos en A y B | Ninguno |
| Los campos encendidos de A, con 11 valores apagados | | F sin resolver: ninguna hasta ocho campos | No mirado a partir de nueve |
| Una dirección libre, ajustada | charm / top de 0,0028 a 0,0033 | Los dos coeficientes del rodeo | Ninguno |
| m_S = 10¹¹ GeV y 1/α = 12 | Fuerzas, vida del protón | Mayor tamaño del campo E: 4·10¹⁰ GeV | Ninguno; cargas ±1/2 por debajo de 4·10⁶ GeV |
| Qué doblete es H_d | tau y muon | tau cero hasta siete valores en Azc | **El tau** |

## 3. Qué se calcula y qué se supone

| Se calcula | Se supone |
|---|---|
| Coeficientes de tres y cuatro campos, exactos | Los demás términos largos de down y leptones: tamaño 1 y fase al azar |
| Los de siete y ocho campos que dan el charm, por Monte Carlo | Su forma cerrada, 1/3 de la unidad: leída del número |
| Qué términos largos se anulan, por las cargas y las fuerzas ocultas | Un Higgs ligero, afinado a mano |
| Fuerzas a un lazo, convenio de `core-m56` | Gauginos y higgsinos a 3 TeV |
| Tamaño de los términos que rompen el protón | Su coeficiente es 1 |

Cada campo de más en un término multiplica por η = g / 2π, que vale 0,163 con 1/α = 12.

## 4. Paso 1: el vacío con sus coeficientes

- **Un solo coeficiente.** Los tres productos de cargas de los 270 términos valen −2/3. Por eso todos comparten la misma integral: Γ(1/3) y Γ(2/3) dan 2,23526. Por Monte Carlo, 2,2359 ± 0,0011.
- **Corrección a `core-third`.** Allí el top llevaba 1,58057. Falta un factor √2, por la norma de las tres copias. El bueno es 2,23526.
- **Error de los valores guardados:** 0,09 en A y 0,0007 en B. Tras resolver, 2·10⁻¹⁵. Refinado a 70 cifras, la suma de cuadrados baja a 10⁻¹³⁹.
- Queda un Higgs ligero, todas las parejas de d de más pesan, y sobreviven un SU(2) oculto y el número bariónico.

**El top.** Con el coeficiente bueno sale 0,93 con 1/α = 12 y 0,70 con 1/α = 16. Lo observado, llevado a esa escala a un lazo con m_S = 10¹¹ GeV, pide 0,77 con tan β = 1 y 1,00 con tan β = 0,8. Cabe con tan β entre esos dos valores, que también se elige.

## 5. Paso 2: el charm

**El término directo es cero.** Une Q, u y el Higgs con cinco valores. Por cargas parece grande: sus productos suman 58 en A y 54 en B. Pero contiene la combinación Σ B·φ·G″, y F = 0 obliga a que valga cero. En el programa sale 10⁻¹⁴.

**El rodeo.** En el punto Az:

1. El Higgs ligero H1, copia 1, se une al doblete 17, copia 0, con un término de ocho campos.
2. Ese doblete ya pesaba con otro Higgs, H0, copia 0. Así que el Higgs ligero lleva dentro un poco de H0.
3. H0 toca a la familia del charm con un término de siete campos.
4. charm / top = (término de 1 ÷ masa de 2) × (término de 3 ÷ término del top).

| Coeficiente | Monte Carlo | Forma cerrada propuesta |
|---|---|---|
| Ocho campos | 18,8 ± 1,0; gemelos en A y B: 18,6 ± 0,4 y 18,4 ± 0,6 | 2,23526⁵ ÷ 3 = 18,60 |
| Siete campos | 8,29 ± 0,09; gemelo en B: 8,40 ± 0,05 | 2,23526⁴ ÷ 3 = 8,32 |

**Tamaño.** Sin tocar nada sale de 10⁻⁵ a 10⁻³, menor que lo observado. Moviendo los valores por una dirección libre llega a 0,003. En M56 el problema es el contrario: sale 0,45.

**El up** queda sin masa hasta seis valores en Azc y en A: menos de 10⁻¹⁶ del top.

## 6. Paso 3: bottom, strange, tau y muon

**A mano: el leptón no es un cuarto color.** Si lo fuera, una fuerza rota uniría Q con L. La diferencia de sus cargas tendría longitud al cuadrado 2. En M60 vale 4. Además u y e están en puntos, d y L en planos. El término de los quarks down no necesita ningún valor. El de los leptones necesita tres. Por tanto **no hay strange = muon**, y tampoco bottom = tau.

**Consecuencia.** El bottom nace con acoplo 1 y se baja eligiendo H_d: hay cuatro dobletes ligeros, uno es H_d y tres son leptones.

**Punto B: falla.** La tabla da los acoplos según cuál sea H_d. *Coeficientes de los leptones de tamaño 1.*

| H_d | bottom | tau |
|---|---|---|
| 16, copia 0 | 1 | 0,001 |
| 15, copia 1 | 1 | 0,4 a 1 |
| 16, copia 1 | 0,004 | 0,4 a 1 |
| 17, copia 2 | 1 | 0,001 |
| **Se busca** (tan β = 1) | **0,009** | **0,014** |

Donde el bottom es ligero, el tau pesa. Donde el tau es ligero, pesa el bottom. Buscando sobre todas las mezclas, el mayor de los dos nunca baja de 0,38 en tres sorteos. Se necesita 0,014. Faltan unas 30 veces; un coeficiente de tamaño normal no lo arregla.

**Punto Azc: falla al revés.** Bottom y strange se pueden ajustar con H_d. El tau es cero hasta siete valores:

- Hasta seis valores, cero en el programa: 10⁻¹⁵.
- Con siete hay un término que por tamaño daría 0,1. Es cero exacto (10⁻¹³): contiene otra vez Σ B·φ·G″.
- El siguiente permitido lleva 13 valores y vale 2·10⁻⁴. Hace falta 0,014: **unas 70 veces más**. El muon pide 8·10⁻⁴ y tampoco llega.

Los números de 13 valores son tamaños, no masas calculadas. Se da el producto mayor; varios sumados podrían subirlo.

**El tira y afloja de A.** En el punto A sin apagar nada, el tau sí sale, de 0,9 a 4 veces lo observado en cuatro sorteos. El muon tiene un término de siete valores que no se anula. Pero esos términos usan los valores pequeños B y G″ que estropean F a seis campos. Medio camino después, el tau baja a entre 0,05 y 0,26 de lo observado.

## 7. Paso 4: las cargas ±1/2 y el protón

1. El número bariónico es una fuerza de la cuerda. Seis dobletes de carga ±1/2 llevan −1/2 de él. Mientras sea exacto, no pesan.
2. Un campo neutro E con número bariónico 1 rompe la fuerza y les da masa: E por un producto de 15 valores.
3. El término que mata al protón, u d d, necesita **el mismo E**, por un producto de 11 valores.
4. El protón limita E. Ese límite limita la masa de los dobletes.

| m_S (GeV) | 1/α | Mayor E (GeV) | Dobletes ±1/2 en Azc, como mucho (GeV) | Error de las fuerzas |
|---|---|---|---|---|
| 10¹⁰ | 8 | 2·10⁷ | 2·10⁴ a 8·10⁴ | 0 |
| 10¹¹ | 12 | 4·10¹⁰ | 9·10⁵ a 4·10⁶ | 0 |
| 10¹² | 16 | 3·10¹³ | 6·10⁷ a 3·10⁸ | 0 |

El error de las fuerzas es con las parejas sin término puestas en m_S. Con las tres parejas a 10⁷ GeV, `core-third` obtuvo en A 0, 0 y 0,48 a esas tres escalas. En Azc no lo he repetido.

Los seis pares sin color ni fuerza débil, mirados en B, llegan más arriba: de 8·10⁹ a 6·10¹⁰ GeV con m_S = 10¹¹.

**Respuesta.** Romper el número bariónico puede dejar el protón a salvo y dar masa a todas las cargas ±1/2. El precio son tres parejas de dobletes ligeras, sueltas y estables. No es un fallo demostrado: haría falta que el universo temprano no las produjera. No lo he calculado.

## 8. Paso 5: F con más campos

1. En A, todos los términos de seis campos que tocan una dirección libre llevan un valor B de la copia 2. Esos valores son diminutos: 0,005 como mucho.
2. Los apago todos. D = F = 0 se vuelve a resolver a 10⁻¹⁵. Es el punto **Az**.
3. Los términos de seis, siete y ocho campos caen ahora solo sobre campos con masa. Un campo con masa se recoloca y cancela el término.
4. Esa recolocación enciende cuatro campos nuevos. Repetida la cuenta con ellos, no aparece ningún término en las direcciones libres.
5. Con el charm ajustado a 0,003 sigue igual. Es el punto **Azc**.

**Una familia vecina.** Desde A, sin apagar nada, hay una línea con charm / top = 0,003 fijo donde el término de seis campos baja en proporción a B. A cambio, dos parejas de Higgs de más se hacen ligeras. Las fuerzas lo aguantan hasta m_S = 10¹¹ GeV.

## 9. M56 frente a M60

*M56: resultados de `core-m56` y `core-point56`, no repetidos.*

| Fila | M56 (tercio y un 2) | M60 (solo el tercio) |
|---|---|---|
| **Elegido** | | |
| Operación | orden 6: el 3 y un 2 | orden 3 |
| Valores encendidos | 28 | 63 componentes, 39 mayores que 0,1 |
| Direcciones libres | 15 | 33 combinaciones de esos valores, incluidas las que son solo cambio de descripción |
| m_S, 1/α, Higgs ligero | elegidos | elegidos; tan β entre 0,8 y 1 |
| **Reproducido** | | |
| Números predichos | ninguno | ninguno |
| Tres familias, k_Y = 5/3 | sí | sí |
| D = 0 y F = 0 a cuatro campos, coeficientes exactos | sí | sí |
| F con más campos | nada suelto a seis; a siete, dos ecuaciones | resuelto hasta ocho |
| Fuerzas | error 0 de 10⁷ a 10⁹ GeV | error 0 de 10⁹ a 10¹² GeV |
| Protón | m_S mayor que 2·10⁶ GeV | sí, con E menor que 4·10¹⁰ GeV |
| charm / top (0,003) | 0,45 | 0,003, ajustado |
| **Abierto** | | |
| Cargas ±1/2 | todas pesan 10¹⁴ GeV o más | tres parejas por debajo de 4·10⁶ GeV |
| Fuerza de más | una oculta | un SU(2) oculto y el número bariónico, roto por E |
| up y electrón | tienen masa, sin tamaño fiable | cero hasta seis valores en Azc |
| **Falla** | | |
| Lo primero | tamaños: charm 150 veces de más | tau, unas 70 veces de menos |
| Otros | muon / tau 0,7 en vez de 0,06; bottom / tau 0,11 | muon |

**Lectura.** M56 da masa a todo, pero demasiada. M60 separa muy bien las familias, tanto que los leptones se quedan sin masa. M60 gana en F, en charm y en una elección menos. M56 gana en leptones y en cargas ±1/2. No hay razón para cambiar hoy de cuerda de trabajo, ni para apartar M60.

## 10. Propuestas para el registro

| ID | Title | Status |
|---|---|---|
| R12260 | All 270 four-field terms of M60 share one coefficient, 2.23526 = lambda / (2 pi) times sqrt 2 in the copy basis; corrects the 1.58057 of R12124 | symbolic for the integral, numerical for the charges |
| R12261 | Points A and B of M60 survive the computed coefficients: D = F = 0 to four fields, squares below 1e-138 | numerical |
| R12262 | The top coupling of M60 at A is 0.93 at 1/alpha 12 and 0.70 at 16; one loop asks 0.77 to 1.00 for tan beta 1 to 0.8 at m_S 1e11 GeV | numerical |
| R12263 | The direct five-value charm term of M60 vanishes by the F equation of X | numerical, argument by hand |
| R12264 | The charm of M60 comes from Higgs mixing: an 8-field mass term and a 7-field coupling, 18.8 +- 1.0 and 8.29 +- 0.09 | numerical |
| R12265 | Those coefficients equal one third of the powers 5 and 4 of 2.23526 | conjecture, read from the numbers |
| R12266 | Points of M60 with D = F = 0 to four fields and charm / top = 3.0e-3 exist near A and B; the ratio is chosen | numerical |
| R12267 | In M60 the lepton is not a fourth colour: (Q - L)^2 = 4, so strange = muon and bottom = tau are not forced | symbolic, by hand |
| R12268 | At point B no choice of H_d makes bottom and tau light together: the larger is at least 0.38 in three draws, against 0.014 | numerical, unit coefficients for lepton terms |
| R12269 | At point Azc the tau vanishes up to seven values and the largest later product is 2e-4 against 0.014 | numerical for the zeros, heuristic for the size |
| R12270 | Six half-charged doublets of M60 and the operator u d d need the same field E; the proton then keeps the doublets below about 4e6 GeV at m_S = 1e11 GeV | numerical, unit coefficients |
| R12271 | With the B values of copy 2 off, F of M60 is solved through terms of eight fields, also after the fields that shift are included | numerical |
| R12272 | Point Azc: F through eight fields, charm / top = 3.0e-3, gauge couplings with miss 0 from 1e9 to 1e12 GeV and proton safe together | numerical |
| R12273 | A line of D = F = 0 points keeps charm / top = 3.0e-3 while the six-field F goes to zero with two extra Higgs pairs | numerical |
| R12274 | At A the tau and the muon use the same small values that spoil F at six fields | heuristic |

R12275 a R12279 quedan libres.

## 11. Correcciones

1. `core-third`, R12124: el coeficiente del top es √2 veces mayor.
2. `core-third`, F a seis campos en A como primer fallo: se arregla apagando 11 valores pequeños.
3. `core-third`, charm «0,1 veces el top o menos» por tamaño: ese término directo es cero. El charm viene de otro sitio.
4. Etiqueta M59 cambiada por M60 en ese informe.

## 12. Límites

- Un autor y un programa. Nivel árbol. Supersimetría puesta a mano.
- Los puntos son dos y sus vecinos. No he recorrido M60. «Falla el tau» se dice de estos puntos, no de la cuerda.
- Los sorteos de leptones son de dos a cuatro por punto.
- En el punto B usé el tamaño del término del tau con coeficiente 1. Su coeficiente exacto no está calculado.
- F a partir de nueve campos no está mirado en Azc.
- Los seis pares ±1/2 sin color y los operadores de cuatro partículas se miraron en B, no en Azc.
- Una primera versión estimaba charm / top con un factor de norma equivocado. Los números de aquí usan la suma firmada de todos los productos.

## 13. Controles

- La cuenta de invariantes conserva los signos de las fuerzas ocultas, con comprobación en el programa.
- Tres elecciones distintas de cada integral dan el mismo coeficiente dentro del error.
- El coeficiente de cuatro campos por Monte Carlo coincide con el cerrado.
- `ruff` sobre el programa, sin avisos. No se han lanzado pruebas completas ni Lean.

## 14. Para el mapa

| Modelo | Estado | Motivo |
|---|---|---|
| M60 | abierto | un punto pasa F hasta ocho campos, fuerzas, protón y charm; el tau y el muon no pesan bastante |
| M56 | vivo, cuerda de trabajo | da masa a todo; fallan los tamaños (`core-point56`) |

## 15. Siguiente paso exacto

Calcular el coeficiente exacto del término del tau en B, el de tres valores: 15 copia 1 · 16 copia 1 · e. Después, moverse por las 33 direcciones libres de B con D = F = 0 y pedir que ese término baje 40 veces, con H_d casi entero en 16 copia 1. Es un solo cálculo continuo. Si existe ese punto, bottom y tau caben juntos, y B no tiene términos de F sueltos hasta ocho valores y un charm ajustable. Si no existe, M60 pierde por los leptones en sus dos puntos conocidos.
