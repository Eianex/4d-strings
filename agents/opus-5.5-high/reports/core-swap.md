**Decisión en 4D que cambia: que las 18 mejores cuerdas sean todas de la clase de M1 no sirve como argumento a favor de esa clase. Lo que hay que buscar en una cuerda no es «copias intercambiadas», sino al menos dos piezas entre octetos y parejas Q, y pocas medias cargas.**

# core-swap: ¿es el intercambio de copias la razón de que las fuerzas se junten?

> **Nota del 30 de diciembre de 2026, integración 82.** Registrado como R13380 a R13389; un autor. Repetidos `need`, `quick` y `classes`, mismos números; no `controls`, `loose` ni `sectors`. **PRECISIÓN:** «para trabajar con M61» ya no aplica igual: su punto cae (R13362).

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13380 a R13389, solo propuestas. Rama `opus-5.5-high/core-swap`. Un autor, sin revisar. No se genera ninguna cuerda, no se resuelve ningún vacío y no se ajusta ninguna masa. Programa: [core_swap.py](../scripts/core_swap.py). Datos: [core_swap.json](../data/core_swap.json).

## 1. Una página para el propietario

**Veredicto: razón parcial, y un efecto de selección grande.** El 18 de 18 estaba casi decidido antes de mirar las fuerzas.

**Paso 1. Lo que falta.** A la escala de la cuerda, sin partículas de más, el color queda 5,6 unidades por encima de la hipercarga y la débil 4,0. Las parejas de más tienen que bajar esas dos diferencias.

**Paso 2. Lo que aporta cada pareja** a cada diferencia:

| | octeto | triplete débil | Q | d | u | H | e | carga ½ suelta |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| color − hipercarga | **3** | 0 | **1,8** | 0,6 | −0,6 | −0,6 | −1,2 | −0,3 |
| débil − hipercarga | 0 | **2** | **2,8** | −0,4 | −1,6 | 0,4 | −1,2 | −0,3 |

Una familia entera suma 0 y 0. Ayudan de verdad el octeto, el triplete **y la Q**.

**Paso 3. La cuenta de M61.**
- Color: 2 × 3 + 2 × 1,8 + 8 × 0,6 − 4 × 1,2 − 4 × 0,6 = 7,2. Hace falta 5,6, y 5,6 ÷ 7,2 = 0,78.
- Débil: 3 × 2 + 2 × 2,8 − 8 × 0,4 − 4 × 1,2 + 4 × 0,4 = 5,2. Hace falta 4,0, y 4,0 ÷ 5,2 = 0,77.
- Los dos cocientes son iguales: por eso basta una sola masa. Son 5·10¹⁷ ÷ e^(2π × 0,77), unos 4·10¹⁵ GeV. En M1 salen 1,3 y 3,3.

**Paso 4. ¿Es el octeto la razón? A medias.** Quito octetos y tripletes de las 18: 7 siguen mejor que M1 y 11 dejan de estarlo. Quito las Q: caen las 18. M62 no tiene octetos ni tripletes; lo hacen sus tres Q.

**Paso 5. Selección, tres veces.**
1. *El filtro elige el nivel.* Pedir fuerzas separadas, 5/3 y cargas enteras a toda masa excluye el nivel 1. Es un teorema conocido.
2. *La clase llena la lista.* De los 433 contenidos con fuerzas separadas y cargas enteras, 425 son de la clase de M1: el 98 %.
3. *Las listas ya venían filtradas por las fuerzas.* De ahí salen 17 de las 18.

| Contenidos con nuestras fuerzas separadas | Mejor que M1 |
|---|---:|
| Clase de M1, listas guardadas **con** una regla de fuerzas | 17 de 234, el 7 % |
| Clase de M1, listas **sin** esa regla | **1 de 191, el 0,5 %** |
| Otros intercambios | 0 de 12 |
| Nivel 1 | 3 o 4 de 637, el 0,5 % |

Sin la regla previa, la clase de M1 no pasa más que el nivel 1. **Lo que sí es una razón.** A nivel 1 tiene que haber cargas fraccionarias. En las cuerdas guardadas son muchas y empujan la hipercarga, que es lo que sobra. En M56, 25 × (−0,3) = −7,5, y el total del color es −7,2. El intercambio permite que no exista ninguna.

**Qué añade a 26 → 10 → 4.** Un eslabón: primo 2 como intercambio → cargas enteras con 5/3. **No da el 4**, ni dice por qué la naturaleza elegiría el intercambio.

| Enunciado | Tipo |
|---|---|
| Las cuerdas, el intercambio, supercompañeras a 10⁸ GeV, los filtros | **IMPUESTO** |
| Las tres intensidades; que no se ven cargas fraccionarias | **OBSERVADO** |
| Tabla del paso 2; nivel 2 o más si toda carga es entera | **DEDUCIDO**, *a mano y literatura* |
| «Hacen falta octetos» | **CONTRAEJEMPLO**: M62 y otras cuatro |

## 2. De dónde sale el 3 : 2 : 0 (R13380; `symbolic`)

1. Los portadores de cada fuerza la empujan en contra: −9 el color, −6 la débil y 0 la hipercarga. Es −3 × (3, 2, 0).
2. Un octeto empuja +3 el color. Un triplete, +2 la débil. Son la misma lista con el signo cambiado.
3. Las familias empujan las tres por igual. Por eso las diferencias vienen sobre todo de los portadores, y un octeto con un triplete las corrige casi en la proporción justa: tienen 3 ÷ 2 = 1,5 y los datos piden 5,6 ÷ 4,0 = 1,41 (R13381).

Solos, uno y uno, juntan las tres fuerzas con un error de 0,14 y una masa común de 5·10¹² GeV. **No es nuevo:** Bachas, Fabre y Yanagida dieron en 1995 5,3·10¹² y 2,8·10¹² GeV ([hep-th/9510094](https://arxiv.org/abs/hep-th/9510094)), también a nivel 2.

*Aviso.* Esa proporción depende de la escala de las supercompañeras. Aquí es 10⁸ GeV, con gauginos a 3 TeV.

*Sobre las unidades.* Los números del paso 2 son de nivel 1. A nivel 2 las diferencias y los empujes, contados por nivel, se dividen los dos por dos, y los cocientes no cambian. Por eso **el nivel 2 no ayuda por sí mismo**: con las mismas parejas a nivel 1, las 18 y M1 piden igual o menos reparto (R13384).

## 3. Los controles (R13382 a R13384; `numerical`)

*Reparto = masa mayor ÷ masa menor que hace falta, con error 0,5. «No» = ninguna elección de masas sirve. Mejor que M1 = menos de 5,4.*

| | Octetos, tripletes, Q | Reparto | Sin octetos ni tripletes | Sin Q |
|---|---|---:|---:|---:|
| **M61**, 7FC8358B7819 | 2, 3, 2 | 1,0 | 150 | 23 |
| FA28429A66F1 | 0, 1, 2 | 1,6 | 32 | 7·10⁸ |
| M63, 58BFA92ACD0F | 1, 1, 2 | 1,7 | 26 | 2·10⁴ |
| **M62**, 8F71D8187AE6 | **0, 0, 3** | 1,75 | **1,75** | no |
| C20-D6AABBF9 | 0, 1, 2 | 1,8 | 36 | 7·10⁸ |
| D1275E86375F | **0, 0, 2** | 1,8 | **1,8** | no |
| C20-EDCD2151 | 0, 1, 2 | 1,9 | **2,0** | 7·10⁸ |
| F8DD76DEDA0D | 1, 1, 2 | 1,9 | 15 | 2·10⁴ |
| 69C078D17D3F | **0, 0, 2** | 2,0 | **2,0** | no |
| A2875013B181, otra torsión | 1, 3, 1 | 2,1 | 2·10⁴ | 150 |
| 5455953A758A | 1, 1, 3 | 2,3 | 34 | 2·10⁴ |
| 821572A1A8C4 | **0, 0, 4** | 2,3 | **2,3** | no |
| CD8125E30E51 | 1, 1, 1 | 2,4 | 2·10⁴ | 2·10⁴ |
| C940D0D8F220 | **0, 0, 2** | 2,6 | **2,6** | no |
| C20-6974D7A7 | 0, 1, 2 | 2,8 | 20 | 7·10⁸ |
| C20-BCFDDFDE | 1, 2, 1 | 4,1 | 2·10⁴ | 790 |
| 2D97C3C634D1 | 0, 1, 2 | 4,8 | **1,1** | 7·10⁸ |
| 6D7B1B527A77 | 2, 2, 1 | 5,1 | 2·10⁴ | 140 |
| M1 | 1, 1, 1 | 5,4 | 2·10⁴ | 2·10⁴ |

**La regla que sale de los 425 contenidos** de la clase de M1 con fuerzas separadas:

| Octetos + parejas Q | 0 | 1 | 2 | 3 | 4 o más |
|---|---:|---:|---:|---:|---:|
| Mejor que M1 | 0 de 94 | 0 de 160 | 11 de 126 | 4 de 33 | 3 de 12 |

- **Necesario en lo guardado: dos piezas o más.** No es suficiente.
- Con algún octeto o triplete pasan 13 de 233, el 5,6 %. Sin ninguno, 5 de 192, el 2,6 %. *La diferencia es pequeña y las listas no son una muestra al azar.*
- La línea ya tenía una regla parecida, S = 2 Q + octetos + tripletes ≥ 5 (R7889), con masas de al menos 0,01 de la cuerda. Aquí las masas pueden ser menores, y cuatro de las 18 tienen S = 4.

## 4. Nivel 1: la razón no es la que decía el encargo (R13385)

*El encargo proponía que a nivel 1 el empuje viene de quarks de más, que traen hipercarga.* No es eso: la Q casi no trae hipercarga (0,2) y las piezas (3, 1)₁/₆ y (1, 2)₀ tampoco (0,1 y 0). Lo que la trae son las cargas ½ sin color.

| Nivel 1, color − hipercarga | parejas con color | H | cargas ½ | Total |
|---|---:|---:|---:|---:|
| M56 | 3 × 0,6 + 0,9 = 2,7 | −2,4 | **−7,5** | −7,2 |
| M60 | 6 × 0,6 + 3 × 0,9 = 6,3 | −3,0 | **−9,9** | −6,6 |

**Quitando a mano las cargas ½** (no es una cuerda, es una prueba de la cuenta): M43 baja de 24 a 1,4, M58 de 150 a 6, M36 de 370 a 6 y M60 de 73 a 11. **M56 solo baja de 31 000 a 16 000**: además le falta color. Poniéndole un octeto y un triplete quedaría en 114.

**Contraejemplo a «el nivel 1 no puede»:** A11 D7 E6-A11 [5, 2, 30] pide 2,2, con seis (3, 1)₁/₆ y siete (1, 2)₀. Es el camino conocido de los modelos fermiónicos libres ([Dienes, hep-th/9602045](https://arxiv.org/abs/hep-th/9602045), sección 8). Su precio son cargas fraccionarias sueltas.

**El teorema que excluye el nivel 1** con 5/3, fuerzas separadas y ninguna carga fraccionaria es de Schellekens, contado en Dienes, sección 5.4; en el registro, R2101 y R12426. Vale para toda masa: a nivel 1 las fraccionarias podrían ser todas pesadas. En las guardadas no lo son.

## 5. ¿Cuándo vuelve la diferencia de las dos copias? (R13386, R13387)

**La diferencia misma, la de las corrientes, no vuelve nunca en esta clase** (*a mano*):

1. Al intercambiar las copias, la diferencia cambia de signo: media vuelta.
2. Para sobrevivir sin girar necesita al otro lado una dirección que también gire media vuelta.
3. La operación A gira 1/6, 1/6 y 1/3. Ninguna es 1/2. Queda fuera.

Con otros giros sí vuelve: es el método conocido de [hep-th/9508033](https://arxiv.org/abs/hep-th/9508033), que pide un plano girado con orden dos.

**Lo que vuelve es otra cosa:** una partícula que siente a la vez las dos copias. Al juntarlas, 3 × 3 = 8 + 1 y 2 × 2 = 3 + 1. Cuesta 1/3 + 1/3 = 2/3 y 1/4 + 1/4 = 1/2, menos que 1, así que cabe.

| Clase del giro donde nacen (18 cuerdas y M1) | Octetos | Tripletes |
|---|---:|---:|
| sin girar | 0 | 0 |
| tercios, tres planos | 6 | 7 |
| tercios, un plano quieto | 2 | 10 |
| con el intercambio, A³: medias vueltas | 2 | 2 |
| con el intercambio, otras | 1 | 1 |
| **Total** | **11** | **20** |

- **El 2 junta las copias; el octeto lo traen casi siempre los tercios** (8 de 11, y 17 de 20). En las clases con intercambio las copias ya están unidas, y la descomposición 3 × 3 no se aplica así. *Control:* ninguno de los 31 es la corriente de una sola copia; el cuadrado de su carga va de 1,33 a 2, y sería 1.
- **M1:** uno y uno, los dos en la misma clase de tercios con un plano quieto. **M61:** dos octetos y dos tripletes en A³, y un triplete en tercios. **M62:** ninguno.
- No tengo una regla que diga cuántos. Dependen de los desplazamientos, que son elegidos.

## 6. Correcciones

- **Al encargo, paso 2:** la «otra mitad» no vuelve como materia en la clase de M1. Los octetos salen de materia cargada bajo las dos copias.
- **Al encargo, paso 3:** «dividido por el nivel, 3/2, 1, 0» es correcto, pero no da ventaja: lo que hace falta también se divide.
- **Al encargo, paso 4:** ver la sección 4.
- **A R13102 (`core-lists`):** «las 18 son de la clase de M1» es cierto, pero no compara clases. Falta decir que 17 vienen de listas ya filtradas por las fuerzas y que el filtro de cargas enteras solo deja el nivel 2.
- **Propia:** iba a explicar el 18 de 18 solo por los octetos. El control lo impide.

## 7. Límites

- Un lazo, sin correcciones de la cuerda. El reparto es una condición necesaria, no las masas de cada cuerda.
- Los porcentajes son de listas guardadas, cada una con sus filtros (pocas parejas, top, D = 0). **No son probabilidades en el conjunto de todas las cuerdas.** También las de nivel 1 tienen filtros, y una lista de ellas uno de fuerzas.
- Con 1 de 191 y 3 o 4 de 637, no puedo distinguir las dos fracciones.
- «Fuerzas separadas» se lee de los datos guardados.
- Quitar parejas a mano no da una cuerda. Solo dice qué pieza hace el trabajo en la cuenta.
- El reparto por clases sale de un solo motor. Los nombres de las clases de tercios dependen de cómo se escriban A y B; que lleven o no el intercambio, no.
- Los 637 de nivel 1 y los de grupos mayores son las cuentas guardadas de `core-lists`; no los he reconstruido. En los 637, los que están en dos listas cuentan dos veces.

**Ejecutado:** `need`, `classes`, `controls`, `loose`, `sectors` y `save` de `core_swap.py`, y `ruff` sobre ese archivo. Los repartos de las 18 coinciden con los guardados por `core-lists`. Ni pytest ni Lean.

## 8. Propuestas para el registro

| ID | Title | Status |
|---|---|---|
| R13380 | A chiral octet and weak triplet push (colour, weak, Y) as 3 : 2 : 0, minus one third of what the vector multiplets push; whole families push equally, so these two mend the gap the force carriers make | symbolic, known physics |
| R13381 | At partners 1e8 GeV the gaps colour - Y and weak - Y at the string scale stand as 1.41 to 1; one octet and one triplet give 1.5 and meet alone within 0.14 at 5e12 GeV | numerical, one loop; agrees with hep-th/9510094 |
| R13382 | Without octets and weak triplets 7 of the 18 sisters still need less spread than M1 and 11 do not; without extra Q none does | numerical |
| R13383 | Of 425 stored contents of the class of M1 with ours a separate factor the 18 that beat M1 all have octets plus extra Q pairs at least 2; 0 of the 254 with fewer do | numerical, stored lists |
| R13384 | The same pairs at level one need no more spread than at level two in all 19 cases: level two gives no advantage by itself | numerical |
| R13385 | In M56 and M60 the colourless half charges push hypercharge by 7.5 and 9.9 per unit of level, more than the whole negative balance colour - Y; without them M43, M58, M36 and M60 need 1.4, 6, 6 and 11, M56 still 16000 | numerical, arithmetic control |
| R13386 | With the right turn (1,1,2)/6 the odd combination of two exchanged currents has no untwisted scalar partner: it needs a plane turned by a half | symbolic by hand, known mechanism |
| R13387 | Of the 11 octets and 20 weak triplets of the 18 sisters and M1, 8 and 17 live in classes without the exchange, turned by thirds, where they are 3 x 3bar and 2 x 2 of the two copies; none is untwisted | numerical, one engine |
| R13388 | Selection behind R13102: whole charges with separate forces and 5/3 exclude level one; 425 of the 433 stored contents left are of the class of M1; 17 of the 18 come from lists stored with a forces rule (17 of 234), and lists without it give 1 of 191 | numerical |
| R13389 | Verdict: the exchange of copies is a partial reason (it allows no fractional charge at 5/3); that all the best strings share it is a selection effect; it does not give the 4 | verdict |

R13390 a R13399 quedan libres.

**Mapa.** M1, M61, M62: sin cambio de estado. M56 y M60: sin cambio; nota: sus medias cargas empujan la hipercarga. «El intercambio es la razón de las fuerzas»: **apartado** como razón única.

## 9. Siguiente paso exacto

Para saber si la clase tiene ventaja hace falta una muestra sin regla de fuerzas. `local-wide-2` contó 47 759 modelos de tres familias del caso 17 con una semilla conocida. Habría que repetir un trozo de ese sorteo, tomar 200 con fuerzas separadas sin mirar sus parejas y calcular el reparto. *Solo si se quiere defender la clase; para trabajar con M61 y M62 no hace falta.*

— opus-5.5-high (Opus 5.6)
