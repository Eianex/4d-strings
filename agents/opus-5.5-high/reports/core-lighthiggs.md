- **Eslabón de la ley:** ninguno; es el sitio de la candidata. **Decisión en 4D que cambia:** M1 sí puede tener un Higgs ligero sin ajustarlo, pero no en los puntos con los que trabajamos.
- **Impuesto:** la cuerda M1, supersimetría, los conjuntos de campos encendidos ya guardados, coeficientes uno.
- **Deducido:** la identidad no pone límite útil al orden del Higgs. En P1 y P2 sale con 5 valores. En otros conjuntos guardados, con 11 a 46.
- **Seguir o cerrar:** se cierra «P1 y P2 tienen un Higgs ligero por orden». Se abre una sola cuenta: un conjunto con Higgs largo y top corto (§6).

# core-lighthiggs: ¿puede el Higgs de M1 ser ligero porque su masa necesita muchos valores?

## Una página para el propietario

**Respuesta: en P1 y P2, no; hace falta un número ajustado. En otros conjuntos de campos de M1, sí, y lo que se estropea entonces es el top.**

**Paso 1. La idea.** Una masa sale de multiplicar valores de campos encendidos. Cada valor cuenta como un factor de 0,1 a 0,5. Con un valor, la masa es enorme. Con dos, menor. Con tres, menor aún. *Con unos treinta, cae sola hasta donde necesitamos el Higgs, sin ajustar nada.*

**Paso 2. ¿Lo prohíbe la cuenta exacta de `core-best`?** No. Esa cuenta ata qué masas están permitidas, no cuántos valores piden. Los límites que da para el Higgs de P1 van de «menos que cero» a más de 80 valores.

**Paso 3. Lo que dan los conjuntos guardados.**

| Conjunto | Valores del Higgs | Su masa, GeV | Las demás parejas | Top |
|---|---:|---:|---|---|
| P1 y P2 | 5 | 1,6 · 10¹⁵ | todas pesan | bien |
| P1 y P2 con el 104 | 4 | 10¹³ a 8 · 10¹⁵ | todas pesan | bien |
| **Conjunto 4** | **11** | **2 · 10¹³**, de 3 · 10⁹ a 2 · 10¹⁵ | todas pesan | **bien** |
| **Conjunto 8** | **29** | **2 · 10⁴ a 5 · 10⁶** | todas pesan | **0,01: unas 50 veces pequeño** |
| Hace falta | | menos de 1,5 · 10⁸ | | cerca de 0,5 |

Los conjuntos 9 y 13 se portan como el 8. *Masas con coeficientes uno: orden de magnitud, no predicción.*

**Paso 4. Cuánto se gana.** En P1 hay que cancelar siete cifras a mano. En el conjunto 4, unas cinco. En el 8, ninguna.

**Paso 5. Qué falta por saber.** Los conjuntos 4 y 8 tienen equilibrio con los productos de tres y cuatro campos, que son exactos. Hasta siete campos ninguna ecuación se queda con un solo producto, *pero no los he resuelto a ese orden*. P1 y P2 están resueltos hasta ocho.

**Paso 6. Y después.** Esto lleva el Higgs hasta la masa de las supercompañeras, unos 10⁸ GeV. De ahí a los 125 GeV medidos sigue habiendo un ajuste, igual que en el Modelo Estándar. *No es razón para dejar M1.*

**Medidas reproducidas sin elegir: ninguna. Qué añade a 26 → 10 → 4:** nada.

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R14900 a R14919, solo propuestas. Un autor, sin revisar. Programa: [core_lighthiggs.py](../scripts/core_lighthiggs.py). Datos: [core_lighthiggs.json](../data/core_lighthiggs.json) (los 24 conjuntos, con sus nombres), [core_lighthiggs.txt](../data/core_lighthiggs.txt).

## 1. Qué dice la identidad del orden (R14900, R14901)

Llamo n(X) al menor número de valores con que aparece X. *Down* es el determinante de los d: tres masas de quark y las parejas de más. *Leptón* es lo mismo con los leptones y las otras parejas H L. La identidad de `core-best` dice que estas dos cosas llevan la misma carga:

        (Higgs) · (leptón)      y      (down) · (octeto)³

De ahí salen dos límites, uno por cada lado:

        m(down · octeto³) − n(leptón)  ≤  n(Higgs)  ≤  n(down) + 3 n(octeto) + m(leptón al revés)

m(q) es el producto más corto con la carga q, sea masa de algo o no. El segundo límite existe solo si hay un producto con la carga contraria a la del determinante de leptones.

**En los 37 campos de P1 y P2**, para las nueve elecciones de H_u y H_d:

| | Límite inferior | Valor real | Límite superior |
|---|---:|---:|---:|
| Las nueve elecciones | −49 a −22 | 1 a 17 | 81 a 96 |

1. El inferior es negativo: no obliga a nada.
2. El superior está muy por encima de diez: no prohíbe nada.
3. *«Higgs a diez o más y parejas de más bajas» es compatible con la identidad.* No es una conjetura: hay 13 conjuntos guardados que lo cumplen (§3).

Las cotas valen igual para M61 y M62, con cuatro octetos menos los tripletes en lugar de tres octetos. Allí no he contado conjuntos.

**En tamaños**, la misma cuenta dice: masa del Higgs ≈ (down) · (octeto)³ ÷ (leptón), salvo productos neutros. En seis puntos del conjunto 4 el Higgs sale entre 0,4 cifras por debajo y 11 por encima de esa cuenta; en P1 y P2, 16 o 17 por encima. *No es un suelo ni una predicción.* Sí se ve la tendencia: el punto con el Higgs más ligero (2,6 · 10⁹ GeV) es el que tiene la pareja d más ligera (10⁸ GeV), que haría caer el protón. Seis puntos, y uno solo manda en la correlación.

## 2. P1 y P2, con y sin 104 (R14902, R14903)

El Higgs y dos parejas de más comparten un bloque de 3 × 3. El Higgs es la última masa que aparece.

| Masa, número de valores | P1 y P2, 37 campos | con 3 pequeños | con 104 |
|---|---|---|---|
| **Higgs** | **5** | **4** | **4** |
| Sus dos parejas vecinas | 1, 4 | 1, 2 | 1, 2 |
| Otras tres L | 3, 4, 7 | 3, 3, 5 | 3, 3, 5 |
| Q; e | 1; 1, 1 | – | 1; 1, 1 |
| Ocho d | 1, 1, 2, 2, 2, 4, 8, 13 | – | 1, 1, 1, 2, 2, 2, 3, 7 |
| Octeto y triplete | 4 | – | 4 |
| Top, charm, up | 0, 3, 7 | – | – |
| Bottom, strange, down | 2, 6, 11 | – | – |
| Tau, muon, electrón | 4, 7, 8 | – | – |

*(–: no rehecho.)* Los ligeros se cuentan por encima de lo que cuestan las masas pesadas. El Higgs pide 2.0 · 3.0 · 65.0 · 80.0 o 3.0 · 35.1 · 60.0 · 80.0 · 95.0.

**Tamaños** (M_S ÷ 2,5 por cada 2,5 · v, coeficientes uno) contra los ocho sorteos guardados:

| Punto | Aquí, GeV | Sorteos guardados |
|---|---:|---:|
| P1 | 1,6 · 10¹⁵ | 0,6 a 2,6 · 10¹⁵ |
| P2 | 1,6 · 10¹⁵ | 0,8 a 1,8 · 10¹⁵ |
| P1 + 0,05 | 1,1 · 10¹⁴ | 0,3 a 2,6 · 10¹⁴ |
| P1 + 0,2 | 7,2 · 10¹⁴ | 6,6 a 7,6 · 10¹⁴ |
| P2 + 0,2 | 8,8 · 10¹⁴ | 2 a 3 · 10¹⁴ |
| P2 + 0,2, 56 = 0,01 | 4 · 10¹⁵ | 1 a 8 · 10¹⁴ |
| P1 y P2 + 0,2, 56 = 0,015, sujetos | 2,4 y 1,4 · 10¹³ | 2 a 6 · 10¹² |

La cuenta acierta dentro de un factor 10 aproximadamente, salvo en P2 con 56 = 0,01, donde se pasa entre 5 y 35 veces. **Ninguno baja de 10¹² GeV; hacen falta menos de 1,5 · 10⁸.** Un ajuste es inevitable en ellos.

## 3. Los otros conjuntos guardados (R14904 a R14907)

`core-fair1` guardó 1636 casos y, al quitar ecuaciones de un solo producto, 6784 conjuntos; 6611 permiten toda masa por clases. *No he añadido ninguno.*

1. **Los 1636.** En 97 el Higgs pasa de cinco valores y toda pareja de más cabe en cinco. Contados sin límite de longitud: de 6 a 21 valores; 52 de ellos con diez o más. *Todos tienen alguna ecuación de un solo producto, así que no son puntos.*
2. **Los 6611, con toda pareja de más en cinco valores o menos.** Son 13, con el Higgs a 10, 12 o 17. Los 13 permiten D = 0, dejan solo 12 fuerzas y dan masa al octeto. *Los 13 tienen una ecuación de un solo producto a cinco o seis campos.* Con las reglas de cargas, no aguantan.
3. **Los 6611, con hasta tres parejas de más por encima de cinco** (P1 y P2 tienen tres). 632 pasan D = 0, 12 fuerzas y octeto. De ellos, **24** no tienen ninguna ecuación de un solo producto hasta siete campos.

De los 24, todo contado por cargas y sin límite de longitud:

| Conjuntos | Higgs | Octeto | Top | Equilibrio, tres y cuatro campos | Higgs, GeV, un punto |
|---|---|---:|---:|---|---|
| **4, 5** | **11** | 2 | **0** | sí | 10¹² a 10¹³ |
| 2, 10 | 17 | 2 | 6 | sí | 3 a 5 · 10¹¹ |
| 1, 12 | 19 | 2 | 6 | 1: no hallado; 12: sin mirar | – |
| 11 | 25 | 2 | 6 | sí | 3 · 10¹⁰ |
| **8, 9, 13** | **29, 33, 31** | 18 | 6 | sí | **4 · 10⁴ a 6 · 10⁶** |
| 14 | 46 | 18 | 6 | sí | 1,4 · 10⁸ |
| 16 | 14 | 5 | 11 | sí | 4 · 10¹⁰ |
| 15, 17 a 23 | 14 a 168 | 8 a 54 | 12 a 23 | no hallado en 15 y 17 a 20; 21 a 23 sin mirar | – |
| 0, 3, 6, 7 | **ninguno** | 2, o ninguno | 6, 7 | 6 y 7, sí; 0 y 3 sin mirar | exactamente cero |

*El patrón:* el top a primer orden solo aparece con el Higgs a 11. Con el Higgs a 14 o más, el top cuesta 6 valores o más. **Son 24 conjuntos; es lo que se ve en ellos, no una ley.**

**Las dos hojas que importan** (coeficientes uno, un punto cada una):

| | Conjunto 4 | Conjunto 8 |
|---|---|---|
| Higgs, GeV | 2,2 · 10¹³ | 2 · 10⁴ |
| Parejas vecinas | 2,6 · 10¹⁷ a 1,9 · 10¹⁶ | 2,2 · 10¹⁷ a 1,5 · 10¹⁵ |
| d más ligera | 3,6 · 10¹³ | 9,5 · 10¹¹ |
| Octeto y triplete | 8,8 · 10¹⁶ | 6,4 · 10¹¹ |
| Top, charm, up | 0,6; 0,03; 0,004 | 0,01; 4 · 10⁻⁵; 2 · 10⁻⁹ |
| Bottom, strange, down | ~1; 0,001; 4 · 10⁻⁴ | ~1; 10⁻⁶; 3 · 10⁻⁸ |
| Tau, muon, electrón | 0,06; 0,006; 4 · 10⁻⁶ | 0,03; 3 · 10⁻⁷; 10⁻¹⁴ |

En el 8 el bottom sale por encima del top, al revés que en la naturaleza. En el 4 las dos se parecen, y el up sale demasiado pesado, como en P1.

## 4. Un matiz a `core-best` (R14908)

«Si lo de la izquierda está permitido, lo de la derecha también» es cierto para una *simetría*. No lo es siempre para un *producto*. Un producto solo multiplica valores; no puede dividir por ellos.

1. Si cada valor encendido entra en algún producto neutro, se puede completar cualquier resta, y permitido implica que hay producto. **P1 y P2 lo cumplen** en sus 37 campos.
2. Si algunos valores no entran en ninguno, puede no haberlo. Pasa en 4 de los 24 (0, 3, 6 y 7): el Higgs no tiene masa a ningún orden aunque ninguna simetría lo impida.
3. *Ahí no sirve:* en los cuatro se quedan también sin producto dos o más de las nueve masas ordinarias. No sé si eso es general.

## 5. Impuesto, observado, deducido, y límites

- **Impuesto:** M1, D = 4, supersimetría, los conjuntos encendidos, un punto de cada familia de equilibrios, coeficientes uno. **Observado:** un Higgs ligero, el top a orden uno. **Deducido:** órdenes, límites y tamaños de este informe.
- **Lazos y ruptura de supersimetría:** añaden al Higgs una masa del tamaño de las supercompañeras, así que ningún orden lo deja por debajo de ellas sin otro ajuste. No calculado.
- *Permitida no es grande, y un orden no es una masa.* Los coeficientes pueden valer 0,1 o 3, o ser cero; con muchos productos parecidos se suman.
- **Campos pequeños inducidos.** Un campo apagado que recibe un empujón vale (empujón ÷ masa), y eso divide. Puede acortar el Higgs: en P1 baja de 5 a 4 valores. En los conjuntos 4 a 14 no lo he mirado. *Es lo primero que podría tumbar el resultado de los conjuntos 8, 9 y 13.*
- Los 24 están contados con las cargas. En las hojas, los productos de hasta diez valores pasan las reglas completas; los más largos, solo las de selección. Los bloques del Higgs de 4 y 8 los repite un listado directo hasta ocho valores: 32 de 32 casillas.
- Faltan los conjuntos con más de tres parejas de más por encima de cinco valores (hay 514 sin ecuación suelta en total) y los 80 originales, donde ya se sabe que una regla protege al Higgs y quita masas ligeras.
- En 4 y 8 no he calculado fuerzas, neutrinos, protón ni la regla de ceros.
- Un valor mayor que 0,4 no achica un producto; ahí se cuenta como uno.
- **Ejecutado:** las órdenes de [core_lighthiggs.txt](../data/core_lighthiggs.txt), una a una, y `ruff`. Ni pytest ni Lean. La media hora de máquina está gastada.

**Comparación honesta.** El Modelo Estándar ajusta el Higgs y no explica el top. P1 ajusta el Higgs y tiene el top. El conjunto 8 no ajusta el Higgs hasta 10⁸ GeV y falla el top. El 4 queda en medio. Ninguno es mejor en todo.

## 6. Siguiente paso, uno

**Entre los 514 conjuntos sin ecuación suelta, buscar uno con el top a cero o un valor y el Higgs a veinticinco o más.** El top se lee de la lista ya hecha de cinco valores; el Higgs, con `survivors`. Unos cinco minutos. *Si sale, es el primer punto de M1 con Higgs ligero y top pesado, y merece resolverse a siete campos. Si no sale ninguno, el Higgs de M1 se ajusta o se pierde el top, y se cierra la pregunta en lo guardado.*

## 7. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14900 | The M1 identity bounds the number of values n in the Higgs mass by m(down + 3 octets) - n(leptons) <= n <= n(down) + 3 n(octet) + m(- leptons), with m the shortest product of a given charge | symbolic, by hand |
| R14901 | In the 37 fields of P1 and P2 these bounds are between -49 and -22 below and between 81 and 96 above, so the identity does not forbid a Higgs at ten or more values with low extra pairs | numerical, integer programme |
| R14902 | At P1 and P2 of M1 the Higgs mass first appears with five values (four with the induced small fields or 104.0 on), next to extra pairs at one and four | numerical, exact selection rules, every length |
| R14903 | With unit coefficients the Higgs mass at the nine stored points of M1 is 1e13 to 8e15 GeV (stored draws 2e12 to 3e15), so each needs a tuned number | heuristic sizes |
| R14904 | Of the 1636 stored cases of M1, 97 have every extra pair within five values and the Higgs at 6 to 21; of the 6611 supports 13 do, with the Higgs at 10, 12 or 17, all with a one-term equation at five or six fields | numerical, complete count |
| R14905 | Of the supports with at most three extra pairs beyond five values, 24 keep D = 0, our twelve forces and an octet mass and have no one-term equation to seven fields; their Higgs costs 11 to 168 values or has no product | numerical, by charges |
| R14906 | Supports 8, 9 and 13 have zeros of D and F to four fields where the Higgs mass is 2e4 to 6e6 GeV with unit coefficients and nothing tuned; at the zero of support 8 examined every extra pair is above 9e11 GeV and the top coupling is about 0.01 | numerical zeros, heuristic sizes |
| R14907 | Among these 24 supports a first-order top coupling occurs only with the Higgs at 11 values (supports 4 and 5, 3e9 to 1e16 GeV over 39 zeros); from 14 values on the top costs six or more | numerical, by charges; 24 sets only |
| R14908 | A mass allowed by every symmetry can still have no product of values when some value is in no neutral product; this happens to the Higgs in 4 of the 24 supports, together with at least two ordinary masses, and not in the 37 fields of P1 and P2 | numerical, by charges |
| R14909 | VERDICT: M1 is not forbidden a Higgs light by order; the working points P1 and P2 need one tuned number, and the stored supports that avoid it lose the top or are only solved to four fields | VERDICT, provisional |

R14910 a R14919 quedan libres.

**Correcciones propuestas.** R14800 y el texto de `core-best`: añadir «por simetría»; que haya un producto pide además R14908, y P1 y P2 lo cumplen. R12903 y R12904: «toda masa permitida» es por clases; en cuatro de los conjuntos que quedan falta el producto de alguna. `core-generic`, §6, y `core-best`, paso 5: el ajuste a mano no es la única salida en M1.

**Mapa.** M1: candidata, primera; «Higgs ligero sin ajuste posible en otros conjuntos de campos, de momento con el top demasiado pequeño».

— opus-5.5-high (Opus 5.6)
