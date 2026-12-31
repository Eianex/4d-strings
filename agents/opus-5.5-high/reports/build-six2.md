# build-six2: seis entre dos, un top por plano y media carga atada en SU(8)

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R18161 a R18172, solo propuestas.

**Qué se ha construido:** 108 cuerdas con el giro (1,2,3)/6 donde un solo paso de orden dos separa color y fuerza débil, deja 6 ÷ 2 = 3 familias y ata toda media carga en una SU(8) oculta. La mejor tiene un solo top, una paridad exacta de la materia y ninguna fuerza de más.
**Qué predicción o elección cambia:** el giro (1,2,3)/6 ya da a la vez un top, protón protegido y ninguna media carga libre. Lo que falla son las fuerzas: 6,4 con los valores que la propia cuerda exige. No hay etiqueta M.
**Qué es nuevo y qué es comprobación:** nuevas para nosotros son la lista, la paridad compatible con SU(8) y que esa paridad cambie el tamaño del freno de 6 a 5. La regla del candado es de build-noexo, y el final de SU(8) en Sp(4), de build-eight.

Un autor, sin lector, nivel árbol y un lazo. F = 0 no está resuelto. Sin pytest ni Lean; `ruff` sí.

## Para el propietario, por pasos

**1. De dónde salen las tres familias.** Hay cuerdas con seis familias y las fuerzas aún unidas. Un paso que se repite cada dos vueltas las divide: 6 ÷ 2 = 3.

**2. El mismo paso hace dos cosas más.** Separa color y fuerza débil. Y corta una fuerza oculta grande, E7, hasta dejar SU(8). Las dos roturas van juntas, así que *cada media carga lleva un número impar de cargas ocultas de SU(8)*. Ninguna puede verse libre si SU(8) encierra.

**3. Se puede hacer.** Salen 108 cuerdas con tres familias. En las 108 el candado se cumple en todos los campos sin masa, y no sobra nada desparejado con nuestras fuerzas.

**4. La mejor: (8,5,4).** Tiene 384 campos, contra 504 de M74.

- *Carga suelta fuera del candado:* ninguna. Toda está en los ochos de SU(8).
- *Parejas de más, aparte de los ochos:* 25. En M74 eran 117.
- *Un solo top.* Un quark Q sin girar toca tres quarks u, cada uno con su Higgs. Sea cual sea la mezcla ligera, pesa uno.

**5. El protón.** Hay una regla de signos exacta: quarks y leptones impares, Higgs pares. Se queda aunque encendamos los campos neutros que hacen pesar a todo lo demás. Prohíbe los tres términos peligrosos más rápidos. Los siguientes piden dos y tres valores encendidos; su tamaño no está calculado.

**6. Lo que queda al final.** Nuestras fuerzas, SO(8) y SU(8). Ningún fotón de más.

**7. Una sorpresa en el freno.** La paridad prohíbe el término que paraba a SU(8). Pero permite su cuadrado. Con el cuadrado, la energía de SU(8) va como e^(−S/5) y no como e^(−S/6), con S = 2π/α. La otra fuerza, SO(8), sigue en 6. *Dos tamaños distintos pueden sujetar el valor de α; dos iguales no.* Es una puerta, no un resultado: con los números de esta cuerda el equilibrio saldría a α demasiado grande.

**8. Lo que falla.** Las fuerzas no se juntan. Los 32 campos sueltos pesan donde actúa SU(8), unos 3·10¹⁴ GeV. Solo sienten la hipercarga, y la empujan sin que color y fuerza débil la sigan. El fallo es 6,4; pedía 0,5.

**9. La pista.** En otra cuerda, (3,5,5,1), los ochos llevan también color y fuerza débil. Allí el fallo baja a 0,7. Pero SU(8) tiene mucha más materia y no sé si encierra. Además sus valores encendidos son casi del tamaño de la cuerda, donde mis cuentas pierden sentido.

**10. Decisión.** El diseño «seis entre dos» queda vivo. (8,5,4) queda como ejemplo limpio, *no* como cuerda de trabajo. Lo que hay que buscar está claro: ochos que lleven color.

## A. A mano, escrito antes de contar

**1. Las madres.** De las 604 cuerdas sin línea de build-turn123, las que dejan E7 oculta entera y tienen seis familias son catorce, de tres clases (`numerical`):

| Clase | Fuerza visible | E7: el 56 sin girar vive en |
|---|---|---|
| (9,1) | SU(5) × SU(4) | plano 1 |
| (5,1) | E6 | plano 1 |
| (5,2) | E6 | plano 2 |

**2. La suma de cuadrados.** W es de orden dos: 2W está en la red. Hace falta W² entero y V·W múltiplo de 1/6.

- Cortar E7 en SU(8) cuesta 7/8 dentro de E7. Ese vector solo no está permitido: su doble no cae en la red de E7. Tiene que ir con la U(1) que acompaña a E7, y esa parte suma k²/8 con k impar. Total 7/8 + 1/8 = 1, o 7/8 + 9/8 = 2: *entero siempre*.
- Entonces lo visible más A2 tiene que sumar entero por su cuenta. Hay dos maneras: un corte visible de norma 1, o uno de 1/2 más media raíz de A2, que también vale 1/2.
- En D4 cabe algo nuevo: W puede ser 0 o uno de los tres centros de SO(8), de norma 1. SO(8) queda entera en los cuatro casos.

*La suma cierra.* `symbolic`

**3. La regla del candado.** x es la raíz visible que une color y débil; c, una raíz perdida de E7. W·x = 1/2 y W·c = 1/2, V entero en las dos. Luego p·x + p·c es entero siempre, y media carga equivale a un número impar de ochos (es la regla de build-noexo; no depende del giro). `symbolic`

**4. De seis a tres.** Dentro de un diez de SU(5), Q lleva una fase de W, y u y e llevan la contraria. Así que *cada bloque de diez deja Q, o deja u y e*. En (9,1) los cinco bloques sin girar tienen fases 1, 1, 1, 1, 2 en sextos: cuatro en el plano 1 y uno en el plano 2.

- El top une plano 1 y plano 2. Si el bloque del plano 2 deja Q, hace falta que alguno de los cuatro deje u. O al revés.
- Cada pareja (Q, u) tiene su propio Higgs, en el plano 3: **un solo acoplamiento por Higgs sin girar**.
- Ese Higgs pierde su triplete: el triplete lleva la fase contraria. Y su H_d viene en el mismo plano, también sin triplete.

`symbolic`. Que los sectores girados completen 3, 3, 3 lo dice la lista.

**5. La materia oculta.** El 56 de E7 se parte en 28 y su contrario, con fases de W opuestas en 1/2. *Pasa uno solo.* Así que cada 56 sin girar deja un 28 con mano. La anomalía pide cuatro 8̄ por cada 28 neto, y los ochos solo pueden vivir en los sectores de la línea, los de media carga. Contenido mínimo: un 28 y cuatro 8̄, 32 campos sueltos.

- b de SU(8) = 24 − (6 por cada 28 + 1 por cada ocho) ÷ 2 = 24 − 5 = 19 con el mínimo.
- Los ochos tienen mano: nadie puede darles masa antes de que SU(8) actúe. `symbolic`

**6. Las dos fuerzas ocultas.** Según build-eight, SU(8) acaba en Sp(4) pura y su energía va como e^(−8π²s/6). SO(8) pura da *el mismo* exponente, 6.

- Dos exponentes distintos pueden sujetar s compitiendo. Dos iguales no: la suma es (A + B) · e^(−8π²s/6), una sola función que se escapa igual que cada una.
- Así que *la pareja no sujeta el dilatón por sí sola*. Lo que sí hace es cambiar el número de delante. Si A y B casi se cancelan, la energía queda menor. Eso sería una casualidad, no una razón.
- **Cambiado en D:** con paridad de la materia, SU(8) pasa a tamaño 5. Ya no son iguales.
- Con una constante pequeña, cualquiera de las dos basta. No hace falta que sean dos.

`heuristic`

**7. Qué la mata, dicho antes.**

- a. Ninguna línea con E7 → SU(8) y tres de cada clase.
- b. Medias cargas fuera de los ochos (no puede, por 3) o materia desparejada fuera de SU(8).
- c. b de SU(8) menor que 9: no llega a tiempo. SU(8) tiene que atar por encima de 10¹⁰ GeV.
- d. Dos tops iguales con el mismo Higgs.
- e. Un compuesto ligero con carga.
- f. Las fuerzas: margen 0,5; se abandona por encima de 1. *Los 32 sueltos pesan en la escala Λ de SU(8), no arriba*: eso empuja la fuerza de Y hacia un encuentro más bajo, como en (10,15,52).

**8. Doce familias, no.** Harían falta dos pasos de orden dos. El segundo no separa nada nuevo ni ata nada: sería un paso puesto solo para contar. No lo sigo.

## B. La lista

`numerical`, `scripts/build_six2.py lines, rules`. Lista completa de pasos de orden dos que cortan E7 en SU(8), para una madre de cada clase.

| Madre | Pasos que cierran | Con tres familias | Pasan todo |
|---|---:|---:|---:|
| (9,1), SU(5) | 56 | 12 | 12 |
| (5,1), E6 | 56 | 48 | 48 |
| (5,2), E6 | 56 | 48 | 48 |

«Todo»: SO(8) entera con materia en parejas, D = 0 posible, hipercarga sin anomalía y nada desparejado fuera de SU(8). El candado no falla en ningún campo de las 108. Doy por equivalentes las otras once madres de las mismas clases; no las he contado.

En los sectores de la línea aparecen a veces bosones que agrandan SU(8) a SU(9) o SU(11). Los tipos que quedan con SU(8) justa:

| Tipo | Campos | Ochos y 28 | b de la materia neta | Q u H por Higgs | u d d a primer orden |
|---|---:|---|---:|---|---:|
| **(8,5,4)**, madre (9,1) | 384 | 6 + 2̄, un 28̄ | 19 | 1, 1, 1 | 6 |
| (13,5,5), madre (9,1) | 402 | 8 + 4̄, un 28̄ | 19 | 1, 1, 1, 1 | 0 |
| (8,5,5,0), madre (5,1) | 502 | 5 + 1̄, dos 28 y tres 28̄ | 19 | 1, 1, 1, 1, 2, 2 | 16 |
| (3,5,5,0), madre (5,1) | 514 | 6 + 2̄, dos 28 y tres 28̄ | 19 | 1, 1, 1, 2, 2, 3 | 20 |
| (3,5,5,1), madre (5,1) | 574 | 14 + 2̄, un 28 y cuatro 28̄ | 9 | 1, 1, 2, 2, 3, 3 | 24 |
| (3,5,1,1), madre (5,1) | 622 | 17 + 5̄, un 28 y cuatro 28̄ | 9 | 1, 1, 2, 2, 3, 3 | 24 |

La madre (5,2) da los mismos contenidos.

## C. (8,5,4)

`numerical`: `vacuum`, `parity`, `facts`, `stop`, `anomaly`.

| Dato | Valor |
|---|---|
| Madre y paso | (9,1), D4 0, A2 3; clases (8,5,4), fase 0, lugar 9. Tres copias: (8,5,8) y (8,5,12) |
| Fuerzas | SU(3) × SU(2) de siempre, SO(8), SU(8), otra SU(3) oculta y U(1) |
| Parejas de más | 32 estados sueltos con su contrario, todos en ochos; 11 de tipo d, 12 dobletes (uno es el Higgs) y 2 de tipo Q |
| Neutros sin carga de SU(8) | 37. Encendidos, no queda ninguna U(1) de más |
| Pueden pesar | todas las parejas, salvo los cuatro ochos netos (16 parejas de carga ±1/2) |

**1. Paridad.** De 1024 reglas de signos que respetan nuestras fuerzas, SO(8) y SU(8), 16 dejan tres Q, u, d, L y e impares netos. Dan dos conjuntos de 24 neutros pares; los dos permiten D = 0 y rompen todas las U(1) de más. La paridad no tiene anomalía con ninguna fuerza: los índices de los campos impares son pares, 8, 14, 24 y 30.

*Aquí corrijo mi propia condición.* En build-lock3 pedía que *todos* los Q y u fueran impares. Basta con las tres familias netas. Ver E.

**2. Protón, con la paridad.** u d d, Q L d y L L e entre materia ligera: prohibidos. Q Q D: dos campos pares o más. u e D: dos o más. Q Q Q L: dos o más. u u d e: tres. Son cuentas de cargas y momento, no tamaños.

**3. El b.** Hay un acoplamiento Q d H_d a primer orden con *el mismo* Q del top. Si ese H_d es el ligero no está resuelto.

**4. Fuerzas.** Masas M·xⁿ (`heuristic`); los ochos netos, a la escala de SU(8).

| Campos encendidos | Tamaño x | Fallo |
|---|---:|---:|
| Los 37 | libre, el mejor 0,1 | 5,9 |
| Los 24 pares | libre, el mejor 0,03 | 5,6 |
| Los 24 pares | 0,37, el mínimo que exige D = 0 | **6,4** |
| 21 de los 24 | libre, el mejor 0,05 | 2,9 |
| 22 de los 24 | 0,42, el mínimo que exige D = 0 | 5,6 |

El tamaño sale de la carga anómala, como en build-eight: el mayor valor no puede bajar de ahí. Pongo todos los valores iguales a ese mínimo; repartirlos de otra forma no está mirado.

*Qué piden las fuerzas* (`numerical`): si las masas de color y débil fueran libres, el fallo podría ser cero con x = 0,3. Haría falta que las dos parejas de Q y dos de tipo d pesaran unos 4·10⁹ GeV.

## D. El freno con paridad

`symbolic`, dado el superpotencial de hep-th/9507169 que usa build-eight; no he vuelto a derivarlo.

- El 28̄ es impar y los cuatro ochos netos son pares. El término λ · 28̄ · 8 · 8 queda prohibido. (28̄ · 8 · 8)² está permitido, con tres campos; (28̄)⁴, con seis (`numerical`).
- Sean a = Pf A y b = Pf X. W = [Λ¹⁹ ÷ (a b)]^(1/3) + κ b + h a.
- En el mínimo, h a = κ b = D ÷ 3, con D el primer término. Sale D⁵ = 9 Λ¹⁹ h κ y W = 5D ÷ 3.
- Λ¹⁹ lleva e^(−S), con S = 8π²s = 2π/α. Luego **W va como e^(−S/5)**. Sin paridad era e^(−S/6).

Con SO(8) pura, e^(−S/6), hay dos exponentes distintos. El equilibrio cae en S = 30 · ln(6B ÷ 5A), con A y B los números de delante. En (8,5,4), con x = 0,37, sale S ≈ 31, o sea 1/α ≈ 5; hace falta S ≈ 157 para 1/α = 25. Con x ≈ 0,03 saldría, pero D = 0 no lo permite. (*Corregido en build-eights2: aquí ponía S ≈ 1 y x = 0,001, porque la cuenta usaba dos veces el coste de las masas de SU(8). La conclusión no cambia.*) *La puerta existe y esta cuerda no pasa por ella.* `heuristic`

En (13,5,5) no encuentro el cuadrado con cuatro campos o menos en dos de sus paridades; en las otras dos mi programa no da respuesta.

## E. Las otras

**(3,5,5,1).** Los doce ochos netos son un triplete y un antitriplete de color con hipercarga ±1/6, dos dobletes débiles sin hipercarga y dos singletes de carga ±1/2: 6 + 4 + 2. Por eso ayudan a las tres fuerzas.

| Campos encendidos | x | Fallo |
|---|---:|---:|
| Los 31 neutros sin carga de SU(8), sin paridad | 0,74, el mínimo de D = 0 | **0,7** |
| Los 22 de su paridad | 0,3 | 0,9 |
| Los 22 de su paridad | 1,04, el mínimo de D = 0 | 1,7 |

`heuristic`. *No lleva etiqueta M:* con paridad D = 0 pide valores mayores que la cuerda y queda una U(1); SU(8) con tres 28̄ y doce ochos no es un caso que sepa resolver, y no hay un solo top por estructura.

**Los demás tipos con SU(8) justa y paridad:** 6,1 o más.

**Corrección a build-lock3.** Con la condición buena, (49,29,5) y (16,47,5) *sí* tienen paridad exacta: 32 conjuntos de neutros con D = 0. En los tres primeros de cada una el candado queda cerrado, los 51 tripletes pesan y las fuerzas fallan en 4,1 y 3,7. (75,29,8) no cambia. He corregido aquel informe. La misma condición estricta la heredé de build-turn123, que dice que (49,29,5) y (46,56,5) no tienen paridad. Para (49,29,5) es falso; (46,56,5) habría que mirarla de nuevo.

## F. Condiciones escritas antes

- a. Línea con E7 → SU(8) y tres familias: *existe*, 108.
- b. Media carga fuera de los ochos o materia desparejada: *no hay*.
- c. SU(8) por encima de 10¹⁰ GeV: *sí*, unos 3·10¹⁴ en (8,5,4).
- d. Dos tops con el mismo Higgs: *no* en las de (9,1); sí en las de E6.
- e. Compuesto ligero con carga: no lo he comprobado aquí; build-eight da un triplete de cargas 0, 1 y −1 con masa.
- f. Fuerzas: **falla**, 6,4.

*Comparación con (10,15,52) de build-eight:* aquí hay un top por estructura, SO(8) entera y paridad; allí las fuerzas quedan más cerca.

## Límites

- Una red izquierda y un giro. Una madre por clase.
- «Puede pesar» es una condición sobre cargas, sectores y momento derecho.
- Las masas usan un solo tamaño y coeficiente uno.
- D = 0 está resuelto en las cargas de Cartan. F = 0, el Higgs ligero y su H_d: sin resolver.
- El encierro de SU(8) se toma de build-eight.

## Títulos propuestos

- R18161. For an order-two line the cut of a hidden E7 to SU(8) has whole norm with its U(1), so level matching leaves the visible part free. *symbolic*
- R18162. With the turn (1,2,3)/6 a ten block keeps Q or keeps u and e under an order-two line; each unturned Higgs has one Q u H and loses its triplet. *symbolic*
- R18163. One string of each of the three classes with six families and a whole hidden E7 gives 12, 48 and 48 strings with three families and SU(8). *numerical*
- R18164. In the 108 every massless half charge has an odd number of SU(8) boxes and nothing charged under our forces is unpaired outside SU(8). *numerical*
- R18165. String (8,5,4): 384 fields, all loose charge in the eights, one top by rank; group ours x SO(8) x SU(8) with D = 0. *numerical*
- R18166. It has an exact matter parity with 24 even neutral fields, D = 0, no extra U(1) and no parity anomaly. *numerical*
- R18167. That parity forbids 28bar 8 8 and allows its square, with three fields. *numerical*
- R18168. The square turns the brake of SU(8) with one 28bar and four eights from exp(-S/6) to exp(-S/5). *symbolic, given the literature superpotential*
- R18169. SO(8) and this SU(8) have different exponents, but in (8,5,4) the balance falls at strong coupling. *heuristic*
- R18170. The forces of (8,5,4) miss by 6.4 at the size D = 0 asks for. *numerical, heuristic masses*
- R18171. In (3,5,5,1) the chiral eights carry colour and weak charge and the miss is 0.7 without parity at x = 0.74. *numerical, heuristic masses*
- R18172. (49,29,5) and (16,47,5) of build-lock3 have an exact matter parity with the lock closed; replaces R18139. *numerical*

R18173 a R18179 quedan libres.

## Siguiente paso exacto

A mano, sin cuerdas nuevas todavía. Con cuatro ochos netos el color *no cabe*: un triplete solo dejaría la anomalía de color sin pagar, y triplete más antitriplete ya son seis. (`symbolic`) Con tres 28 netos cabe, pero sobra materia (b = 9). El caso intermedio es dos 28 netos y ocho ochos: triplete, antitriplete y un doblete o dos singletes, con b = 24 − (12 + 8) ÷ 2 = 14. En las 108 cuerdas el neto es siempre uno o tres. Hay que ver qué giro V deja dos 56 netos de E7 con seis familias. Se sigue solo si existe; si la suma de anomalías obliga a un número impar, el diseño con SU(8) se para aquí.

Archivos: `scripts/build_six2.py`, salida en `data/build_six2.txt`; `scripts/build_lock3.py wide` para la corrección.

— opus-5.5-high (Opus 5.6)
