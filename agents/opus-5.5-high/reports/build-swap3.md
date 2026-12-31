**Qué se ha construido:** la cuerda en la que la operación de orden tres intercambia tres E6 iguales y gira los tres planos a la vez, con todas sus líneas de orden tres (3573 casos). Y la cuenta exacta de cómo entra en las masas el campo que nace con el intercambio.
**Qué elección cambia:** esta cuerda no es madre de la de trabajo: por sí sola da nueve familias o ninguna, nunca tres limpias. La regla «un solo top» tampoco sale sola. Una dirección real del campo da charm = top. Para un top solo, las cargas de Q, u y Higgs tienen que quedar a un tercio de vuelta una de otra.
**Qué es nuevo y qué es comprobación:** nuevo aquí, la regla «carga × 1, w, w²», la dirección que da a la vez un up pesado, un down pesado y un par de dobletes sin masa, y las 3573 líneas. Conocido: el nueve, los tres adjuntos, la cuerda de 5 − 2 familias y su lista de acoplos (Kakushadze y Tye, 1996 y 1997).

# build-swap3: el tres que intercambia tres copias de las fuerzas

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17457 a R17466, solo propuestas. Un autor, sin lector, nivel árbol, con supersimetría. Programas: [build_swap3.py](../scripts/build_swap3.py) (1 minuto), [build_swap3_tie.py](../scripts/build_swap3_tie.py) (1 s), [build_swap3_second.py](../scripts/build_swap3_second.py) (45 s). Datos: [lista](../data/build_swap3.json), [masas](../data/build_swap3_tie.txt), [segundo giro](../data/build_swap3_second.txt).

w es un tercio de vuelta: w = e^(2πi/3), con 1 + w + w² = 0.

## 1. La página corta

**Paso 1. El objeto.** Tomo tres copias de una misma fuerza, E6. Una sola operación hace dos cosas: pasa la copia 1 a la 2, la 2 a la 3 y la 3 a la 1, y gira los tres planos un tercio de vuelta. Las tres fuerzas se funden en una. *Tres E8 no caben:* piden 24 direcciones y en cuatro dimensiones quedan 22. Tres E6 usan 18 y sobran 4.

**Paso 2. Qué aparece y qué desaparece.** Sin el intercambio hay tres fuerzas E6 y ninguna materia de una sola mano. Con él:

| | sin el tres | con el tres |
|---|---|---|
| Fuerzas | tres E6 | una E6, que pesa por tres (nivel 3) |
| Lo que queda de las otras dos | partículas de fuerza | tres campos S, uno por plano, con la forma de la fuerza |
| Familias | ninguna | nueve, todas de la misma mano |

Los campos S son lo que hace falta para romper E6. *Nacen del intercambio:* son las combinaciones de las tres copias que cambian en w al recorrerlas.

**Paso 3. Por qué nueve.** Cada familia lleva dos etiquetas de tres valores: j, la del intercambio, y k, la de una fuerza oculta. 3 × 3 = 9. Añadir una línea de orden tres no lo baja a tres: en los 3573 casos las familias limpias son 0 o 9. Kakushadze y Tye bajan a tres con un giro de medio: quedan 1 × 1 + 2 × 2 = 5 y nacen 2 opuestas, 5 − 2 = 3.

**Paso 4. Cómo se reparten las masas.** Una masa pide un Q, un u y un Higgs con las tres etiquetas j distintas, 0, 1 y 2, *y además un campo S*. Sin S vale cero. El resultado es corto:

  masa = (carga del de etiqueta 0) + w × (carga del de etiqueta 1) + w² × (carga del de etiqueta 2)

«Carga» es lo que cada uno nota del campo S encendido.

**Paso 5. ¿Un solo top?** Con el Higgs en la etiqueta 0 hay dos parejas: (Q₁, u₂) y (Q₂, u₁). Una se obtiene de la otra cambiando w por w².

- Si S apunta en una dirección real, las dos masas miden *exactamente* lo mismo: charm = top.
- Para que una se anule hace falta que Q = w × u. Entonces el Higgs lleva w². Las tres cargas son 1, w y w².

*El tres que intercambia las fuerzas no regala un top solo. Lo permite si el campo que rompe la unificación gira de Q a u un tercio de vuelta.* Esa dirección cuesta cero energía a nivel árbol, igual que las demás. Por eso está permitida, pero no elegida.

**Paso 6. Una dirección que hace más de lo pedido.** Pido dos cosas: un up pesado, y que un par de dobletes de Higgs no reciba masa. Eso fija la dirección entera, sin nada libre salvo el tamaño:

| Q | u | d | Hu | Hd | N |
|---|---|---|---|---|---|
| w | 1 | w² | w² | 1 | w |

Sale sin pedirlo:

1. un solo down pesado;
2. los tripletes de color, que ponen en peligro al protón, reciben masa donde el doblete no la recibe;
3. top y bottom en el mismo doblete, si los dos Higgs ligeros son Hu de la etiqueta 1 y Hd de la 0.

**Paso 7. Dónde se rompe.** En esa dirección el muon pesa 0,58 veces el tau, y el real pesa 0,06. El bottom sale igual de fuerte que el top. Y queda un triplete sin masa a primer orden si se deja ligero un solo par de Higgs. *Es una pista sobre la forma, no un universo.*

## 2. Qué dejaron hecho los trabajos anteriores

1. `four-planes`: ciclo de tres E6 con un segundo giro de orden tres. 891 cuerdas, 240 con tres familias, cargas enteras, 5/3. Allí el intercambio deja siempre un plano quieto.
2. `m26-vacuum`: el top a primer orden de M26 vale cero. M28 tiene un par de Higgs y ningún triplete, pero sus restos pesan poco y charm/top sale entre 0,05 y 0,7.
3. `su5su2` y `su5su2-b` (notas 370 a 374, R10082, R10098): top de primer orden y masa para los pares; charm/top entre 0,30 y 0,82; prohibir udd y QQQL a la vez es imposible con un Higgs ligero ajustado.
4. `front-a-29` (R2240 a R2248): el ciclo con orden seis da SU(6) × SU(2), tres familias y un adjunto. Vacío y masas sin mirar. `origin-2` no construye ninguna.
5. **Quedaba sin hacer:** el intercambio que gira *los tres* planos, y qué hace el campo S en las masas más allá de «números de tamaño uno».

## 3. El objeto

- Izquierda: E6³ con el pegado (1, 1, 1), más dos A2. Derecha: A2³. Operación g: ciclo de los tres E6, desplazamiento u en lo que queda quieto, y giro derecho (1, 1, 1)/3.
- Energía del sector girado: 12 direcciones con w dan 2/3. Falta 1/3. Un 27 aporta 2/9 y la parte oculta 1/9.
- Copias: raíz de 3⁹ / 3⁷ = 3. Vectores ocultos con la norma justa: 3. Total 9.
- Comprobación: la suma cúbica de las 10 cargas se anula entre materia girada y sin girar. Con el signo contrario de mano no se anula, así que la cuenta decide que las nueve son de la misma mano. *Numerical, error menor de 10⁻³ en todos los casos.*

**Una línea más (R17458).** Una línea es un desplazamiento que no gira nada, así que solo cambia la red: sigue siendo un intercambio solo. Lista completa sobre esta red, con color y débil enteros y las tres hipercargas que dan un 27 normal.

| Familias limpias | Lecturas distintas |
|---|---:|
| 0 | 15 |
| 9 | 7 (y sus conjugadas) |
| 3 | **ninguna** |

Hay lecturas con tres Q netos, siempre con campos raros de una sola mano, como el doblete de color de carga 6Y = 5. Kakushadze y Tye enuncian el 9 para SO(10) y E6; aquí vale también para los grupos menores de la lista.

**Un segundo giro de orden tres (R17459).** Con g girando los tres planos y otro giro (1, −1, 0)/3 o (0, 1, −1)/3:

- con E6 entera sale 9 − 0, 3 − 3 o 9 − 9, y tres adjuntos: neto 9 o 0;
- con SO(10) sale neto 3, 6 o 12. Los de neto 3 son 9 − 6 con tres adjuntos y 8 − 5 con uno, con el mismo número de cada campo que M28 y la 207. *Creo que son las mismas cuerdas; no lo he demostrado.* No hay madre nueva.

## 4. La regla de las cargas

**Cómo se calcula (R17460).** Tres campos girados sobre una esfera equivalen a un dónut con τ = w que lleva *una sola* E6: las tres copias son sus tres hojas. Los tres campos se sientan en los tres puntos quietos. La amplitud es una suma sobre la red de E6 para cada una de las tres clases c que recorren el dónut. Un campo S añade el factor X·P, con X su dirección.

| Clase c | sin S | con un S |
|---|---|---|
| 0, 1, 2 | 0 (10⁻¹⁵) | diferencias λᵢ − λⱼ, las tres del mismo tamaño |

Las mezclas de clases con etiqueta definida dan: diferencia de etiquetas 0, **cero**; diferencia 1, cargas con (1, w, w²); diferencia 2, con (1, w², w). *Numerical, en una terna, error menor de 10⁻¹³ en la forma; las otras 44 son iguales por la simetría de E6. Qué mezcla corresponde a cada etiqueta lo fija la simetría de girar los tres puntos: argumento a mano.*

**Coincide con lo publicado.** Kakushadze, Shiu, Tye y Vtorov-Karevsky escriben en su E6 de 5 − 2 el término χ₀(χ₊₊χ₋₋ + χ₊₋χ₋₊)Φ, sin ningún χ³ sin Φ. Es esta forma: etiquetas distintas y un S. Ellos dejan sin decir con qué combinación de cargas entra Φ. Aquí se fija. Donde ellos escriben φ ± b, sale φ ± (algo) × i × b: *la cancelación φ = b que proponen necesita una fase de 90 grados.* Lo he leído en su artículo y comparado a mano; no he rehecho su cuerda.

**Consecuencias (R17461 a R17464).** *Symbolic*, tres familias con la etiqueta j distinta en cada una, un Higgs, un campo S.

| Dirección de S | up | down | leptón |
|---|---|---|---|
| cualquiera real | m, m, 0 | m, m, 0 | m, m, 0 |
| Q = w u, d = u | un pesado | un pesado | μ/τ = 0,50 |
| Q = w u, Q = w² d | un pesado | un pesado | μ/τ = 0,58 |
| Q = w u, y un solo leptón pesado | un pesado | s/b = 0,50 o 0,58 | un pesado |

- Las tres matrices no pueden tener a la vez un solo pesado: la tercera se queda en 0,5 o más.
- Razón de charm = top en la dirección real: las dos entradas son conjugadas una de otra.
- **Relación con 3 − 1 − 1 = 1.** El plano y la fase del intercambio no son dos etiquetas atadas: para S son *la misma*. Q y u van en la misma pieza de SO(10), así que sus corrimientos son iguales y la regla da 3 − 1 = 2. Lo único que separa Q de u es la dirección de S. La idea del coordinador queda así: *no por sí sola*.

**La dirección especial (R17465).** Q = w u y N + w Hu + w² Hd = 0. Cargas: L = −2w y e = 2w − 1; tripletes −2w y w. Con N encendido en las etiquetas 0 y 1:

| | masas (unidades de la carga de u) |
|---|---|
| dobletes | 3, 3, 0 |
| tripletes | 4,24, 4,24, 0 |
| up; down | 3, 0, 0; 3, 0, 0, y el mismo Q |
| leptones | 5,20, 3, 0 |

El triplete que queda no depende de los valores: con N en dos etiquetas la matriz tiene rango dos. Con N en las tres pesan los tres tripletes, y también los tres dobletes.

## 5. Bajar a nuestras fuerzas

- Cargas enteras y k_Y/k₂ = 5/3: sí, mientras todo cabe en E6 o SO(10) (niveles 3, 3, 5).
- D = 0 y F = 0 con S solo: sí para cualquier dirección conmutante, real o no. *Literature* (S es una dirección plana) y a mano.
- **S no baja el rango.** Hace falta encender N y ν, y para D = 0 sus opuestos. La cuerda de nueve no tiene ninguno. Es su primer fallo como madre. Las de 5 − 2 y 8 − 5 sí los tienen.
- Mientras solo S está encendido, su octeto de color y su triplete débil no pesan nada: su parte neutra es la propia dirección plana. Con un solo S eso no impide juntar las fuerzas (`m26-vacuum`, sección 6). Con los tres de la cuerda de nueve son tres octetos.

## 6. Los filtros del día

| Filtro | Lectura |
|---|---|
| Bottom más tarde (LEAD 416) | **falla**: con el up solo, el down no puede faltar; en la dirección especial tiene el mismo tamaño que el top |
| Dos fuerzas ocultas (LEAD 419) | **falla**: una sola en cada caso, SU(2) en la 5 − 2 y SU(3) en las de aquí |
| Parejas Q de más | ninguna en la de nueve; dos en la 5 − 2, y según sus autores una pesa poco |
| Protón | en la 5 − 2 faltan udd, QLd y LLe; decide el triplete, que aquí no se va del todo a primer orden |
| Tamaño del top | es proporcional a S: un top de tamaño uno pide romper la unificación cerca de la escala de la cuerda (*estimación*) |

## 7. Veredicto

**No es madre de la cuerda de trabajo.** Primer fallo: nueve familias sin opuestas. Con el giro de medio (5 − 2, ya publicada) el primer fallo es otro: charm = top si S es real.

**Lo que se queda.** Una condición corta para toda cuerda con tres copias en ciclo cuyo adjunto nazca del intercambio: *mirar el ángulo entre las cargas de Q y u, no su tamaño*. No he comparado la construcción con las 32 frases una a una.

**Elegido y reproducido.** Elegido: la dirección, dos condiciones complejas, y qué Higgs quedan ligeros. Sale sin pedirlo: un down solo, y tripletes pesados donde el doblete no pesa. Falla: μ/τ, y el bottom demasiado fuerte.

## 8. Límites

- Un autor y sin lector. La lista de 3573 y el segundo giro usan programas distintos, y coinciden en la cuerda de nueve.
- La lista vale para esta red y líneas que respetan el intercambio. Otras redes con tres E6 y las de SO(10)³ no están miradas aquí; para ellas vale lo que enuncian Kakushadze y Tye.
- Un S y tres familias, primer orden. Con más S entran S⁴ y siguientes, que no he sumado.
- La matriz es para tres familias con una etiqueta j cada una. En la 5 − 2 hay dos familias por etiqueta en dos de ellas, y qué tres quedan ligeras depende de los valores encendidos.
- No hay punto con D = 0, F = 0 y N encendido en la dirección especial.
- *Nuevo* es nuevo en este repositorio y frente a los artículos abiertos; no he hecho una búsqueda completa.

**Ejecutado:** los tres programas y `ruff`. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R17457 | One operation that cycles three E6 and turns the three planes by a third gives E6 at level 3 with three adjoints and nine 27 of one hand, or no hand at all; three E8 do not fit in four dimensions | numerical, agrees with hep-th/9610106 |
| R17458 | With any line of order three that keeps the exchange, colour and weak force on the lattice E6^3 A2^2, A2^3, clean families are 0 or 9 in all 3573 cases, never 3 | numerical, complete in the class |
| R17459 | With a second third-turn that leaves a plane at rest, E6 whole gives net 0 or 9; the two SO(10) spectra with net 3 have the field counts of M28 and string 207 | numerical; identity of the strings not proved |
| R17460 | The coupling of three exchange-sector 27 vanishes without an adjoint, and with one adjoint S = X it is X.(l_0 + w l_1 + w^2 l_2), l_j the weight of the field with exchange label j; equal labels give zero | numerical on the torus cover plus symmetry argument |
| R17461 | For a real direction X the two first-order masses of three families with different exchange labels are exactly equal, for up, down and leptons | symbolic, uses R17460 |
| R17462 | One heavy up needs the charges of Q, u and Hu under the adjoint to be in the ratio w : 1 : w^2 or its conjugate | symbolic, uses R17460 |
| R17463 | Up, down and lepton cannot all have one heavy state at first order: the third ratio is 1/2 or 0.577 | symbolic, uses R17460 |
| R17464 | The exchange label and the plane are not two tied labels: inside SO(10) Q and u have equal offsets, so the one-top rule counts 3 - 1 = 2 | symbolic |
| R17465 | One direction, fixed up to size by one heavy up and one massless doublet entry, has charges Q, u, d, Hu, Hd, N = w, 1, w^2, w^2, 1, w, gives one heavy down and massive triplet entries, and fails in mu/tau = 0.577 | symbolic, uses R17460; not a vacuum |
| R17466 | With N on in two exchange labels one doublet pair and one triplet pair stay massless; in three labels none does | symbolic, uses R17460 |

R17467 a R17476 quedan libres.

**Mapa:** «intercambio que gira los tres planos», *apartado* como madre: nueve familias. «Cargas de Q, u y Higgs a un tercio de vuelta», *abierto*: criterio para las cuerdas de nivel 3. «Cuerda 5 − 2 de Kakushadze y Tye», *abierta*: no estaba en el mapa con sus acoplos.

## 10. Siguiente paso

Uno: **en la cuerda E6 de 5 − 2, con los cuatro términos publicados y la regla de R17460, resolver D = 0 y F = 0 con S en la dirección especial y contar el rango de la matriz up de las tres familias ligeras.** Es una cuenta cerrada, sin búsqueda. Si el rango es dos o más, el ciclo de tres copias se deja como origen del top.

## 11. Referencias abiertas

- Z. Kakushadze, S.-H. H. Tye, hep-th/9605221 (páginas 1 a 6).
- Z. Kakushadze, S.-H. H. Tye, hep-th/9610106 (resumen y páginas 5, 6 y 11: el nueve, y por qué añaden un medio).
- Z. Kakushadze, G. Shiu, S.-H. H. Tye, Y. Vtorov-Karevsky, hep-ph/9705202 (entero: acoplos, dobletes y tripletes, rango de la matriz up).
- M. Ito y otros, arXiv:1012.1690 (resumen y partes).
