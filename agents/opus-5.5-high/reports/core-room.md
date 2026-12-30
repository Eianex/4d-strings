**Decisión en 4D que cambia: «seis direcciones pequeñas» deja de ser una hipótesis suelta. Si la cuerda es débil también en el tamaño grande, la intensidad medida de nuestras fuerzas pone un techo: una sola dirección no pasa de unas cien longitudes de cuerda. Pero el techo no protege a M56 ni a M60: queda fuera de la zona donde sabemos calcular, y se apoya en «cuerda débil», que sigue IMPUESTO.**

**Lo primero que falla es la frase «si una dirección creciera, nuestras fuerzas se apagarían». Solo es cierta si la cuerda conserva su intensidad. En nuestras direcciones libres pasa lo contrario: las fuerzas no cambian y es la cuerda la que se vuelve fuerte.**

# core-room: ¿cuánto sitio dejan nuestras fuerzas a las otras seis direcciones?

> **Nota del 30 de diciembre de 2026, integración 76.** **CORRECCIÓN al §7** (R12683, R12684, `core-trunk`): el techo ya tiene una versión para interiores sin forma de espacio, un centenar de copias de cada gluon como mucho. «Dos grandes» ya no se impone (R12680); que duren, sí.

> **Nota del 30 de diciembre de 2026, integración 75.** Registrado como R12540 a R12551. Repetido al integrar, con la misma salida. Es un techo, no un freno: «dos grandes, seis no» sigue impuesto, y ahora se apoya en «cuerda débil».

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R12540 a R12551, solo propuestas. Rama `opus-5.5-high/core-room`. Un autor, sin revisar. Programa: [core_room.py](../scripts/core_room.py), un segundo; salida en [core_room.txt](../data/core_room.txt).

**No es nuevo.** El argumento es de Kaplunovsky (1985). Lo leo en la revisión de [Caceres, Kaplunovsky y Mandelberg](https://arxiv.org/abs/hep-th/9606036) y en [Witten](https://arxiv.org/abs/hep-th/9602070). En el registro ya estaba apuntado, sin número, en R11368: «con acoplos como los medidos el volumen no puede crecer mucho». Lo que añado: el factor comprobado, los contraejemplos uno a uno y la cuenta en M56 y M60.

## 1. Una página para el propietario

**La idea.** Una fuerza que se reparte por más sitio llega más débil. Las nuestras se reparten por las seis direcciones internas. Las medimos, y no son débiles del todo. Luego no hay mucho sitio.

**La cuenta, por pasos.**

1. **Medir el sitio en habitaciones.** Una habitación es el espacio interno más natural: seis círculos, cada uno con radio igual a la longitud de la cuerda. Llamo V al número de habitaciones.
2. **La regla.** 1/α dice lo débil que es una fuerza. g dice lo intensa que es la cuerda. Entonces

        1/α = V ÷ g²

   El factor que faltaba es exactamente 1.
3. **Poner el límite.** Si la cuerda es débil, g no pasa de 1. Entonces V no pasa de 1/α.
4. **Poner el número.** Con 1/α = 25 caben, como mucho, **25 habitaciones**.
5. **Repartirlas.** Ninguna dirección mide menos que la cuerda, más o menos: encoger por debajo es lo mismo que crecer. Por eso, si crece una sola, se lleva las 25. Si crecen dos por igual, 5 cada una, porque 5 × 5 = 25. Si crecen las seis, 1,7 cada una.

En una cuerda girada, el giro junta puntos y divide el sitio. Con un giro de orden 6, el círculo de partida puede ser 6 veces mayor: 6 × 25 = 150. De ahí «unas cien».

**Cuánto me fío del 25.** Del orden de magnitud, por arriba. «Débil» no tiene una frontera exacta. Con g ≤ 1/2 el 25 baja a 6. Con el criterio más estricto de los autores citados, ni siquiera cabe una habitación. *Es un techo generoso, no una medida.*

**Por qué el espacio sí puede ser enorme.** Las fuerzas se miden a una distancia, por ejemplo un metro.

- La fuerza sale de la carga y se abre como una esfera. A un metro solo importa lo que hay hasta un metro. *Que el universo mida diez metros o mil millones de años luz no cambia nada.*
- Una dirección interna es mucho más corta que ese metro. La fuerza ya la ha llenado entera, y ha perdido intensidad por ello.
- Si una dirección interna creciera más allá del metro, no veríamos una fuerza más débil, sino otra ley: 1/r³ en vez de 1/r².

Las dos clases de dirección no se distinguen por una ley, sino por su tamaño comparado con nuestra regla.

**Lo que no se sigue.** Que el tamaño sea estable. Que haya justo dos direcciones de espacio transversales. Ni que una dirección libre no pueda moverse: si se mueve, las fuerzas aguantan y crece g. *El techo dice hasta dónde podemos llamarla cuerda débil; no es una pared.*

| Enunciado | Tipo | Confianza |
|---|---|---|
| Cuerda débil, también en diez dimensiones: g ≤ 1 | **IMPUESTO** | – |
| Hay direcciones internas con tamaño | **IMPUESTO** | – |
| Nuestras tres fuerzas y su intensidad | **OBSERVADO** a baja energía | – |
| 1/α entre 12 y 50 a la escala de la cuerda | **OBSERVADO + hipótesis** sobre las partículas que faltan | *un lazo* |
| Las fuerzas están en el lado de las cargas | **DEDUCIDO** (R12520 y R8300) | *a acoplo débil* |
| 1/α = V ÷ g² | **DEDUCIDO** | *exacto a nivel árbol; conocido* |
| Una dirección no pasa de unas cien longitudes de cuerda | **DEDUCIDO** de lo anterior | *orden de magnitud* |
| Que las seis sean estables | **no se sigue** | – |
| Que las dos del espacio sean enormes | **IMPUESTO** | – |

**La frase para la ley.** *«Si la cuerda es débil en todos los tamaños, la fuerza de nuestras interacciones deja a las direcciones internas unas 25 habitaciones como mucho. Las del espacio no tienen ese límite.»* No cambia el 26, ni el 10, ni el 4.

## 2. La relación exacta (R12540, R12541)

*Simbólico.* α′ es el cuadrado de la longitud de la cuerda, κ la gravedad y N el orden del giro. Con r = R/√α′ y v el producto de los seis r, el número de habitaciones es V = v/N. Uso 2κ₁₀² = (2π)⁷ g² α′⁴.

    k · g₄² = 4κ₄²/α′      1/α = k · v ÷ (N · g²)      G = α · α′/8  (k = 1)

**Comprobación propia, en el radio √α′.**

1. Un círculo da dos fuerzas: la del movimiento y la del enrollado. Dos cargas iguales no se atraen ni se repelen. Eso fija la carga: e = √2 · κ · (masa).
2. En ese radio, una unidad de movimiento y una de enrollado pesan 1/√α′ cada una. Juntas forman el W de un SU(2).
3. A la derecha, las dos cargas se restan: 0. A la izquierda se suman: (√2 + √2) ÷ √2 · κ/√α′ = 2κ/√α′.
4. Luego g₄² = 4κ₄²/α′. Sale exacto.

**Una discrepancia entre fuentes.** Witten escribe G = α · α′/4. Caceres y otros, α · α′/8. La comprobación da **1/8**, con el W de carga 1. Witten avisa en una nota de que las convenciones varían; un factor 2 no cambia el argumento.

**La gravedad no ayuda.** En G = α · α′/8 el volumen no aparece. Por eso Newton fija la longitud de la cuerda, no el tamaño interno: 1/√α′ = g₄ · M_P/2, con M_P = 2,4 · 10¹⁸ GeV.

| 1/α | 1/√α′ | √α′ | Movimiento más ligero en el techo (N = 6; g = 1) |
|---:|---:|---:|---:|
| 19 | 9,9 · 10¹⁷ GeV | 2,0 · 10⁻³⁴ m | 9 · 10¹⁵ GeV |
| 25 | 8,6 · 10¹⁷ GeV | 2,3 · 10⁻³⁴ m | 6 · 10¹⁵ GeV |
| 50 | 6,1 · 10¹⁷ GeV | 3,2 · 10⁻³⁴ m | 2 · 10¹⁵ GeV |

**De lo medido a 1/α.** A baja energía, 8,5, 29,6 y 137. Subiendo solo con las partículas conocidas, color y débil llegan a 49 y 48. Materia cargada de más baja esos números. Los subirían partículas nuevas que porten fuerza. *Sin ellas, 1/α ≤ 50.* Los puntos guardados usan 19 (M56) y 12 (M60). *Aquí no compruebo que sus fuerzas se junten: `core-check70` ha puesto en duda M56.*

## 3. El techo y su margen (R12542)

| Criterio de «cuerda débil» | V máximo, 1/α = 25 | Una dirección, N = 6 |
|---|---:|---:|
| g ≤ 1 | 25 | 150 |
| g ≤ 1/2 | 6,2 | 38 |
| 16π² g² ≤ 1, el de Caceres y otros | 0,16 | 0,95 |

**Segunda estimación, sin usar g.** Una fuerza en cinco dimensiones deja de ser débil cuando su lazo, a la energía de la cuerda, vale 1. Con el color y 1/α = 19 sale r = 60 para un círculo. Dos direcciones con 1/α = 12: r = 5,7 cada una. *Mismo orden que con g entre 1/2 y 1.*

El suelo por dualidad vale √α′ para un círculo sin campos. Con campos internos cambia en un factor de orden 1, que no he calculado.

## 4. Hipótesis, una a una (R12543 a R12547)

| Si quito… | ¿Cae el techo? | Contraejemplo |
|---|---|---|
| **Cuerda débil** | **sí** | *Hořava y Witten:* en E8 × E8 fuerte aparece una dirección undécima. Las fuerzas viven en sus bordes, y crecer no las debilita. Solo la gravedad la limita |
| **Fuerzas del lado izquierdo** | **sí** | Fuerzas de instantones encogidos: su nivel es 0 y su intensidad no viene del volumen (Caceres y otros). También las de branas |
| **Sin correcciones que crezcan** | **a veces** | Apartado siguiente |
| **Direcciones con tamaño** | no se aplica | Una dirección girada solo a la derecha no tiene tamaño neutro. El techo vale cuando los campos con carga le dan uno |
| **Fuerzas de clase sin girar** | **no** | Ver abajo |

**Fuerzas de origen girado.** *Simbólico, a mano.* Una partícula de fuerza usa a la derecha la vibración del espacio, que ya gasta todo el peso permitido. Para el interior derecho queda peso 0, y eso es solo «nada». Venga de la clase que venga, es una corriente izquierda, y 1/α = k/α común. No hay excepción a acoplo débil.

**Las correcciones que crecen con el tamaño.** Con un plano abierto y ocho supercargas, R6044 da

    1/α = S + (T/2) · r

S es el nivel árbol, T el área del plano, medida como en R6044, y r un número de la cuerda. *Comprobado aquí en un caso conocido:* con los dos E8 repartidos como 12 + n y 12 − n, sale r = n/2 y r = −n/2. Suman cero.

- **r > 0 para nosotros.** Las fuerzas se debilitan todavía más, y el techo se refuerza. Si además hay una fuerza oculta con −r, esa se haría infinita antes: T ≤ (1/α) ÷ r. *Ejemplo:* con r = 3/2 y 1/α = 19, T ≤ 12,7. **Este techo no necesita g ≤ 1.** En la órbita 0 las tres r son positivas; no he buscado allí la fuerza con −r.
- **r = 0.** No hay corrección. Solo queda el techo de g.
- **r < 0.** Aquí la corrección puede ganar: los dos términos se compensan, y T puede ser enorme con 1/α = 25. Pide un ajuste fino en un valor de g: 0,47 con r = −3/2, N = 6 y cuatro direcciones en su tamaño mínimo. *Es menor que 1.* Para nuestras tres fuerzas, además, las tres r deben ser casi iguales.

Entonces «g ≤ 1» solo no basta: hay que pedir también que la corrección sea menor que el nivel árbol.

**Sin cuerda débil, ¿qué dicen los datos?** Hay techo, pero altísimo.

- Si nuestras fuerzas viven en la dirección, habría copias pesadas del fotón y del gluon. [Appelquist, Cheng y Dobrescu](https://arxiv.org/abs/hep-ph/0012100) (resumen, del año 2000) dan 300 GeV o más para una dimensión: hasta **3 · 10¹⁵** longitudes de cuerda. Hay límites más nuevos; no los he abierto.
- En E8 × E8 fuerte, Caceres y otros dan 4 · 10⁷ GeV o más para las seis: unas **2 · 10¹⁰**. Usan gravedad comprobada hasta 2 mm; hoy se llega a 52 µm (R12211).

De 10¹⁵ a cien: esa diferencia la pone «cuerda débil», no lo medido.

## 5. M56 y M60 (R12548, R12549)

*Heurístico: estas direcciones no son círculos de un toro conocido, y no he construido la cuerda abierta.* Tomo un volumen inicial entre el del toro E₆, √3/8 = 0,22, y 1.

| | **M56**, par 289 + 297 | **M60**, trío S′ · S · V |
|---|---:|---:|
| 1/α, orden N | 19; 6 | 12; 3 |
| Direcciones que abre | 1 | 2 |
| g en el tamaño inicial | 0,04 a 0,09 | 0,08 a 0,17 |
| Tamaño con g = 1/2 | 28 a 130 | 3 a 6 cada una |
| **Tamaño con g = 1** | **110 a 530** | **6 a 13 cada una** |
| Hasta dónde vale la cuenta por campos | **1,5** (`core-stop`) | no calculado |
| 16π² g² en el tamaño inicial | 0,3 a 1,4 | 0,9 a 4,4 |

- **¿Cae el techo en la zona fiable?** En M56, **no**. El valor 1,5 corresponde a tres veces el par guardado. Entre 1,5 y el techo no sabemos calcular. En M60 no hay dato; el techo está más cerca.
- **Con el criterio estricto** las dos están ya en el borde sin crecer. Es un aviso sobre la palabra «débil», no una exclusión.
- **¿Peligran?** Su dirección sigue libre. Al recorrerla no cambia el dilatón de 4D, luego 1/α no cambia y g sube: en M56 con la raíz del tamaño, en M60 con el tamaño. El dato no las frena. *Lo que cambia es el final: antes del techo son 4D con un interior de tamaño microscópico. Una dimensión visible pediría salir de la cuerda débil.*
- **M60 y las correcciones.** Su giro mueve los tres planos a la vez. Lejos de la punta quedan 16 supercargas, y ahí r = 0. *Argumento físico, no comprobado.* Para M56 no conozco las r.

## 6. Lo primero que falla y correcciones

- **Al encargo, punto 4.** «Si una dirección creciera, nuestras fuerzas se apagarían; las vemos, luego no creció.» Falta «con g fijo». Con 1/α fijo crece g. El dato y la hipótesis entran juntos.
- **Al encargo, título.** El tamaño tiene un techo «puesto por los datos» solo si se acepta cuerda débil.
- **A R11368.** Su frase sobre el volumen ya tiene número, y necesita la misma hipótesis.
- **A `core-statement` y `core-free`.** El punto impuesto «dos direcciones grandes, seis no» se puede partir. «Seis no» pasa a deducido, como techo, si «acoplo débil» quiere decir g ≤ 1 en diez dimensiones y correcciones menores que el árbol. «Dos grandes» y «dura» siguen impuestos. *No es una hipótesis menos gratis: se carga más sobre una que ya estaba.*

## 7. Límites

- Nivel árbol, más una corrección de un lazo para un plano. Nada sobre cinco dimensiones a un lazo.
- Los números T ≤ 12,7 y g = 0,47 usan la medida de T de la órbita 0, donde un subgrupo de orden 3 deja quieto el plano. En otro giro cambian en un factor de orden 1.
- El techo tiene un margen mayor que 10. El número «cien» es para g ≤ 1.
- Con un interior sin forma de espacio, V no es un volumen y el argumento no dice qué es «una dirección».
- De Kaplunovsky (1985) y de Hořava y Witten no he abierto los artículos: los cito por los dos textos abiertos.
- **Ejecutado:** `core_room.py`, con sus comprobaciones, y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12540 | Heterotic tree level: k g^2 = 4 kappa^2/alpha' and G = alpha alpha'/8 at k = 1, checked with the W boson of the self-dual circle | symbolic; literature hep-th/9606036 (hep-th/9602070 writes alpha'/4) |
| R12541 | 1/alpha = k v/(N g_s^2), v the product of the six R/sqrt(alpha') and 2 kappa_10^2 = (2 pi)^7 g_s^2 alpha'^4; Newton's constant fixes alpha', not v | symbolic; literature |
| R12542 | With g_s <= 1 the quotient volume is at most 1/alpha cells (2 pi)^6 alpha'^3: 12 to 50; one direction of an order 6 quotient at most about 100 to 300 string lengths; 4 times less for g_s <= 1/2, and no room with 16 pi^2 g_s^2 <= 1 | symbolic for the relation, heuristic for the ceiling; known argument |
| R12543 | The ceiling needs weak coupling in ten dimensions: along a flat direction at fixed 4D dilaton 1/alpha stays and g_s grows | symbolic |
| R12544 | Every perturbative heterotic force, twisted classes included, is a left current with 1/alpha = k/alpha_st, so none escapes the ceiling; small-instanton forces have k = 0 and do | symbolic, by hand; literature for k = 0 |
| R12545 | One open plane with eight supercharges: slopes n/2 and -n/2 for the two E8; for our r > 0 a hidden force with -r gives T <= 1/(alpha r) without asking g_s <= 1 | symbolic, uses R6044 |
| R12546 | For r < 0 the loop term can cancel the tree growth at one value of g_s, 0.47 for r = -3/2, N = 6 and four directions at size one: g_s <= 1 alone does not give a ceiling there | symbolic |
| R12547 | Without weak coupling the opened bounds are far looser: 1/R >= 300 GeV if all forces feel one extra direction, 1/R >= 4e7 GeV for the six of strongly coupled E8 x E8 | literature, hep-ph/0012100 (abstract), hep-th/9606036 |
| R12548 | M56, pair 289 + 297: g_s = 1/2 to 1 is reached at 28 to 530 times the symmetric size, far beyond the 1.5 where the field expansion holds | heuristic, uses R12447 |
| R12549 | M60, trio S' S V: g_s = 1/2 to 1 is reached at 3 to 13 times the symmetric size per direction | heuristic |
| R12550 | The strength of a force at distance d does not depend on the extent of directions longer than d, so the ceiling binds inner directions and not space | symbolic |
| R12551 | 'Six not large' follows, as a ceiling, from weak coupling plus the measured strengths; its stability and 'two large' stay imposed | verdict |

R12552 a R12559 quedan libres.

**Mapa.** M56: **candidata**, sin cambio de estado; nota: techo de tamaño de unas 30 a 500 veces si la cuerda es débil. M60: **abierta**, sin cambio; nota: techo de 3 a 13 veces por dirección.

## 9. Siguiente paso

Una cuenta corta y decisiva: las r de color, fuerza débil e hipercarga en el D = 6 que abre el trío de M60. Se espera r = 0 en las tres. Si sale así, el techo de M60 depende solo de g. Si alguna es negativa, el techo tiene un agujero. Basta contar campos cargados sin masa con la fórmula de R6044.
