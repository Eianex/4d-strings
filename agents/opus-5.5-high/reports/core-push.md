**Decisión en 4D que cambia: en el punto de trabajo de M56, si la supersimetría la rompe solo el dilatón, el par 289 + 297 es empujado hacia dentro, no hacia fuera. Esa quinta dirección se cerraría sola. Pero depende de cómo se rompa la supersimetría: con otro reparto de masas el signo se da la vuelta. M56 no queda refutada, y «seis se quedan pequeñas» sigue siendo IMPUESTO.**

**Lo que falla primero: la hipótesis. No se conoce ningún vacío de M56 en el que el dilatón rompa la supersimetría con energía cero. El signo de aquí es condicional.**

# core-push: ¿la supersimetría rota sujeta o suelta al par 289 + 297 de M56?

> **Nota del 30 de diciembre de 2026, integración 76.** Las otras direcciones ya se han mirado: con la misma hipótesis ninguna sale hacia fuera (R12642). El dilatón lleva carga, y quien la pague puede cambiar el signo (R12645). El plano de 1/3 refuerza el par, pero da la vuelta al campo 4 (R12648). **CORRECCIÓN** (`core-hidden`, R12707): con la métrica más simple, «solo el dilatón rompe la supersimetría, a energía cero» no es solo algo no hallado: está excluido. La cuenta es correcta, pero de una situación que no puede darse así. El dilatón puede poner como mucho el 58 % (R12706).

> **Nota del 30 de diciembre de 2026, integración 75.** Registrado como R12500 a R12509; R12448 y R12326 pasan a sustituidos. Condicional: no se conoce un vacío en el que solo el dilatón rompa la supersimetría a energía cero. Repetidas las seis órdenes al integrar, con la misma salida.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R12500 a R12509, solo propuestas. Rama `opus-5.5-high/core-push`. Un autor, sin revisar, un lazo. Programa: [core_push.py](../scripts/core_push.py); salida en [core_push.txt](../data/core_push.txt). Sigue a `core-stop` §6 y `core-grow` §3.

## 1. Una página para el propietario

**La pregunta.** En M56 hay dos campos de carga opuesta, el 289 y el 297. Cuando crecen juntos se abre una quinta dirección. `core-stop` vio que ninguna ecuación los para. Quedaba una esperanza: que la supersimetría rota les ponga un muelle. ¿El muelle tira hacia dentro o empuja hacia fuera?

**La cuenta, por pasos.**

1. **Todos empiezan igual.** Si solo el dilatón rompe la supersimetría, cada campo arranca con masa² = +1, en unidades del gravitino. Es un muelle que tira hacia dentro.
2. **Dos efectos lo cambian al bajar de energía.** Las fuerzas que siente el campo lo endurecen. Los acoplos con parejas de partículas lo ablandan. Basta contar: parejas menos fuerza.
3. **Contar el 289.** Tiene 5 parejas y siente fuerza 3. Resultado: 5 − 3 = **+2**, se ablanda.
4. **Contar el 297.** Tiene 9 parejas y siente fuerza 3. Resultado: 9 − 3 = **+6**, se ablanda más. Media del par: (2 + 6) ÷ 2 = **+4**.
5. **Multiplicar por el recorrido.** El ablandamiento crece con el camino entre la escala de la cuerda y la masa de las partículas de la pareja. Una partícula pesada deja de contar pronto.

El paso 4 dependía de nueve acoplos sin calcular. **Ya están: los nueve valen exactamente g**, la intensidad de las fuerzas. Ninguno es cero.

El paso 5 es el que decide, y `core-stop` no lo había hecho en el punto de trabajo:

- **Con el par cerca de cero y todos los demás valores apagados**, las parejas no pesan. El camino es largo, 23 en logaritmo hasta 10⁸ GeV. El muelle se vuelve negativo: masa² ≈ −1,1. **Empuja hacia fuera.**
- **En el punto de trabajo**, el propio par da a sus parejas masas de unos 2·10¹⁷ GeV. El camino es corto, cerca de 1. Masa² ≈ **+0,7. Tira hacia dentro.**

**Qué pasa entonces.** El par baja desde el punto de trabajo hasta casi cerrarse. No se escapa. Incluso si empieza en cero y es empujado, se para pronto: a unos 10¹⁵ GeV, donde la dirección mide 1,005 veces su tamaño inicial o menos.

**Hasta dónde es firme.** Bajo la hipótesis, el signo en el punto de trabajo aguanta todo el rango probado. Para darle la vuelta, cada uno de los 14 caminos tendría que alargarse en 2,0, es decir, parejas unas 7 veces más ligeras.

**Cambiar la hipótesis sí lo cambia.** Si las masas vienen en parte del tamaño de los dos planos que giran 1/6, el par puede arrancar ya con masa² negativa, hasta −0,5. Entonces sale hacia fuera. Si vienen del plano de 1/3, tira hacia dentro. **Conclusión: depende de cómo se rompa la supersimetría.**

| Enunciado | Tipo | Confianza |
|---|---|---|
| M56, su giro, sus 28 valores | **IMPUESTO** | – |
| Solo el dilatón rompe la supersimetría, con energía cero | **IMPUESTO, y no hallado** (R11988) | – |
| Solo cuatro dimensiones grandes | **OBSERVADO** | – |
| Los nueve acoplos valen g; ninguno es cero | **DEDUCIDO** | *exacto; a mano y con el programa* |
| Al quitar todos los valores, el par es empujado hacia fuera y se para cerca | **DEDUCIDO**, condicional | *numérico, un lazo* |
| En el punto de trabajo, el par es empujado hacia dentro | **DEDUCIDO**, condicional | *numérico, un lazo; masas del punto* |
| El signo cambia con otro origen de las masas | **DEDUCIDO**, condicional | *simbólico* |
| Dos grandes y seis no | **IMPUESTO** | – |

**Qué añade a la ley 26 → 10 → 4.** La cuenta 2 + 24 ÷ [(1 + 2) × (1 + 3)] = 4 no cambia. Se añade una causa posible para «esta dirección no crece», solo en M56 y solo si manda el dilatón. No sale del 2 ni del 3, y no explica por qué las otras dos son enormes.

## 2. La regla del signo, a mano (R12500)

Con L = ln(escala de la cuerda ÷ escala final):

        masa² ÷ gravitino² = 1 − 12 · (parejas − fuerza) · g² · L ÷ 16π²

**Dos derivaciones que coinciden.** *Simbólico.*

1. *Por el tamaño del campo.* masa² = 1 − 3 x² (d² ln Z / dx²), con x = 1/α y ln Z = 2 · (parejas − fuerza) · g² · L ÷ 16π². Es la de `core-grow`.
2. *Por las ecuaciones de un lazo.* Cada pareja resta 2 g² × (suma de tres masas² + A²) = 2 g² × (3 + 3) = 12 g². La fuerza suma 4 g² × 3 = 12 g² por unidad. Sale el mismo 12.

**La unidad.** En la teoría con supersimetría máxima nada se ablanda ni se endurece: parejas = fuerza. Con SU(3), 6 = 6, y con SU(5), 10 = 10, contando cada acoplo de tamaño 1 como g. Por tanto «tamaño 1» es g.

**¿Vale para un conjunto de carga total cero?** Sí, y es donde hay que usarla:

- Las cargas del 289 y del 297 suman cero, las 22. Bajo la fuerza anómala, +24 − 24 = 0.
- Al crecer el par, los dos X suben lo mismo y los demás no cambian (tabla de `core-stop` §5, de 1 a 3 veces), así que la energía cambia con la suma de las dos masas². Cuenta la **media**.
- Los empujes de las fuerzas, incluido el anómalo de 10¹⁷ GeV, se cancelan en esa media.

**Hipótesis, todas:** solo el dilatón rompe la supersimetría; energía total cero, sin vacío conocido (R11988); masas iguales en la escala de la cuerda, 8,6·10¹⁷ GeV; un lazo; campos con normalización simple en esa escala; W sin dependencia escondida en la dirección.

## 3. Los nueve acoplos (R12501, R12502)

**Por qué son exactos.** *A mano, comprobado con los 310 campos.*

1. En M56 el giro actúa solo a la derecha y se puede escribir como un desplazamiento. Entonces cada partícula es **una sola onda** en cada lado, sin vibraciones: carga izquierda² = 2 y peso derecho completo en las 310.
2. Las 310 combinaciones de cargas izquierda, derecha y de plano son distintas. No hay mezclas que elegir. Los puntos fijos ya están ahí: son los distintos valores de la carga derecha.
3. El producto de tres ondas puras es un signo si las cargas cuadran, y cero si no. No queda factor de punto fijo ni de vibración por añadir.
4. Es la misma cuenta que da la intensidad de las fuerzas. Tamaño = g.

**Comprobación.** Las cargas que cuadran dan 174 acoplos de tres campos. El programa exacto da los mismos 174, todos con módulo 1.

| Campo | Acoplo de la lista de nueve | Sectores | Tamaño |
|---|---|---|---|
| 289 | 66 · 196 | 1, 2, 3 | g |
| 289 | 110 · 186 | 1, 2, 3 | g |
| 289 | 111 · 187 | 1, 2, 3 | g |
| 297 | 67 · 135 | 1, 2, 3 | g |
| 297 | 75 · 161 | 1, 2, 3 | g |
| 297 | 76 · 160 | 1, 2, 3 | g |
| 297 | 77 · 162 | 1, 2, 3 | g |
| 297 | 87 · 250 | 1, 2, 3 | g |
| 297 | 93 · 197 | 1, 2, 3 | g |

**Las dos reglas de `core-point56` no anulan ninguno.**

- *Una sola clase y corrientes impares del plano sencillo.* Con tres campos no hay ninguna corriente: 0, que es par. No se aplica.
- *Dos copias iguales.* Ninguno de los nueve lleva campos con segunda copia. No se aplica.

## 4. El signo (R12503 a R12505)

### Con todos los demás valores apagados

Un lazo, los 174 acoplos, intensidades que corren. Masa² media del par:

| 1/α | 10⁶ GeV | 10⁸ | 10¹⁰ | 10¹² | 10¹⁴ | 10¹⁶ | 10¹⁷ | El signo cambia en | Se para en v ≈ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 15 | −1,30 | −1,19 | −1,05 | −0,85 | −0,54 | +0,01 | +0,46 | 9·10¹⁵ | 6·10¹⁵ |
| 17,5 | −1,21 | −1,09 | −0,94 | −0,74 | −0,42 | +0,12 | +0,53 | 4·10¹⁵ | 3·10¹⁵ |
| 20 | −1,12 | −1,01 | −0,85 | −0,63 | −0,31 | +0,21 | +0,59 | 2·10¹⁵ | 1,6·10¹⁵ |
| 25 | −0,98 | −0,85 | −0,69 | −0,46 | −0,14 | +0,35 | +0,67 | 5·10¹⁴ | 4·10¹⁴ |

**Hacia fuera de 10⁶ a 10¹² GeV, en todo el rango de 1/α.** Pero no es una huida. Con el par encendido a tamaño v, las parejas pesan g · v y el camino acaba ahí. La energía es 2 · masa²(g·v) · v². Tiene un solo mínimo y desde él sube hasta la escala de la cuerda. *Ejemplo:* v = 6·10¹⁵ GeV da un tamaño e^(2v ÷ M_P) = e^0,005 = 1,005.

Este punto es solo un control: M56 no puede tener todos los valores apagados.

### En el punto de trabajo, y al mover el par

Cada pareja se corta en la masa que le dan los 28 valores, con términos de uno y dos valores. Se incluyen todas las partículas, también las impares.

| Situación | 1/α = 15 | 19 | 25 | Signo |
|---|---:|---:|---:|---|
| **Punto de trabajo** | +0,70 | **+0,71** | +0,74 | **hacia dentro** |
| Sin contar la ayuda de las fuerzas | +0,65 | +0,64 | +0,65 | hacia dentro |
| Solo con las masas que da el propio par | +0,66 | +0,69 | +0,72 | hacia dentro |
| Par tres veces mayor | +0,84 | +0,81 | +0,81 | hacia dentro |
| Par casi cerrado, X₂₈₉ = 0,001 | +0,44 | +0,51 | +0,59 | hacia dentro |

- Empezar en 4·10¹⁷ o en 2·10¹⁸ GeV da +0,89 o +0,54, con 1/α = 19.
- Con el 289 apagado del todo queda −0,21: dos de sus parejas pierden la masa. El signo cambia hacia X₂₈₉ ≈ 10⁻⁹ con 1/α = 15 y 10⁻¹² con 19. Con 25 no cambia hasta donde he mirado, 10⁻¹⁴. A efectos de tamaño, el par está cerrado.
- El 297 no se apaga: queda en X ≈ 3,5, porque D = 0 lo pide.

**Razón sencilla.** El par tiene carga total cero, así que no paga ninguna ecuación D. Encenderlo solo cuesta. Con muelles positivos lo barato es cerrarlo.

**Resumen:** en el punto de trabajo, **hacia dentro**. Con todos los valores apagados, **hacia fuera hasta un tamaño mínimo**. Que exista el vacío donde esto se aplica: **no decidido**.

## 5. ¿Cuánto depende de la hipótesis? (R12506, R12507)

**Otro reparto simple.** Rompen la supersimetría a medias el dilatón y los tamaños de los tres planos. Sea c la parte de los tamaños, de 0 a 1, y s la fracción de c que viene de los dos planos de 1/6. Los dos campos del par tienen cargas de plano (1/2, 1/2, 0). Entonces:

        masa² = 1 − (3/2) · c · s − (1 − c) · B

B es el efecto de un lazo con el dilatón solo: 0,29 en el punto de trabajo y 2,0 con todo apagado hasta 10⁸ GeV, con 1/α = 19. *Simbólico; la fórmula de partida es la habitual y no he abierto fuente.*

| Punto de trabajo, 1/α = 19 | c = 0 | 1/4 | 1/2 | 3/4 | 1 |
|---|---:|---:|---:|---:|---:|
| Solo el plano de 1/3 (s = 0) | +0,71 | +0,79 | +0,86 | +0,93 | +1,00 |
| Tres planos iguales (s = 2/3) | +0,71 | +0,54 | +0,36 | +0,18 | 0 |
| Solo los planos de 1/6 (s = 1) | +0,71 | +0,41 | +0,11 | **−0,20** | **−0,50** |

**El signo se da la vuelta** si más de 0,59 de la rotura (c > 0,59) viene de los planos de 1/6.

- *A favor del «hacia dentro»:* en M56 ningún campo sin girar mueve los planos de 1/6 (R12206). El único plano con tamaño de esa clase es el de 1/3, y ese refuerza el muelle.
- *En contra:* M56 no tiene ningún tamaño neutro. Todo este apartado es un modelo de masas, no algo que M56 contenga ya. Y el propio par es un tamaño: si él participara en la rotura, esta cuenta no vale.

**Conclusión del apartado:** depende de cómo se rompa la supersimetría.

## 6. De paso: el signo que `core-grow` dejó abierto (R12508)

R12326 no sabía el signo de los tríos que rompen la hipercarga, por 112 acoplos sin tamaño. Todos valen g por el mismo argumento. La masa² media más baja, entre todas las direcciones planas de los 32 campos sin girar menos los octetes de SO(8), queda entre **+0,16 y +0,42**, de 10⁶ a 10¹² GeV y con 1/α de 15 a 25. Positiva siempre, en el punto simétrico y con las mismas hipótesis. El campo 25 suelto sigue en el borde: −0,01, +0,02, +0,06 y +0,13 a 10⁸ GeV.

## 7. Lo primero que falla y correcciones

**Lo primero que falla:** el vacío. Sin un punto donde el dilatón rompa la supersimetría con energía cero, «hacia dentro» es una frase condicional.

- **A `core-stop` §1 y §6, R12448.** «Si los acoplos valen lo que creo, al empezar el muelle empuja hacia fuera» es cierto solo con los demás valores apagados. En el punto de trabajo es al revés. Allí ya se avisaba de que el efecto sería menor; faltaba ver que cambia el signo. Y el −4,0 de primer orden es −1,1 con todo corriendo.
- **A `core-stop`, R12451.** «Nada conocido las sujeta» sigue bien sin supersimetría rota. Con ella hay un candidato que sujeta esta dirección, condicional.
- **A `core-grow`, R12326.** Deja de estar abierto bajo sus hipótesis: positivo.
- **Al encargo.** Pedía el umbral 0,58 para el par. Ese número supone partículas sin masa hasta 10⁸ GeV, y en el punto de trabajo no es así.

## 8. Límites

- Un autor y un programa. La lista de acoplos tiene dos cuentas, pero ambas usan las mismas cargas guardadas.
- **Los caminos en el punto de trabajo valen cerca de 1.** Las constantes de un lazo que no calculo pesan parecido. El signo aguanta mientras no sumen 2,0 por acoplo en contra.
- Los 28 valores juntos suman |campo|² ≈ 0,29 en unidades de Planck. Las correcciones a la normalización de los campos pueden ser de decenas de por ciento, y no las he calculado.
- `core-check70` encuentra que las fuerzas solo se juntan si algunas partículas pesan unas 10⁷ veces menos. Si fueran las parejas del par, el signo podría cambiar. El propio par les da masa g·v, así que haría falta una cancelación.
- Las masas usan términos hasta dos valores. El corte por masas es una estimación, no la función de un lazo completa.
- Solo miro el par. No he comprobado las otras 14 direcciones libres del punto ni si el vacío entero baja a otro sitio.
- **Ejecutado:** las órdenes `rule`, `nine`, `sign`, `place`, `pattern` y `trios` de `core_push.py`, y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12500 | If only the dilaton breaks supersymmetry at zero energy, m^2 / gravitino^2 = 1 - 12 (pairs - force) g^2 L / 16 pi^2, from ln Z and from the one-loop soft-mass equations; for the pair 289, 297 of M56 all D terms cancel in the mean | symbolic, conditional |
| R12501 | M56: its 310 chiral fields are 310 different single exponentials, so all 174 three-field couplings allowed by the charges have size exactly g | symbolic by hand; list and sizes checked with the exact program |
| R12502 | The nine couplings of the pair 289, 297 among twisted fields all equal g; neither zero rule of core-point56 applies to them | numerical, exact |
| R12503 | At the symmetric point of M56 the mean m^2 of the pair is negative from 1e6 to 1e12 GeV for 1/alpha 15 to 25 (-1.3 to -0.5), and turns positive between 5e14 and 9e15 GeV | numerical, one loop, conditional |
| R12504 | From the symmetric point the pair is pushed out only to v of 4e14 to 6e15 GeV, a size at most 1.005 times the symmetric one | numerical, leading potential, conditional |
| R12505 | At the 28-value point of M56 the mean m^2 of the pair is +0.70 to +0.74 gravitino^2 for 1/alpha 15 to 25: with dilaton breaking the pair is pulled inwards | numerical, one loop cut at tree masses, conditional |
| R12506 | With dilaton angle and plane angles the mean m^2 of the pair is 1 - 3 c s / 2 - (1 - c) B: breaking by the 1/3 plane keeps it positive, breaking by the 1/6 planes turns it negative for c above 0.59 at the 28-value point | symbolic + numerical B, conditional; usual formula, source not opened |
| R12507 | Whether broken supersymmetry holds the fifth direction of M56 depends on how supersymmetry breaks; no such vacuum is known | verdict, open |
| R12508 | With the exact couplings the least mean m^2 over the flat directions of the 32 unturned fields of M56, SO(8) octets left out, is +0.16 to +0.42 gravitino^2 from 1e6 to 1e12 GeV: settles R12326 under its hypotheses | numerical, one loop, conditional |
| R12509 | 'Two directions large, six not' stays imposed in M56 | verdict |

R12510 a R12519 quedan libres. Cambios de estado propuestos: R12326 y R12448 pasan de abiertos a decididos por R12508 y por R12503 con R12505.

**Mapa.** M56: **candidata**, sin cambio de estado; nota: con rotura por el dilatón, el par 289 + 297 es empujado hacia dentro en el punto de trabajo; depende de esa hipótesis.

## 10. Siguiente paso

Una pregunta corta, sin estudiar cómo se rompe la supersimetría: con los 174 acoplos ya exactos, ¿tira hacia dentro la misma regla en **todas** las 15 direcciones libres del punto de 28 valores, o hay alguna hacia fuera? Es la misma cuenta que `place`, una matriz de 15 por 15, menos de un minuto. Si todas van hacia dentro, el punto de trabajo se movería hasta donde lo frenen las ecuaciones D, y habría que rehacer allí masas y fuerzas. Si alguna va hacia fuera, esa es la siguiente dirección peligrosa.
