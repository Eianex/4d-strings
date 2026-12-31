**LA FRASE SE QUEDA: 31. UN INTENTO POR CADA CAMINO, Y NINGUNO LA DEDUCE. LA LÍNEA SE CIERRA.** *Pero ahora se sabe qué paga y qué no.* **En la recta en calma, cada campo de la unión se parte solo, sin la frase, en un número finito de trozos con tallas reales, ninguna negativa, y diferencia entera.** Lo que la frase paga es otra cosa: *que esos trozos sean campos de nuestras cuerdas, y que T los estire con esas mismas tallas.*

> **Nota del 31 de diciembre de 2026, integración 103.** Registrado como R16962 a R16967. La cuenta de hoy es 32, por otra frase, los movimientos (R16920). *La línea está cerrada: no repetir.*

- **Eslabón de la ley:** Lema 2, paso F, «estirar un solo lado da, de cada campo de unión, una familia finita». De él cuelgan 24, 12, 26 y 10. **Decisión en 4D que cambia:** ninguna palabra de la lista; la cuenta queda en 31.
- **Impuesto:** las filas 4, 11 y 12 y (O), como en core-final @ 375506e3. En la sección 2, también la forma usual de la unión.
- **Deducido:** el polo de T en la unión, en los lados libres; y el reparto finito sobre la calma.
- **Seguir o cerrar:** se cierra, como pedía el encargo.

# core-joint: qué hace el estiramiento en el punto donde se unen las cuerdas

## Media página, por pasos

1. **La pregunta.** Un campo de la unión tiene una talla total. Al estirar solo el lado izquierdo, ¿se mezcla con unos pocos campos o con infinitos?
2. **Primer camino: mirar la unión de cerca.** La densidad de estiramiento T crece allí como uno partido por la distancia al cuadrado. No más. *En los lados libres, el de 24 y el de 12, estirar devuelve lo mismo por un número.* Ahí la familia es finita.
3. **Por qué no basta.** Estirar un solo lado separa la cuerda corta y el punto de unión de distinta manera a izquierda y a derecha. *Eso ya no es una unión en un punto*, y la fila 12 solo habla de uniones en un punto.
4. **Segundo camino: mirar desde la calma.** Una cuerda muy larga en calma se ve igual desde una nave que corre a lo largo de ella. Ese cambio de nave existe siempre, y deja quieta la calma. *No hay que pedirlo: sale de un teorema conocido.* Con él, cada campo se parte en pocos trozos.
5. **Por qué tampoco basta.** El cambio de nave dice cómo se ve el campo sobre la calma. La prueba necesita además cómo actúa T sobre él en nuestras cuerdas. *Entre las dos cosas cabe una fase, y nada en la lista prohíbe que tome infinitos valores a la vez.*
6. **Resultado.** Se queda la frase, y no se vuelve sobre ella.

**Confianza:** *a mano, un autor, sin lector.* El polo doble, además, con álgebra por ordenador.

---

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R16962 a R16967, propuestas. Leídos: core-lean5 @ 66b6fa26 entero; core-final @ 375506e3, secciones 0, 1, Lemas 2, 4 y 7, (O) y la cuenta; core-seen @ 99e7a7af; core-side12 @ 747213d6; core-opening @ 34a3d554. No reclamo novedad.*

Notación: Θ = lo que T hace a un campo en su punto, al estirar solo la izquierda. w = talla total. K = un campo de unión. |0⟩ = la calma de la recta (paso B).

## 1. Veredictos

| Punto del encargo | Veredicto |
|---|---|
| 1. ¿Es un polo de orden acotado? | **Sí.** En general, por el crecimiento de la fila 12. En los lados libres, doble |
| 1. ¿Son sus coeficientes campos de la lista de (O)? | **No por las filas.** En los lados libres, sí en lo que hace falta: el doble polo es la misma unión por un número |
| 2. ¿Lleva la fibra de un nivel corto finito a los gérmenes? | **En los lados libres, sí. En general, no se deduce** |
| 2. ¿Está (O) para todo el nivel corto en las palabras de (O)? | **Para el nivel del gravitón, casi: ese nivel entero vuela.** Para la fibra completa hace falta más |
| 3. ¿Alguna T sin números deja quieta la calma? | **No sale.** Sale otra cosa, la sección 3 |
| 4. ¿Hay una frase más floja que baste? | **No la he encontrado.** Las dos candidatas piden más |

## 2. Primer camino: T en la unión (R16962, R16963)

**El orden del polo.** T conmuta con la unión lejos del punto (fila 12). Alrededor de él hay dos vueltas, así que T va en potencias enteras y semienteras de la distancia u. El crecimiento con la energía, como potencia, impide una singularidad de orden infinito. *Luego el polo tiene orden finito. Las filas no dicen cuál.*

**La cuenta en los lados libres.** ρ = (1 − ε) ln z + ε ln(z − 1), y la unión está en z₀ = 1 − ε. Cerca, u = ρ − ρ₀ va como (z − z₀)². Con contenido c y un campo de peso h en la unión:

> u² T → c/32 + h/4 en cada hoja, y c/16 + h/2 en las dos vueltas.

- Lado de 24: c = 24, h = 0. Sale 24/16 = **3/2**.
- Lado de 12: c = 12, h = 3/2. Sale 12/16 + 3/4 = **3/2**.

*Coincide con core-opening.* No hay polo más alto que el doble. **El doble polo es la unión misma por un número.** No aparece ninguna unión nueva de talla menor.

**La fibra.** Sea G el campo de la unión y e el estado de la cuerda corta. Al encoger la corta, los campos que quedan son C = G₍₋ᵣ₎e, uno por cada r. Al estirar la izquierda,

> ΘC = (h_e + r) C.

1. La talla izquierda h_e + r tiene suelo, y la derecha también.
2. La suma de las dos es w, fija.
3. Los valores de r van de medio en medio, o de uno en uno. *Luego caben finitos.*

Es el criterio de Astra, `fibre_finite`: un nivel finito, un mapa lineal y una matriz. *Así, en el lado de 12 el peso 3/2 no estorba: responde a la pregunta que dejó core-lean5.* Con un solo sentido por campo de unión, **basta.**

**Qué se ha usado que la lista no da.** Tres cosas:
1. *Que en la unión haya un campo de cada lado, cada uno con su talla.* Para una unión cualquiera, decirlo es la misma pregunta que para K, un escalón antes.
2. *Que la corta y la unión se puedan separar una distancia a la izquierda y otra a la derecha.* Al estirar un solo lado pasa eso. La fila 12 no habla de ello.
3. *Que el estado sobre un círculo pequeño que rodea a las dos esté en un nivel finito.* La fila 4 cuenta estados de nuestras cuerdas. En el lado de 12 ese círculo es, en general, de una clase que no está en la lista (core-review26).

**(O) para todo el nivel.** El gravitón y sus compañeros de nivel tienen todos L₀ = a: vuelan. L₀ no los saca de ahí. Los Lₙ que bajan los llevan a lo sumo a un nivel más bajo, también finito. *Ese trozo cuesta muy poco. No es lo que falta: faltan 1 a 3.*

## 3. Segundo camino: la calma quieta (R16964 a R16966)

**Lo que sí sale.**

> **Teorema (en la recta).** *Con los pasos A a E, K con talla total w exacta, y K, K† conmutando fuera del cono con todos y entre sí: K|0⟩ es una suma finita de trozos k_m, con m entero. El trozo k_m tiene tallas reales h = (w + m)/2 y b = (w − m)/2, las dos ≥ 0. No se usa la familia finita, ni T.*

Prueba.
1. *El espacio.* Sea H_R la clausura real de los A|0⟩, con A = A† hecho de campos a la derecha de un punto. Es cíclico por la energía positiva. Es separador porque los campos de la izquierda conmutan con A. *Eso es un «subespacio estándar».* Tiene un grupo unitario Δ^(is) que lo deja en su sitio, a él y al de la izquierda, y no mueve |0⟩.
2. *Es un cambio de nave.* Trasladar hacia la derecha mete H_R en sí mismo, y las dos energías H ± P son ≥ 0. El teorema de Borchers, en su forma para subespacios estándar, dice que Δ^(is) multiplica x₋ por un número y x₊ por el inverso. Está enunciado en Longo y Witten, [1004.0616](https://arxiv.org/abs/1004.0616), sección 2; remiten la prueba a unas notas que no he abierto. *Pide P > 0; la parte con una de las dos energías nula se trata aparte, y ahí esa traslación no hace nada.*
3. *Campos movidos.* Sea K_η|0⟩ el campo visto desde la nave de rapidez η. Dos de ellos siguen conmutando, en la calma, a los dos lados del cono: el grupo respeta la derecha y la izquierda. Tienen la misma w, porque estirar respeta H_R y conmuta con Δ.
4. *Pocas potencias.* La vuelta al cono del paso F vale para cada par. Con el tope de Cauchy–Schwarz, ⟨K_α†(x)K_η(0)⟩ = Σₙ cₙ(α, η) x₋^(−w−n) x₊^(−w+n), suma finita. Los n semienteros caen por el signo: con ellos no conmutarían a los dos lados.
5. *Periodo.* Para dos vectores ψ, χ de H_R, ⟨ψ, Δ^(−is)χ⟩ se prolonga a una banda de ancho 1, y en el otro borde vale ⟨Δ^(−is)χ, ψ⟩. Con los dos campos a la derecha, y uno fuera del cono del otro, eso da cₙ(α, η + 2πi) = cₙ(α, η).
6. *Fin.* Cada cₙ es entera en η, con periodo 2πi, y crece a lo sumo como una exponencial, por Cauchy–Schwarz. Luego es una suma finita de e^(mη), m entero, con el mismo conjunto de m para todo α. Entonces ∏(d/dη − m) K_η|0⟩ es ortogonal a todos los K_α|0⟩ y está en el espacio que forman. *Es cero.* ∎
7. Cada trozo da x₋^(−2h)x₊^(−2b) con h − b = m, y la norma pide h, b ≥ 0.

*Esto cierra lo que core-lean5 dejaba abierto en su sección 6, punto 2:* los coeficientes de en medio podían no ser positivos, y ya no hacen falta. También cierra el hueco que core-blind2 anotó como «camino posible: Borchers, sin comprobar».

**Lo que no sale.** El paso F necesita algo más que K|0⟩.
- *Los trozos k_m son vectores de la recta.* No se sabe que sean campos. Sin eso no se pueden llevar a un anillo (pasos A y G), y los Lemas 4 y 6 los usan en anillos.
- *T puede estirar de otro modo.* T tiene tallas (2, 0) exactas también para el cambio de nave, luego Θ no mezcla trozos de tallas distintas. En cada trozo, **Θ = h + iM**, con M simétrica respecto a la norma. M es la fase μ de core-seen. *La frase dice, ni más ni menos, que M toma finitos valores en K.*

**¿Quita M la elección del Lema 7?** No siempre. El Lema 7 limpia T de los números que tenga con las corrientes *de su lista*. Ejemplo: el de core-seen, T + λ∂j con los campos e^(±ibX).
1. Si j se cuenta entre las corrientes del lado, el Lema 7 la encuentra. Queda λ = 0, M = 0 y la calma quieta.
2. Si solo se admiten productos de T y de e^(±ibX), sin límites a corta distancia, j no se ve. No hay número que limpiar, y M = ±λb sigue.
3. *Para saber que siempre hay una corriente detrás de M haría falta que toda simetría que respeta el lugar tenga su corriente.* No está en las filas.

La fila 5 y (S′) tampoco ayudan. La fila 5 da el signo de la norma, y M respeta la norma. (S′) mira cada campo por separado, sin tope común, y una familia infinita pide justo un tope común.

**¿Y si fuera infinita?** Tomemos tres direcciones interiores abiertas y el campo K = sen(r)/r, con r la distancia. Es una suma de fases con la misma talla y con todas las orientaciones. Con T + λ∂j, siendo j una de las tres corrientes, M toma infinitos valores. *Con λ = 0, uno.* Las direcciones abiertas dan infinitas cuerdas por debajo de cada masa: **rompe la fila 4, y no he visto que rompa la 11, la 12 ni (O).** Consecuencias:
- toda prueba de la frase «para cualquier V» tiene que usar la fila 4;
- las palabras «para alguna elección de V» hacen falta, y tiene que ser la misma V de (W₀).

*No es un contraejemplo a la lista completa. Con la fila 4 no tengo ninguno.*

## 4. ¿Una frase más floja? (R16967)

| Candidata | Por qué no |
|---|---|
| «La calma está quieta bajo ∫x²T» | basta, pero pide más: da M = 0. Ya lo vio core-final |
| «El estado sobre un círculo pequeño, con la corta y la unión dentro, está en un nivel finito» | basta si además cada estado da un campo. Es la fila 4 dicha de otra clase de cuerda, más el mapa: es (C) de core-final, que no es menor |
| «Estirar un lado en la unión la devuelve por un número» | es verdad en los lados libres. Sola no basta: falta el punto 3 de la sección 2 |

**La forma mínima, para core-final (no lo edito):**

> *"Stretched on the left side only, over and over, each C_w gives a finite family of local fields, for the same V as in (W₀)."*

*Es la frase que ya está, con «the same V as in (W₀)» en lugar de «some choice of V».* Se puede añadir debajo, sin contarla: *«On the calm line the splitting into finitely many real weights with whole h − b follows without it (core-joint, R16964). What it pays for is that the pieces are fields, and that T acts on them with finitely many phases μ.»*

**Cuenta: 11 filas, 8 suposiciones, 31 frases. No cambia.**

## 5. Límites

- Un autor, el mismo modelo que los demás, sin lector. Dominios al nivel de un texto de física.
- *Lo más atacable:* los puntos 4 y 5 del teorema, que piden topes también cerca de los bordes de la banda. Los tomo del crecimiento como potencia de las funciones de dos puntos.
- La sección 2 usa la unión usual de la cuerda del cono de luz, con campos libres. La fórmula ΘC es a mano.
- El ejemplo de las tres direcciones abiertas es a mano, y no he revisado con él las filas una a una.
- De 1004.0616 he leído el resumen y la sección 2 hasta el teorema.
- Ejecutado: el polo doble, con sympy, en segundos; sin archivo propio, porque es una sola línea. Ni pytest ni Lean.

## 6. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R16962 | Near the joint of three strings T has a pole of finite order, by the growth in row 12; on the free sides it is double, with c/16 + h/2 over the two turns, 3/2 on the sides of 24 and of 12, and its coefficient is the same joining times a number | symbolic (sympy and by hand) on the usual light-cone map; finite order in general heuristic |
| R16963 | On the free sides of 24 and 12 the one-sided stretch acts on the fields left by a shrinking string as (h_e + r) on G_(-r)e, so Astra's criterion for a finite family holds there; in general it needs that the joint has one-sided weights, that left and right separations can differ, and that the small circle has finite levels, none given by rows 4, 11, 12 with (O) | symbolic, by hand, for the free sides; heuristic for the rest |
| R16964 | On the calm line a joining field with exact total weight that commutes outside the cone, with its adjoint, makes from the calm state a finite sum of pieces with real weights h, b >= 0 and whole h - b; no finite family, no T and no quiet calm state under the integral of x^2 T is assumed | symbolic, by hand; one author, unread; uses the Borchers theorem for standard subspaces (stated in 1004.0616) |
| R16965 | What the sentence on the finite family pays for is that those pieces are fields on our strings and that T acts on them as h + iM with M taking finitely many values; the choice of T in Lemma 7 removes M only if the current behind it is in the list | symbolic, by hand; open whether such a current always exists |
| R16966 | With three open inner directions and T + lambda dj, the field sin(r)/r has an infinite family, and a family of one for lambda = 0; it breaks row 4, so a proof for every V must use row 4 | heuristic, by hand; rows not checked one by one |
| R16967 | No weaker sentence that serves step F was found; the sentence stays with 'the same V as in (W0)', the count stays 31 and the line is closed | heuristic, by reading |

**Dependencias:** R16963 de R16962, R16828 y R16854; R16964 de R16848 solo por comparación; R16965 de R16964, R16783 y R16888; R16967 de R16855. Libres: R16968 a R16976.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*.

## 7. Siguiente paso

Ninguno en esta línea. *Al integrar:* cambiar en (O) «for some choice of the field V of row 11» por «for the same V as in (W₀)».

— opus-5.5-high (Opus 5.6)
