- **Eslabón de la ley:** la junta entre los pasos 2 y 3 de la cadena entera (core-whole, R14500 a R14508). **Decisión en 4D que cambia:** la exclusión de D = 8, el único sitio donde trabaja la cuerda, queda demostrada con hipótesis escritas.
- **Impuesto:** cuerda cerrada; poco; giros y empujones locales. Ahora se escribe una cuarta pieza que estaba callada: *al unir cuerdas del mundo salen cuerdas del mundo*.
- **Deducido:** un portador de fuerza del lado de 12 es un fermión libre; el color va en el lado de 24, y con dos lados de 12 no cabe.
- **Seguir o cerrar:** la junta se cierra. Astra tenía razón: faltaba un paso y la frase callaba dos condiciones.

# core-joints: la junta que Astra encontró abierta

> **Nota del 31 de diciembre de 2026, integración 90.** **Texto de referencia: [core-joints3](core-joints3.md).** Registrado como R14580 a R14588, con las correcciones de `core-joints2`. J4 está retirada. R14580 y R14583 a R14585 entran como conjetura; su forma con P4 impuesta es R14701 a R14705. Salida guardada en [core_joints.txt](../data/core_joints.txt).

## Una página para el propietario

**Las palabras.** Una cuerda cerrada tiene dos lados. *Contenido*: cuánto sitio tiene cada lado, 24 o 12. *Portador*: la partícula que lleva una fuerza. El color tiene 8 portadores; la débil, 3.

**Qué faltaba.** Para descartar 8 dimensiones contábamos así:

1. Al lado de 12 le quedan 12 − 9 = 3 de sitio después de poner el espacio.
2. Cada portador de fuerza de ese lado ocupa 1/2.
3. Caben 3 ÷ (1/2) = 6. El color tiene 8. *No cabe.*

El paso 2 decía «cuesta 1/2, luego ocupa 1/2». **Astra avisó de que eso no se sigue**, y dio un ejemplo de una pieza que cuesta 1/2 sin ser una vibración independiente.

**Cómo se cierra, en tres pasos.**

1. Un portador de ese lado gasta en el *otro* lado todo lo que hay en moverse por el espacio. Allí no le queda nada más.
2. Por eso su parte interna vive entera en un lado.
3. Se juntan dos portadores. Lo que sale tiene que encajar otra vez en los dos lados, y el otro lado solo ofrece números enteros. *Así que solo salen pesos enteros.* Con coste 1/2, eso obliga a una vibración independiente, que ocupa 1/2.

**¿Y el ejemplo de Astra?** Al juntar dos de sus piezas aparecen pesos 1/6 y 5/3, que no encajan. Solo puede ser un portador si se completa, y entonces resulta ser *cinco vibraciones independientes*. Es decir, cumple la regla.

**Dos lados de 12.** Si un quark toma su giro de un lado, en ese lado caben como mucho 2 portadores. El color tampoco cabe repartido entre los dos lados.

**Una simplificación, de Astra.** En 8 dimensiones basta con saber dónde vive el color. No hace falta situar la fuerza débil.

**La frase, corregida.**

> *Si la gravedad, las fuerzas y los quarks son vibraciones de una misma cuerda cerrada que interactúa poco, y cada lado gira y se empuja punto a punto, entonces un mundo donde la fuerza débil distingue a los quarks de los antiquarks de su misma mano, con tantos quarks como antiquarks zurdos y sin otra materia de color de una sola mano, solo puede tener 4 dimensiones.*

Se mira antes de que actúe el Higgs y quitando las parejas espejo.

**Lo que no dice.** *No explica el 4:* esos datos se midieron en cuatro dimensiones.

**Confianza.** *Demostrado a mano con hipótesis; los números, comprobados por código. Un autor, sin revisar.*

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R14580 a R14588, solo propuestas. Programa: [core_joints.py](../scripts/core_joints.py), un segundo, fracciones exactas. No reclamo novedad.

| Impuesto | Deducido | Contraejemplo que lo tumbaría |
|---|---|---|
| J1 a J4, abajo | R14580 a R14586 | un portador sin masa del lado de 12 cuyo producto dé un peso no entero; o más de 6 portadores en ese lado en D = 8. *Mirado:* SU(2) nivel 10 × Ising. *No buscado en listas de cuerdas.* |

**Hipótesis.**

- **J1.** Interior de energías separadas, normas positivas, un solo vacío.
- **J2.** Espacio plano y uniforme, sin mezcla con el interior.
- **J3.** Giro propio local. En el lado de 12 y D = 8 es so(6) de nivel 1, contenido 3.
- **J4.** Los campos transversales tienen una ley de producto asociativa, y al unir cuerdas del espectro salen cuerdas del espectro, con la misma diferencia de energías entre los dos lados. *Es parte de lo que quiere decir «interactúa»; core-whole no la escribía.*

## 1. El paso que faltaba (punto 2 de Astra)

### 1.1 Lema 1: coste 1/2 y nada al otro lado obliga a un fermión libre (R14580)

**Qué es un portador del lado de 12.** Es un vector sin masa. En D = 8, si el giro lo lleva el lado de 24, su estado es ∂Xᵢ ⊗ χₐ. ∂Xᵢ cuesta 1, todo lo que hay. Luego χₐ es un operador interior de pesos **(0, 1/2)**: 0 en el lado de 24 y 1/2 en el de 12.

**Prueba.**

1. *Un solo lado.* ‖L₋₁χ‖² = 2 × 0 × ‖χ‖² = 0. Con normas positivas, L₋₁χ = 0: χ no depende de la coordenada del lado de 24.
2. *Pesos enteros.* Sea O un campo que sale de χₐ × χ_b. Tiene pesos (0, h). Unimos los dos portadores a un gravitón, ∂X ⊗ ψ, que tiene el interior vacío. Sale una cuerda con h + 1/2 más un entero en el lado de 12, y un entero en el de 24. Las cuerdas del espectro cumplen (energía del 24) − 1 = (energía del 12) − 1/2. Luego **h es entero**.
3. *Un solo polo.* χₐ(z) χ_b(0) = Σ z^(h−1) O(0), con h = 0, 1, 2... El único campo con h = 0 es el vacío, porque es de pesos (0, 0). Queda

       χₐ(z) χ_b(0) = δₐ_b / z + términos sin polo

   en una base real ortonormal. Al cambiar el orden cambia el signo: *son fermiones libres*.
4. *Sitio.* Su energía T_χ = ½ Σ :∂χ χ: es un campo del mismo lado, y lo que queda tiene contenido no negativo. Con N fermiones, **N/2 ≤ contenido interior**. ∎

En D = 8: N ≤ 2 × 3 = 6. El paso 4 es conocido: Goddard y Schwimmer, [Phys. Lett. B 214 (1988) 209](https://inspirehep.net/literature/263290) (solo he abierto el resumen): los campos de peso 1/2 de una teoría *meromorfa* se separan como fermiones libres. *El trabajo aquí es llegar a «meromorfa».*

### 1.2 Las dos sugerencias de Astra (R14581)

| Sugerencia | ¿Correcta? | ¿Cierra sola? |
|---|---|---|
| **A.** Cuatro puntos con polarizaciones i, i, j, j | sí | le falta la localidad; con J4, sí |
| **B.** Basta localidad entre los propios χ | sí, y es lo más económico | lo mismo |

- **A.** En el lado opuesto solo se emparejan índices iguales: 1/z₁₂² × 1/z₃₄² con ∂X, y 1/z₁₂ × 1/z₃₄ con la pareja de espín. *No hay ceros*, así que se puede dividir. Queda una función de una sola coordenada, con polos simples y residuos δ. Con i, i, i, i habría tres sumandos y ceros: elegir i ≠ j es necesario.
- **Lo que Astra pedía justificar.** La localidad de los campos transversales no se supone: es el paso 2, que solo usa la igualdad de niveles. También vale con los vértices vestidos. Todos los portadores llevan el mismo factor fantasma, e^(−φ), y e^(−φ) × e^(−φ) da una potencia entera, z⁻¹. Si el vestido es local, el χ lo es, salvo un signo al intercambiar.
- **Los momentos van aparte.** Su factor es |z|^(…), sin cortes, porque el espacio no se mezcla con el interior.
- **B. ¿Campo, u operador que solo existe tras quitar otro factor?** Con un lado de 24 lo que se quita es ∂X, que es un campo local. Con dos lados de 12 se quita ψ̃ᵢ, el vector de so(6) de nivel 1. *Astra acierta: peso cero en el resto no es lo mismo que quitar el vector.* Pero vector × vector da un solo canal, el vacío, con potencias enteras. Al dividir quedan funciones de una coordenada sin cortes, y esas funciones definen la teoría de los χ. Además T_χ aparece en el canal vacío del otro lado: es un campo de la teoría entera. La cota de sitio no depende de que χ exista suelto.
- **Con proyecciones.** El vacío puede faltar del espectro. No importa: aparece como operador en el producto, y el estado que se comprueba en el paso 2 es el del gravitón, que sí está.

**Cierra la junta: A o B, más el paso 2, bajo J1 a J4.** No hace falta localidad con los campos de espín.

### 1.3 El control de Astra (R14582)

SU(2) de nivel 10 × Ising, pieza j = 2:

| Canal de j = 2 con j = 2 | Peso | ¿Entero? | Coeficiente de cruce |
|---:|---:|---|---:|
| 0 | 0 | sí | 0,268 |
| 1 | **1/6** | **no** | 0,443 |
| 2 | **1/2** | **no** | 0,518 |
| 3 | 1 | sí | 0,518 |
| 4 | **5/3** | **no** | 0,443 |

1. El coeficiente que lleva del canal vacío al canal j es √dⱼ ÷ d₂, y ninguno es cero. Sin ampliar el álgebra, los canales 1/6, 1/2 y 5/3 aparecen siempre.
2. Eso rompe el paso 2. *Queda excluido por la igualdad de niveles, no por el peso.* En la teoría diagonal ordinaria j = 2 tiene pesos (1/2, 1/2): con ∂X gasta 3/2 en el lado de 24 y no es un portador sin masa.
3. Sí existe una versión local. Añadiendo j = 3, de peso 1, j = 2 y j = 5 forman el vector de **cinco fermiones libres**: 5/2 = 5 × 1/2. Comprobado por código hasta el nivel 12 (dimensiones 1, 5, 10, 15, 30, 56, 85, 130...).
4. Con el fermión de Ising son 6, y 6 × 1/2 = 3. *El control, completado, llena justo la cota.*

**Astra tenía razón en que «cuesta 1/2, luego es libre» no era una prueba.** El ejemplo no contradice el resultado.

## 2. Un quark en el lado de 12 deja sitio para 2 portadores (R14583)

**Lema 2.** Si una cuerda sin masa toma espín 1/2 de un lado de 12, ese lado tiene como mucho **10 − D** portadores. En D = 8, dos.

1. En ese lado el gravitón lleva ψᵢ y el portador χₐ. Su producto contiene O = ψᵢ χₐ, de peso 1 y de un solo lado: un campo de la teoría.
2. O actúa sobre cualquier cuerda del espectro sin tocar el otro lado. Por la igualdad de niveles, sus modos son enteros. *Si fueran semienteros, O₋₁/₂ daría un estado de norma positiva con los niveles descuadrados.*
3. Las O junto con el giro propio ψᵢψⱼ forman so(n + N) de nivel 1, con n = D − 2. Un estado que es espinor de so(n) es espinor de so(n + N), y pesa al menos (n + N)/16.
4. Hay 1/2. Luego n + N ≤ 8, o sea N ≤ 10 − D. ∎

*Control:* el toro da exactamente 10 − D portadores de ese lado en cada D, y tiene espín 1/2 sin masa.

Este lema usa la acción sobre cuerdas de espín, así que pide más que B. La sección 3.1 **no lo necesita**.

**Consecuencia para 2.2.1 de core-whole.** El caso «la débil cabe, pero el doblete cuesta 3/16» sobra: con un quark ahí no caben ni los 3 portadores. No hay que suponer que la débil actúa por corrientes sobre los tres fermiones. La cuenta de Astra, 3/16 contra 1/8 con niveles residuales 1 y 2, da lo mismo por otro camino.

## 3. D = 8, caso a caso

### 3.1 Un lado de 24 y uno de 12 (R14584)

1. Los portadores son de dos clases: χₐ ⊗ ∂Xᵢ (pesos (0, 1/2)) y J_b ⊗ ψᵢ (pesos (1, 0)). No hay más: el espinor cuesta 3/8 y el lado de 24 no tiene espín propio que lo complete a vector.
2. *Las dos clases no se mezclan.* La constante que uniría dos de una con uno de la otra es proporcional al valor medio en el vacío de un campo interior de peso positivo, que es cero. Las fuerzas son la suma de las dos partes.
3. El color es simple: está entero en una. En el lado de 12 caben 6 y tiene 8. **Está en el de 24.**
4. El lema 1 con h = 1 da el álgebra de corrientes del color, con nivel k₃ > 0 por norma positiva.
5. Un solo B: el lado de 24 gasta todo en un índice, el de 12 también, y el vacío es único.

### 3.2 Dos lados de 12 (R14585)

Cada lado: contenido interior 3. Portadores:

| Clase | Lado 1 | Lado 2 | Cuántos |
|---|---|---|---|
| g₁ | χ, interior 1/2 | ψ̃ᵢ | N₁ ≤ 6 |
| g₂ | ψᵢ | χ̃, interior 1/2 | N₂ ≤ 6 |
| g′ | espinor, interior 1/8 | espinor, interior 1/8 | por ver |

**La involución.** Girar una vuelta entera solo el espín del lado 1 es una operación local de la cuerda. Vale +1 en g₁ y g₂ y **−1 en g′**. Se conserva en toda interacción, así que es un automorfismo θ de orden dos del álgebra de las fuerzas:

    [g₀, g₀] ⊂ g₀     [g₀, g′] ⊂ g′     [g′, g′] ⊂ g₀     con g₀ = g₁ + g₂

g₁ y g₂ no se mezclan entre sí, por el mismo motivo que en 3.1.

**Caso 1: g′ = 0.** El color está entero en g₁ o en g₂. Tiene 8 y caben 6. *No cabe.*

**Caso 2: g′ ≠ 0.** Un portador de g′ es espinor en los *dos* lados. El lema 2 da N₁ ≤ 2 y N₂ ≤ 2. Un álgebra compacta de dimensión 1 o 2 es abeliana, luego **g₀ es abeliana**. Entonces:

- *Si θ conserva el color,* la parte fija es SU(3), SU(2) × U(1) o SO(3): dimensiones 8, 4 o 3. Ninguna es abeliana. Imposible.
- *Si θ cambia el color por otra copia,* la parte fija contiene la diagonal, otro SU(3). Imposible.

Luego el color no cabe con dos lados de 12. ∎ No he usado el doblete ni el 3/16.

**El caso 4 × 4̄ (R14586).** Bajo SO(6): 4 × 4 = 6 + 10 y 4 × 4̄ = 1 + 15.

- El vector 6 solo sale de 4 × 4 y 4̄ × 4̄: ahí están los portadores de g′.
- El 15 es un campo de dos índices: **puede haber otros B**. *Astra tiene razón:* con dos lados de 12 el argumento del pagador único no se puede usar.
- El orden correcto es: primero se excluye 12 + 12 con las fuerzas, como arriba; después se usa el pagador único, solo en 24 + 12. Así el 15 no molesta. core-whole decía «vale también con dos lados de 12» sin separar esto.

**Dos lados de 24:** no hay quarks.

## 4. El atajo de Astra (R14587)

**Adoptado.** Con equilibrio exacto basta situar el color:

1. Las sumas sin pagar tienen que ser (k₃ tr F₃² + k₂ tr F₂² + …) × (α tr F₃³ + …), con *un* solo B.
2. El término color³ × color² vale b/144, con b = tripletes 3 menos tripletes 3̄, todos zurdos (cada doblete de quark cuenta dos). Aquí se usa tr F⁵ = (5/6) tr F² tr F³. Si b = 0, entonces k₃ α = 0. Como k₃ > 0, **α = 0**.
3. El término color³ × débil² vale N/12, con N dobletes de quark, y tendría que ser k₂ α = 0. Pero ningún antiquark zurdo compensa: N > 0. Contradicción.

*Da igual k₂, su signo y el lado de la débil.*

**Si b no es cero:** b k₂ = 12 N k₃. Ahí sí cuenta el signo de k₂. El quark toma su espín del lado de 12, así que caben 2 portadores (lema 2) y la débil, con 3, está en el de 24: k₂ > 0. Entonces b > 0. **D = 8 sigue fuera si b es cero o negativo,** y solo vuelve con más quarks que antiquarks zurdos.

**Lo que la frase tiene que decir:** H5 («tantos quarks como antiquarks zurdos»), H6 («sin otra materia de color de una sola mano») y H8 («antes del Higgs, sin parejas espejo»). H7, la débil es SU(2), va en el nombre «fuerza débil».

## 5. Texto que sustituye a core-whole

No edito el informe original. Cambios:

- **2.2, punto 1.** «Cuesta 1/2. Luego es un fermión libre» → «Tiene pesos (0, 1/2). Por el lema 1 es un fermión libre».
- **2.2, punto 3.** Se quita. En 24 + 12 no hace falta situar la débil si b = 0; si b < 0, lema 2.
- **2.2, punto 4.** Se cambia por la sección 3.2.
- **2.3, puntos 2 y 3.** «Un solo campo B» → «un solo campo B *en 24 + 12*».
- **2.3, puntos 4 y 5.** Se quita la débil; basta k₃ > 0 y b = 0.
- **3, lo impuesto.** Añadir J4, dentro de «interactúa».
- **La frase y el enunciado de la sección 5:** los de la primera página.

## 6. Astra, punto por punto

| Punto | Respuesta |
|---|---|
| 1. CPT en 6 y 10 | de acuerdo; queda escrito «mano en esa dimensión, débil sin romper, espectro neto» |
| 2. El hueco | **correcto**; cerrado con los pesos (0, 1/2), la igualdad de niveles y A o B |
| 3. 12 + 12 | **correcto**; involución escrita, reparto g₁, g₂, g′; el 15 obliga a cambiar el orden |
| 4. Atajo | **adoptado**; H5, H6 y H8 en la frase |

## 7. Límites

- Un autor. *La prueba es a mano; el programa solo comprueba números.* Es de primer orden en la fuerza de las cuerdas.
- **J4 es lo más débil.** Es la consistencia habitual de la cuerda. No está deducida de «poco». Quien la niegue reabre el hueco.
- El lema 2 usa cuerdas de espín. De él dependen 3.2 (caso 2) y el caso b < 0, no el caso 24 + 12 con b = 0.
- J3 es la hipótesis «local» de siempre (R14467); la estudia core-local.
- No se ha buscado en listas de cuerdas de D = 8. No demuestra que exista una cuerda en D = 4.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14580 | An ordinary force carrier on the side of content 12 has inner weights (0, 1/2); one-sidedness by positive norm, integer weights in its products by level matching against the graviton and a unique vacuum make it a free fermion, so N carriers need N/2 of inner content | symbolic, by hand; the factorisation is known |
| R14581 | Astra's two routes (four points with polarisations i,i,j,j; mutual locality among carriers only) both close the step once level matching supplies the locality of the transverse fields; also with two sides of 12, where the opposite so(6) vector has one channel | symbolic, by hand |
| R14582 | Astra's control SU(2) level 10 times Ising, j = 2, is excluded by its channels of weight 1/6, 1/2 and 5/3; its only local completion adds j = 3 and is five free fermions, which with Ising saturates six | symbolic; characters checked to level 12 |
| R14583 | If a massless string takes spin 1/2 from a side of content 12, that side has at most 10 - D ordinary carriers: two in D = 8, so no non-abelian force | symbolic, by hand, uses R14580 |
| R14584 | In D = 8 with sides 24 and 12 colour lies wholly on the side of 24 with positive level, without placing the weak force and without surface supersymmetry | symbolic, by hand, uses R14580 |
| R14585 | In D = 8 with two sides of 12 colour does not fit: a full turn of one side's own spin is an order-two automorphism whose fixed part is abelian whenever carriers with spin 1/2 on both sides exist | symbolic, by hand, uses R14580, R14583 |
| R14586 | Two sides of 12 can carry further two-forms (4 x 4bar contains 15), so that case must be excluded by the forces before the single two-form argument is used | symbolic |
| R14587 | With exact balance the D = 8 exclusion needs only a non-zero coupling of colour to the single two-form; with imbalance b k2 = 12 N k3, and both levels are positive, so zero or negative b is excluded | symbolic, uses R8221, R14583, R14584 |
| R14588 | VERDICT: the joint of core-whole is closed under J1 to J4; J4 (joining strings of the spectrum gives strings of the spectrum) was used and not written | heuristic; symbolic pieces |

**Correcciones a lo propuesto en core-whole:**

- **R14500:** depende también de R14584, R14585 y R14587; añadir J4, H5, H6 y H8.
- **R14501:** la conclusión se mantiene. La prueba por peso 1/2 se sustituye por R14580, y la del doblete (3/16 contra 1/8) por R14583 y R14585.
- **R14502:** vale solo con lados 24 y 12; con equilibrio exacto no necesita la débil.
- **R14503:** «closed» incluye J4, que hay que decir.
- **R14504 a R14508:** sin cambio.

R14589 a R14599 quedan libres.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*, junta cerrada con hipótesis.

## 9. Siguiente paso

Que Astra ataque **solo el paso 2 del lema 1 y el paso 2 del lema 2**, donde la igualdad de niveles hace el trabajo. Si aguantan, integrar core-whole con estos cambios. No abrir más casos de D = 8.
