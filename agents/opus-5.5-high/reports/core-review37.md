**(J) PUEDE SALIR: LA SECCIÓN 2 DE CORE-BLIND2 CIERRA CON CUATRO ARREGLOS, Y NINGUNO ES UNA SUPOSICIÓN DEL TAMAÑO DE (J). QUEDARÍAN SIETE.** *A mano, un lector del mismo modelo que los autores. Hasta que lo lea Astra, la cuenta oficial sigue en ocho.* **Además, el paso F de core-final tiene una fórmula mal: tal como está, deja pasar medias vueltas. Se arregla en una línea.**

> **Nota del 31 de diciembre de 2026, integración 103.** Registrado como R16670 a R16677. **(J) no sale:** Astra leyó después el camino y faltan piezas (R16802). *Las suposiciones siguen siendo 8.*

- **Eslabón de la ley:** el Lema 2, «cada lado tiene sus Lₙ con un número c». De ahí cuelgan 24, 12, 26 y 10. **Decisión en 4D que cambia:** con cuántas suposiciones se sostiene la base.
- **Impuesto:** filas 4, 5, 7, 9, 11 y 12 de core-final, con (W), (S′) y (O).
- **Deducido:** lo que se pedía a (J) para polinomios de campos; que el número suelto del paso C es cero.
- **Seguir o cerrar:** se cierra esta lectura. *Se sigue* con un pase corto de core-final: los textos están en la sección 7.

# core-review37: lectura hostil del «Lema 2 sin (J)»

## Media página, por pasos

1. **La pregunta.** Un trozo de cuerda, ¿puede guardar una marca que cambie de una cuerda a otra? (J) lo prohibía por decreto. core-blind2 dice que no hace falta: *se deduce.*
2. **La idea.** Una cuerda y un gravitón se unen en un punto. Lejos del punto, el trozo no se entera. Lo que era cero en él sigue siendo cero, al menos en los estados que salen de la unión.
3. **El salto.** Hay que pasar de «esos estados» a «todos». Se consigue sacudiendo la cuerda cerca de la unión: la energía tiene suelo, y entonces sacudir un trozo pequeño alcanza todo el anillo. *Es un teorema conocido, y aquí se cumplen sus condiciones.*
4. **La trampa.** ¿Y si una parte de la cuerda no se une nunca? Esa parte no es nuestro mundo. *Pero hay que decirlo así, por partes.* Un gravitón puede ser mezcla de dos mundos y tirar de los dos. Con las palabras de core-blind2, eso se colaba.
5. **El precio.** La unión no puede crecer demasiado deprisa con la energía. No es un precio nuevo: la prueba que usa (J) pide lo mismo, y no lo decía.
6. **El resultado.** Una suposición menos, si otro modelo está de acuerdo.

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R16670 a R16677, propuestas. Leídos: core-blind2 @ 5ea7c65b, core-final @ 461cbfb6 y 1689204f, core-exists3 @ d7f3afed; de 6215f48f, solo los cambios que tocan (J) y (O). Programa: [core_review37.py](../scripts/core_review37.py), un segundo.*

## 1. La tabla

| Línea | Veredicto | Por qué |
|---|---|---|
| 2.1, V deja pasar los campos del trozo | **se tiene** | fila 12. En la cuerda que sale, la unión toca *dos* puntos del anillo, los extremos del arco del gravitón. El trozo va dentro de un arco |
| 2.2, P conmuta con lo que cae sobre la unión | **se tiene** | solo se mueven campos fuera del cono de I. Nunca se pide que conmuten con V |
| 2.3, extensión analítica | **con arreglo A1** | las variables son n + 1 y todas se extienden; falta decir cuánto crece V |
| 2.4, piezas irreducibles | **con arreglo A2** | «mismo gravitón» no basta: un gravitón puede ser mezcla de dos mundos |
| «sin la frase de la fila 4 sobre la etiqueta» | **falla** | esa frase hace falta, con otras palabras (A2) |
| 2.5, la vuelta con V† | **se tiene, con A3** | V† es el adjunto de la misma V. No usa (R) |
| Cualquier largo, I casi todo el anillo | **se tiene** | sección 3 |
| Campos que anticonmutan, «con un signo» | **con arreglo A4** | no basta si P mezcla pares e impares |
| Usos de (J) en core-final | **sobreviven todos** | sección 4 |
| Paso C de 1689204f, con V local | **se tiene** | V está en la fila 11, *si «densidad» quiere decir campo local*; sección 5 |
| Paso C de core-blind2, sección 4 | **falla como está** | sección 5 |
| Paso F de 1689204f, línea de los enteros | **falla como está; arreglo F1** | sen 2π(h − b) = 0 admite h − b = 1/2 |
| Paso F, «cada pieza es un polinomio» | **se tiene, con F2** | piden funciones de prueba de varios puntos a la vez |
| Camino corto de core-exists3, sección 4 | **no cierra como está** | sección 2, al final |

## 2. Los puntos 3 y 4

**El argumento, entero.** Sea P = 0 en la pieza de la que sale φ, un estado de energía fija. Se toma

> F(x₁, …, xₙ, x) = ⟨P†χ, O₁(x₁) … Oₙ(xₙ) V(x) φ⟩, V(x) φ = (fase) · U(x) V φ.

- *Dónde es cero.* Con todos los puntos fuera del cono de I, P pasa hasta V, y P V φ = V P φ = 0.
- *Dónde es analítica.* U(x₁), U(x₂ − x₁), …, U(x − xₙ) llevan cada uno e^(iHt − iPσ), con H ≥ |P| − const/ℓ. **Las n + 1 variables se extienden al mismo tubo,** también la primera, porque a la izquierda hay un vector fijo. El suelo negativo solo da un factor.
- *Conclusión.* Una función así, con valor de borde cero en un abierto real, es cero. Vale para los xᵢ en todo el anillo. Como P† está definido en un conjunto denso, P = 0 en el espacio que los campos del anillo generan desde V(f) φ. ∎

**La fuente.** [math-ph/0202003](https://arxiv.org/abs/math-ph/0202003), Proposición 5.3 y Teorema 5.4, *leídos*. Vale en toda superficie analítica, también un cilindro, y no solo para la calma: la observación tras el Teorema 5.2 incluye los estados analíticos en la energía. La observación 5.7 dice que *no usa conmutación*, así que admite fermiones. *No cubre letra por letra nuestro caso:* allí se parte de un estado de la teoría, y aquí de V φ. La prueba es la misma, con V como un campo más.

**A1, el crecimiento.** *«Menos que toda exponencial» no basta.* Para repartir V en un tiempo corto hace falta una función que sea cero fuera de él. La transformada de una función así no puede caer como e^(−E/ln E). **Palabras que sí bastan:** *la norma de la parte de V φ con energía menor que E crece como mucho como una potencia de E.* En M50-26 ocurre (core-exists3, R16653).
- *¿Sale de la lista?* De (O), no: habla de cuerdas cortas y niveles fijos. De la fila 9, tampoco: no mira el crecimiento.
- *¿Es una petición nueva?* **No respecto a core-final.** La fila 12 dice «operador local que conmuta lejos del punto». V en un instante exacto no da un vector, así que esa frase ya necesita repartirla en un tiempo corto. Y el paso A con (J) habla de «el cierre de su imagen»: sin vectores no hay imagen.
- *Cómo contarla.* Es decir entera la fila 12. **Quien prefiera contarla aparte debe sumarla también a la versión con (J).** La diferencia entre las dos es uno, en ambos casos.

**A2, qué es «nuestro mundo».** El contraejemplo a las palabras de core-blind2:

> dos mundos sumados, A con c y B con c′, y el gravitón g = (g_A + g_B)/√2.

g es un estado sin masa y tira de cuerdas de A y de B. Cumple las filas, salvo la frase de la etiqueta. «El mismo gravitón obliga a igual etiqueta» es falso ahí, porque g no está en una pieza irreducible. *El arreglo es hablar de piezas, no de estados.*
- Cada anillo se parte en piezas irreducibles bajo sus campos: hay finitos estados bajo cada energía (4, L1).
- Dos piezas están unidas si alguna unión entre ellas no es nula. **Nuestro mundo = las piezas unidas, paso a paso, a la de nuestro quark.**
- En cada unión no nula, las tres piezas tienen el mismo núcleo. Luego todo el mundo tiene uno solo. ∎

*No es una frase nueva:* sustituye a «si llevan una etiqueta clásica, tomamos el valor de nuestro quark», que (J) también necesita («once the label of our world is fixed»).

**¿Hay una pieza de nuestro mundo a la que V no llegue? No, por definición; y la definición no esconde nada:**

| Caso | Qué pasa |
|---|---|
| varios gravitones | si comparten una cuerda, comparten núcleo. Si no comparten nada, son mundos distintos |
| cuerdas que ningún gravitón une | fuera. L10, 4.1 y F2 las usan, y no usan el Lema 2 |
| niveles con copias | r = r₁ + r₂, con r₂ en una pieza sin unir: r₂ es otro mundo. *Con (J) pasa lo mismo* |
| unida solo por la curvatura | dentro: V ≠ 0 basta. Entonces el número de tirón Φ_a es el mismo que en las demás y no es cero: *tales cuerdas no existen en nuestro mundo* (con L4) |
| gluones y W | dentro, aunque no se mire el gravitón: su unión con el quark no es nula |

**¿Usa (T)?** No su parte nueva. «Un gravitón tira» es un vértice de un choque (fila 2). Que ese vértice sea una unión de la fila 12 es la dirección que ya se usaba. (T) añade la contraria, que toda unión se ve, y aquí no hace falta.

**El camino corto de core-exists3.** Parte cada campo en cerca y lejos, y pasa lo de lejos a la derecha. *Es correcto para campos en un instante.* Con campos repartidos en un tiempo fijo, hay puntos que ni quedan fuera del cono de I ni fuera del cono de los campos ya puestos: ahí no conmuta nada. Haría falta que lo que ocurre en un instante genere lo demás, y eso no está en la lista. **El camino analítico no tiene ese hueco. Me quedo con él.**

## 3. La vuelta, los largos y los fermiones

**A3, V†.** Es el adjunto de V como operador, no «la separación». (R) solo haría falta para decir que ese adjunto es una separación física, y nadie lo dice aquí. *No hay círculo.* Dos precisiones:
- P = 0 da P† = 0, y P†V†χ = V†P†χ = 0. Se mueven los campos O†, sobre *dos* anillos a la vez: la energía es la suma y el empujón es común. La extensión es la misma. A1 se pide en las tres patas.
- La familia tiene que contener los adjuntos. Con densidades solas es inmediato. Con campos de unión es la frase nueva de (O) en 1689204f, que cita (R). *Ese es el único sitio donde entra (R), y la versión con (J) también lo necesita.*

**Todos los largos.** Se quiere comparar r con largo L₁ y con largo L₂, ambos mayores que I. Se elige un gravitón de largo ε, *entre |I| y el menor de los dos*. Siempre lo hay, aunque I sea casi todo el anillo. Se pone I dentro del arco del gravitón: núcleo de r en L₁ = núcleo de g en ε = núcleo de r en L₂. Queda sitio fuera de I, porque el borde del arco no toca I.
*¿Es V no nula en ese largo?* Sí. Por L3 el vértice es (e·p)²G más términos con menos potencias de e·p. A cada largo se elige p con e·p grande, y no es cero.

**A4, fermiones.** *Con un signo* vale si P es par o impar. Si P = P₀ + P₁, mover un campo impar da P₀ − P₁, que no se sabe que sea cero. **Arreglo:** pedirlo para cada parte por separado. *No nos afecta:* por (O), los campos de la familia conmutan. En el lado de 12, el fermión suelto no está en la lista.

## 4. Los demás usos de (J) en core-final

| Sitio | Qué usa | Sin (J) |
|---|---|---|
| L2 A | núcleo igual en todas las cuerdas | sección 2 |
| L2 B, C | «O no nulo en 𝒜(I)» tiene sentido sin decir en qué cuerda | igual, por A |
| L2 D, E, F | un campo constante es un número (c, y peso (0, 0)) | constante en el anillo; en una pieza irreducible es un número (Schur, niveles finitos); V da el mismo en todo el mundo |
| L4, N y Φ_a; 4.3, paso 4 | un número por gravitón y por mundo | igual que la línea anterior. El argumento de los tres gravitones no cambia |
| 4.3, paso 3 | interiores de peso 0, etiqueta μ | no usa (J) |
| Corchetes de L2, Teorema 1, tabla y «cómo se agrupan» de la sección 5 | la cita | se borra; el paquete «la superficie se porta bien» queda en tres |
| core-onecut 3.4; core-exists3, sección 4 | (J) como algo que se comprueba | siguen valiendo; dejan de hacer falta |

*(J) dice más que lo que se deduce.* Lo deducido vale para polinomios. No prohíbe una marca que solo aparezca como límite. **El Lema 2 no usa límites:** he repasado B a G. *Con una condición, F2:* «polinomio» debe admitir una función de prueba de varios puntos, ∫f(x₁, …, xₙ) O(x₁)…O(xₙ). Los campos O_l de un conmutador y las piezas de peso h se sacan así. El argumento de la sección 2 los cubre.

## 5. Los pasos C y F

**C de 1689204f: se tiene.** Rehecho a mano y por programa (partes 1a a 1c).
- La conservación da k − h = ∂ₜVᵗ + ∂_σV^σ, y el cambio de densidades da k = h sin tocar las dos leyes. Con f y r²f cuadráticas queda f = A, y A = 0.
- **¿Está V local en la fila 11? Sí, con una lectura.** «El estiramiento es suma de densidades locales» ya pide una densidad d(σ). Si d está hecha de campos locales con coeficientes en t y σ, la forma t·h − σ·g + V se deduce: trasladar cambia el estiramiento en un múltiplo de P, y lo que sobra es una derivada, que se quita. *Usa que una densidad local de suma cero es la derivada de una local; el artículo citado también.* **No es una petición nueva, pero tiene contenido:** «hay simetría al estirar», sin densidad, sería menos. V debe estar en la familia 𝒜(I), porque B se aplica a las densidades cambiadas.
- **Un número que sobra.** El texto deja «un número entre ℓ, que va en a». *Es cero.* La suma sobre el anillo de una pieza de peso w va como ℓ^(1−w); la energía va como 1/ℓ (fila 9); solo cabe w = 2. Conviene decirlo: si no, ese número podría cambiar de una pieza a otra, y a con él. Cuadra con R16461.

**C de core-blind2, sección 4: no cierra.** Dos motivos.
1. Pide pesos izquierdo y derecho antes de tener T y T̄. (W) da un solo peso. *De acuerdo con core-final.*
2. «El valor medio del conmutador tiene pesos (4, 0), porque solo los números tienen valor medio». Un conmutador de dos puntos no es un campo en un punto: es un operador repartido en el cono, y su media no se lee por pesos sin un desarrollo a corta distancia, que no está en la lista. El término que quiere quitar, x₋⁻³x₊⁻¹, da justo un conmutador que no existe a tiempo igual. **R16634 no queda probada,** y no hace falta.

**F de 1689204f: la línea de los enteros.** Dice ∫dμ(h) ρ^(2h) sen 2π(h − b) = 0. *Con h − b = 1/2 el seno también es cero.* Lo correcto (parte 2a):

> ⟨K(0)K†(x)⟩ y ⟨K†(x)K(0)⟩ tienen medidas positivas μ′ y μ, y fuera del cono μ′(h) = e^(2πi(h−b)) μ(h). Las dos son positivas: **e^(2πi(h−b)) = 1**, y h − b es entero.

Con 1/2 sale −1, que es anticonmutar. *Lo que excluye las medias vueltas es la norma positiva junto con (O), no el seno.*
Y un segundo descuido: ⟨K†K⟩ *no es* una suma de términos diagonales con dμ ≥ 0. Para K = ∂_σA hay un término cruzado x₋^(−2h−1)x₊^(−2b−1) (parte 2b). **F1:** mover K y K† por separado con el estiramiento izquierdo; siguen siendo locales y conmutan. Así cada par (h, h′) se aísla, y los diagonales sí son positivos. *Que ese estiramiento sea diagonal, sin logaritmos, ya estaba en el texto y no lo he rehecho.*

## 6. Intentos de romper el Lema 2 sin (J)

| Superficie | Qué pasa |
|---|---|
| dos mundos sumados, con gravitón mezcla | rompe «un solo c» **si no se dice A2**. Con A2, cada mundo cumple el lema |
| un campo K que es cero en el gravitón y no en r | K sería cero en todo lo que sale de V, luego en la pieza de r. Imposible |
| una marca que solo aparece como límite de polinomios | posible en principio; el lema no la ve ni la necesita. No tengo ejemplo |
| unión que crece como e^(E/ln E) | la sección 2 no la cubre. *El paso A con (J), tampoco* |

**No encuentro una superficie que cumpla lo demás, falle (J) y rompa el lema.** No es una prueba de que no la haya.

## 7. Textos para core-final

1. **Fila 4, última frase:** "*Our world* = the irreducible pieces of strings linked, joining by joining, to that of our quark. A piece is irreducible under the local fields of its ring; two pieces are linked if some joining between them is not zero."
2. **Fila 12, en lugar de (J):** "Spread over a short time, the joining is an operator: below an energy E, the norm of the state it makes grows at most as a power of E, in each of its three legs."
3. **L2 A:** el argumento de la sección 2, con la elección del gravitón de la sección 3 y "polynomial, with a test function of all its points".
4. **L2 C:** "On a ring they leave nothing: a piece of weight w goes as ℓ^(1−w), and the energy as 1/ℓ."
5. **L2 F:** la fórmula de la sección 5, en lugar de la del seno, y F1.

## 8. La cuenta

| | Con (J) | Sin (J) |
|---|---:|---:|
| Suposiciones con nombre | 8 | **7** |
| Total de piezas y frases | 30 | **29** |
| Si se cuenta aparte el crecimiento de la unión | 31 | 30 |

**¿Es un cambio de (J) por otra frase igual de grande? No.** Entran dos redacciones. La del crecimiento ya la necesitaba la prueba con (J). La del mundo sustituye a la de la etiqueta. *Mi recomendación: quitar (J) del cuerpo solo cuando Astra lea la sección 2; hasta entonces, ocho.*

## 9. Límites

- Mismo modelo que los autores. Conocía el resultado y las dudas antes de leer. *No es una lectura de fuera.*
- Todo a mano, salvo el álgebra de C y las fases de F. Dominios al nivel de un texto de física: supongo, como el autor, que los productos de campos actúan sobre V(f) φ.
- *El punto más débil:* A1 en las tres patas. En M50-26 se ha visto para el estado que crea la unión; al abrir una cuerda en dos no lo ha comprobado nadie.
- No he juzgado si (W), (S′), (O) o (R) son ciertas, ni el paso F entero, ni el cambio de (O) de 6215f48f.
- Ejecutado: el programa y `ruff` sobre él. Ni pytest ni Lean.

## 10. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R16670 | Assumption (J) is not needed in Lemma 2 of core-final: section 2 of core-blind2 closes with four repairs (growth of the joining, world defined by irreducible pieces, adjoints and three legs, parity of the polynomial); named assumptions would go from 8 to 7 | symbolic, by hand; one reader of the authors' model; waits for another model; builds on R16631 |
| R16671 | The joining must grow at most as a power of the energy; "less than any exponential" is not enough to spread it over a short time; step A with (J) needs the same, so it is not a new demand of the proof without (J) | symbolic, by hand; amends R16631 |
| R16672 | "Joined to the same graviton" does not fix one label: a graviton that is a mixture of two summed worlds pulls both; the world must be a linked set of irreducible pieces, which replaces the clause on the label in row 4 | symbolic, by hand; amends R16632 |
| R16673 | The way back uses the operator adjoint of the joining, not (R), and holds for every length, by a graviton longer than the piece and shorter than the ring | symbolic, by hand |
| R16674 | Step C of core-final at 1689204f holds; the local field V is contained in row 11 if the density of the stretch is built from local fields; the number over the length that it leaves is zero | symbolic; algebra by program; amends R16481 |
| R16675 | Section 4 of core-blind2 does not close: it assumes separate left and right weights and reads a two-point commutator as a local field; R16634 is not proved | symbolic, by hand; challenges R16633, R16634 |
| R16676 | Step F of core-final at 1689204f: the condition sin 2 pi (h - b) = 0 admits half-integers; the right one is exp(2 pi i (h - b)) = 1, from two positive measures; cross terms between weights are removed by moving K and its adjoint apart with the left stretch | symbolic, by hand; phases by program; amends R16482 |
| R16677 | The route without analytic functions sketched in core-exists3 works for fields at one instant, not for fields spread in time, unless one instant generates the rest | symbolic, by hand |

**Dependencias:** R16670 de R16671 a R16673, R16483 y R16631; R16674 de R16481; R16676 de R16482. Libres: R16678 a R16689.

**Mapa:** ninguna cuerda cambia de estado.

## 11. Siguiente paso

Los cinco textos de la sección 7 en core-final, con (J) aún en la lista. *Pregunta exacta para Astra:* ¿es el crecimiento de V, en las tres patas, parte de «operador local» en la fila 12, y basta con «piezas unidas a la de nuestro quark» para que el argumento de la sección 2 llegue a todo?
