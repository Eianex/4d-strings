**(T) SON DOS FRASES. «Lo que puede unirse se nota» SÍ SE DEDUCE. «Los choques están hechos de las uniones» NO: hay un ejemplo que cumple todas las filas citadas, sin ella, y tiene D = 30. La cuenta no baja: 30.** **(S′) sí se puede acortar: el Lema 2 aguanta con campos sueltos y productos de dos, con un arreglo en F, línea 3. Ese arreglo también le hace falta a core-final.** *A mano, con controles exactos por programa. Un lector del mismo modelo que los autores.*

> **Nota del 31 de diciembre de 2026, integración 103.** Registrado como R16778 a R16784. **Dos correcciones.** (1) El ejemplo de D = 30 rompe la fila 11, y no vale para la lista entera (R16872); que (T2) no se deduce descansa en otro, R16873. (2) En la sección 4, «el cambio de c con λ no engaña a la ley» no es cierto tal cual: el lema 7 no llevaba el término cruzado, y sus cuentas solo valen para un reparto elegido (R16809, R16870, R16888).

- **Eslabón de la ley:** dos premisas de 26 → 10 → 4: (T), y (S′) en el Lema 2, paso B. **Decisión en 4D que cambia:** con qué palabras se pide el puente entre la superficie y los choques, y qué cae sin él.
- **Impuesto:** las filas y suposiciones de core-final @ 6215f48f, con sus palabras; (S″) de core-tremor @ 82d685ab.
- **Deducido:** que una unión no nula se ve; que el Lema 10 y 4.1 no necesitan que el vértice sea la unión; que los pasos B a G no usan productos de tres.
- **Seguir o cerrar:** se cierra. *Sigue solo un pase de texto de core-final (sección 6).*

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R16778 a R16784, propuestas. No reclamo novedad. Programa: [core_seen.py](../scripts/core_seen.py), un segundo.*

## Veredictos

| Línea | Veredicto |
|---|---|
| «Lo que puede unirse, se nota en algún choque» | **se deduce**, de las otras dos mitades de (T), las filas 2, 4, 5 y (R) |
| «En cada polo entra toda cuerda de esa masa, con el mismo vértice en todos los choques» (T1) | es la fila 2 dicha entera. *Tiene contenido* |
| «Ese vértice es la unión de la fila 12» (T2) | **no se deduce.** Es lo irreducible |
| «Sin (T) cae también "4, 8, 12, …"» (core-final, sección 8) | **corregir:** eso cae sin T1. Sin T2 caen 24, 12, 26, 10 y «no 8» |
| core-tremor, B, C, D, E, G | **se tienen** |
| core-tremor, F, línea 1 | **se tiene.** Era la más atacable |
| F, línea 2 | **se tiene**, si la familia contiene los adjuntos |
| F, línea 3 | **con arreglo.** Las tallas de un lado no tienen por qué ser reales |

## Media página, por pasos

1. **Dos libros.** La prueba lleva dos. En uno, la cuerda es un anillo que tiembla, y dos anillos se unen en un punto. En el otro, unas partículas chocan y salen otras.
2. **Quién los une.** La relatividad está escrita en el segundo libro: *los choques* se ven igual desde cualquier nave. El 24 se lee en el primero, en cómo tiembla el anillo.
3. **La pregunta.** ¿Dice alguna condición que los choques están hechos de esas uniones? *No.* Se daba por supuesto.
4. **El ejemplo.** Se toma un mundo de 30 dimensiones donde chocan gravitones, y nada más. Al lado se pone una cuerda con 28 direcciones para temblar. Cada libro está bien por separado. Pero la cuerda es un adorno: *ningún choque sabe que existe.* Y el 26 se ha perdido.
5. **Lo que sí se gana.** Si los choques están hechos de las uniones, ninguna se esconde. Se junta con ella misma, vista al revés: dos cuerdas se unen y luego se vuelven a separar. Sale un número al cuadrado, y un cuadrado que no es cero se ve.
6. **La otra pregunta.** Al alargar la cuerda, ¿hay que vigilar todas las combinaciones de temblores? No: basta cada temblor suelto y las parejas. *Es la misma suposición con menos casos.*

## 1. Qué necesita cada uso

T1 = una sola tabla de vértices, completa en cada polo. T2 = la tabla es la de las uniones.

| Uso | T1 | T2 | ¿Lo cita core-final? |
|---|---|---|---|
| L2 A: el gravitón tira, luego V ≠ 0 | – | **sí** | **no** |
| L4 y L6: L3 se aplica a los elementos de V | – | **sí** | **no** |
| 4.2: el gluón corto lee (e·p)Q^a | – | **sí** | **no** |
| Regla blanda, con sus G_i como primeros acoplos | sí | no | (T) |
| L5, pasos 2 a 4: nuestro gravitón entra con la N de L4 | sí | **sí** | (T) en el 4 |
| L10, pasos 2 a 7; 4.1 | sí | **no** | (T) |
| 4.3, pasos 3 y 4: Φ_a de L4 contra el vértice g_abc | sí | **sí** | (T) |
| Lema R de core-back, para los vértices | sí | no | – |
| Lema R, para que valga de las uniones | sí | sí | – |

- **L10 y 4.1 no miran la superficie.** Sus corchetes citan las filas 2, 4, 5, 8 y 9, nunca la 11 ni la 12. «Vértice» es ahí el de la fila 2. Luego «4, 8, 12, …» se queda sin T2.
- **T2 se usa en más sitios de los contados:** L2 A, L4, L6 y 4.2 no la citan. L3 habla de choques, y L4 la aplica a uniones.
- *L5, paso 4, no necesita que entre toda cuerda sin masa.* Le basta que nuestro gravitón entre con N. Una que no entre no estorba.

## 2. «Se nota» se deduce

> **Lema (visto) [2 con T1, 4, 5 con (R), 9].** *Si un vértice V(ab → c) no es cero en vuelo, el choque ab → ab tiene un polo en la masa de c con residuo no nulo.*

1. Se toma P = p_a + p_b real, con P² = −M_c². p_a puede ser complejo. Las ternas no colineales con esas masas son una sola órbita del Spin complejo (en D = 4 con tres masas cero, una por rama). *Luego V no es cero en una con P real.*
2. A la salida se ponen los momentos conjugados. Suman P* = P. Por (R), el vértice de vuelta es V†.
3. Por T1 entran todas las cuerdas de masa M_c. El residuo es Σ_c |V(ab → c)|², con norma definida (5): no es cero.
4. El residuo es analítico en los momentos de fuera, a P fijo. Si no es cero en un punto, no lo es en general. ∎

*En D = 4, con tres masas cero:* la ida va en una rama y la vuelta en la otra. Solo se anulan los invariantes del polo, como en L10.

**No hay círculo:** no usa L4, L5 ni L10. *Tampoco hace falta el gravitón.*

**Sin (R),** que es lo que necesita core-back para cambiar (R) por (R0), sirve el gravitón del encargo:
1. Si una pata es de nuestro mundo, se le pega un gravitón blando de los que tiran: U = N(e·p)²(1 + O(t)), por L4 y T2. *Es invertible para casi todo q.* Ningún vector se escapa: L4 da la identidad en giros y copias.
2. El choque a₁ h₁ b₁ h₂ → c₁ h₃ tiene momentos reales con dos o más a cada lado. Su residuo triple es U_c V(ab → c)(U_a ⊗ U_b). Con las tres U invertibles, no es cero si V no lo es.
3. En D = 4, sin masa, se elige la mano del gravitón que deja la rama contraria a la de V.
4. Si solo tira de una pata, basta que cada una de las otras pueda ir fuera y el gravitón rebote en esa: a₁ h b → h′ c.

*Condicional a (P), (O) y T2, como L4. No usa (R) ni L5.* Si no tira de ninguna pata, solo queda el lema de arriba, con (R).

**Uniones que son cero en vuelo y no fuera.** Ningún choque las ve. No son un contraejemplo útil, pero «no nula» debe decir **«no nula en vuelo»**. Con «uniones» a secas, (T) es demasiado fuerte. L4 y L6 ya tratan aparte los campos no vistos.

## 3. «Es la unión» no se deduce

**Ejemplo 1: rompe T2, y con ella el Teorema 1 y el tope 26.** Cumple las filas del Teorema 1 como están escritas; *las comprobaciones, a mano.*

| Libro | Contenido | Filas |
|---|---|---|
| Choques, D = 30 | los de la gravedad con B y dilatón, a orden más bajo. Las cuerdas pesadas no chocan | 2: polos simples, solo en masa cero, que es de la lista. 7, 9, (R): sí |
| Superficie | 28 posiciones libres por lado, coste a = 1. Su primer nivel son esos mismos campos sin masa | 1, 3, 4, 5, 11, (W), (S′), (J): sí, son campos libres |
| Unión | la de siempre: tres anillos que casan en un punto | 12 y (O): sí. Pasar de 24 a 28 direcciones solo cambia un número común, función de los largos, que las filas no fijan |

El gravitón corto da N(e·p)² en los dos libros. **Pero los giros de la cuerda pesada no cierran:** en L7, con contenido 28 y coste 1, sobra −(n² − 1)/3 por vibración. Programa: n = 2, sale −3 y se pide −2; n = 3, sale −20/3 y se pide −4. Con 24 y 1 cuadra. *La fila 9 no protesta, porque solo habla de choques.*

*No lleva quark, gluones ni W (fila 8): el Teorema 1 y el tope 26 no los citan.* No he construido uno con ellos.

**Ejemplo 2: rompe solo «todas».** Una cuerda c y una copia suya c̃. Las uniones hacen las dos; los choques solo conocen c. Es el mismo operador local por una matriz en las copias. *Quitar c̃ de la lista no siempre sale gratis:* si un campo de unión lleva c a c̃, sin ella K y K† pueden dejar de conmutar.

**Significado físico.** Sin T2, la superficie podría ser un adorno: tiembla, se une y cumple sus reglas, y las partículas chocan por su cuenta. *T2 dice que lo que choca son esas cuerdas.* Es el único sitio donde la relatividad de los choques llega a la superficie.

**La parte irreducible, en diez palabras:**

> *The vertices of collisions are the joinings, whole and all.*

«Whole»: con todos sus elementos en vuelo. «All»: con todas las copias.

**¿Es parte de la fila 2?** Se puede escribir allí. *Es lo que cualquiera entiende por «primer término de la serie en la fuerza de unirse».* Pero la fila 2 no lo dice y el ejemplo 1 lo aprovecha. **Eso es moverla, no quitarla.**

**La cuenta.** 30, igual, con (T) = T1 y T2 en una frase. *Quien cuente T1 y T2 por separado tiene 31.* Se retira de (T) la parte «se nota», que ya no se pide.

## 4. Parte B: el Lema 2 con la (S′) corta

(S″): cada campo local ni crece ni se apaga; cada producto de dos no crece.

| Paso | Cómo lo he atacado | Resultado |
|---|---|---|
| **B, convergencia** | Solo hay topes de dos campos. Para cada campo A, f → sup ‖A(f)Ω_ℓ‖ es finita, luego continua (Banach–Steinhaus). Las funciones de dos campos son equicontinuas. La diagonal pide una familia numerable; se necesita la que generan las densidades, K y K† | se tiene |
| **B, energía** | H ≥ \|P\| se lee probando con funciones de frecuencia fuera del cono. Al trasladar, ‖A(f)Ω_ℓ‖ no cambia, porque la calma tiene H y P definidos. La cola tiene tope: *la convergencia dominada sobrevive* | se tiene |
| **B, estirar** | La media en ln ℓ cambia en 2·tope·ln λ/R → 0. Hace falta solo el tope | se tiene |
| **B, normas** | El espacio es el de *un* campo sobre la calma. Sumas de campos: positivas en el límite | se tiene. Ya no hay un estado completo, y nadie lo usa |
| **C** (con V local, 6215f48f) | ρ_h, ρ_g, ρ_j y las medias de los conmutadores son de dos campos. (∂ₜh + ∂_σg)\|0⟩ = 0 es de un campo suelto | se tiene. *Ya no hace falta el arreglo de core-blind2, que core-review37 da por no cerrado* |
| **D, E** | Cada O_l es un campo local, con talla ≥ 0 por D. Que H y P muevan T es del álgebra | se tienen |
| **F, 1** | Ver abajo | se tiene |
| **F, 2** | ω([X, K†K′]) pide tope para K†K′ y para su adjunto K′†K. Los dos son productos de dos. El conmutador da y·∂₋K más D_T K, campos locales | se tiene, con K† en la familia (cláusula de (O)) |
| **F, 3** | Ver abajo | **con arreglo** |
| **G** | Álgebra; ninguna media | se tiene |

**F, línea 1, rehecha.** Con f = x χ(ln|x|/L), la norma es (c/24π)∫k³|f̂|². Depende solo de cómo varía f′, que va de 1 a 0 a lo largo de L pasos de ln|x|: da const·c/L. *Programa:* L × (la integral doble) = 30,4; 28,8; 28,3; 28,2 para L = 5, 10, 20, 40. Tiende a una constante. En el anillo se suma algo del orden de h₀(e^(2L)/ℓ)², con h₀ la talla de la calma, y se va con ℓ → ∞ a L fijo. La media de T sola no aparece porque f es impar. **Se tiene, en ese orden de límites.**

**¿Dónde entran productos de tres o más?** T con K†K′ es de tres, y *no se le pide tope:* se parte en ‖XΩ‖ y ‖K†K′Ω‖. Fuera del Lema 2 he mirado L4, L6, el Teorema 2 y 4.2: sus productos, :TC: y el de Sugawara, se leen por modos en el anillo. *Ninguno usa la recta.*

**F, línea 3: el fallo.** core-tremor toma tallas (h, b) separadas, que (W) ya no da. core-final las saca con T y supone que son reales. **No siempre lo son.**

> Ejemplo exacto: una posición en un círculo, con cuerdas que llevan momento y ninguna que dé vueltas. T′ = T + λ∂j a la izquierda, y con −λ a la derecha. T′ también es local, de un solo sentido, con L′ₙ† = L′₋ₙ, y cierra Virasoro con c′ = 1 + 12λ². El campo e^(ib·X) tiene tallas b²/2 + iλb y b²/2 − iλb.

- La suma es real, como pide (W). Cada una por separado, no.
- Las normas van con b²/2, sin λ (programa, niveles 0 a 5). *Así, «D_T − h» no mata la pieza, y el producto ∏(D_T − hⱼ) de core-final no separa.*
- *De dónde sale:* el campo V de la fila 11 no es único. Se le puede sumar la corriente j. Con T′, la calma no está quieta bajo ∫x²T′. **core-weigh 3.4, punto 2, dice que siempre lo está: no vale para toda elección de V.**

**El arreglo, sin productos nuevos.** Sea 𝒱 la familia que da D_T al actuar una y otra vez sobre K. *Se pide que sea finita.*
1. Líneas 1 y 2 dan, para A y B de 𝒱: x₋∂₋⟨A†B⟩ + ⟨(D_T A)†B⟩ + ⟨A†D_T B⟩ = 0.
2. *Sin logaritmos.* Si D_T = z + N en un bloque y m es la última potencia con N^m ≠ 0, m ≥ 1, entonces ‖N^m A‖² = ±⟨A†N^(2m)A⟩ = 0. Luego N = 0. Cada pieza es un polinomio en D_T aplicado a K: *un campo local.*
3. Pieza con valor h + iμ: ⟨K†K⟩ = x₋^(−2h)x₊^(−2b), con h y b las partes reales. La norma da h, b ≥ 0.
4. K y K† conmutan a los dos lados del cono: e^(2πi(h−b)) = 1. h − b es entero. *(La fórmula es de core-review37.)*
5. Si b = 0, ∂₊K se apaga, luego es cero. K vive en un lado, su talla derecha es 0 *exacta*, y μ = 0 porque la suma es real. Igual al revés.

**Lo que la ley usa queda en pie:** un campo (h, 0) vive en un lado; uno (0, 0) es un número; lista finita. Solo un campo con h y b no nulas puede llevar μ. E1 a E3 piden allí h y b distintos de 0, y eso se mantiene. *El cambio de c con λ no engaña a la ley:* L6 y L7 ya llevan ese término, la corriente U de nivel κ, y L8 da κ = 0.

**«𝒱 finita» no es de (S″):** core-final la usa callada, con cualquier (S′). Cabe en la «suma finita de campos» de (O), pero hay que decirlo. *Quien cuente cláusulas tiene una más.* No sé deducirla.

**Veredicto de la parte B: (S′) se encoge a (S″).** Una suposición, con menos casos. Cuenta igual.

## 5. Límites

- Mismo modelo que los autores, y conocía sus dudas. Dominios al nivel de un texto de física.
- El ejemplo 1 está hecho a mano. El programa solo comprueba que sus giros no cierran. *Lo más débil:* que (O) valga con 28 direcciones; se apoya en que la forma de la unión es la misma para cada dirección, y en que un factor común en los largos es libre.
- En el ejemplo de tallas complejas el programa comprueba la talla con n = 1 y 2 y las normas; el cierre de Virasoro y L′ₙ† = L′₋ₙ son los de core_tremor.py, con λ real. La versión sin vueltas no la he construido con todas sus uniones.
- T1 la doy por contenido de la fila 2 *por lectura*: «vértice» quiere decir el mismo en todos los choques, dentro o fuera.
- No he leído (W) ni (O) por su cuenta: es de core-review38. No he editado core-final ni core-law.
- Ejecutado: el programa y `ruff` sobre él. Ni pytest ni Lean.

## 6. Textos para core-final

1. **Fila 2, (T):** "*(T) The vertices of collisions are the joinings of row 12, whole and all: one table, the same in every collision, inside or outside; at each pole every string of that mass enters, copies included.*" Fuera «What can join is seen»: pasa a ser el lema de la sección 2, con «in flight».
2. **Corchetes:** añadir (T) en L2 A, L4, L6 y 4.2. En L10 y 4.1, «only the first half of (T): one table, complete».
3. **Sección 8:** sin la segunda mitad caen 24, 12, 26, 10 y «no 8»; sin la primera, también «4, 8, 12, …».
4. **(S′):** (S″), y en L2 F las líneas 1 y 2 de core-tremor más los cinco puntos de arriba. En (O): "*the family that the one-sided stretch makes from each C_w is finite*".
5. **core-weigh 3.4, si se adopta:** decir qué V se elige, o quitar «mata la calma».

## 7. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R16778 | (T) of core-final is two sentences: one complete table of vertices, the same in every collision (T1), and that this table is the joinings of row 12 (T2); Lemma 10 and 4.1 use only T1, while Lemmas 2 A, 4, 5, 6, 4.2 and 4.3 use T2, four of them without citing it | symbolic, by reading; amends R16484 |
| R16779 | Given T1, positive norms and (R), every joining that is not zero in flight is seen: the residue of ab → ab at the mass of c is a sum of squares at real total momentum; no Lemma 4, 5 or 10 is used | symbolic, by hand; one author, unread |
| R16780 | Without (R), a joining with a leg that our graviton pulls is seen after dressing that leg with a soft graviton, whose vertex is an invertible matrix at generic momentum | symbolic, by hand; conditional on (P), (O), T2; builds on R16611 |
| R16781 | T2 does not follow from the rows of Theorem 1: lowest-order gravity in D = 30 beside a surface with 28 free positions and cost 1 obeys them as worded, with D above 26 and content not 24 times the cost | heuristic, by hand; failure of closure exact in core_seen.py; no quark, gluon or W in it |
| R16782 | Lemma 2 stands with (S') asked only of local fields and, for growth, of products of two; dominated convergence and the diagonal limit survive with two-point bounds; the cut stretch has norm squared of order c/L | symbolic, by hand; numerical control in core_seen.py; reads R16691; one reader of the authors' model |
| R16783 | The left and right weights read with T in step F need not be real: T + lambda dj, with opposite signs on the two sides, is an equally good pair of currents and gives b²/2 ± i lambda b; the statement that the calm state is still under the integral of x² T fails for that choice | symbolic; weight exact in core_seen.py; amends R16482, challenges point 2 of section 3.4 of core-weigh (R16713) |
| R16784 | Step F closes without real weights if the family made by the one-sided stretch from each joining field is finite: no logarithms, real parts with integer difference, and one-sided fields have exact weights; the finiteness was used in silence | symbolic, by hand; unread; amends R16482 and R16691 |

**Dependencias:** R16779 de R16778; R16780 de R16778 y R16196; R16782 de R16691 y R16784; R16784 de R16676 y R16783. **Libres:** R16785 a R16797. **Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*.

**Siguiente paso.** Los textos de la sección 6 en la decimoséptima pasada de core-final. *Pregunta exacta para Astra:* ¿rompe el ejemplo de D = 30 alguna fila que yo no haya visto?
