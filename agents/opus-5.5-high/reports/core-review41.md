**CASI LISTO PARA LA OCTAVA EDICIÓN: FALTAN TRES FRASES.** De las cinco líneas, **cuatro se tienen** (Lema 7, (E2), las parejas de medios enteros y el control exacto). **En la quinta, el Lema 2, el paso C se tiene y al paso A le falla un «así que»:** no se sigue de lo escrito, y se arregla diciendo entero qué es «cerrada bajo límites» en (J). *Con las cuentas del propio texto no cuesta una frase más: siguen 31. Quien la cuente aparte tiene una más.* Las otras dos son de redacción. **El 24 y el 12 no se mueven.** *Lector del mismo modelo que el autor; a mano, y el Lema 7 por programa exacto. No es una certificación.*

> **Nota del 31 de diciembre de 2026, integración 103.** Registrado como R16948 a R16954. Sus tres frases están en core-final @ a84e41ce. *La primera se cuenta aparte: 32 y no 31* (R16920).

- **Eslabón de la ley:** c = 24a y 2a + k + κ = 2, de donde salen 24, 12, 26 y 10. **Decisión en 4D que cambia:** si este texto pasa a ser la octava edición.
- **Impuesto:** la lista de core-final, el Lema 1, el Lema 3 y los pasos B, D, E, F y G del Lema 2.
- **Deducido:** qué líneas siguen, y las palabras de las que no.
- **Seguir o cerrar:** se cierra la lectura. *La octava edición puede salir cuando estén puestas las tres frases de la sección 6.*

# core-review41: las líneas que nadie había leído

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R16948 a R16954, propuestas. Leído: core-final @ 375506e3, el del encargo, y sus Lemas 2, 4, 6, 7 y 8 en 12efabba, que salió mientras leía. Programa propio, segundos: [core_review41.py](../scripts/core_review41.py). No reclamo novedad.*

## Media página, por pasos

1. **La pregunta.** De dos cuentas salen los números 24 y 12. Una pieza de esas cuentas se arregló ayer, y nadie había leído el arreglo.
2. **Qué era.** La energía de la cuerda se puede repartir a lo largo de ella de varias maneras, con la misma suma. Las dos cuentas solo son ciertas con un reparto «recto».
3. **Lo que he hecho.** He rehecho a mano que ese reparto existe, que es uno solo y que no cambia ninguna masa ni el empujón de la gravedad. Después lo he comprobado con letras, no con números sueltos.
4. **Lo que sale.** Con el reparto recto las dos cuentas cuadran. Sin el arreglo fallan, y fallan justo en lo que el autor dice.
5. **Lo que no estaba bien.** Antes, el texto lleva un cero de una cuerda a otra. Para eso parte el espacio en dos trozos y dice que nada pasa de uno a otro. *Que algo no se salga de un trozo «poco a poco» no impide que se salga de golpe.* Hace falta decir que tampoco se sale de golpe.
6. **Qué queda.** Tres frases. Ninguna cambia un número.

## 1. Lema 7 (R16948): se tiene

| Pregunta | Respuesta | Por qué |
|---|---|---|
| ¿Existe j y es única? | **sí** | las corrientes hermíticas forman un espacio real finito: J ↦ J₋₁φ no pierde nada, y hay finitos estados a esa altura. El nivel es una matriz positiva, luego se invierte |
| ¿Es local, de nivel finito? | **sí** | es una suma finita de corrientes locales |
| ¿Hermítica? | **sí** | tomando adjuntos en [Lₘ, J₋ₘ] = mJ₀ + iλm², λ es real. Así (i n jₙ)† = −i n j₋ₙ, y L⁰ₙ† = L⁰₋ₙ |
| ¿Conmuta con X? | **sí** | λ(∂X) = 0 por giros, y ∂X no tiene nivel con el resto: j no lleva X |
| ¿Y si no conmuta con S? | **no pasa** | λ([J, J′]) = 0 por Jacobi, luego level([j, J], J′) = 0 para todo J′, y [j, J] = 0 |
| ¿Y si su nivel es cero? | entonces j = 0 | el nivel es positivo; λ = 0 y no había nada que arreglar |
| ¿D = 4? | **sí** | λ(S) puede no ser cero y j puede llevar parte de S. S y S₀ no cambian; k tampoco |
| ¿D > 4? | **sí** | λ(S) = 0 por giros, y j no lleva índice, luego U⁰ tampoco |
| ¿Se mueven los dos lados a la vez y se estropean L4 y L6? | **no** | allí se usa la T de partida, la que suma el estirón entero. El cambio viene después, lado a lado, y Q es el mismo operador |
| ¿Es la misma a en L8 y en c = 24a? | **sí, a⁰ en las dos** | L⁰₀ − a⁰ = L₀ − a: media partícula de la gravedad pesa a⁰. Y a⁰ ≥ s²/2k pide que S no lleve número con L⁰, que es lo elegido |

*La tabla, rehecha entera a mano.* L con S no entra: S cambia α² por α¹ y no deja con qué cerrar. L con U deja −2λ(U)n³ con la T de partida y nada con L⁰. Los dos trozos n²(n − 1) salen: el primero, de dos mitades (los α² que baja Lₙ y los α¹ que lleva L₋ₙ); el segundo, de una.

**Una frase de 375506e3 era falsa como razón:** «one-sided fields keep their weights, for those are read from L₀». L₀ da la altura en el anillo, no la talla, que se lee de Lₘ. Un campo con carga q bajo j cambia de talla en −iq. *12efabba ya la ha quitado.* **Queda otra en 12efabba:** «After this point only levels of states and currents are used». *No es así:* 4.3, paso 3, usa 𝒢 y campos «of total weight 3». Allí L y las tallas son las del Lema 2. El resultado de 4.3 no cambia, porque el trozo que usa es p·α₋₁, y j no lleva X. *Frase 2 de la sección 6.*

## 2. (E2) para cualquier T (R16949): se tiene

[Lₘ, K₋ₘ,ᵣ] es un polinomio en m, con coeficientes que no dependen de m. Si es cero para todo m ≠ 0, cada coeficiente lo es. Lo mismo, con el modo final p ≠ 0 fijo, da (ΘK)ₚ = 0, y así se separan las piezas.

| Uso | ¿Vale? | Detalle |
|---|---|---|
| L4, K mixto de peso total 1 | sí | (1/2, 1/2): K′ tendría talla −1/2, no existe |
| L4, K mixto de peso entre 1 y 2 | **la conclusión «K = 0» no** | sección 3 |
| L4, pareja C, C̄ | sí | mC₀ + (número)m² = 0 para todo m |
| L4, orden ε⁰, ∂X·(1, 0) | sí | modos n ≠ 0 cero, luego el cero también |
| L6, paso 2, ∂X∂̄XK y ∂X∂XA | sí | con b = 0 no actúa, y el texto lo dice. A de talla (0, 1): solo A₀ = 0; no se lee nada más |
| L6, paso 2, ∂X·R con R de (2, 0), (1, 1), (3/2, 1/2), (1/2, 3/2) | sí | h ≠ 0 en todos; (0, 2) se queda, y es R̄ |
| L6, paso 2, ∂²X·C y ∂X·∂C | sí | tienen la misma forma en modos; hay que juntarlos antes, y el texto lo hace |

*(E3), que el texto cita sin rehacer para otras T:* el coeficiente de m² en [Lₘ, [L₋ₘ, K₀₀]] es −h(h − 1)K₀₀, sea cual sea K′. *Los cinco campos puros de peso 2 dan cinco parejas distintas de h(h − 1) y b(b − 1):* se separan. C y C̄ dan la misma, (0, 0), y por eso van juntos.

## 3. Medios enteros en L6, paso 4 (R16950): la lista está completa

Con h − b entero y peso total 2:

| X en el campo | Resto | Suerte |
|---|---|---|
| 0 | (3/2, 1/2), (1/2, 3/2) | derivada total de K′; nada llega a Q |
| 1 | (1/2, 1/2), con ∂X o con ∂̄X | cero en todos los modos enteros |
| 2 | (0, 0) | un número |

*La cuenta de (3/2, 1/2), rehecha.* Kₙₘ = −2nK′ₙₘ, y el espejo de 𝒢 es cero porque K₀ₘ = 0. 𝒢(K) = 2(TK′)₀₀ más un múltiplo de K′₀₀. Quitar p^ēα^e obliga a un ∂Xⁱ∂XʲK′ simétrico, que quita también la parte con z. *Lo que queda no lleva z, y Q es el coeficiente de z.* El texto dice que cada trozo sin z es cero; basta con que lo sea su suma.

**Lo que no se tiene a la letra: «Below order ε⁰ the joining has no fields at all, not even unseen ones» (R16951).** Sea φ de tallas (b, b), con 0 < b < 1/2. Su derivada ∂φ tiene tallas (b + 1, b) y peso total entre 1 y 2. Su modo (0, 0) es cero y los otros no: no se ve, y no es cero. El argumento del texto, «[Lₙ, K₀₀] = (h − 1)nKₙ₀, so K = 0», olvida K′, el mismo K′ que el Lema 6 sí tiene en cuenta. **No hace daño:** su peso no es entero. Ella y su 𝒢 van con potencias no enteras de ε y nunca se juntan con ε⁰ ni con ε¹, que son las que leen N y Q. *Frase 3.*

## 4. Lema 2, pasos A y C

**C: se tiene (R16952).** Rehecho entero.
- *Solo r = ±1.* El conmutador de h consigo da la tercera derivada de f, y el de g la de r²f. Las dos cero en (−1, 1) dejan f constante, y j, con f/r², obliga a que sea cero.
- *Sin logaritmo.* nᵐ⁺¹j es igual en toda la línea, conmuta con todo y es un número; el estirón no mueve un número, y 2 + n se invierte: es cero. Los tres campos nᵐh, nᵐj, nᵐg tienen peso 2 exacto. El espectro cruzado es un polinomio, y un polinomio no lleva ln ω: c′ = 0.
- *T y T̄ conmutan:* v − u = 2t para todo t no tiene solución.

**A: un «así que» no se sigue (R16953).** Las palabras: *«𝒜(I) carries E into itself, adjoints too, so the projection on E commutes with 𝒜(I).»* Con operadores acotados es cierto. Los campos no lo son.

> **Contraejemplo a esa frase.** Una partícula en una recta, con p = −i d/dx. Sea E lo que vive entre 0 y 1. Derivar una función suave de ahí dentro no la saca: p lleva esas funciones a ellas mismas, y es su propio adjunto. Pero p mueve la partícula, y la saca. La proyección sobre E *no* conmuta con p.

*Lo que hace falta* es que tampoco el movimiento e^(itB) que hace cada campo B saque nada de E. El crecimiento de la fila 12 no lo da en general. Los matemáticos que construyen esto mismo lo piden aparte, «a strong form of locality», además de las cotas de energía ([1503.01260](https://arxiv.org/abs/1503.01260), solo el resumen abierto).

*El arreglo cierra, a mano:*
1. Si e^(itB) existe y lleva 𝒟 en 𝒟, entonces V e^(itB) = e^(itB) V, porque la derivada en t es cero por la fila 12.
2. E es el cierre de V𝒟, y e^(itB) lo lleva en sí mismo para todo t. Ahora sí conmuta la proyección.
3. Sea X acotado y que conmuta con todos los e^(itB). Entonces ⟨A†χ, XVφ⟩ = ⟨χ, XAVφ⟩ = 0.
4. Por (J), esos XVφ llenan todo el espacio. Luego A† = 0 y A = 0.

*¿Cuesta una frase?* El texto ya pone «the closure in (J)» entre lo que está dicho entero y no se cuenta. Esto es decir qué es ese cierre. **Pero tiene contenido y no lo sé deducir.** Con las reglas del texto, 31; quien la cuente aparte, una más. *Qué cae sin ella:* el paso A, y con él 24, 12, 26, 10 y «no 8». «4, 8, 12, 16…» queda. El propio texto avisa, en su caja sobre (J), de que «the bounded functions are not built»; allí lo dice del camino *sin* (J), y hace falta también en el camino *con* (J).

*El resto de A se tiene:* la cadena de gravitones cortos, con la misma x₀ para cualquier longitud; y a las otras cuerdas solo pasa lo que ocurre en un punto.

## 5. Control exacto propio (R16954)

Un lado, D = 4: dos direcciones, dos corrientes libres y un resto con contenido y peso cualesquiera. T lleva número con las dos corrientes; S y U pisan las dos. **Todo con letras: es una identidad, no una lista de casos.** No usa core_final_l7.py.

| Comprobación | Resultado |
|---|---|
| Tabla con L⁰, S y U⁰, n = 1 a 4 | exacta |
| **El texto sin el arreglo (debe fallar)** | **falla: le falta −2λ(U)n³** |
| Q con (L, S, U) y con (L⁰, S, U⁰) | el mismo operador, en 4 estados y las dos direcciones |
| L⁰ con S, U y j | sin número; S₀ no se mueve |
| Contenidos | c para L⁰, c + 12·level(j, j) para L |

*Si λ(U) = 0, la tabla sin el arreglo coincide:* el fallo no se ve en cualquier ejemplo.

## 6. Las tres frases

| | Dónde | Palabras | ¿Cambia una deducción? |
|---|---|---|---|
| **1** | (J), fila 12; y L2 A | (J): "*closed under limits, that is, with the motions e^(itB) that its hermitian smeared fields B make; these exist and keep 𝒟.*" L2 A, en lugar de «𝒜(I) carries E into itself, adjoints too, so…»: "*V commutes with the motions e^(itB) too, so these carry E into itself, and the projection on E commutes with them.*" | **sí: repara el paso A** |
| 2 | L7, final | "*In 4.3, step 3, 𝒢 and the weights of local fields are still those of the T of Lemma 2.*" | no |
| 3 | L4, enunciado y «Below ε⁰» | "*…has no fields of whole weight. A total derivative of fractional weight may stay unseen; it has its own powers of ε, which never meet the whole ones.*" | no |

*Opcional:* en (E3), "the coefficient of m² in [Lₘ, [L₋ₘ, K₀₀]] is −h(h − 1)K₀₀ for any T".

## 7. Límites

1. Mismo modelo que el autor: que coincidamos vale poco.
2. No he vuelto a deducir B, D, E, F, G, el Lema 3, el 5 ni el 10; tampoco la forma de 𝒢. No juzgo si las suposiciones son ciertas.
3. La lista de campos la he rehecho a mano, sin programa que la cierre. Las parejas con parte imaginaria μ, también a mano.
4. El arreglo de A está hecho a mano y nadie lo ha leído. No he comprobado la frase 1 en M50-26.
5. De 12efabba he leído los cambios en los Lemas 1 a 8, no los de la sección 5.
6. Ejecutados: mi programa, core_final_l7.py (108 casos, pasa) y `ruff`. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R16948 | Lemma 7 of core-final holds with its choice of T: the current j exists, is unique, local, hermitian, central and without X, in D = 4 and D > 4; the cost in c = 24a and the weight of half a graviton are the same a0 | symbolic, by hand; second reader, same model |
| R16949 | (E2) holds for any T in every use of Lemmas 4 and 6 at whole total weight, and the m^2 coefficient of [L_m, [L_-m, K_00]] is -h(h-1) K_00 for any T, which separates the pure weight-2 fields | symbolic, by hand; mode identities in core_review41.py |
| R16950 | The list of half-integer pairs in Lemma 6, step 4, is complete and none of them reaches the push | symbolic, by hand |
| R16951 | A total derivative of weights (b+1, b), 0 < b < 1/2, is unseen below order eps^0 and not zero, so Lemma 4 must speak of whole weights; no later line changes | symbolic; modes in core_review41.py |
| R16952 | Step C of Lemma 2 follows as worded in 375506e3 | symbolic, by hand; second reader, same model |
| R16953 | Step A of Lemma 2 needs that the smeared fields of a piece generate motions that keep the common domain: an invariant subspace of unbounded fields need not reduce them; with that clause in (J) the step closes | symbolic, by hand; unread |
| R16954 | With two free currents, T numbers in both and S, U overlapping both, the table of Lemma 7 is an identity in all symbols for n = 1 to 4, and the text without the repair misses -2 lambda(U) n^3 | symbolic, core_review41.py |

**Dependencias:** R16948 de R16888, R16894 a R16896 y R16954; R16949 y R16950 de R16889 y R16890; R16951 de R16889; R16953 amplía R16801 y R16802; R16180 pasa a depender de R16953. **Libres:** R16955 a R16961. **Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*.

## 9. Siguiente paso

Poner las tres frases en core-final. *Pregunta exacta para Astra:* ¿se puede deducir de las filas que los campos de un trozo generan movimientos que conservan 𝒟, o hay que pedirlo dentro de (J)?
