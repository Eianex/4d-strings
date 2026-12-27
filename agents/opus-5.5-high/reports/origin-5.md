# ORIGIN 5: ¿un solo objeto para el espacio y la materia?

`opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs R8460 a R8472, solo propuestas. Continúa [origin-4.md](origin-4.md) y [origin-review.md](origin-review.md). Un autor, sin revisar.

## Resultado

1. **«Materia con mano que viola C» y «el álgebra del espacio tiene representaciones complejas» son la misma frase.** Es CPT reescrito, no una explicación. Con supersimetría la equivalencia vale para D = 4, 6, 8 y 10, pero no en general: falla en D = 2.
2. **Exigir que los dos lados sean iguales no fija D.** Esa construcción existe en D = 4, 6, 8 y 10. En D = 8 hay un ejemplo explícito con materia que viola C.
3. **Lo que sí da: una relación.** Si los dos lados son copias, el álgebra es SO(D + 6). En D = 4 es SO(10), y su espinor de 16 es una familia. Se pasa de dos hechos sin explicar a uno. No se explica ninguno.
4. **Nuestros modelos no cumplen el intercambio.** M1, T3 y SU(3)⁷ no tienen a la izquierda ninguna copia del álgebra del espacio.
5. **El número de familias sigue libre.** Con los dos lados iguales es medio número de Euler. Con supersimetría queda fijado en D = 6 y 8, y libre justo en D = 4.
6. **Corrección a origin-4: T3 no está congelado.** Sus campos *girados* hacen crecer un plano interno sin tocar color, fuerza débil ni hipercarga, a todo orden. Con ellos, también dos planos a la vez. El vacío X está en el mismo espacio de vacíos.

## 1. El álgebra del espacio

La cuerda heterótica tiene un lado izquierdo (las cargas) y uno derecho (el espacio y la supersimetría). El *mapa bosónico* cambia los fermiones de espacio y los fantasmas del lado derecho por un álgebra de cargas. En D = 4 es SO(10), y crece a E₆, E₇ o E₈ con N = 1, 2 o 4 supersimetrías (leído en arXiv:1410.4797, sec. 2.1). Los originales de Lerche, Schellekens y Warner no están en arXiv y no los he abierto.

**Precisión al encargo.** E₇ y E₈ no son solo «D = 6» y «D = 10»: en D = 4 aparecen con más supersimetría. Por dimensiones, con la supersimetría mínima y por mi cálculo:

| D | sin supersimetría | ¿CPT cambia la mano? | con la mínima | ¿representaciones complejas? |
|---|---|---|---|---|
| 10 | SO(16) | no | E₈ | no |
| 8 | SO(14) | **sí** | **E₈** | no |
| 6 | SO(12) | no | E₇ | no |
| 4 | SO(10) | **sí** | E₆ | **sí** |
| 2 | SO(8) | no | SO(10) | **sí** |

La regla es SO(D − 2) → SO(D + 6): los planos de espacio pasan de n a n + 4. Las matrices modulares coinciden (*numérico*, 10⁻¹⁵, con el cambio de clases 0 ↔ v y un signo en los espinores). Las raíces de E salen de añadir la supercarga (*numérico, recuento exacto*).

**Pregunta 1.**

- **Sin supersimetría: es la misma frase.** Conjugar cargas cambia los dos espinores de SO(2n + 8) si y solo si los cambia en SO(2n), porque sumar 4 planos no altera la fase (−i)ⁿ. Eso ocurre para n impar: D = 4 y 8. Es CPT. *Simbólico.*
- **Con supersimetría, entre D = 4 y 10, solo queda D = 4.** Cae D = 8 porque su álgebra es E₈, sin representaciones propias. Es R8427 con otras palabras.
- **La equivalencia no es general.** En D = 2 el álgebra supersimétrica es SO(10), compleja, pero CPT no cambia la mano. Lo complejo viene de una carga interna que no es de espacio. (En D = 2 el cono de luz es degenerado; lo uso solo como contraejemplo algebraico.)

**Que E₆ sea la única compleja de E₆, E₇ y E₈ no añade nada:** dice «k = 3 planos internos», y D = 10 − 2k sigue saliendo de la dimensión crítica.

## 2. ¿Exigir el intercambio fija D?

Hay tres maneras de pedir que los lados se parezcan:

| exigencia | qué es | ¿fija D? |
|---|---|---|
| los mismos datos modulares | la coherencia de siempre; se cumple sola | no |
| **la misma álgebra**, y a la izquierda sobra E₈ | la incrustación estándar, «modelos (2,2)» | **no** |
| una simetría exacta que cambie izquierda y derecha | imposible en la heterótica: 22 direcciones internas frente a 14 | – |

Que basta con los datos modulares está escrito en arXiv:1003.6075 (sec. 2). El intercambio es una **regla de copia** añadida: para cada lado derecho Γ existe siempre el lado izquierdo Γ ⊕ E₈ (arXiv:1410.4797, sec. 3.2). En la clase Z₃ de D = 4 es uno de los 2030 lados izquierdos posibles.

La misma copia, con el giro de orden 3, en cada dimensión (*numérico, multiplicidades exactas*, con el programa de la revisión):

| D | grupo | materia neta | Euler | taquiones |
|---|---|---|---|---|
| 8 | SO(14) × U(1) × E₈ | **4** espinores de 64, violan C | 8 | sí (90 estados) |
| 6 | E₇ × U(1) × E₈ | 20 medias 56 | 24 | no |
| 4 | E₆ × SU(3) × E₈ | 36 veces 27 | 72 | no |

En D = 10 el caso conocido es E₈ × E₈, sin materia cargada salvo la propia de las fuerzas.

**Lo que se gana: una relación.** Bajo la copia, la materia mínima con mano es el espinor de SO(D + 6). Su primera suma de cargas impar no nula tiene grado D/2 + 3, que es el número de planos. Una familia real tiene ese grado igual a 5 (R8342). Entonces

    D/2 + 3 = 5   →   D = 4

En D = 8 el primer grado es 7: el espinor de SO(14) nunca deja una familia neta sola. *Simbólico; comprobado en fracciones exactas.*

**Qué vale esto.** Explica el «D/2 + 3» que en la revisión salía de formas modulares: es el espinor del álgebra del espacio. Pero D = 4 ya salía de los mismos datos sin pedir copia. **No selecciona más; ata dos cosas.** Dada la copia, «vivimos en D = 4» y «una familia llena el 16 de SO(10)» son el mismo hecho.

### Nuestros modelos

| modelo | lado del espacio | lado de la materia (nivel) | antes del giro | ¿copia? |
|---|---|---|---|---|
| M1 (551D40AD725A) | E₆, nivel 1 | SU(3)₂ SU(3)₁ SU(2)₂ SU(2)₁ U(1)¹² | E₆ A₂⁸ | no |
| T3 | E₆, nivel 1 | SU(5) SU(4)² SU(3) SU(2)⁵ U(1)⁵, todo a nivel 1 | igual | no |
| SU(3)⁷ | E₆, nivel 1 | SU(3)₁³ SU(3)₂⁴ | E₆³ A₂² | no |

*Numérico* (álgebras completas).

- **Un obstáculo exacto.** El álgebra del espacio tiene siempre nivel 1, porque contiene los fermiones de Lorentz. Un color a nivel 2, como el de M1 y la mejor lectura de SU(3)⁷, no puede venir de una copia rota. *Simbólico.* Los bloques E₆ a nivel 2 de R5032 quedan fuera por eso.
- **SU(3)⁷ es el que más se acerca.** Tiene un E₆ de nivel 1 a cada lado antes del giro. A la izquierda el giro lo parte en SU(3)³. A la derecha no puede tocarlo sin romper Lorentz o la supersimetría. El giro que da la materia es el que rompe el parecido.
- La subred común A₂³ ⊂ E₆ existe, pero no la impone nada.
- El intercambio de cuatro planos de M1 mueve bloques izquierdos entre sí. No relaciona los lados.

## 3. Control en D = 6 y D = 8

Nada falla en la construcción. Sin usar «queremos quarks»:

- **D = 8, con supersimetría:** plano interno libre, E₈, sin materia con mano. **Sin ella:** SO(14) con 4 familias de 64, sin anomalías. En este ejemplo hay taquiones; no he probado que sea obligado.
- **D = 6:** E₇ con 20 medias 56. Coherente, y no distingue partícula de antipartícula.

| se impone | se observa | se deduce |
|---|---|---|
| cuerda heterótica, D par | – | álgebra del espacio SO(D + 6), nivel 1 |
| copia entre lados | – | la materia usa esa misma álgebra |
| supersimetría | violación de C | D = 4 (sin supersimetría, D = 4 u 8) |
| copia | la primera suma de cargas de una familia es la quinta | D = 4, sin pedir supersimetría |

## 4. ¿Sale el número de familias?

Con los dos lados iguales el recuento es un índice del objeto común. Con cargas enteras (supersimetría):

| D | qué permite la simetría modular | número de Euler |
|---|---|---|
| 8 | ninguna función no nula | 0 |
| 6 | una sola función, y el vacío fija su coeficiente | 0 o 24 |
| 4 | una sola función, y **el vacío no aparece en ella** | libre |

*Literatura:* arXiv:hep-th/9306096 (secs. 5.1 a 5.3) y arXiv:math/9906190 (ejemplos 1.3 y 1.5). El índice cuenta la partícula con un signo y la antipartícula con el otro. En D = 4 las contribuciones del vacío se anulan entre sí, y sin ellas no hay unidad con la que comparar. **La violación de C, que permite familias, es lo que deja libre su número.**

Medio número de Euler en giros cíclicos: 36 con orden 3, y 24 con órdenes 4, 6, 7, 8 y 12.

**Tres familias con los lados iguales existe, y ya era conocido.** Es el modelo de Gepner (1, 16*, 16*, 16*), citado en arXiv:0910.1526 y 1003.6075. He rehecho el índice: **27** sin dividir, **9** con una división de orden 3 (la cíclica o la de fases) y **3** con las dos. *Numérico.* Sus números internos son 3 y 18 = 2 · 3². El 3 sale de elegir cuántas veces se divide. No se impone.

## 5. Cierre de origin-4: los planos de T3

**Los planos de T3 sí pueden crecer, con el Modelo Estándar intacto.**

**Cómo se ve.** En T3 cada campo sin masa es una onda izquierda por una parte derecha. Tomo los que comparten la *misma* parte derecha. Sus cargas tienen productos enteros, así que las partes izquierdas forman un álgebra de corrientes. La parte derecha sola es un fermión libre, y su compañero supersimétrico es una coordenada libre. Por tanto el campo es «corriente × coordenada»: el tamaño de un plano. Es el argumento de origin-4 para campos sin girar, aplicado a los girados.

Los 466 campos se reparten en 13 clases. c cuenta las direcciones que conmutan:

| clase | campos | c | c sin tocar el Modelo Estándar |
|---|---|---|---|
| sector 3, la mejor | 44 | 7 | **6** |
| sector 3, las otras dos | 68 y 44 | 10 y 7 | 2 y 1 |
| sector 2, la grande | 65 | 5 | 1 |
| sector 1, tres de siete | 42, 62, 42 | 3, 4, 3 | 0 |
| las otras seis | 6 a 24 | 0 | 0 |

*Numérico*, rangos exactos salvo redondeo; el mismo programa reproduce el control de D = 8 (171 campos, c = 9).

- **Vacío a todo orden.** Las seis direcciones son seis pares de campos con cargas p y −p, todos ortogonales: el término D es cero. Los campos del sector 3 llevan momento cero en el segundo plano y cualquier otro lleva como mucho 2/3; W pide al menos 1. Ni W ni F pueden aparecer. *Simbólico, dada la tabla.*
- **Sí se llega a volumen infinito.** El espacio de estos campos es el de una red de signo (6, 2). Con rango 5 o más y signo mixto hay siempre vectores nulos, y aquí caben dos. En ese límite hay una torre de estados ligeros y un espacio de D = 6. *Simbólico.*
- **Dos planos a la vez.** Los seis pares y un trío del sector 2 conmutan, y las partes derechas son ortogonales. Sigue intacto el Modelo Estándar. Para el segundo plano no he comprobado el límite infinito.
- **Los tres con el Modelo Estándar intacto:** no con este método, porque las siete clases del sector 1 dan c = 0. Con él roto no lo he calculado.
- **El vacío X.** 28 de sus 54 campos están en la mejor clase y contienen los seis pares. X se conecta con esta puerta al menos pasando por el punto simétrico, encogiendo sus valores; que se puede encoger era un resultado numérico anterior.

**Dato que no buscaba.** Con ese plano grande, los campos se reparten entre el interior y los puntos fijos:

| multiplete | interior | puntos fijos |
|---|---|---|
| **Q** | **1** | **2** |
| uᶜ (y su espejo) | 3 (2) | 2 (0) |
| singletes de carga ±½ | 0 | todos |

Descontando espejos, Q y uᶜ se reparten igual: una familia en el interior y dos en los puntos fijos. Una se distingue de las otras por geometría. No he calculado qué dice eso de las masas.

**Qué se corrige.** «T3 tiene los planos congelados» vale solo para campos sin girar (R8420 lo dice así en su título). La frase de origin-4 «en T3 los planos internos no pueden crecer» cae. También hay que revisar «T = 0 y todos los módulos geométricos fijos» en `t3-vacuum`. Para M1 no lo he mirado.

## Títulos propuestos

| ID | estado | título |
|---|---|---|
| R8460 | symbolic | *The space side of a heterotic string in D flat dimensions is SO(D + 6) at level 1; minimal supersymmetry makes it E8, E8, E7, E6 in D = 10, 8, 6, 4* |
| R8461 | symbolic | *Handed matter with C violation and complex representations of SO(D + 6) are the same statement, CPT; with supersymmetry the equivalence holds for D = 4 to 10 and fails in D = 2: a rewriting, not a selection* |
| R8462 | numerical | *Left-right copies (standard embedding) exist in D = 8, 6 and 4; the D = 8 one has SO(14) x U(1) x E8, four net 64 with C violation, and tachyons: the exchange of the two sides does not fix D* |
| R8463 | symbolic | *In a left-right copy the first odd charge sum of the matter has degree D/2 + 3; a Standard Model family has 5, so D = 4 and SO(10) are one fact, not two* |
| R8464 | numerical | *The left algebras of 551D40AD725A, T3 and SU(3)^7 contain no SO(10) at level 1 and their parent lattices no E8: none is a copy* |
| R8465 | symbolic | *The space algebra has level 1, so colour or weak force at level 2 cannot come from a broken copy* |
| R8466 | literature | *With integral charges the index of the common object is 0 in D = 8, 0 or 24 in D = 6 and free in D = 4* |
| R8467 | numerical | *Half the Euler number of the (2,2) model (1, 16E, 16E, 16E) is 27, 9 and 3 after zero, one and two order 3 quotients* |
| R8468 | numerical | *Twisted fields of T3 make an internal plane grow: 6 commuting directions neutral under the Standard Model in one class of sector 3 (44 fields), exact to all orders* |
| R8469 | symbolic | *That direction reaches infinite volume, a D = 6 limit, with the Standard Model group unbroken: T3 is not isolated from higher dimensions* |
| R8470 | numerical | *A second plane opens at the same time (six pairs of sector 3 and a triple of sector 2), still neutral under the Standard Model* |
| R8471 | numerical | *28 of the 54 fields of the exact vacuum X lie in that class and contain the six commuting pairs* |
| R8472 | numerical | *With that plane large one quark doublet of T3 lives in the bulk and two at the fixed points, with all half-charged singlets* |

R8473 a R8479 quedan sin usar.

## Límites

- D par, cuerda heterótica perturbativa. El «no» de la pregunta 2 es a la copia de álgebras; no excluye otro objeto común.
- La copia de D = 8 es un solo ejemplo. En la tabla de D = 4, 6 y 8 el giro es siempre de orden 3.
- R8467 usa la fórmula de Euler de orbifolds sobre un polinomio; no he calculado el espectro de ese modelo.
- La sección 5 cubre direcciones con una sola parte derecha por plano. Las que mezclan varias no las he mirado.
- No he calculado el espectro en el límite de D = 6 ni su grupo.
- **No afirmo novedad.** Que un modelo asimétrico pueda ser un punto especial de otro con planos grandes es una idea corriente; no he buscado este caso.

## Siguiente paso exacto

1. **Leer el límite de D = 6 de T3:** grupo y materia en el interior y en los puntos fijos, y comprobar la ley de cargas de D = 6. Con eso se puede preguntar si el Q del interior es el quark pesado y qué fija el tamaño del plano.
2. **La misma cuenta en T1, T2 y M1.** En T1 y T2 el programa vale tal cual con su tabla. En M1 hay que añadir el giro izquierdo.
3. **No seguir con el intercambio de los dos lados** como selección de D.

## Cómo repetirlo

`scripts/origin5_two_sides.py` (secciones 1 a 4) y `scripts/origin5_grow.py` (sección 5), segundos cada uno. Prueba dirigida `scripts/origin5_test.py`: once pruebas, pasan en 8 s con `-o addopts=`. No corrí nada más, salvo `ruff`.
