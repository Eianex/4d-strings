- **Eslabón de la ley:** la premisa 3 de core-law («la superficie es la misma para todos los observadores, y cada trozo puede girar»), en su segundo uso: quitar D = 8. **Decisión en 4D que cambia:** esa premisa puede salir del paso del 8 con lados 24 + 12. Con 12 + 12 queda una frase más pequeña.
- **Impuesto:** premisas 1, 2 y 4 de core-law; del paso 1, solo su *resultado* (lados de 24 o de 12, contados aparte); un observador muy rápido, y uniones en un punto.
- **Deducido:** el color no cabe en un lado de 12; la suma de cargas de D = 8 sigue sin pagarse.
- **Seguir o cerrar:** se cierra. La ley cambiada tiene el mismo número de condiciones que la de hoy, no menos. *Que valga entera depende de core-partner,* que revisa el paso 1 por choques.

# core-d8join: quitar las 8 dimensiones sin la premisa 3

> **Nota del 31 de diciembre de 2026, integración 96.** La ley en vigor es ya la cuarta edición, [core-law](core-law.md) (R15200); la tercera está entera en [core-law3](core-law3.md). Su recuento de condiciones (R15128) queda sustituido por R15201.

> **Nota del 31 de diciembre de 2026, integración 95.** R15126 corregido: hace falta un nivel de color *que no sea cero*, izquierdo menos derecho, no uno positivo (R15380).

> **Nota del 31 de diciembre de 2026, integración 94.** El recuento de condiciones de la sección 5 queda viejo: ver [core-law4](core-law4.md) (R15201).

> **Nota del 31 de diciembre de 2026, integración 93.** Registrado como R15120 a R15128. Programa repetido, misma salida. *La ley no lo usa:* R15128 depende del paso 1 sin la premisa 3. **Correcciones de [core-review17](core-review17.md), segundo lector de la misma línea:** la prueba principal es la de los pesos (4 > 3) y basta en 24 + 12; la de fermiones libres pide además que J y ψχ vuelvan con el mismo signo (R15162). *La frase extra de 12 + 12 sobra* (R15163; R15124, superada). Son 15 condiciones, no 16. La cota ya estaba en SLAC-PUB-4282 (1987) para la clase habitual. La dependencia de R14949 se cambia por R15046.

## Una página para el propietario

**La pregunta.** La ley descarta un mundo de 8 dimensiones con una frase que nadie ha medido: *la cuerda es la misma superficie para todos los observadores, y cada trozo puede girar.* ¿Hace falta?

**Respuesta.** *Para el 8, casi no.* Basta un solo observador, muy rápido, y mirar cómo se unen las cuerdas. Va en tres pasos.

**Paso 1. Cuánto sitio hay.** Un lado con espín tiene sitio 12. En 8 dimensiones hay 6 direcciones a lo ancho, y cada una ocupa 1 + 1/2 = 3/2.

> 12 − 6 × 3/2 = **3**

**Paso 2. ¿Cabe el color en ese 3?** El color tiene 8 portadores (los gluones). Allí cada uno ocupa 1/2:

> caben 3 ÷ 1/2 = **6**, y son **8**. No cabe.

*¿Por qué ocupa cada uno 1/2?* Un gluón puede salir de cualquier punto de la cuerda, porque una cuerda cerrada no tiene marcas. Si doy una vuelta entera, la regla debe volver a ser la misma. Eso obliga a que los portadores sean piezas sueltas de tamaño 1/2. Antes se deducía de la premisa 3; ahora, de «se unen en un punto» y de que los gluones se notan entre sí.

**Paso 3. Entonces la suma no sale.** El color va entero en el lado de 24. En 8 dimensiones entran cinco fuerzas en cada cuenta de cargas, y nuestros quarks dejan 1/12 sin pagar. La cuerda solo tiene un campo para pagar, y si paga eso estropea otra cuenta que ya estaba a cero. *Este paso nunca usó la premisa 3.*

**Lo que queda suelto.** Si *los dos* lados son de 12, hay un rincón donde hace falta decir algo más:

> *Al unirse dos cuerdas, la regla es la de un lado multiplicada por la del otro.*

Es más pequeña que la premisa 3: habla de un solo observador y solo se usa ahí. *No conozco ninguna cuerda en ese rincón.*

**¿Es más corta la ley?** No. Hoy son cuatro frases, y seguirían siendo cuatro. En la lista técnica salen 16 y 16. *Lo que mejora es la clase de frase:* hoy se impone algo sobre la superficie que nadie ve; ahora varias hablan de choques de partículas, que a baja energía se miden. A la energía de la cuerda se extrapolan.

**Qué no dice.** No explica por qué hay cuatro dimensiones, ni el 1/6.

**Confianza.** *Demostrado a mano con hipótesis; los números, por código exacto. Un autor, sin revisar.* No digo que sea nuevo.

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15120 a R15128, solo propuestas. Programa: [core_d8join.py](../scripts/core_d8join.py), menos de un segundo; salida: [core_d8join.txt](../data/core_d8join.txt). *Comprueba números; no demuestra los lemas.* Lee sin fusionar core-onecharge (885ec103), core-loop12 (49b085df), core-lightspin (c2285782) y core-review15 (fe9c1399).

**Notación.** X, ψ = posiciones y sus parejas, 6 de cada. χ = pieza interior de un portador en el lado de 12, de pesos (0, 1/2). J, J̃ = corrientes de carga de cada lado. O = operador del punto de unión; en 24 + 12 es ψ·∂X + G′, con G′ interior de peso 3/2. NS o R = el giro propio de ese lado es entero o medio.

**Qué se toma del paso 1:** contenido 24 con coste 1 y sin giro propio, o contenido 12 con coste 1/2 y ψ, un fermión libre por dirección.

## 1. Línea a línea: quién usa la premisa 3

*Clase A:* pide el giro propio local con sus componentes hacia el tiempo (0i), o la escritura igual para todos. *Clase B:* solo giros a lo ancho, vistos por un observador. *Clase C:* nada de esto.

| Paso de la prueba actual | Clase | Por qué | Sustituto |
|---|---|---|---|
| Interior 12 − 9 = 3 | C | cuenta de campos libres | el mismo |
| χ con pesos (0, 1/2) | C | coste del estado sin masa | el mismo |
| Lema 1, χ son fermiones libres, N ≤ 6 | **A** | cociente con 4 gravitones, o fantasmas e^(−φ) | 2.1 |
| Lema 2, N ≤ 2 si hay espín 1/2 | **A** | representantes R en forma −1/2 | 2.3, solo para 12 + 12 |
| Paridad de los g′ | **A** | Spin(4, C) y bloques completos, o vuelta de ψ con fantasmas | 2.2: signos alrededor de la unión |
| g₁ y g₂ no se mezclan | **A** | cambio de forma de un solo lado | 2.1: no hace falta |
| El interior no gira con el mundo | **A** | S local y universal | 2.4 |
| Lema de álgebra | C | álgebra | el mismo |
| Un solo campo de dos índices | B | recuento a lo ancho | el mismo |
| La suma de cargas | C | partículas sin masa, un lazo | el mismo |
| El quark pide un lado de 12 | B | cambia de signo al dar una vuelta | el mismo |

**Cuatro lemas y una hipótesis callada usan la clase A.** *En ninguno trabaja la componente 0i por sí misma:* lo que se usaba era la localidad entre cuerdas que la escritura covariante regala.

## 2. Los sustitutos

### 2.1 El color no cabe en un lado de 12 (R15120, R15121)

**a. Un portador corto.** Lo hago muy corto, β → 0. El punto de unión está en z₀ = β₂/(β₁ + β₂) y el portador en 1: se juntan. *Elegir β es elegir observador; el resultado no puede cambiar.* Los dos términos de O dan, con la misma potencia,

    V^a = (J^a + k·ψ χ^a) × ∂̄X·ē e^(ikX),   J^a = G′ sobre χ^a, de peso 1

El vacío no aparece: pediría que G′ y χ pesaran lo mismo, y pesan 3/2 y 1/2.

**b. La cuerda no tiene marca.** V^a se suma por toda la cuerda. Lleva estados físicos a estados físicos, y los dos cierran igual al dar una vuelta. Si V^a cambiara de signo con la vuelta, esa suma sería cero. *Si el estado siente la carga a, no lo es.* Luego V^a vuelve igual, y ψχ^a también: es otro término del mismo V^a.

**c. χ es libre.** Sobre otro portador χ^b, ψ da mitades. Luego χ^a también, y χ^aχ^b solo tiene potencias enteras: δ/z y nada más, porque de peso 0 solo está el vacío. *¿Y si a y b no se sienten, como a = b?* Giro a hacia un a′ que sí siente a b; la diferencia entre los dos también lo siente. En una fuerza simple se llega a todos.

**d. Sitio.** N fermiones ocupan N/2 ≤ 3: **N ≤ 6**.

**e. Por qué basta para el color, sin «no mezcla».** La carga es el coeficiente del momento en V: una corriente de peso (1, 0) más otra de peso (0, 1). Q = J₀ + J̃₀. Actúa sobre χ^a ⊗ ∂̄X sin salir de su clase, porque el vacío interior del otro lado es neutro. Entonces la parte de los 8 gluones en esa clase es *cero u ocho entera*. Ocho no caben. **Es cero.** ∎

**Segundo camino, independiente de c.** Si fueran ocho, χ^a sería un octeto de una corriente de color de nivel k en ese lado, con peso 3/(k + 3) ≤ 1/2. Pide k ≥ 3, que ocupa 8k/(k + 3) ≥ **4 > 3**. *No usa ni un solo cociente de choques.*

**Resultado.** En **24 + 12** no hay más clases de portador. Todo el color va en j̃, en el lado de 24, con nivel k₃ > 0. **Aquí se acaba la premisa 3.** No hacen falta el lema 2, la paridad ni la no mezcla. *Usa tres cuerdas, a cualquier velocidad; ningún choque de cuatro.*

### 2.2 La paridad (R15122)

Encargo: ¿sale de que los niveles pesados llenen grupos completos de SO(7)?

- **No.** SO(7) gira los dos lados a la vez. Un bosón NS–NS y uno R–R pueden llenar el mismo grupo con la misma masa. *El giro total no ve la paridad de un lado.*
- **Sale de la unión, y es más corto.** Alrededor de cada cuerda, ψ vuelve con signo ε. ψ es un campo local de la superficie y O lleva solo potencias enteras de él. En la esfera con tres agujeros, ε₁ε₂ε₃ = 1. *El número de lados R en una unión es par.* En dos lados de 12, los signos se cuentan por separado.

### 2.3 Dos lados de 12 (R15123, R15124)

Sean 𝔤 la fuerza entera, 𝔤₀ los portadores NS–NS y 𝔤₁ los R–R. Por 2.2, 𝔤₁ es la parte impar.

1. *𝔤₁ = 0.* Cada fuerza simple pone en alguno de los dos lados una copia entera de sus portadores: 6 o menos. No hay color.
2. *𝔤₁ ≠ 0.* Contar no basta: su(3) = SO(3) + 5, o SU(2) × U(1) + 4, tiene una parte par de 3 o 4, que cabe. **El corchete solo no lo prohíbe.**
3. *Lo prohíbe el peso.* Un g′ tiene interior 1/2 − 6/16 = **1/8** en cada lado. Una fuerza simple de 𝔤₀ con sus portadores χ en ese lado es SU(2): tres fermiones de contenido 3/2, y un resto que cabe en 3/2, de nivel 1 o 2. El estado más ligero que la siente pesa **3/16 > 1/8**. Los g′ no la sienten.
4. Entonces la parte no abeliana de 𝔤₀ se separa del resto, y lo que queda tiene parte par abeliana. Por el lema de álgebra (R14666), no contiene su(3). Y en la parte separada solo hay SU(2). **No hay color.** ∎

**Lo que usa el punto 3.** Que si los portadores están en un lado, su corriente también. Con O = (ψ·∂X + G′)(ψ̃·∂̄X + G̃′) es inmediato. En general, los pesos (3/2, 3/2) admiten además un término cruzado, χ^b J̃^b ∂X·ψ̃: portadores en un lado y carga en el otro. Entonces SU(2) de nivel 4 o más, sin portadores en ese lado, deja pesos de 1/8 o menos. *No lo he podido quitar.*

> **Frase que lo cierra, solo en 12 + 12:** *al unirse dos cuerdas, la regla es la de un lado por la del otro.*

- *Es más pequeña que la premisa 3 y que P4 (b):* habla del punto de unión y de un observador, no de amplitudes ni de giros.
- **El rincón más pequeño sin ella:** SU(2) con tres χ a la derecha y corriente de nivel 4 a la izquierda, contenido 2 de 3. *Es un hueco de pesos; no es una cuerda, y no lo presento como contraejemplo.*
- También uso que cada cuerda tiene un signo ε definido: es NS o R en cada lado, no una mezcla.

### 2.4 ¿Y si el interior también gira? (R15125)

El observador rápido solo ve el giro *total*. Podría haber un segundo giro propio dentro. R14885 lo descartaba a primer orden, sin segundo lector. En D = 8 se ve contando:

1. El giro que sobra conmuta con X y ψ. Es una simetría continua de un interior compacto, y tomo sus corrientes. En el lado de 12 forman SO(6) de nivel k′, con contenido 15k′/(k′ + 4) ≤ 3. Solo k′ = 1, y **llena el 3 entero**.
2. Entonces los pesos interiores son 0, 3/8 o 1/2, más enteros.
3. Un quark sin masa pide 1/8 si ψ da el medio giro. Si lo da el interior, pide 1/2 con giro medio, y ése pesa 3/8. *Ninguno sirve.*

**Con quarks de espín 1/2 en ese lado, no hay segundo giro en el lado de 12.** Usa F1, no la premisa 3.

*En el lado de 24.* «Sin giro propio» es parte del resultado del paso 1. core-review15 avisó de que se citaba por el camino antiguo. Hay otro, si se impone el tirón igual de todo giro (la premisa nueva de core-onecharge): allí la gravedad entra solo con ∂̄X, y lee solo el giro de X. *Un giro propio extra no se notaría; luego no lo hay.* **Heurístico:** un párrafo, sin comprobar pieza a pieza.

## 3. La suma (R15126)

Rehecha con el programa: un quark zurdo débil y dos antiquarks dan tr C³ tr W² ÷ 12 y nada más.

| Lo que usa | ¿Premisa 3? |
|---|---|
| Partículas sin masa de una mano, débil sin romper, masas pequeñas frente a la cuerda (frase A, R15065) | no |
| Un lazo cierra las cuentas | no: premisa 4 |
| Un solo campo B: ψ[ⁱ∂̄Xʲ]. Un índice gasta el coste entero de cada lado, y el vacío interior es único | no: recuento a lo ancho, con 2.4 |
| k₃ > 0 | no: es la norma de j̃, por 2.1 |
| B paga en producto, (k₃ tr C² + k₂ tr W² − p₁) α tr C³ | no: teoría de partículas |
| Los escalares solo pagan términos con una carga suelta (R13006) | no |

Con tantos quarks como antiquarks zurdos, k₃ α = 0. Luego α = 0 y **1/12 queda sin pagar**. Basta la suma tr C² tr C³: no hace falta saber cómo entra p₁. *Tampoco importa en qué lado vive la débil.*

*Más antiquarks que quarks (b < 0), que core-joints3 también cubría:* pide k₂ > 0. El quark pesa 1/8 dentro del lado de 12, así que por 2.3, punto 3, no siente una SU(2) puesta allí. La siente por el lado de 24, y k₂ > 0. *No hace falta con los hechos de la ley.*

## 4. Veredicto (R15127)

| Lados | ¿Hace falta la premisa 3 para quitar D = 8? |
|---|---|
| 24 + 24 | no: no hay quarks |
| **24 + 12** | **no.** Bastan un observador rápido, la unión en un punto sin marca, y que los gluones se noten entre sí |
| 12 + 12 | no entera. Basta: *la regla de la unión es la de un lado por la del otro* |

**La premisa 3 puede salir del paso del 8.** *Contraejemplo que la hiciera necesaria: no he encontrado ninguno.*

| Impuesto | Observado, en 4D | Deducido |
|---|---|---|
| cerrada, débil, un vacío, normas positivas, interior compacto | color SU(3), sus gluones se notan entre sí | χ libres, N ≤ 6 |
| un observador muy rápido; la energía se suma por trozos | quarks de espín 1/2, los zurdos con débil y los antiquarks zurdos sin ella | color en el lado de 24, k₃ > 0 |
| unión en un punto, sin marca | tantos quarks como antiquarks zurdos; color con mano, solo 3 y 3̄ | paridad por signos |
| 24 y 12, con ψ (salida del paso 1) | el resultado no depende de la velocidad; *se extrapola* | sin segundo giro en el lado de 12 |
| producto de lados, *solo en 12 + 12* | | D = 8 fuera |

## 5. La ley con la premisa 3 cambiada en los dos usos (R15128)

*Borrador para comparar. No edito core-law. Vale solo si core-partner da por bueno el paso 1 por choques.*

1. *La cuerda.* Igual que hoy: cerrada, orientada, débil, en espacio plano con un tiempo; lo pequeño va aparte; probabilidades y energías positivas.
2. *El contacto.* La gravedad, las fuerzas y los quarks son vibraciones suyas. *Los choques no dependen de quién los mira, y la gravedad tira igual de toda masa y de todo giro.*
3. *La unión.* Para un observador muy rápido la cuerda es una suma de trozos iguales. *Dos cuerdas se unen en un punto, siempre con la misma regla,* sin marcas y sin saber cuánto miden.
4. *Las cuentas.* La cuerda que da una vuelta cerrada está completa, y las sumas de cargas cierran.

**Condición a condición.**

| | Condición | Qué es |
|---|---|---|
| 1 a 5 | las cinco de la premisa 1 (1a a 1e) | impuestas, como hoy |
| 6 | la gravedad es una vibración y tira de todo igual | impuesta la primera mitad; la segunda, *medida a baja energía* |
| 7 | fuerzas y quarks también son vibraciones | impuesta, como hoy |
| 8 | un observador muy rápido corta la cuerda en trozos iguales | impuesta |
| 9 | la energía se suma trozo a trozo, sin escala propia | impuesta |
| 10 | unión en un punto, con regla única, sin marca ni longitudes | impuesta |
| 11 | un lazo completo, y cada operador es bosón o fermión | impuesta |
| 12 | choques iguales para todos, también los que forman cuerdas pesadas | *medida a baja energía, extrapolada* |
| 13 | la gravedad tira igual de todo giro, también en cuerdas pesadas | *medida a baja energía, extrapolada* |
| 14 | hay una partícula sin giro ajena al giro propio | impuesta, técnica |
| 15 | las sumas de cargas cierran | impuesta, como hoy |
| 16 | la unión es un producto de lados | impuesta, solo para 12 + 12 en D = 8 |

**¿Más corta o más larga? Igual.** Hoy son 15 filas (1a a 4e) más las sumas con un lazo: 16. Salen siete: 2c, 3, 3′, 4a, 4b, 4d y 4e; y de 4c queda la suma. Entran 8 a 14 y 16. *Otro reparto de filas daría 15 o 17: no hay que leer nada en el empate.*

**¿Mejor?** *A favor:* desaparecen el giro local hacia el tiempo, las reglas de superficie, los fantasmas y los descartes; y 12 y 13 tienen una versión medida. *En contra:* 8 a 11 siguen siendo frases sobre la superficie que nadie ha visto; 12 y 13 se extrapolan a energías enormes; y el paso 1 nuevo tiene menos lectores que el antiguo. **No recomiendo cambiar core-law hasta tener el veredicto de core-partner.**

## 6. Fuentes abiertas

| Fuente | Qué uso |
|---|---|
| [hep-th/9703030](https://arxiv.org/abs/hep-th/9703030), sección del vértice | en cono de luz hay que añadir ψ·∂X en el punto de unión para que el resultado sea relativista (lo atribuye a Mandelstam); pesos (3/2, 3/2), un factor por lado |
| [arXiv:0906.3577](https://arxiv.org/abs/0906.3577), resumen, introducción y discusión | lo mismo para la cuerda NSR. *Aviso:* cuando dos puntos de unión se juntan hay infinitos; lo resuelven con cuatro cuerdas NS–NS |

Ese aviso toca los choques de cuatro cuerdas, no las uniones de tres que uso en la sección 2. *Sí toca a core-onecharge.* No he abierto el original de Mandelstam. Los pesos y contenidos de SU(2), SU(3) y SO(6) son de libro, citados de memoria y evaluados en el programa.

## 7. Límites

1. **Lo que hay que atacar:** 2.1 b. Supone que V^a tiene un signo definido al dar la vuelta, y que se puede hacer el portador tan corto como se quiera con momentos complejos.
2. En 24 + 12, los pesos dejarían también en O términos (1, 1/2), como ∂̄X·ψ o j̃χ. *La conclusión no cambia:* 2.1 e cuenta portadores, sea cual sea la corriente. El paso b sí usa que ψ·∂X está en O.
3. 2.4 usa que toda simetría continua del interior tiene corriente. *No es un teorema* (R14520); lo tomo como parte de «interior compacto y sencillo».
4. Condiciones necesarias, al orden más bajo, salvo las sumas.
5. 12 y 24 se toman del paso 1. *Si core-partner lo tumba, esto sigue valiendo con el paso 1 antiguo, pero la premisa 3 no se va de la ley.*
6. Datos medidos en 4D y trasladados a 8: compara, no explica.
7. **Ejecutado:** `core_d8join.py` y `ruff` sobre él. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R15120 | Light cone, D = 8: a short carrier leaves V = J + k.psi chi on a side of 12; since a closed string has no marked point and gluons feel each other, chi has whole exponents with itself, so carriers are free fermions and at most 6 fit; three-string joinings only | symbolic, by hand, with hypotheses |
| R15121 | Colour does not fit on a side of 12 in D = 8, two ways: 8 carriers against 6, and an octet of weight at most 1/2 needs level 3 and content 4 against 3; in 24 + 12 colour is wholly on the side of 24 with positive level, without premise 3, parity or non-mixing | symbolic; numbers by code |
| R15122 | The parity of half-spin sides follows from signs around a three-string joining, not from complete SO(7) groups, which only see the total turn | symbolic, by hand |
| R15123 | In 12 + 12 the bracket alone allows su(3) = so(3) + 5 or su(2) + u(1) + 4; weights forbid it: an SU(2) with its three carriers on a side needs 3/16, a half-spin side has 1/8 | symbolic, given R15124's sentence; numbers by code |
| R15124 | Smallest extra sentence for 12 + 12 in D = 8: the joining rule is a product of one factor per side; without it an SU(2) with carriers on one side and level at least 4 on the other is not excluded by weights | symbolic for the weights; no string known |
| R15125 | In D = 8 a second own spin SO(6) inside the side of 12 fills the content 3 and leaves no massless spin 1/2 state, so the quark excludes it | symbolic; assumes the extra spin has currents |
| R15126 | The D = 8 sum colour^3 x weak^2 uses closed string, one loop and one two-index field, and nothing of premise 3; with b = 0 only k_3 > 0 is needed, not the place of the weak force | symbolic |
| R15127 | VERDICT: premise 3 can leave the D = 8 step; with 24 + 12 nothing replaces it beyond one fast observer and a pointlike joining, with 12 + 12 the sentence of R15124 does | heuristic; symbolic pieces |
| R15128 | The law with premise 3 replaced on both sides has four sentences and 16 conditions, as many as now; two of the new ones are measured at low energy and extrapolated; it holds only if step 1 by collisions does | heuristic |

**Dependencias:** R15121 de R15120; R15123 de R15121, R15122, R15124 y R14666; R15126 de R12780, R13006 y R15121; R15127 de R15121 a R15126; R15128 de R15127, R15040 a R15046 y R14949. Libres: R15129 a R15139.

**Enmiendas propuestas:** R14887 y R14949, nota: «D = 8 without the old premise: R15127, not reviewed». R14885: «no further own spin on the side of 12 in D = 8: R15125». R14782 y R14702 a R14704, *sin cambio:* siguen siendo la prueba en vigor.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*.

## 9. Siguiente paso

Un lector hostil, mejor Astra, para 2.1 b. Si aguanta y core-partner también, escribir la sección 5 como cuarta edición de core-law.
