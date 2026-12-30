**Decisión en 4D que cambia: el paso 1 deja de estar «en reparación». Queda forzado con hipótesis, por otro orden. El 4 no sale de aquí.**

- **Eslabón de la ley:** la raíz del paso 1: por qué cada lado de la cuerda es de 24 con coste 1 o de 12 con coste 1/2.
- **Impuesto:** las cuatro frases de la sección 2.
- **Deducido:** cuántas reglas tiene la superficie, cuál es la segunda, y cuánto giro propio cabe.
- **Seguir o cerrar:** se cierra con hipótesis. Astra tenía razón: el paso 3 antiguo no estaba demostrado, y ya no se usa.

# core-timelike2: el paso 1, en un solo texto

> **Nota del 31 de diciembre de 2026, integración 90.** Registrado como R14720 a R14729. Programa repetido, misma salida. Espera un segundo lector. R14726 entra como heurístico, la etiqueta más débil de las dos que propone.

## Una página para el propietario

**Qué falló.** Yo descartaba un caso mirando un estado con *dos* vibraciones. Astra vio que la cuerda puede no tener ese estado. *Era un hueco de verdad.*

**Palabras.** *Regla de superficie*: dice qué vibraciones cuentan como reales. *Coste*: la energía que hay que pagar para llegar a masa cero.

**La idea nueva: preguntar solo por estados que la gravedad ya garantiza.**

1. **El gravitón existe.** Es una vibración de la cuerda, y toca a todas las cosas según su velocidad.
2. **Cuento reglas.** Sin supersimetría de superficie el coste es 1. Cada una lo baja 1/2: con una, 1/2; con dos, 0. *Con coste 0 no hay gravitón.* Así que hay una o ninguna.
3. **Si no hay ninguna,** no puede haber giro propio. Si lo hubiera, girar el gravitón hacia el tiempo daría un estado de probabilidad negativa.
4. **Si hay una,** la gravedad obliga a que cada posición tenga una pareja de espín.
5. **¿Cabe más giro que el de esas parejas?** Entonces habría otra vibración, tan ligera como el gravitón y del mismo tipo, con probabilidad negativa. *Se fabrica a partir del propio gravitón: nada puede quitar una y dejar la otra.* No cabe.

| Supersimetrías de superficie | Coste | Vibraciones que quedan | ¿Gravitón? | Tope de dimensiones |
|---:|---:|---:|---|---:|
| 0 | 1 | 24 | sí | 26 |
| 1 | 1/2 | 12 | sí | 10 |
| 2 | 0 | 0 | no | – |

**¿Qué ganamos?** El argumento es más corto y pide menos. También sale solo que la segunda regla es *una*.

**¿Qué sigue puesto a mano?** Que la superficie sea igual para todos los observadores, y que no tenga reglas más complicadas que la energía.

**Dos errores míos que corrijo.** Dije que «cerrar las cuentas» fija el giro propio: *falso*, hay un ejemplo que cierra con el triple de giro y falla solo por el tiempo. Y un signo mal puesto en un programa cambia un recuento de 18 a 15.

**Confianza:** *demostrado a mano con hipótesis; los ejemplos, por código. Un autor; Astra propuso parte del orden y no ha leído esta versión.* No digo que sea nuevo.

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R14720 a R14729, solo propuestas. Programa: [core_timelike2.py](../scripts/core_timelike2.py), un segundo. Salida: [core_timelike2.txt](../data/core_timelike2.txt). **Este texto sustituye a las secciones 1, 2 y 5 de core-timelike.**

## 1. El teorema

### 1.1 Hipótesis, un lado

- **T1.** Posiciones Xᵘ libres en espacio plano, D ≥ 3, un tiempo. El resto, M, no se mezcla con ellas. Normas positivas al girar el tiempo a espacio, energías separadas, un vacío.
- **T2.** El giro propio es una corriente local S^{μν} de peso 1 y nivel k, *también en las componentes 0i*, y pertenece a la teoría final.
- **T3.** Las reglas son corrientes sin índices del espacio, de peso 1/2, 1, 3/2 o 2. Actúan sobre todas las cuerdas. Cierran entre sí: en sus productos solo salen reglas, derivadas y *productos de reglas*. De peso 2 solo hay una independiente: T. Los fantasmas son los habituales.
- **T4.** El gravitón es un estado de la cuerda. A momento cero su operador en este lado es Jᵘ = i∂Xᵘ, que es lo que pide el acoplo universal. Si hay reglas G de peso 3/2, Jᵘ sale aplicando una de ellas al estado sin masa.
- **T5.** Ningún estado físico tiene norma negativa.

*Conclusión (R14720).* Sea n el número de reglas de peso 3/2.

| n | k | Forma | Materia | Coste, contenido |
|---:|---:|---|---|---|
| 0 | 0 | T | D + c = 26 | 1, 24 |
| 1 | 1 | T y G = ψ·J + G′, con G′G′ ~ 2T′ | 3D/2 + c = 15 | 1/2, 12 |

*Las dos últimas columnas y «ninguna otra regla de peso 1/2 o 1» piden además que las reglas cierren linealmente (1.6).*

### 1.2 Dos hechos que se usan todo el rato

1. **Peso cero.** En M solo el vacío tiene peso 0, y no lleva índices. Un campo de peso 0 con un índice, o con dos antisimétricos, es cero (D ≥ 3).
2. **Las reglas Φ (peso 1) y η (peso 1/2)** son de M: no hay con qué contraer una Jᵘ. Son escalares, luego S₀ las anula. S₁Φ tiene peso 0 y dos índices: cero. S₁η tiene peso negativo. **S conmuta con Φ y η.**

### 1.3 Cuántas reglas de peso 3/2: el gravitón decide (R14721)

1. Los fantasmas dan coste a = 1 − n/2. Las reglas de peso 1 y 1/2 no lo cambian.
2. El gravitón está en el sector del vacío: su operador a momento cero es J, y GJ solo tiene polos enteros. *Por eso vale la cuenta con modos semienteros.*
3. Un vector sin masa necesita peso a con un índice. Con a = 0 solo está el vacío; con a < 0, nada. **Luego n = 0 o n = 1.**

### 1.4 n = 0: no hay giro propio (R14722)

1. El gravitón es Jᵘ₋₁|p⟩ con p² = 0. J₁ lo lleva a |p⟩, y S₋₁ sube: S⁰ⁱ₋₁|p⟩ tiene el mismo nivel. *J y S son operadores de la teoría: el estado existe, con el mismo otro lado y los niveles igualados.*
2. Lo anulan Lₙ (n > 0; S es primaria), Φₙ (n ≥ 0) y η, por 1.2.
3. Su norma es −k. **Luego k = 0, y S = 0** por norma positiva. ∎

### 1.5 n = 1: la regla y el giro quedan fijados

**Paso A. La pareja (R14723).** Lo general es G = Vᵘ·J_μ + G_M, con Vᵘ de peso 1/2 en M. *Es el campo que fija el producto de G con J.*

1. El estado sin masa es Uᵘ₋₁/₂|p⟩, con U de M. Por T4, G₋₁/₂U contiene J: V no es cero.
2. VᵘVᵛ ~ N ηᵘᵛ/z, por 1.2. Al girar el tiempo, N > 0. Con N = 1, **V = ψ es un fermión libre** y M = ψ ⊗ M′.
3. ψᵘ₋₁/₂|p⟩ también está en la teoría: S₀ gira ese estado, y la parte de U ajena a ψ se separa con la corriente ψᵘψᵛ, que sale de J, J, G y G.

**Paso B. No hay términos mezclados (R14723).** Sea C el polo simple de GG: C = λT + productos de reglas.

1. [Jᵘₘ, G_r] = m ψᵘₘ₊ᵣ. Entonces Jᵘ₁C = Jᵘ₁G₋₁/₂G₋₃/₂|0⟩ = 2(Jᵘ + wᵘ), con wᵘ = ψᵘ₁/₂G_M, de peso 1 en M.
2. Por el otro lado, Jᵘ₁T = Jᵘ. Los productos de reglas no llevan J, *salvo uno*, ηG, que da αηψᵘ.
3. Luego λ = 2 y 2wᵘ = αηψᵘ. Pero ψᵛ₁/₂wᵘ es antisimétrico en μν, y ψᵛ₁/₂(ηψᵘ) es proporcional a ηᵘᵛ. **Luego α = 0 y wᵘ = 0.**
4. Con eso **G = ψ·J + G′**, con G′ en M′. De una vez se van ψψχ, ψψψ y ψ·V′.

**Paso C. El estado de prueba (R14724).** Sea S = ψψ + S′, con S′ ajeno a ψ. Sea χ^{μν} = S′₁G′, de peso 1/2 y con dos índices.

1. *Misma clase que el gravitón.* Vale esta igualdad:

       S⁰ⁱ₁ G₋₃/₂ G₁/₂ (e·ψ₋₁/₂)|p⟩ = (e·p) [ χ⁰ⁱ₋₁/₂ + (ψ⁰pⁱ − ψⁱp⁰)₋₁/₂ ] |p⟩

   A la izquierda solo hay S, *un par* de G y el gravitón. El segundo término es otro gravitón girado. La polarización con e·p ≠ 0 no es física, pero S₀ la da girando una que sí lo es, y aquí solo hace falta que sea un operador de la teoría. **Luego χ⁰ⁱ₋₁/₂|p⟩ está en la teoría:** toda proyección que conserve gravitón, S y G lo conserva. Peso, masa, paridad y otro lado son los de ψ.
2. *Es físico.* L₁ y Φ₁ dan peso negativo. G₁/₂χ y η₁/₂χ tienen peso 0 y dos índices: cero. Φ₀χ = S′₁Φ₀G′. Φ₀G = aG + (productos y derivadas de Φ y η). Aplicando J₁, Φ₀ψ = aψ; como Φ₀ conserva la norma, a = 0. Lo demás no lo toca S′: cero.
3. *Es de norma negativa.* La invariancia da ⟨χ⁰ⁱ|χ⁰ⁱ⟩ = −⟨χⁱʲ|χⁱʲ⟩ < 0 si χ ≠ 0. En D = 4 cabe además un término m ε^{μνρσ}, pero ε⁰ⁱ⁰ⁱ = 0. *Las dos mitades de so(4) no cambian nada.*
4. *No desaparece de la cohomología.* Lo que se identifica con cero es ortogonal a todo lo físico, incluido él mismo. Un estado físico con ⟨v|v⟩ ≠ 0 no puede ser de esos.

Por T5, **χ = 0**.

**Paso D. No sobra giro (R14725).**

1. S′₀G = 0 porque G es escalar, y S′₁G = χ = 0. S′ conmuta con G, y también con Φ y η.
2. Luego conmuta con C = 2T + productos de reglas, y por tanto con T.
3. Entonces ∂S′ = [L₋₁, S′] = 0, y **S′ = 0**. Queda S = ψψ y **k = 1**. ∎

### 1.6 Las demás reglas (R14726)

**Contenido.** La anomalía pide materia 26 − 11n + 2f + e, con f reglas de peso 1 y e de peso 1/2. Quitan 2 las de peso entero y 1 las de peso semientero. El resto es 24 − 12n, *haya las que haya*. El contenido 24 o 12 no depende de este apartado, si se acepta esa forma de contar.

**Con cierre lineal no hay ninguna.**

1. *Peso 1/2.* El término constante de ηη tendría que cancelarse con los fantasmas, y estos no dan ninguno. Norma cero: η = 0.
2. *Peso 1.* Los fantasmas de las Φ suman nivel cero o positivo, y G no lleva carga de Φ. La materia necesitaría nivel cero o negativo: Φ = 0.

*No sirve decirlo antes de fijar n.* Con dos G cargadas, Φ puede tener nivel positivo: es la regla J de la cuerda N = 2. Mi sección 1.3 antigua se saltaba esto.

Quedan T, y T con G. Los totales son 26 y 15, y de c ≥ 0 salen los topes 26 y 10.

## 2. Las premisas del paso 1

1. *Una cuerda cerrada que interactúa poco, en espacio plano, con energías interiores separadas, un vacío y probabilidades positivas.*
2. *El gravitón es una de sus vibraciones y la toca en un punto.*
3. *La cuerda es una superficie, la misma para todos los observadores: su giro propio es local también hacia el tiempo.*
4. *La superficie tiene una sola energía, y ninguna regla de peso mayor que 2; sus reglas valen para todas las cuerdas y cierran entre sí.*

**Cambios.** «Al menos 4 dimensiones» sobra: basta D ≥ 3. La frase 4 dice ahora dos cosas que estaban calladas.

**Encaje con la cadena «quarks → D = 4»** (core-joints3, R14700 a R14709, sus premisas P1 a P4):

| Aquí | Allí |
|---|---|
| 1 | P1 |
| 2, dicha solo del gravitón | P2, dicha también de fuerzas y quarks, y con «pasear un punto alrededor de otro no cambia nada» |
| 3 y 4 | **sustituyen a P3** («cada lado gira y se empuja punto a punto»). *Se usa un camino u otro; no hacen falta los dos* |
| no se usa | P4, el factor común de los dos lados. Solo trabaja en D = 8 y sigue impuesta |

**Se mantiene de core-timelike:** la densidad local del empujón (S^{ij}∂Xʲ + ψⁱG′) sale deducida (R14606), y la escritura de las reglas no es física: lo son coste, nivel y contenido (R14603).

## 3. Astra, punto por punto

| Punto | Respuesta |
|---|---|
| 1. χ⁰¹χ²³ puede no sobrevivir | **correcto; retirado.** Con la proyección habitual desaparece |
| 1. ε y las dos partes de so(4) en D = 4 | mirado: ε solo une 0i con jk y no toca la norma de 0i |
| 2. Fijar ψ por el producto con ∂X, y quitar los términos lineales | **adoptado**, 1.5 A y B. Sustituye a los pasos 2, 4 y 5 antiguos |
| 3. χ = S′₁G′, y un solo χ⁰ⁱ | **adoptado**, 1.5 C y D |
| 3. ¿Conservan χ las proyecciones y las reglas? | **demostrado bajo T2 a T4:** la igualdad de 1.5 C1. *Si una proyección quita S o cambia G por algo distinto de ±G, falla T2 o T3* |
| 3. ¿Desaparece de la cohomología? | no: norma distinta de cero, 1.5 C4 |
| 4. Productos de reglas y derivadas en GG | admitidos en toda la prueba de k = 1. El único peligroso, ηG, cae por simetría |

## 4. Ejemplos exactos (R14727)

| Contenido | ¿Cierra GG = 2T? | Resultado |
|---|---|---|
| ψ·J | sí | k = 1 |
| **ψ·J + (i/√2) χχχ**, seis χ^{μν} | **sí** | k = 3, materia 9 < 15. *Cierra y cabe;* solo cae por los 3 estados χ⁰ⁱ |
| ψ·J + ψψχ | no | aparece J·(ψχ), como dice el paso B |
| Segunda familia de vectores (V, W) | dos G, *una sola energía* | S no gira a W, falla T2; coste 0, sin gravitón |

El segundo muestra que hace falta el tiempo. El cuarto muestra que «dos supersimetrías dan dos energías» no es una regla general.

## 5. Correcciones a R14600-R14608

- **R14601:** el paso 3 no valía. Además, *«el cierre fija k = 1» es falso*: contraejemplo con k = 3. Lo fijan el cierre **y** la norma de χ⁰ⁱ. D ≥ 3 basta.
- **R14602:** la conclusión sigue; la prueba cambia. La unicidad de G sale del gravitón, y la ausencia de reglas de peso 1 y 1/2 pide cierre lineal.
- **R14600:** sigue. Se añade por qué el estado existe (1.4, punto 1).
- **R14608:** en la fila «parejas de los giros con término cúbico», el programa no bajaba el índice de tiempo, y esa G no cerraba. Con el signo y la fase buenos los estados negativos son 0, 3, **15**, no 0, 3, 18. *El veredicto no cambia.* No he tocado el programa antiguo.
- **R14603 a R14607:** sin cambios.

## 6. Impuesto, observado, deducido, contraejemplo

| Enunciado | Tipo | Confianza |
|---|---|---|
| Las cuatro frases de la sección 2 | IMPUESTO | – |
| Gravedad que toca a todo, relatividad | OBSERVADO | – |
| Una G o ninguna | DEDUCIDO | *a mano, con la cuenta de fantasmas de los libros* |
| k = 0 o k = 1; G = ψ·J + G′ | DEDUCIDO | *a mano; ejemplos por código* |
| Contenido 24 o 12, topes 26 y 10 | DEDUCIDO | *a mano* |
| Reglas de peso 5/2 o más | NO EXCLUIDO | R14604, abierta |
| Una cuerda con gravitón, estas premisas y giro propio de nivel 2 o más | CONTRAEJEMPLO que lo tumbaría | no buscado en listas |
| D = 4, 1/6, primos 2 y 3 | NO SALE | – |

## 7. Límites

- *A mano, un autor.* El código comprueba ejemplos libres, no el teorema.
- Los puntos más débiles: T2 en las componentes 0i, y T3 (peso 2 como mucho).
- Sin cierre lineal no excluyo reglas extra de peso 1 y 1/2 dentro de M′. k, coste y tope del número de G no dependen de ello; el recuento 24 o 12, solo como cuenta de grados de libertad.
- El coste 1 − n/2 y el teorema del fermión libre son de libro; no he abierto fuentes nuevas.
- Orden más bajo en la fuerza de la cuerda. No se han ejecutado pruebas generales.

## 8. Propuestas para el registro

- **R14720** (symbolic): With surface rules of weight at most 2, one energy, a local own spin and a graviton, each side has either T alone and no own spin, or T and one G = psi.J + G' with own spin of level exactly one; replaces the proof of R14601 and R14602
- **R14721** (symbolic): A massless graviton in the vacuum sector allows at most one weight-3/2 rule, because the cost is 1 - n/2
- **R14722** (symbolic): With no weight-3/2 rule the state S^{0i}_{-1}|p>, reached from the graviton with local currents, is physical with norm -k, so k = 0
- **R14723** (symbolic): The J-linear part of GG fixes G = psi.J + G' with G' regular with psi, products of rules included
- **R14724** (symbolic): chi^{0i}_{-1/2}|p>, chi = S'_1 G', is obtained from the graviton with S and a pair of G, so no projection keeping them removes it; it is physical, of negative norm and not exact
- **R14725** (symbolic): chi = 0 makes the remaining own spin commute with T, hence vanish: k = 1
- **R14726** (symbolic under linear closure; heuristic count otherwise): No further rules of weight 1/2 or 1; content 24 - 12n whatever their number
- **R14727** (symbolic): Exact free example, D = 4: G = psi.J + (i/sqrt 2) chi chi chi closes with k = 3 and matter 9, so closure alone does not fix the level; two supercurrents with one energy also exist
- **R14728** (numerical): Corrected count for that example: 0, 3, 15 negative-norm physical states at levels 0, 1/2, 1 (R14608 had 18, from a sign)
- **R14729** (symbolic): Final premises of step 1: four sentences, D at least 3 instead of 4

Dependencias: R14720 de R14721 a R14725; R14726 de R14721; R14728 corrige R14608; R14601 y R14602 pasan a depender de R14720. Quedan libres R14730 a R14739.

## 9. Siguiente paso

Que otro modelo ataque una sola línea: *la igualdad de 1.5 C1*. Si aguanta, el paso 1 queda como está y los puestos de fundamento siguen con el interior, donde se decide el 4.

**Mapa:** ninguna cuerda cambia de estado.
