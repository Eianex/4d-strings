- **Eslabón de la ley:** la junta «un portador del lado de 12 es un fermión libre», que descarta D = 8. **Decisión en 4D que cambia:** la exclusión del 8 deja de apoyarse en una hipótesis mal escrita (J4).
- **Impuesto:** las cuatro premisas del paso 1 (core-timelike), con la segunda **ampliada**: *todas* las cuerdas, no solo el gravitón, se tocan en puntos, y el camino no importa.
- **Deducido:** los portadores del lado de 12 son fermiones libres, caben 6 en D = 8 y el color no cabe en ese lado ni repartido entre dos.
- **Seguir o cerrar:** cerrada con hipótesis. La ampliación no se deduce de lo demás.

# core-joints2: qué sustituye a J4

> **Nota del 31 de diciembre de 2026, integración 90.** Registrado como R14660 a R14667. **CONDICIÓN, tercera lectura de Astra (suya):** correcto solo si se imponen a la vista un factor común y la separación de los dos lados; la localidad sola no los da. Las polarizaciones de 1.3 y la paridad de 3.1 piden su arreglo. R14661, R14664 y R14665 entran como conjetura. Lo escribe `core-joints3`. Salida guardada en [core_joints2.txt](../data/core_joints2.txt).

## Una página para el propietario

**Las palabras.** *Portador*: la partícula que lleva una fuerza; el color tiene 8. *Contenido*: el sitio de cada lado de la cuerda, 24 o 12.

**Qué falló.** Yo escribí: «al unir cuerdas del mundo salen cuerdas del mundo». Astra vio que no basta: *solo habla de lo que sale, y calla sobre lo que no llega a salir.* Además, leída al pie de la letra, prohibía hasta el vacío. **Tenía razón.**

**Con qué se sustituye.** Con una frase sobre la superficie que barre la cuerda:

> *Cada cuerda toca esa superficie en un punto. Si paseo un punto alrededor de otro y vuelvo, todo queda igual.*

**Cómo se usa, en tres pasos.**

1. Tomo cuatro portadores. Repito la cuenta con cuatro gravitones en los mismos sitios.
2. Divido una cuenta por la otra. *Todo lo que no conozco es común y se va.*
3. Queda una función que solo puede ser la de vibraciones independientes. Cada una ocupa 1/2, y en 8 dimensiones hay sitio para 3 ÷ (1/2) = **6 portadores. El color tiene 8.**

**¿Es una premisa más?** *Sí en contenido.* La lista del paso 1 solo pedía esto al gravitón; ahora se lo pide a los portadores y a los quarks. No alarga la lista: amplía la segunda frase. En los libros forma parte de lo que se llama «una cuerda».

**Dos lados de 12.** El argumento de Astra es mejor que el mío: si hay portadores con espín en los dos lados, las fuerzas solo pueden ser copias de la débil y cargas sueltas. *El color no cabe ni escondido en una fuerza mayor.*

**La frase, corregida.**

> *Si la gravedad, las fuerzas y los quarks son vibraciones de una misma cuerda cerrada que interactúa poco, y se tocan en puntos de una sola superficie, igual para todos y con reglas sencillas, entonces un mundo donde la fuerza débil distingue a los quarks de los antiquarks de su misma mano, con tantos quarks como antiquarks zurdos y sin otra materia de color de una sola mano, solo puede tener 4 dimensiones.*

Se mira antes del Higgs y sin las parejas espejo. *No explica el 4:* esos datos se midieron en cuatro dimensiones.

**Confianza.** *Demostrado a mano con hipótesis; los números, por código. Un autor; Astra revisó la versión anterior, no esta.*

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R14660 a R14667, solo propuestas. Programa: [core_joints2.py](../scripts/core_joints2.py), un segundo. No reclamo novedad.

| Impuesto | Deducido | Contraejemplo que lo tumbaría |
|---|---|---|
| P1 a P4, sección 5 | R14661 a R14665 | una cuerda que cumpla P1 a P4 con más de 6 portadores de un lado de 12 en D = 8. *No buscada en listas.* |

## 1. El hueco y su sustituto (puntos 1, 2 y 3 de Astra)

### 1.1 Por qué J4 no servía

1. Un canal que no iguala niveles *no deja polo* en la amplitud. Pedir buenos polos no dice nada de él.
2. El canal vacío de χχ tiene pesos (0, 0) y tampoco iguala 24 + 12 (hace falta diferencia 1/2). J4 al pie de la letra lo quitaba.
3. Yo pegaba el canal a un gravitón sin demostrar que esa cuerda sobrevive.

Igualar niveles y ser local son dos condiciones distintas. Así lo separa [arXiv:1706.03305](https://arxiv.org/abs/1706.03305), sección 3 (leída esa parte): que el vértice sea periódico «no basta», y añade la localidad mutua.

### 1.2 El sustituto: encuentro local (R14660)

**J4′.** Para gravitones, portadores y cuerdas sin masa de espín 1/2 existen correladores completos en la esfera, W(z₁, …, z_m), también con otras cuerdas insertadas, tales que:

- **(a) Factor común.** W = U × (espacio, lado 1) × (espacio, lado 2) × (interior). U depende de los puntos, los momentos y la clase de espín. *No depende de qué portador es, y es el mismo si se cambia un portador por un gravitón de la misma clase.* No se anula.
- **(b) Un solo valor.** Llevar un punto alrededor de otro y volver deja W igual.
- **(c) Unión.** Lo que se inserta donde se juntan las cuerdas es un producto, un factor por lado, y cumple (b).

No se pide que U tenga una forma concreta, ni fantasmas, ni que χ exista suelto.

**¿Teorema o definición?**

| Formulación | Estado de J4′ |
|---|---|
| Covariante: fondo = teoría conforme local completa, con todas las cuerdas como vértices | *parte de la definición*. Si no, la integral sobre la posición no está definida |
| Solo vibraciones físicas | *impuesta*. La amplitud es correlador transversal × factor común, pero con inserciones en los puntos de unión: [arXiv:0906.3577](https://arxiv.org/abs/0906.3577), sección 2 (leída esa parte) |
| Solo amplitudes con polos físicos | *no se deduce*. Es el hueco de Astra |

Otro aviso de la literatura: con ramas en los productos «hace falta una proyección para tener amplitudes bien definidas» ([hep-th/9411028](https://arxiv.org/abs/hep-th/9411028), caso fraccionario). *Es el resquicio de Astra, y lleva a una ampliación local.*

### 1.3 Lema 1, reescrito (R14661)

**Enunciado.** Con P1 y J4′, N portadores de pesos interiores (0, 1/2) tienen producto χₐ(z) χ_b(0) = δₐ_b / z + regular, y **N ≤ 2 × (contenido interior de su lado)**.

1. *Una coordenada.* ‖L₋₁χ‖² = 0 en el lado opuesto. Los correladores interiores de χ no dependen de esa coordenada fuera de los puntos de choque.
2. *Cuatro portadores, polarizaciones i, i, j, j en el lado opuesto, con i ≠ j.* Los cuatro momentos ocupan como mucho 3 dimensiones; en D = 8 quedan 5 para elegir i y j perpendiculares. El factor del lado opuesto es un solo término sin ceros: 1/w₁₂² w₃₄² con ∂X, o 1/w₁₂ w₃₄ con ψ̃.
3. *Cuatro gravitones con los mismos momentos:* i, i, j, j en el lado opuesto y k, k, l, l en el propio, k ≠ l. Su factor propio es 1/z₁₂ z₃₄.
4. *Cociente.* U, los momentos y el lado opuesto se van:

       W(portadores) / W(gravitones) = F_abcd(z₁, …, z₄) × z₁₂ z₃₄

   Por (b), F tiene un solo valor. *No hace falta saber nada de U ni usar fantasmas.*
5. *Polos simples.* Los pesos interiores no son negativos: F crece como mucho como 1/z. Un solo valor obliga a pesos enteros en **todo canal que aparece con coeficiente no nulo**. Con peso 0 solo está el vacío. Como F cae como 1/z₁ lejos, queda fijada:

       F_abcd = δ_ab δ_cd / z₁₂z₃₄ − δ_ac δ_bd / z₁₃z₂₄ + δ_ad δ_bc / z₁₄z₂₃

6. *De la función al operador.* Si χₐ χ_b produce un campo O, su norma aparece en ⟨χₐ χ_b χ_b χₐ⟩. Luego O tiene peso entero.
7. *Sitio, sin suponer que χ exista suelto.* Sumo a, a, b, b con x = z₁₂z₃₄ / z₁₃z₂₄:

       N² + N (x/(1−x) − x) = N² + N x² + N x³ + …

   La energía interior, de contenido c, aporta (2h²/c) N² x² = N² x² / 2c, con h = 1/2. Las demás aportaciones son positivas: N²/2c ≤ N, o sea **N ≤ 2c**. ∎

En D = 8, c = 3 y N ≤ 6. *Esta cota solo usa cuatro puntos y normas positivas.* Lo mismo con corrientes de peso 1 en el lado de 24: salen polos dobles y simples, y nivel positivo.

### 1.4 Fuerza del sustituto

| Comparación | Respuesta |
|---|---|
| ¿Equivale a suponer campos locales de un solo lado? | **No, es menos.** SU(2) nivel 10 completo tiene j = 2 con pesos (1/2, 1/2): todo es local y no hay campo de un lado. El campo de un lado sale de J4′ *más* los pesos (0, 1/2) |
| ¿Sale de «cada lado gira punto a punto»? | **No.** ∂X pegado a la pieza j = 2 de *un solo lado* tiene giros locales y no cumple (b) |
| ¿Da los giros locales? | con el argumento del gravitón de baja energía (R14521, heurístico), sí. *El empujón, no* |
| ¿Se deduce de «poco» o «cerrada»? | no lo sé hacer |

### 1.5 ¿Lo dan ya las cuatro premisas de core-timelike? (R14662)

**Tal como están escritas, no.** Piden local tres cosas: el giro propio, las reglas de la superficie y el toque del *gravitón*. Ninguna habla de portadores ni de quarks. El ejemplo de ∂X con la pieza j = 2 enseña el salto lógico: energía y giros locales, gravitón en un punto, y portadores que no lo son. *Es un ejemplo del salto, no una cuerda; no he mirado si admite la regla G.*

**Si «la cuerda es una superficie» se lee como «teoría local completa, en la que toda cuerda del espectro es un operador puntual», sí:** J4′ es entonces parte de la premisa y no hay que añadir frase. Pero esa lectura contiene más que T1 a T4. Lo honrado es escribirla. Propongo ampliar la premisa 2, sección 5. *Siguen siendo cuatro frases, con un supuesto más dentro.*

### 1.6 El control de Astra, corregido (R14663)

SU(2) de nivel 10, j = 2, código:

| Combinación en un canal | Pesos que salen en el canal cruzado |
|---|---|
| solo el vacío | 1/6, 1/2 y 5/3, con coeficientes −0,443, 0,518 y 0,443 |
| vacío + (−1,414) × (j = 3) | **solo 0 y 1** |

- Queda fuera por (b), no por igualdad de niveles, que es lo que yo decía.
- La única función de un solo valor necesita j = 3. *Es la ampliación local que permite una proyección:* cinco fermiones libres. Astra tiene razón en dejar esa puerta abierta, y por ella se entra en el lema, no se sale.

## 2. Lema 2 con el atajo de Astra (punto 4, R14664)

**Enunciado.** Si una cuerda sin masa S toma espín 1/2 de un lado de 12, ese lado tiene N ≤ 10 − D portadores ordinarios. S puede ser un quark o un portador g′ con espín en los dos lados.

1. Comparo Gᵏ = ψᵏ × (índice i opuesto) y Cₐ = χₐ × (*el mismo* i), dos copias de cada uno, alrededor de la misma S y su conjugada.
2. U es común. El factor opuesto también, y es *una sola función*: vector × espinor da un único canal; con ∂X las potencias son enteras (i perpendicular a los momentos).
3. El cociente deja ⟨S|χₐχ_b|S⟩ / ⟨S|ψᵏψᵏ|S⟩ con un solo valor. ψ cambia de signo alrededor de un espinor. **Luego χₐ también cambia de signo.**
4. No es una función nula: su residuo en el choque es δₐ_b. Entonces χₐ tiene modos enteros sobre S.
5. *Energía.* T_χ = ½ Σ :∂χ χ: sale del producto del lema 1. Sobre S vale N/16 más términos positivos. Lo que queda, T − T_χ, tiene contenido no negativo y la energía acotada por abajo: no resta. Luego el peso interior de S es al menos N/16.
6. (D − 2)/16 + N/16 ≤ 1/2, o sea **N ≤ 10 − D**. En D = 8, 6/16 + N/16 ≤ 8/16: N ≤ 2. ∎

**Hipótesis usadas:** J4′ con S incluida, y el mismo factor común para Gᵏ y Cₐ. *Ya no uso los modos de O = ψχ.* La advertencia de Astra es correcta: O₋₁/₂ puede dar cero en un estado concreto; mi paso 2 antiguo necesitaba modos negativos grandes. Queda retirado.

*Control de libro:* tipo II sobre un toro en D = 8 tiene N₁ = N₂ = 2, justo el tope, y dos portadores con espín en los dos lados. Todas sus fuerzas son cargas sueltas.

## 3. Las fuerzas con dos lados de 12 (puntos 5 y 6)

g₁ = χ × ψ̃; g₂ = ψ × χ̃; g′ = espinor × espinor. g₀ = g₁ + g₂.

### 3.1 La paridad (R14665)

θ = dar una vuelta entera solo al giro propio del lado 1: +1 en g₀, −1 en g′.

- *Astra tiene razón:* que la corriente sea local no basta. La unión tiene que respetar θ.
- **Lo respeta, por J4′ (c).** Sea P la inserción del lado 1. Un trozo tensor y un trozo espinor de P dan signos opuestos cuando un gravitón los rodea, con el mismo U. No pueden cumplir (b) los dos. Tres gravitones se acoplan (hay gravedad), y eso exige el trozo tensor. *P es par.* Entonces las constantes con un número impar de g′ son cero.

### 3.2 g₁ y g₂ no se mezclan (R14665)

Mi razón antigua olvidaba la inserción. La nueva no necesita conocerla:

1. Sea m_c el factor del lado 2 para (ψ̃, ψ̃, χ̃_c). Con dos índices, su número de momentos es par: es simétrico al cambiar los dos primeros.
2. Ese mismo factor aparece en «dos gravitones y un portador», junto al factor (ψ, ψ, ψ) del lado 1, que es antisimétrico.
3. El total sería antisimétrico para dos bosones del mismo juego: tiene que ser cero. El factor (ψ, ψ, ψ) no lo es. Luego **m_c = 0**.
4. Dos de g₁ y uno de g₂ llevan m_c: cero. Al revés, igual. *Vale también en 24 + 12.*

### 3.3 El lema de álgebra (R14666)

**Enunciado (Astra).** Sea g compacta con una paridad cuya parte par g₀ es abeliana. Entonces g es una suma de su(2) y un centro.

Verificado línea a línea, con g_C = g₀ + pesos a de g₀ en la parte impar:

1. [p_a, p_b] tiene peso a + b y es par. Lo par tiene peso 0: **cero salvo a + b = 0**.
2. ⟨H, [X, X̄]⟩ = a(H) ⟨X, X̄⟩: **[X, X̄] = ⟨X, X̄⟩ a\***.
3. Y de peso b ≠ ±a: por 1, X y X̄ conmutan con Y. Jacobi da ⟨X, X̄⟩ (a·b) Y = 0: **a·b = 0**.
4. Y de peso a, ortogonal a X: por 2, [X̄, Y] = 0. Jacobi da (a·a) Y = 0. Como a·a > 0, **Y = 0**: multiplicidad uno.
5. Peso 0 impar: conmuta con g₀; con p_b da algo par de peso b ≠ 0, cero; con otro de peso 0, el producto por cualquier H es cero. **Central.**
6. Cada ±a, con a\*, es un su(2). Lo demás es centro. ∎

Usa norma positiva (en 2 y 4). *No hay hueco.* **su(3) no cabe:** su proyección a cada su(2) sería inyectiva (8 > 3) o cero. Tampoco como diagonal ni dentro de una fuerza mayor.

*Código exacto:* su(2)³ cumple todos los pasos. su(3) con su parte diagonal como g₀ falla en el paso 1, donde debe: 12 parejas ordenadas de elementos impares tienen corchete *impar*. Esa división no es una paridad.

### 3.4 Conclusión (R14665)

- **g′ = 0:** g = g₁ + g₂, cada una con 6 portadores o menos. La proyección del color a cada una es cero (8 > 6).
- **g′ ≠ 0:** por el lema 2, N₁ ≤ 2 y N₂ ≤ 2. Son abelianas y no se mezclan: g₀ es abeliana. Por 3.3, no hay color.

**Se retira «el color es un sumando entero de las fuerzas».** También en 24 + 12: la parte del lado de 12 tiene 6 o menos, así que el color entero está en el de 24, con nivel positivo.

## 4. Astra, punto por punto

| Punto | Respuesta |
|---|---|
| 1. El momento común no cambia la diferencia | de acuerdo |
| 2. El hueco de J4 | **correcto en los dos avisos**; J4 retirada |
| 3. Correladores locales y puntos i, i, j, j | **adoptado**, y el factor común se elimina dividiendo por gravitones; proyecciones: control rehecho |
| 4. Atajo del lema 2 | **adoptado**; hipótesis escritas; O₋₁/₂ retirado |
| 5. Involución | **correcto**; deducida de J4′ (c) y de que tres gravitones se acoplan |
| 6. Álgebra | **correcto y adoptado**; «ideal» fuera de toda la prueba |

## 5. Lista final de hipótesis (R14667)

**Impuesto (la lista de core-timelike, con la segunda ampliada):**

1. *Una cuerda cerrada que interactúa poco,* en espacio plano de al menos 4 dimensiones, con energías interiores separadas, un vacío y probabilidades positivas.
2. *La gravedad, las fuerzas y los quarks son vibraciones suyas. Cada una toca la superficie en un punto, y pasear un punto alrededor de otro no cambia nada.* **Lo nuevo: «las fuerzas y los quarks» y la segunda mitad.**
3. *La cuerda es una superficie, la misma para todos los observadores.*
4. *Esa superficie tiene una sola energía y ninguna regla de peso mayor que 2.*

**Consistencia, ya usada:** las sumas de cargas de las partículas sin masa cierran.

**Observado, medido en 4D:**

5. Gravedad y relatividad.
6. La débil, una SU(2), actúa sobre los quarks zurdos y sobre ningún antiquark zurdo. Se mira sin romper y sin parejas espejo.
7. Hay tantos quarks como antiquarks zurdos (basta con que no haya más quarks).
8. Con color y una sola mano, solo tripletes y antitripletes.

**Entonces D = 4.** *Alternativa a 3 y 4:* «cada lado gira y se empuja punto a punto». La premisa 2 ampliada hace falta en los dos caminos.

**La frase cambia:** está en la primera página. «Con reglas sencillas» quiere decir la premisa 4.

## 6. Correcciones propuestas

Las de core-joints no están en el registro; se integran ya corregidas.

- **R14580:** se mantiene la conclusión. Sustituir «level matching against the graviton» por J4′ y el cociente con gravitones. Prueba: R14661.
- **R14581:** falsa la frase «level matching supplies the locality». La da J4′.
- **R14582:** excluida por falta de un solo valor; admitida solo con j = 3.
- **R14583:** prueba sustituida por R14664.
- **R14584:** el color no necesita ser un sumando; g₁ y las corrientes no se mezclan por R14665.
- **R14585:** prueba sustituida por R14665 y R14666.
- **R14586 y R14587:** sin cambio.
- **R14588:** cerrada con P1 a P4; J4 retirada.
- **R14500:** cerrada con las hipótesis de la sección 5; depende además de R14661, R14664, R14665 y R14587.
- **R14501:** la conclusión pasa a apoyarse en R14661, R14664 y R14665; la prueba por peso 1/2 y la del 3/16 contra 1/8 se retiran.
- **R14502:** vale solo con lados 24 y 12; con equilibrio exacto no usa la débil.
- **R14503:** impuesto hoy: las cuatro frases de la sección 5.

## 7. Límites

- *A mano, sin segunda derivación.* El código comprueba la cota, el cruce, el álgebra y la cuenta de espín; no comprueba J4′.
- **J4′ es lo más débil.** No la deduzco de amplitudes físicas. El apartado (c), un factor por lado, es lo habitual y también está supuesto.
- El paso 3.2 usa el acoplo de tres partículas sin masa con momentos complejos, como es costumbre.
- Primer orden en la fuerza de la cuerda. No he revisado core-timelike: uso sus premisas.
- Las fuentes: solo los apartados citados. El control del toro es de libro, no recalculado.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14660 | J4 is replaced by local joining: complete sphere correlators of gravitons, carriers and spin 1/2 strings with a common external factor and one value when a point goes round another; part of the definition of a covariant background, imposed otherwise | heuristic; literature for the definition |
| R14661 | Dividing four carriers of weights (0, 1/2) by four gravitons at the same momenta removes the external factor, forces the free-fermion four-point function and, with positive norms, N at most twice the inner content | symbolic, by hand; expansion checked by code |
| R14662 | The four premises of core-timelike as written make only the graviton, the own spin and the constraints local; read as a complete local surface theory they contain local joining, so premise 2 must be widened and the list keeps four sentences with one more assumption | heuristic |
| R14663 | For SU(2) level 10, j = 2, one-valued four-point functions exist only when j = 3 joins the vacuum channel | numerical, 1e-9 |
| R14664 | A massless string with spin 1/2 from a side of content 12 makes the N carriers of that side periodic, by comparison with the graviton around the same string, so N is at most 10 - D | symbolic, by hand |
| R14665 | In D = 8 with two sides of 12 colour is not a subalgebra of the forces: the spin parity of a side is kept by the joining and the two ordinary classes do not mix, both from the coupling of gravitons | symbolic, by hand |
| R14666 | Astra's lemma: a compact algebra with an order-two automorphism whose fixed part is abelian is a sum of su(2)s and a centre, so it has no su(3) subalgebra | symbolic, by hand; exact examples |
| R14667 | VERDICT: the chain from gravity and the observed quark to D = 4 closes under four imposed sentences, the second widened to forces and quarks; it links the quarks to D = 4 and does not explain the 4 | heuristic; symbolic pieces |

Dependencias: R14661 de R14660; R14664 de R14661; R14665 de R14660, R14664 y R14666; R14667 de R14662, R14587, R14665 y R14602. R14668 a R14679 quedan libres.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*, junta cerrada con hipótesis.

## 9. Siguiente paso

Integrar core-whole, core-joints y este informe como un solo texto con la lista de la sección 5. Para Astra, lo único que queda por atacar: el paso 4 del lema 1 (¿es de verdad común el factor U?) y 3.2.
