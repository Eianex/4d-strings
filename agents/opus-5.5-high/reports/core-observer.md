**Decisión en 4D que cambia: la premisa más débil de la ley se cambia por otra más débil en el paso 1. Los lados de 24 y de 12 ya no piden nada a la superficie para observadores en movimiento. Para descartar D = 8, la premisa antigua sigue puesta.**

- **Eslabón de la ley:** la premisa 3 de core-law, de la que cuelgan 24 y 12, 26 y 10.
- **Impuesto:** cuerda hecha de trozos iguales, con energía que se suma; se une y se parte en un punto, siempre igual; y lo de la sección 3.
- **Deducido:** cada lado es (24, coste 1) o (12, coste 1/2). *No sale del espectro; sale de los choques.*
- **Seguir o cerrar:** se cierra la pregunta. Falta un lector hostil de la sección 3 antes de cambiar la ley.

# core-observer: ¿hace falta que la superficie sea igual para todos los observadores?

> **Nota del 31 de diciembre de 2026, integración 93.** Lo que sigue a este informe: la luz no cierra el paso 1 (R15027). La lista más completa por choques es la de [core-onecharge](core-onecharge.md), R15046, heurística y sin usar en la ley.

> **Nota del 31 de diciembre de 2026, integración 92.** Registrado como R14880 a R14888, *solo como posible recambio futuro de la premisa 3*; la ley no lo usa. Programa repetido, misma salida. **CORRECCIÓN ([core-joining](core-joining.md), objeciones de Astra, suyas):** con el gravitón solo no se elige si los dos lados cuestan menos de 1, porque a = 1/4 pasa; O6 se retira; 3/2 por lado es una hipótesis. R14884 y R14887 entran como conjetura; R14883 y R14885, como heurístico.

## Una página para el propietario

**La pregunta.** Poníamos a mano que la superficie de la cuerda se ve igual desde cualquier observador en movimiento. Eso nadie lo ha visto. Lo que sí se ve: *las partículas y sus choques cumplen la relatividad.* ¿Basta con eso?

**Respuesta corta.** *Con las partículas sueltas, no. Con los choques, sí,* para obtener 24 y 12.

**Paso 1. Las partículas sueltas no bastan.** Una partícula con masa, quieta, tiene que poder girar en todas las direcciones. Eso obliga a que sus vibraciones vengan en grupos completos. He buscado una cuerda que lo cumpla y no sea de las nuestras. Existe:

| | Coste | Sitio | ¿Grupos completos? | ¿Vibración de giro 2 sin masa? |
|---|---:|---:|---|---|
| nuestro lado sin pareja | 1 | 24 | sí | sí |
| nuestro lado con pareja | 1/2 | 12 | sí | sí |
| **la intrusa** | **1/3** | **8** | **sí, en todos los niveles** | **sí** |

**Paso 2. Ahora la hago chocar.** Dos cuerdas se unen en un punto. El choque tiene que salir igual si todo va más deprisa. Eso fija cuánto debe «pesar» el punto de unión:

> peso del punto = 3 − 3 × coste

**Paso 3. La gravedad pide otra cosa.** Tira de cada cuerda según su velocidad. Para eso, el punto de unión debe llevar una velocidad (pesa 1) y la pareja del gravitón (pesa lo que su coste):

> peso del punto = 1 + coste

**Paso 4. Las dos a la vez.** 3 − 3 × coste = 1 + coste. Luego 4 × coste = 2, y **coste = 1/2**. El sitio es 24 × 1/2 = **12**.

La otra salida: el gravitón es una vibración de posición. Cuesta 1, el punto no lleva nada (3 − 3 × 1 = 0), y el sitio es **24**.

**La intrusa cae.** Con coste 1/3 el punto debería pesar 3 − 1 = 2, y pesa 1 + 1/3 = 4/3. *Su gravitón no puede tirar de nada.* Con coste 1/6 pasa igual: 5/2 contra 7/6.

**La premisa 3 nueva, en palabras.** *La cuerda es una suma de trozos iguales: su energía se suma trozo a trozo, y las cuerdas se unen y se parten en un punto, siempre del mismo modo.* La relatividad ya no se pide a la superficie: se pide a las partículas y a sus choques, donde se ha medido.

**Lo que sobra.** «Cualquier trozo puede girar» tampoco hace falta aquí. La pareja de espín sale sola.

**Lo que no cambia.** El 4 lo sigue pidiendo la fuerza débil. Para descartar 8 dimensiones aún usamos la premisa antigua. El 1/6 no sale.

**Confianza:** *la intrusa, comprobada por código y con una razón general. Los choques, demostrados a mano con hipótesis; las potencias, comprobadas por código. Un autor, sin revisar.* Las piezas son conocidas; no digo que sea nuevo.

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R14880 a R14888, solo propuestas. Programa: [core_observer.py](../scripts/core_observer.py), menos de un segundo, exacto. Salida: [core_observer.txt](../data/core_observer.txt).

**Notación de un lado.** a = coste; c = contenido, 1 por posición; s = giro propio; k = nivel del giro propio, con coste mínimo s²/2k. β = p⁺ de cada cuerda, que es su longitud; β₃ = −β₁ − β₂. P = momento transversal relativo, β₂p₁ − β₁p₂. Masa² = peso − a.

## 1. Solo el espectro

### 1.1 Sin giro propio: sale el coste, no el contenido (R14880)

1. El gravitón pide α₋₁ sin masa: **a = 1**.
2. Las posiciones solas, con g en SO(D − 2):
   ∏ 1/det(1 − qⁿg) = ∏ (1 − qⁿ) / det_{D−1}(1 − qⁿg).
   Cada nivel es una combinación de grupos de SO(D − 1), con signos. Peso 2: simétrico sin traza. Peso 3: cúbico sin traza más antisimétrico. *En todo D.* El único nivel que no llena es el 1.
3. Con un interior de estados I_w, el vector α₋₁ ⊗ I_w pide I_w escalares en el peso w + 1. Los hay: L₋₁ no anula nada si w > 0.
4. Luego en los tres primeros niveles **todo interior unitario llena, con cualquier c**. D = 25 con 23 posiciones pasa.

*En D = 4 la condición es solo una desigualdad:* las copias de helicidad s no pueden ser menos que las de s + 1. Por eso ata tan poco.

### 1.2 Con giro propio: tampoco sale el coste (R14881)

**La intrusa, D = 4, los dos lados iguales.** Ocho posiciones:

- X¹, X², las del espacio; Y, una interior;
- dos en la red de pesos de SU(3), con su suma diagonal; tres más, en un toro cualquiera.

**El giro propio** es S = T₃ de SO(3) ⊂ SU(3), con 3 → giro 1. Es una corriente local, transversal, de nivel k = 2.

| Se pide | ¿Cumple? |
|---|---|
| normas positivas | sí: son posiciones |
| energía de superficie: a = c/24 | sí, 8/24 = 1/3 |
| un lazo consistente | sí: es un toro |
| gravitón | sí: 3 pesa 1/3. *Hay dos copias,* 3 ⊗ 3 y 3̄ ⊗ 3̄ |
| niveles completos | sí, **todos**: (X¹, X², Y) es un vector de SO(3), y la red da grupos de SU(2) de nivel 4 |

| Masa² de un lado | Giros |
|---:|---|
| 2/3 | 1 × giro 2, 2 × giro 1, 3 × giro 0 |
| 1 | 4 × giro 2, 10 × giro 1, 4 × giro 0 |
| 5/3 | 1 × giro 3, 8 × giro 2, 11 × giro 1, 12 × giro 0 |

*Control:* sin Y ni las otras tres, el primer nivel falla.

Como cada nivel llena, existe un empujón que cierra: el de cada partícula suelta. *No es local.* Es el hueco que R14525 dejaba abierto, ahora con ejemplo.

**No es la única.** Con SU(2) de nivel K, la vibración de giro 1 cuesta 2/(K + 2). Caben K = 3 a 7, con contenido 48/(K + 2). La de menor contenido es K = 7: 16/3. K = 4 es la más simple: *solo posiciones libres*. Tiene taquiones, como la cuerda de 26.

**Veredicto del espectro: no fuerza ni (24, 1) ni (12, 1/2).**

## 2. Lo que ya fija la superficie de un solo observador (R14882)

1. Masa²/2p⁺ con p⁺ = longitud: la energía va como 1/longitud. Una teoría local, positiva y sin escala es conforme.
2. Su energía más baja en un círculo es −c/24. Un término a − c/24 repartido como 1/longitud no es una suma de trozos: no cabe. Luego **c = 24a**, sin contar lazos.

## 3. Los choques

### 3.1 Hipótesis

- **O1.** Descripción de cono de luz: cada trozo lleva la misma porción de p⁺. *Es un solo observador, muy rápido.*
- **O2.** La energía se suma trozo a trozo. Un vacío, normas positivas, X libres aparte del interior.
- **O3.** Las cuerdas se unen en un punto, con un operador local O, el mismo para todas. Puede ser la identidad. *Si los dos lados tienen a < 1, además: O no distingue orientación, o sea, pesa lo mismo en los dos.*
- **O4.** *Relatividad de los choques:* tres partículas dan la misma amplitud a cualquier p⁺, y su dependencia en β es la de su helicidad.
- **O5.** *Principio de equivalencia:* el gravitón de helicidad +2 tira de una partícula sin giro como (P/β₃)², con la misma fuerza para todas.
- **O6.** O5 se aplica también al estado base de la cuerda antes de proyectar.

No se pide nada de S⁰ⁱ, ni densidad del empujón, ni reglas de superficie, ni giro propio local.

### 3.2 El peso del punto (R14883)

El punto de unión es un ángulo doble. Pesa c/16 por lado, más h/2 si O pesa h. La amplitud a cualquier p⁺ pide 3 en total, 3/2 por lado:

    c/16 + h/2 = 3/2,   y con c = 24a:   h = 3(1 − a)

- *Controles:* 24 posiciones, h = 0. Supercuerda, h = 3/2. Son los valores conocidos; el (3/2, 3/2) está en Dijkgraaf, Verlinde y Verlinde.
- h ≥ 0 da **a ≤ 1 y c ≤ 24**, sin gravitón.

### 3.3 El tirón de la gravedad (R14884)

1. *a = 1:* c = 24 y h = 0. Con α₋₁, el tirón es P/β₃ exacto. ✓
2. *a < 1:* α₋₁ no cabe en un estado sin masa. El gravitón es U, de peso a, sin α. Sin nada en O, su tirón no lleva P, y **es cero para lo que no tiene giro**.
3. O5 pide dos ∂X entre los dos lados. ¿Dos en el mismo? No: ∂X⁺∂X⁺ contiene α⁺₋₁α⁺₁, que cambia en 2 la helicidad de una cuerda *quieta*. Eso no va con P². Luego **uno por lado**.
4. En el límite de gravitón blando, el tirón es igual para todas. Entonces O contiene ∂X · V, con V la pareja de U, de peso a, o una derivada suya: h = 1 + a + m.
5. Con 3.2: a = 1/2 − m/4. Quedan m = 0 y m = 1.
6. *m = 1* daría a = 1/4, c = 6. ∂²X · U cambia al empujar de lado, y se prohíbe. ∂X · ∂U tira como 1 − 2x, con x = β₁/(β₁ + β₂): *cero cuando las dos cuerdas son iguales*. Contradice O5.
7. *m = 0:* el tirón no depende de x. **a = 1/2, c = 12, h = 3/2.** ∎

**Un lado de cada clase.** En el de a = 1, O tiene que ser la identidad: si no, el tirón sobre el estado base es cero. No hace falta que O pese igual en los dos lados: el 3 total da el otro. Con dos lados de a < 1 sí. Sin eso solo sabría a_izq + a_der = 1.

### 3.4 Lo que sale de regalo (R14885)

- U pesa 1/2: es un **fermión libre** ψⁱ, uno por dirección. El giro propio ψψ es local, *deducido*. Y O = ψ·∂X + G′ tiene el peso de la supercorriente. Que su álgebra sea la supersimetría no lo demuestro aquí.
- **Topes.** 24 posiciones: D ≤ 26. Con ψⁱ: 3(D − 2)/2 ≤ 12, D ≤ 10.
- *Tres gravitones:* las ψ dan β₃²/(β₁β₂) frente a un escalar. Es lo que pide la helicidad. ✓

**¿Y más giro propio, S′, que no sea ψψ?** El espectro lo admite: basta sumar al giro una carga interior de SU(2). O4 pide un factor (β₁/β₂)^(±s′). La unión de 3.3 no lo da: s′ = 0. *A mano y a primer orden en β₃.* Con esto un quark de giro 1/2 pide el lado de 12.

### 3.5 La familia intrusa, de golpe

| K | Coste | O debe pesar | ∂X · V pesa | ¿Iguales? |
|---:|---:|---:|---:|---|
| **2** | **1/2** | **3/2** | **3/2** | **sí** |
| 3 | 2/5 | 9/5 | 7/5 | no |
| 4 | 1/3 | 2 | 4/3 | no |
| 6 | 1/4 | 9/4 | 5/4 | no |

(K + 4)/(K + 2) = 3K/(K + 2) solo con K = 2. *El 4/3 es la regla fraccionaria conocida:* aquí cae por los choques, sin suponer giros locales hacia el tiempo.

## 4. ¿Dice el quark que «cualquier trozo puede girar»? (R14886)

No. El quark dice que la cuerda *entera* cambia de signo al dar una vuelta. Las posiciones solo giran enteros: hay algo de giro propio. Pero un signo de la cuerda entera no dice cómo se reparte, y core-local tiene ejemplos de giro sin reparto. Tampoco basta añadir gravitones de giro 2 en la misma cuerda: la intrusa con K impar tiene giros enteros y medios. Lo que da el reparto es el *tirón* del gravitón, y solo tras fijar a = 1/2. El quark sirve después: elige el lado de 12.

## 5. Impuesto, observado, deducido (R14887)

| Frase | Tipo |
|---|---|
| Cerrada, débil, espacio plano, un vacío, positiva | IMPUESTO, como antes |
| Existe la descripción de cono de luz, O1 | **IMPUESTO**, ahora dicho |
| La energía es suma de trozos; unión en un punto, igual para todas | **IMPUESTO**: la premisa 3 nueva |
| O6, y en 12 + 12 el punto sin orientación | **IMPUESTO**, técnico |
| Relatividad de partículas y choques; la gravedad tira de todo igual | OBSERVADO en 4D; *se extrapola* a la escala de la cuerda y al gravitón suelto |
| El gravitón es una vibración de la cuerda | IMPUESTO |
| c = 24a; (24, 1) o (12, 1/2); ψⁱ y su giro local | DEDUCIDO |
| D = 4, 1/6, primos 2 y 3 | NO SALE |

**¿Es de verdad más débil?** La superficie igual para todos, con sus reglas, da una descripción de cono de luz. Al revés no lo sé. *No es gratis:* O1 y O3 son frases sobre la superficie, pero de un solo observador. Desaparecen: S⁰ⁱ local, «cualquier trozo puede girar», las reglas de peso ≤ 2 y su cierre, *solo en el paso 1*.

**Lo que se pierde sin la premisa antigua.** En D = 8, la cadena usa representantes locales covariantes (R14782). No lo he traducido. Quedan dos opciones:

- *ley completa:* premisa 3 antigua, solo para el 8;
- *ley hasta «4 u 8»:* premisa 3 nueva. F1 y F2 quitan los demás.

## 6. Fuentes abiertas

| Fuente | Qué uso |
|---|---|
| [hep-th/9703030](https://arxiv.org/abs/hep-th/9703030), sección del vértice | la unión pide peso (3/2, 3/2); 24 posiciones o 8 con su pareja |
| [arXiv:0909.4675](https://arxiv.org/abs/0909.4675), ec. 2.33, C.22 y C.23 | factor de la unión con contenido cualquiera; fuera de 26 se rompe la relatividad *en la superficie* |
| [hep-th/9706180](https://arxiv.org/abs/hep-th/9706180), resumen e introducción | cuerda libre relativista en cono de luz con 1 < D < 25; dejan abiertos los choques. *Apoya 1.1* |
| [hep-th/0005097](https://arxiv.org/abs/hep-th/0005097), resumen e introducción | lo mismo con fermiones |
| [hep-th/9109001](https://arxiv.org/abs/hep-th/9109001), resumen | cuerdas fraccionarias |

Curtright y Thorn (1986) parece tratar los grupos de giro nivel a nivel. *No lo he podido abrir; no lo uso.*

## 7. Límites

1. **Lo que hay que atacar:** 3.3, puntos 3 y 4 (que O contenga ∂X · V con V de la familia de U), y O6.
2. La potencia de β del vacío, (β₁β₂β₃)^((1−a)/2), usa la fórmula publicada para c cualquiera y se normaliza con c = 24. Coincide con el peso 3/2, y la supercuerda sale bien *sin ajustarla*.
3. Condiciones necesarias: tres cuerdas, orden más bajo. No pruebo que nada más cierre.
4. 3.4, s′ = 0, es la parte menos firme.
5. En la intrusa, 1.2 vale en todos los niveles por construcción; el código mira tres. La positividad de 1.1 la afirmo hasta el peso 3 en todo D, y hasta el 4 en D = 4.
6. Ejecutado: `core_observer.py` y `ruff`. Ni pytest ni Lean.

## 8. Registro propuesto

- **R14880** (symbolic): Spectrum only, no own spin: the graviton gives cost 1, and at the first three massive levels the transverse oscillators with any unitary interior fill SO(D-1) in every D, so the content is not fixed
- **R14881** (symbolic): Smallest free-field counterexample to "the spectrum fixes the sides" in D = 4: content 8, cost 1/3, own spin level 2 from SO(3) in SU(3) at level 1; positive, one-loop consistent, spin 2 massless states, all massive levels filled; the SU(2)_K relatives fit for K = 3 to 7
- **R14882** (symbolic): If the surface energy is a sum over pieces and scales as 1/length, c = 24 a on each side without loops
- **R14883** (symbolic): A pointlike joining whose result is the same at any p+ needs c/16 + h/2 = 3/2 per side, so h = 3(1 - a), a <= 1 and content at most 24
- **R14884** (symbolic): With the equivalence principle for the graviton, the joining carries momentum times the partner of the graviton, h = 1 + a, so a = 1/2 and c = 12, or a = 1 and c = 24; no surface symmetry for moving observers is assumed (hypotheses O1 to O6)
- **R14885** (symbolic; heuristic for the absence of further own spin): On the side of 12 the graviton field is a free fermion per direction, its spin is local, and the joining operator has weight 3/2; ceilings 26 and 10
- **R14886** (heuristic): Spin 1/2 quarks and spin 2 gravitons on one string do not imply that a piece of string can be turned
- **R14887** (heuristic): VERDICT: for step 1 premise 3 is weakened to one light-front observer, energy summed over pieces and one pointlike joining, plus observed relativity of collisions; the exclusion of D = 8 still uses the old premise
- **R14888** (symbolic): Fractional sides miss the joining rule: (K+4)/(K+2) = 3K/(K+2) only for K = 2

Dependencias: R14884 de R14882 y R14883; R14885 y R14888 de R14884; R14887 de R14881, R14884 y R14782. **Enmiendas:** R14525, añadir «ejemplo en R14881»; R14780, nota: «para 24 y 12, 3 y 4 tienen la alternativa R14884, sin revisar». Libre: R14889 a R14899.

## 9. Siguiente paso

Un lector hostil de 3.3 y O6, de otro modelo si se puede. Si aguanta, una pregunta: *¿se puede descartar D = 8 en cono de luz, con O = ψ·∂X + G′?* Así la premisa antigua se iría del todo.

**Mapa:** ninguna cuerda cambia de estado.
