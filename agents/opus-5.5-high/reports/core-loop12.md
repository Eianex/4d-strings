**Decisión en 4D que cambia: el lazo no sustituye a la premisa débil del paso 1. Quita 24 + 6 y 12 + 6, pero deja pasar lados iguales de cualquier tamaño, y hay un 6 + 6 explícito en D = 4 que lo pasa todo. Nuestro color sí quita ese 6 + 6.**

- **Eslabón de la ley:** paso 1, por qué los contenidos son 24 y 12.
- **Impuesto:** contenido = 24 × coste (R14882); en la superficie, cada partícula es bosón o fermión, sin más opciones; las fuerzas son cargas repartidas por un lado.
- **Deducido:** la diferencia de contenidos es 0 o 12; con contenido de 8,33 o menos no cabe nuestro color.
- **Seguir o cerrar:** *se cierra como camino propio.* Sirve de ayuda a core-joining: de sus costes que suman 1 deja solo 18 + 6.

# core-loop12: ¿fijan el lazo y nuestro mundo los números 24 y 12?

> **Nota del 31 de diciembre de 2026, integración 95.** El espectro 6 + 6 es correcto, pero no tiene choques consistentes, con hipótesis: a su cuerda más ligera con momento en un círculo le falta una pareja de giro 1 (R15363).

> **Nota del 31 de diciembre de 2026, integración 94.** Donde se dice «literatura» para el quark repartido en 12 + 12, la prueba está en R15261 ([core-split12](core-split12.md)). El 6 + 6 falla en su primer nivel pesado si las cuerdas se unen en un punto: 3 donde se pide 2 (R15185). *Sin esa frase sigue sin excluirse por choques.*

> **Nota del 31 de diciembre de 2026, integración 93.** Registrado como R15000 a R15009. Programa repetido, misma salida. Correcciones de [core-review15](core-review15.md): 1.3 necesita además que el dilatón y el axión sean vibraciones de la misma cuerda (R15061); el nivel del color es al menos 2, y su lado tiene giro propio (R15063); que los costes sumen 1 es un resultado, y la luz no hace falta (R15064). En 18 + 6, la luz puede ir mitad y mitad o entera en el lado de 18, (1, 0): core-lightspin tenía razón (R15085, tercera lectura de la misma línea). *Los «12 gravitones o más» del lazo con E₇ se retiran:* leído con mitades 3/2 y 1/2 tiene uno solo (R15089).

## Una página para el propietario

**La pregunta.** La cuerda cerrada tiene dos lados. Buscamos por qué uno tiene sitio 24 y el otro 12. Aquí miro una cuerda que da una vuelta y se cierra: *el lazo*.

**Paso 1. Una regla para la diferencia.** La gravedad es una vibración de los dos lados a la vez. Si en la superficie cada vibración es *bosón o fermión*, los costes de los dos lados se diferencian en 0 o en 1/2. Como sitio = 24 × coste:

> sitio izquierdo − sitio derecho = 24 × 0 = **0**, o 24 × 1/2 = **12**

**Paso 2. Pruebo parejas.**

| Pareja | Resta | ¿Pasa el lazo? |
|---|---:|---|
| 24 + 24 | 0 | sí |
| 24 + 12 | 12 | sí |
| 12 + 12 | 0 | sí |
| 24 + 6 | 18 | **no** |
| 12 + 6 | 6 | **no** |
| 18 + 6 | 12 | sí |
| 6 + 6 | 0 | sí |

**Paso 3. ¿Es 6 + 6 una rareza de papel?** No. *He escrito una entera, en 4 dimensiones:* su lazo cierra, no tiene taquión, tiene gravitón, y sus vibraciones pesadas forman grupos completos en todos los niveles que he mirado, 14. Falta saber si sus choques funcionan.

**Paso 4. Entra lo que vemos: el color.** Sus 8 portadores ocupan sitio, y más cuanto menor es el coste:

| Sitio del lado | Libre | Pide el color | ¿Cabe? |
|---:|---:|---:|---|
| 6 | 6 − 3 = 3 | 6 | no |
| 8 | 8 − 3 = 5 | 5,33 | no |
| 9,6 | 9,6 − 3 = 6,6 | 5 | sí |
| 12 | 12 − 3 = 9 | 4 | sí |

**Así que 6 + 6 no puede ser nuestro mundo.** *Lo quita el color, no el lazo.*

**Paso 5. Lo que queda.** Con lazo y color siguen vivas, entre otras, 18 + 6 y 9,6 + 9,6. *Por este camino no salen 24 y 12.* Con las reglas de los choques queda una sola: **18 + 6**. Se diferencia en que la luz tendría que girar mitad en cada lado. No conozco una con un único gravitón.

**¿Y los tercios?** Nuestro giro de un tercio no cambia nada de esto. Solo lo cambiaría una superficie con partículas que no fueran ni bosones ni fermiones.

**Confianza.** *La regla del 0 o 12: demostrada a mano con hipótesis. El 6 + 6: comprobado por código exacto. El sitio del color: a mano, con hipótesis. Un autor, sin revisar.* No digo que sea nuevo.

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15000 a R15009, solo propuestas. Programa: [core_loop12.py](../scripts/core_loop12.py), menos de un segundo, exacto. Salida: [core_loop12.txt](../data/core_loop12.txt). Lee, sin fusionar, [core-observer](https://github.com/Eianex/4d-strings/blob/ab1838d3654bbaf3c23ff8495dd288e32c0dae34/agents/opus-5.5-high/reports/core-observer.md) y [core-joining](https://github.com/Eianex/4d-strings/blob/3d1f7befe29a0b91b450042a68dc740dd695269e/agents/opus-5.5-high/reports/core-joining.md).

**Notación.** a = coste de un lado, c = 24a su contenido, 0 < a ≤ 1. Δ = c_izq − c_der. U^± = parte del gravitón en un lado, de peso a y giro propio ±1. k = nivel del giro propio. *Peso de superficie* = peso izquierdo − peso derecho.

## 1. La condición exacta (R15000 a R15002)

**Hipótesis.** L1: cono de luz; D − 2 posiciones y un interior; cada lado tiene energía más baja −c/24. L2: la teoría antes de proyectar es completa y local, con (−1)^F, y se suma sobre las formas de cerrar. L3: ningún vector sin masa se añade a mano.

### 1.1 Solo un signo

Tres sectores: NS+, NS− y R+. Sea w = exp(2πi Δ/24). El cuarto, R−, queda solo.

- T: NS+ → w⁻¹ NS−, NS− → w⁻¹ NS+, R+ → w² R+.
- S: NS− ↔ R+.

La suma NS+ + x NS− + y R+ pide x = y, x = w⁻¹ = w. Luego w² = 1:

    Δ es múltiplo de 12, y el signo x vale (−1)^(Δ/12)

Con 0 < c ≤ 24 en los dos lados: **Δ = 0 o ±12**.

**Tres consecuencias.**

1. *Si Δ = 12, x = −1.* El mismo signo quita el estado más bajo y da a R signo negativo: fermiones del espacio.
2. *Si Δ = 0, x = +1.* Un signo común **no** quita el estado más bajo. Hace falta un signo que actúe en un solo lado (sección 2).
3. *Giro propio.* Un giro entero del espacio es un flujo que da peso de superficie (k_izq − k_der)/2. Para que R tenga giro entero o semientero según su signo: k_izq − k_der ≡ Δ/12 (mod 2). Es la relación Δ = 12 (k_der − k_izq) de R14321, *solo en paridad*, por otro camino.

**Atajo sin lazo.** El gravitón es un operador de peso de superficie a_izq − a_der. Si todo operador es bosón o fermión, ese número es entero o semientero. *Con c = 24a es la misma frase.* **El lazo no añade una premisa independiente: lo que trabaja es «bosón o fermión».**

### 1.2 Operación de orden n

- **Un cociente ordinario de orden n no afloja nada.** Conserva el sector sin girar, y T lo devuelve a sí mismo. Nuestro 1/3 y nuestro 1/6 son de esta clase.
- *Aflojaría* una superficie con operadores de peso de superficie en 1/n, sumados con sus propias formas de cerrar. Entonces Δ es múltiplo de 24/n. Es condición necesaria, no suficiente.

| Pareja | Δ | Orden mínimo | ¿Existe un lazo? |
|---|---:|---:|---|
| 24 + 8 (K = 4) | 16 | 3 | sí: Dienes y Tye |
| 24 + 4,8 (K = 8) | 19,2 | 5 | sí: Dienes y Tye |
| 8 + 8, 4,8 + 4,8 | 0 | 1 para T | sí, sin taquión: Argyres y Tye |
| 24 + 6 | 18 | 4 | no lo he buscado |

*Que K = 8 pida orden 5, y no 8, sale de su coste 1/5.* **Estas parejas prueban que el lazo solo, sin «bosón o fermión», no fija nada.**

### 1.3 Un canal y un solo gravitón (R15003)

Si U^± se juntan siempre de una sola manera y U⁻ es la conjugada de U⁺, comparo U⁺U⁺ con U⁺U⁻. Una alrededor de la otra da la fase exp(4πi(a_izq + a_der)). Debe ser 1:

    2(a_izq + a_der) entero   y   a_izq − a_der en mitades   ⇒   4a entero

Contenidos posibles: 6, 12, 18, 24. Parejas: **6 + 6, 12 + 12, 18 + 18, 24 + 24, 24 + 12, 18 + 6**. *El 1/4 de Astra es justo el primero que pasa.* Pide giro propio en los dos lados; con a = 1 en uno, a del otro sale de 1.1. K = 4 escapa con dos gravitones; K = 3, con más de un canal.

### 1.4 La premisa que sí daría el paso 1 (R15004)

*«Media vibración del gravitón, la de un lado, es ya por sí sola un bosón o un fermión de la superficie.»* Entonces a es 1/2 o 1, y c es 12 o 24. **Es corta, pero no la justifica nada de aquí:** en el ejemplo siguiente falla, porque cada mitad pesa 1/4 y solo el par es local.

## 2. Un 6 + 6 completo en D = 4 (R15005)

Por lado: X¹, X²; dos círculos de radio autodual, p₁ y p₂; dos círculos más, libres. 2 + 2 + 2 = **6**. Coste 6/24 = 1/4.

- *Teoría de partida:* la diagonal de SU(2)₁ × SU(2)₁. Clases χ₀, peso 0, y χ₁, peso 1/4.
- *Un signo, solo izquierdo:* desplazar p₁ y p₂ en 1/√2. Su norma es 1, y por eso el sector nuevo tiene pesos enteros o semienteros.
- *Giro propio:* S = √2 p₁ + p₂/√2 en cada lado. Entero sin girar, semientero en el sector nuevo. k = 5/2 en los dos lados.
- *Resultado*, con el signo negativo de los fermiones del espacio:

      Z = | χ₁χ₀ − χ₀χ₁ |² × (X y dos círculos)

| Se pide | ¿Cumple? |
|---|---|
| normas positivas | sí: son posiciones |
| S y T | sí, exacto: el bloque va a menos sí mismo por lado, y (−1)(−1) = 1 |
| sin taquión | sí: lo más bajo es 1/4 + 1/4, masa cero |
| un gravitón | sí, uno |
| sin masa | giros 2; 3/2 (dos); 1; 1/2 (dos); 0 (cuatro) |
| bosones = fermiones | sí, en cada nivel |
| grupos completos con masa | sí, todas las parejas de niveles de 0 a 14, con cualquier momento en los dos círculos libres |

*Un lado solo no llena* los niveles 0 y 2; los dos juntos, sí. La pareja (0, 0) con momento en un círculo libre también: cuando ese momento es cero, es la parte sin masa.

**Qué es.** Por lado son las posiciones y los fermiones de la cuerda de Green y Schwarz de seis dimensiones, con dos en círculos y el giro mezclado con una carga interior. *Esto lo identifico yo por el recuento 4 + 2; no lo he contrastado con una fuente.*

**Qué enseña a core-joining.** Su prueba de la luz supone que luz y gravitón giran con el mismo campo. Aquí hay una partícula de giro 1 que gira solo con p₂, y el gravitón, con p₁. *Su «segundo campo de giro 1» existe en el espectro.* No es nuestra luz: nada lleva su carga. Que los choques cierren queda sin probar.

## 3. Lo que quitan los hechos observados (R15006, R15007)

**F1, hipótesis.** La carga de una fuerza se suma trozo a trozo: es una corriente j de peso 1, en un solo lado, que no gira.

1. En un lado con a < 1, j₋₁ pesa demasiado. El portador sin masa usa ahí un campo χ, en la adjunta y de peso como mucho a. Con peso menor que 1, ningún modo positivo de j lo baja: es primario.
2. Su peso es al menos N/(κ + N), con κ el nivel de SU(N). Luego **κ ≥ N(1/a − 1)**.
3. La corriente ocupa (N² − 1)κ/(κ + N), que es **al menos (N² − 1)(1 − a)**.
4. Sitio libre: 24a − 2 posiciones − 1 de giro propio = **24a − 3**.

Para el color: 8(1 − a) ≤ 24a − 3. Con κ entero:

| Qué cabe en un lado | Coste mínimo | Contenido mínimo |
|---|---:|---:|
| débil | 2/9 | 16/3 |
| débil y Y | 0,2604 | 6,25 |
| **color** | **25/72** | **25/3 = 8,33** |
| color, débil y Y | 0,4321 | 10,37 |

*Control:* con a = 1/2 sale κ ≥ 3 y sitio 4 + 3/2 + 1 = 13/2 de 9, lo conocido.

**Quedan fuera** todas las parejas con los dos lados por debajo de 8,33: 6 + 6, 8 + 8, 16/3 + 16/3, 4,8 + 4,8. *No hace falta mirar la mano de los quarks: el color ya no cabe.*

**No quedan fuera:**

- *Δ = 12, c + 12 y c, con c < 12.* El color va en el lado grande.
- *Lados iguales desde 8,33.* El menor de la familia SU(2)_K es K = 3: **9,6 + 9,6**, con el color en un lado (κ = 5: 5 de 6,6) y la débil y Y en el otro (2,8 de 6,6). El doblete de quarks pesaría 1/6 y 3/20, menos que 2/5. *Es un recuento; no he construido ninguno ni mirado su mano.*
- *12 + 12* cumple el sitio. Lo quita el quark: con color y débil en el mismo lado pesa 7/12 o 25/48, más que 1/2 (R11000); repartidos, no deja fermión sin masa (literatura, anotada en el registro del límite 10 frente a 9).
- *24 + 24* no tiene quarks: todo giro es entero.

## 4. La cadena, y lo que sobrevive (R15008, R15009)

| Eslabón | Tipo | Deja |
|---|---|---|
| contenido = 24 × coste | impuesto: la energía se suma trozo a trozo | cualquier par |
| cada operador es bosón o fermión; un lazo | impuesto | Δ = 0 o 12 |
| color, F1 | **observado**, con hipótesis | alguno de los lados ≥ 8,33 |
| quark de giro 1/2 con color y débil | **observado** | fuera 24 + 24 y 12 + 12 |
| *total por este camino* | | 24 + 12, **y además** c + 12 con c < 12, y lados iguales entre 8,33 y 24 distintos de 12 |

**Veredicto: el paso 1 no sale sin la premisa débil.** «La única operación es el signo» no la sustituye.

**Junto con core-joining.** Allí, dos lados menores que 1 dan coste 1/2, o costes que suman 1. El lazo añade a_izq − a_der = 0 o 1/2. De los que suman 1 queda uno: **3/4 + 1/4, o sea 18 + 6**. Las dos cuentas son distintas y se cruzan ahí.

**Cómo sería 18 + 6.** Con sus potencias, una partícula sin masa con giros propios (s, s̃) pide (s − s̃)/2 entero. Así:

| Partícula | Giro por lado | ¿Pasa? |
|---|---|---|
| gravitón | (1, 1) | sí |
| fuerza con el giro en un lado | (0, 1) o (1, 0) | no |
| fuerza con el giro repartido | (1/2, 1/2) | sí |
| quark | (1/2, 0) o (0, 1/2) | no |
| quark repartido | (1/4, 1/4) | sí |

*Salida probable, heurística.* Si la carga va en una corriente de un lado (F1), el portador en reposo lleva su giro en el otro, como el gravitón: es (0, 1) o (1, 0), y 18 + 6 cae. No he demostrado ese paso desde F1. Si se demuestra, lazo, choques y nuestras fuerzas dan el paso 1 sin la premisa antigua.

**Un lazo 18 + 6 sí existe.** Cambio SU(2)₁ por E₇ a la izquierda: 56 estados de peso 3/4, contenido 2 + 2 + 7 + 7 = 18, y la misma cuenta S, T da (−1)(−1) = 1. *Pero trae al menos 12 gravitones:* Σ S² sobre los 56 es 12 s², con s² ≥ 2, y 24 = 2 × 12. Si s² es mayor, hay más copias o giros de más de 2. No cuenta como mundo nuestro.

## 5. Impuesto, observado, deducido, contraejemplo

- **Impuesto:** cono de luz; contenido = 24 × coste; bosón o fermión; F1.
- **Observado en 4D, extrapolado a la cuerda:** un gravitón; color; débil; quarks de giro 1/2.
- **Deducido:** Δ = 0 o 12; paridad de k; 4a entero con un canal y un gravitón; contenido ≥ 25/3 para el color.
- **Contraejemplo a «el lazo da 24 y 12»:** el 6 + 6 de la sección 2; en la literatura, 8 + 8 y 4,8 + 4,8.
- **No sale:** D = 4, 1/6, los primos 2 y 3.

## 6. Fuentes abiertas

| Fuente | Qué uso |
|---|---|
| Argyres y Tye, [hep-th/9109001](https://arxiv.org/abs/hep-th/9109001), texto | lazos sin taquión K = 4 en D = 6 y K = 8 en D = 4; los de K = 16 tienen taquión |
| Dienes y Tye, [hep-th/9112015](https://arxiv.org/abs/hep-th/9112015), secciones sobre lazos | los heteróticos, un lado de 24 y otro fraccionario |
| [arXiv:2012.07529](https://arxiv.org/abs/2012.07529), solo el resumen | con orden mayor que 2, los lazos de parafermiones cambian de otra manera |

*La regla de los 16 fermiones de Majorana no la he comprobado en una fuente y no la uso.* En la sección 2 compruebo el sector nuevo directamente.

## 7. Límites

1. Un lazo, no dos. Con un toro no se ve toda la consistencia. El signo de los fermiones del espacio es una entrada en la sección 2.
2. 1.1 supone la acción habitual de S sin fase extra; 1.1.3 usa que el flujo de un giro entero es un operador local.
3. Los niveles completos del 6 + 6 son código hasta el nivel 14, no prueba. Sus choques no están hechos.
4. F1 y «un solo lado» son hipótesis. Si las cargas vinieran de otro sitio, la sección 3 cae.
5. El sitio cuenta solo el mínimo. «Cabe» no quiere decir que exista.
6. «Nada entre 18 + 6 y nosotros» depende de core-joining, sin revisar.
7. Ejecutado: `core_loop12.py` y `ruff` sobre él. Ni pytest ni Lean.

## 8. Registro propuesto

- **R15000** (symbolic, with hypotheses): If surface operators are only bosons or fermions, one loop allows c_L - c_R = 0 or 12 for contents up to 24; the pairs 24 + 6 and 12 + 6 fall, 18 + 6 and all equal pairs stay
- **R15001** (symbolic, with hypotheses): A common sign removes the lowest state exactly when c_L - c_R is an odd multiple of 12, and then k_L - k_R is odd; for equal contents it stays unless a sign acts on one side
- **R15002** (symbolic; literature for the examples): An ordinary quotient of order n does not loosen the rule; surface spins in 1/n would allow multiples of 24/n, as in the fractional heterotic partition functions 24 + 8 and 24 + 24/5
- **R15003** (symbolic, with hypotheses): With one graviton whose halves fuse in a single channel, own spin on both sides, 4a is whole: contents 6, 12, 18, 24 and pairs 6 + 6, 12 + 12, 18 + 18, 24 + 24, 24 + 12, 18 + 6
- **R15004** (symbolic): If each half of the graviton is by itself a boson or a fermion of the surface, the cost is 1/2 or 1; this premise fails in R15005
- **R15005** (symbolic; numerical for the filling, exact up to level 14): An explicit 6 + 6 string spectrum in D = 4: one-loop invariant, no tachyon, one graviton, positive norms, complete massive spin groups; interactions not checked
- **R15006** (symbolic, with hypotheses): A gauge group SU(N) on a side of cost a < 1 needs level at least N(1/a - 1) and content at least (N^2 - 1)(1 - a) out of 24a - 3
- **R15007** (symbolic, with hypotheses): Observed colour needs a side of content at least 25/3, so 6 + 6, 8 + 8, 16/3 + 16/3 and 24/5 + 24/5 are not our world
- **R15008** (heuristic): Combined with the joining rules, the loop leaves 18 + 6 as the only pair of costs adding to 1 besides 12 + 12; an E7 x E7 loop of that kind exists but has at least 12 gravitons
- **R15009** (heuristic): VERDICT: loop plus observed facts do not give 24 + 12 without the old premise; a force whose charge is a current of one side would remove 18 + 6 if its carrier spins on the other side

Dependencias: R15000 y R15006 de R14882; R15001 a R15005 de R15000; R15007 de R15006; R15008 de R15000 y R14947; R15009 de R15005, R15007 y R15008. Libres: R15010 a R15019. **Nota para R14945 y R14949:** un segundo campo de giro 1 existe en el espectro de R15005.

## 9. Siguiente paso

Una pregunta: *si la carga de una fuerza es una corriente de un lado, ¿lleva su portador todo el giro en el otro, también cuando los dos lados cuestan menos de 1?* Con un sí, 18 + 6 cae y la premisa antigua sobra en el paso 1. Después, los choques del 6 + 6 como control.

**Mapa:** ninguna cuerda cambia de estado.
