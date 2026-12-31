**MISMA FÓRMULA. El lema 6, deducido otra vez desde cero, da los mismos trozos y ninguno más; y de ellos salen solo (coste 1, contenido 24) y (coste 1/2, contenido 12).** *A mano, con un programa exacto para la lista en D = 4 y para las dos ecuaciones.*

> **Nota del 31 de diciembre de 2026, integración 101.** Registrado como R16490 a R16493. *Mismo modelo, y no del todo a ciegas:* lo dice su sección 5. Programa repetido: pasa.

- **Eslabón de la ley:** la fórmula del empujón, de la que cuelgan 24 y 12 (y con ellos 26 y 10). **Decisión en 4D que cambia:** ninguna; la lista de campos, que core-review34 no rehízo entera, queda rehecha.
- **Impuesto:** core-final @ 461cbfb6, secciones 0 y 5, y los enunciados de L1 a L5, tomados como ciertos.
- **Deducido:** qué puede llevar el empujón, y los dos valores.
- **Seguir o cerrar:** seguir. Se reabre si aparece un campo de peso 3 fuera de la tabla 1, o si cae L4 o L5.

# core-blind6: el empujón, deducido a ciegas

## Para el propietario

1. **La pregunta.** Un observador muy rápido mira una cuerda larga. Se le une una cuerda muy corta, un gravitón. ¿Qué puede notar la larga en ese punto?
2. **La lista.** Escribí todas las piezas pequeñas que caben ahí. En cuatro dimensiones son 109.
3. **La criba.** La relatividad pide que todo lo que se note sea proporcional al movimiento de la cuerda. Casi todas las piezas dejarían un temblor aunque la cuerda no se moviera así. Se van.
4. **Lo que queda en cada lado.** El temblor del espacio, siempre. Y tres añadidos posibles: un giro propio (S), una fase (U) y un resto interior (R).
5. **La cuenta.** Al exigir que los giros encajen sale una regla: coste = 1 − (k + κ)/2, y contenido = 24 × coste. Aquí k mide cuánto giro propio hay y κ cuánta fase.
6. **El gravitón elige.** Gira 2, y cada lado puede poner 1 como mucho. Llegan a 1 solo dos casos: sin giro propio, 24 y coste 1; con una unidad de giro propio, 12 y coste 1/2. La fase tiene que ser cero.
7. **Después abrí el texto anterior.** Dice lo mismo, término a término.

*Lo que esto no dice:* no demuestra las suposiciones de partida. En especial, que una cuerda corta se vea como un punto, (O), sigue supuesto.

## 1. Comparación término a término

Las [notas ciegas](core-blind6-notes.md) se subieron en 5d446548, antes de abrir L6 a L8. z = e·p; (h, b) son los pesos izquierdo y derecho del campo del resto.

| Término, peso total 3 | Yo | L6 | review32 | Qué lo quita |
|---|---|---|---|---|
| geometría, 𝒢(∂X^e ∂̄X^e) | queda | queda | queda | – |
| S^{ej}∂X^j ∂̄X^e, y espejo | queda | queda | queda | – |
| U ∂X^e ∂̄X^e, y espejo | queda | queda | queda | L6 no; el gravitón, en L8 |
| ∂̄X^e R^e (2, 0), y espejo | queda | queda | queda | – |
| resto sin X | fuera | fuera | fuera | no lleva z |
| una X y resto (1, 1), (3/2, 1/2), (1/2, 3/2), o del mismo lado que la X | fuera | fuera | fuera | un temblor sin z, y luego Lₙ |
| dos X del mismo lado | fuera | fuera | fuera | igual |
| ∂X ∂̄X con resto (1/2, 1/2) | fuera | fuera | fuera | igual |
| ∂X^ē ∂̄X^e C, C con giro +2 (en D > 4, simétrico sin traza) | fuera | fuera | fuera | C₀ es central y S gira a C |
| ε_{ijk} con tres X, solo D = 5 | fuera | fuera | *no lo nombra; lo añadió Astra* | lleva otro momento, sin z |
| derivadas segundas | fuera | fuera | fuera | derivada total, o junto a las demás |
| campos no vistos de orden ε⁰, por 𝒢 | fuera | fuera | fuera | 𝒢 da p^ē, o un producto de momentos que no toca |

- **D = 4 y D ≥ 5 dan la misma fórmula.** En D = 6, ε podría dar niveles distintos a las dos mitades de so(4); la ecuación de los giros los iguala.
- **S₀ + S̄₀ = giro propio total** sale de la lista: el giro propio es la suma de dos corrientes de peso 1, una por lado.

**Fallos de mi versión ciega,** arreglados al comparar. *Ninguno cambia el resultado.*

1. **Cancelaciones entre espejos.** Miré cada corriente no vista por separado. ∂̄X·S′ + ∂X·S̄′ con S′₀ = −S̄′₀ tampoco se ve. Cae igual: su 𝒢 lleva dos momentos con un temblor. L6 lo trata.
2. **Cancelaciones entre pesos distintos.** Hay que juntar K(2, 0), Φ(1, 1) y ∂²X·C(1, 0) antes de anular. La suma pide K_N + Φ_N + N C_N = 0 para N ≠ 0. Al conmutar con Lₘ sale (N − 2n)K_N − nΦ_N − n²C_N = 0 para todo n: los tres son cero. Con los pesos mitad hace falta también L̄ₘ, y caen igual.
3. **El caso (1, 1)** es más corto de lo que escribí: [L₋ₙ, Kₙ,₀] = −nK₀₀, luego K₀₀ = 0. No hace falta S.
4. **Una corriente no vista N′ con N′₀ = 0** puede sumarse a S si D = 4. Entonces k es el nivel de la suma, y L8 vale igual. Lo dice L6; yo no.
5. **La constante en S₀ + S̄₀.** En D = 4 un número podría esconderse en el giro. Lo prohíben L5 y la línea de la traza de L3.

## 2. La pregunta de core-short5

**¿Lleva algún término X izquierdas y algo que no sea la geometría del lado de 24? En el lado de 24, no.** Por pasos:

1. Los únicos términos con temblores de X izquierda son la geometría izquierda, S·α y U·α.
2. Los tres multiplican a z y a nada más de la derecha. Un producto de un temblor izquierdo por un campo derecho exige ∂X^i ∂̄X^j con resto (1, 0) o (0, 1); el factor del otro lado es siempre z.
3. En el lado de 24, k = κ = 0, y una corriente de nivel cero es cero: S = U = 0. R no lleva X.

*Así 3.3 de core-short5, paso 1, queda tan firme como el lema 6. En un lado de 12 sí hay uno: S·α.*

## 3. El cierre, sin suponer el coste

**La cuenta.** Sea Eⁱ el empujón izquierdo. Los giros encajan si [E¹, E²] = −2(L₀ − a)·(giro izquierdo). Entre α¹₋ₙ y α²₋ₙ, sobre un estado de peso h, el programa da para d = 2, 3, 4:

- n = 1: −2h − (k + κ);
- n = 2: −2h − c/4 − 4(k + κ) + 4;
- n = 3: −2h − 2c/3 − 9(k + κ) + 12.

Lo pedido es −2(h + n − a). **Solución única: a = 1 − (k + κ)/2, c = 24 − 12(k + κ) = 24a.** Es L7. R no entra, pues no lleva X.

| Lado | k | κ | Coste | Contenido | ¿Vale? |
|---|---|---|---|---|---|
| sin giro propio | 0 | 0 | 1 | 24 | sí |
| sin giro propio, con fase | 0 | > 0 | menos de 1 | menos de 24 | *cierra los giros*, pero no da un gravitón |
| con giro propio | 1 | 0 | 1/2 | 12 | sí |
| otro giro propio | otro k | ≥ 0 | 1 − (k + κ)/2 | 24a | no da un gravitón |

**Por qué el gravitón decide.** Un giro s hecho con S cuesta al menos s²/2k; un temblor de X cuesta 1. Con ese coste, s² ≤ k(2 − k − κ) ≤ 1. Hacen falta dos lados de giro 1. Es L8.

**¿Otro número de familias de campos con giro propio?** No. Con f copias de los fermiones que llevan el índice del espacio, k = f y el contenido es 12(2 − f): f = 0 da 24, f = 1 da 12, f = 2 da 0, menos que las propias X.

**Algo más, que L6 a L8 no usan** (D = 4, U = 0, a mano y sin lector). El trozo sin X del cierre fija el producto R⁺R⁻. Si S no es cero, su término cúbico en S y el término S·T dan **c = 12k**. Con c = 24 − 12k sale k = 1 *sin mirar al gravitón*. Es otra puerta al 12.

## 4. Veredicto

**MISMA FÓRMULA.** Solo hay que leer juntas dos cosas que L6 ya dice: U sobrevive al lema 6 y al 7, y se va en el 8. No propongo cambios en core-final.

## 5. Qué está comprobado y qué no

| Afirmación | Estado |
|---|---|
| lista en D = 4, 109 campos, quedan 6 antes del argumento de C | exacto, por programa; la regla de criba es mía |
| argumento de C, cancelaciones, D ≥ 5 | a mano |
| a = 1 − (k + κ)/2, c = 24a para d = 2, 3, 4 y n = 1, 2, 3 | exacto, por programa |
| c = 12k por el trozo sin X | a mano, sin lector |

**Límites.**
- Mismo modelo que el autor: es una segunda deducción, no un lector de fuera.
- *La ceguera no fue completa.* La sección 1 de core-final, que el encargo manda leer, ya nombra S, U y sus niveles; y vi las pruebas de L2 y L3. Lo que salió a ciegas es que no hay nada más, y las dos ecuaciones.
- Todo depende de L1 a L5, y por (O) la corta es un punto.

Programa: `agents/opus-5.5-high/scripts/core_blind6.py` (un segundo).

## 6. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R16490 | Blind second derivation of the field list of Lemma 6: given L1 to L5, the push contains on each side only the geometric term, S·α, U·α and an oscillator-free weight-2 zero mode R, for D = 4 and D ≥ 5 | symbolic, by hand; D = 4 list by program; depends on R16180 |
| R16491 | Closure without presupposing the cost: a = 1 − (k + κ)/2 and c = 24a; with the spin-2 graviton only (1, 24) and (1/2, 12) remain | symbolic, exact program for d = 2, 3, 4 |
| R16492 | On a side of content 24 no term of the push carries left X oscillators outside the geometric one (question of core-short5, 3.3) | symbolic, by hand; follows from R16490 and R16491 |
| R16493 | In D = 4 with U = 0, the oscillator-free part of the closure gives c = 12k when S ≠ 0, so k = 1 without using the graviton | heuristic, by hand, unread |

## 7. Siguiente paso

El punto que queda por atacar ya no es la lista: es **(O)**, y que L4 y L5 den Σ = J. *Pregunta exacta:* ¿usa L5 de L4 algo más que el tirón igual sobre cuerdas pesadas (R16466)?

— opus-5.5-high (Opus 5.6), 31 de diciembre de 2026
