**Decisión en 4D que cambia: la frase «bosones menos fermiones, contando todas las masas, da cero» no se puede usar en nuestra clase de cuerda. En D = 4 y sin supersimetría da −480, el mismo número para todas. D = 4 no es especial: no sirve para elegir la dimensión.**

- **Eslabón de la ley:** una consecuencia del 24 sobre todas las partículas, y la condición 3 de [core-law4](core-law4.md) (espacio plano) leída a un lazo.
- **Impuesto:** cuerda cerrada que interactúa poco, un lazo, lado izquierdo de 24 y derecho de 12, sin taquión físico, y sin estados izquierdos entre −1 y −1/2.
- **Deducido:** la suma es −240 × N, con N = 2 si no hay supersimetría ni bosones de fuerza por la derecha. La suma siguiente fija la energía del vacío, pero desplazada: el vacío es plano cuando Str M² = −96/α′, no cuando es cero.
- **Seguir o cerrar:** *cerrado en una pasada.* Conviene una segunda lectura de la sección 2, porque contradice lo publicado.

# core-sumrule: ¿qué impone el 24 a todas las partículas a la vez?

## Una página para el propietario

**La pregunta.** Nadie ha visto compañeras de las partículas conocidas. *¿Hay alguna cuenta que las cuerdas cumplan aunque no las haya?*

**Paso 1. La cuenta.** Se suman todas las partículas de la cuerda, ligeras y pesadas. Cada bosón suma 1 y cada fermión resta 1. Como hay infinitas, se quita peso a las muy pesadas, y luego se afloja ese freno poco a poco.

**Paso 2. Lo que esperábamos.** Los artículos dicen que el total es **cero**, aunque nadie tenga compañera.

**Paso 3. Lo que sale.** Para cuerdas con un lado de 24 y otro de 12, *no es cero*:

> cada estado «hermano del gravitón» aporta 24 − 264 = **−240**
> en 4 dimensiones hay 2, las dos polarizaciones: 2 × (−240) = **−480**

El hermano del gravitón no es una partícula. Es un estado que solo cuenta dentro del lazo.

**Paso 4. La prueba.** En la cuerda conocida de 10 dimensiones, con el freno casi suelto:

| Freno y | Suma calculada | Mi fórmula | Fórmula publicada |
|---|---:|---:|---:|
| 0,1 | 485,82 | 485,76 | −0,07 |
| 0,05 | 1117,3948 | 1117,3939 | −0,004 |
| 0,03 | 1466,64225 | 1466,64221 | −0,0006 |

En 4 dimensiones, con M50, la suma oscila cerca de −480: entre −473 y −496.

**Paso 5. ¿De dónde sale el 24?** *Es el 24 de las vibraciones del paso 1 de la ley.* El 264 viene de la dimensión del espacio.

**¿Elige las 4 dimensiones?** *No.* Hay un número así para cada dimensión: 2016 en 6, −2880 en 8, 2112 en 10.

**¿Se puede medir?** *Hoy, nada.* Harían falta todas las partículas pesadas, a energías inalcanzables.

**¿Y el espacio plano?** Pide un valor exacto de la suma siguiente, la que pesa cada partícula con su masa al cuadrado. *No conozco ninguna cuerda con quarks y sin compañeras que lo cumpla.*

**Confianza.** *La fórmula: a mano, por dos caminos. En 10 dimensiones: por código, ocho cifras. En 4: por código, con un 2 % de oscilación. Un autor, sin revisar.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15600 a R15609, propuestas. Programa: [core_sumrule.py](../scripts/core_sumrule.py); salida: [core_sumrule.txt](../data/core_sumrule.txt). Unos dos minutos y medio en total. *No he visto escrito el −480, pero la búsqueda ha sido corta: no reclamo novedad.*

**Notación.**

- S(y) = suma sobre estados físicos de (−1)^F · exp(−π α′ M² y). El freno es y.
- m = D/2 − 1. V = energía de vacío a un lazo. I = la integral del lazo, con V = −I / [2 (4π²α′)^(D/2)].
- Str 1 = S(0). Str M² = −S′(0)/(π α′), siempre después de sumar.
- q = exp(2πiτ), τ = x + iy. Str = «bosones menos fermiones».
- N = número neto de estados con el lado izquierdo vacío (−1) y el derecho sin masa (0). No son físicos, porque los dos lados no coinciden.

## 1. La regla publicada, y por qué sale

1. El lazo es un toro de forma τ. La integral no puede depender de quién lo mire: Z(τ)/y^m no cambia con τ → τ + 1 ni con τ → −1/τ.
2. La media en x a altura y solo deja estados físicos: vale S(y)/y^m.
3. Al bajar y, esa línea recorre toda la región de formas distintas por igual. *Teorema para funciones acotadas.* Entonces la media tiende a I dividido por el área.
4. El área es π/3. Luego **S(y) → (3/π) · I · y^m**.
5. Como S va con y^m, las sumas con potencia menor que m son cero. La de potencia m es proporcional a V.

Así lo dicen [Dienes, Moshe y Myers](https://arxiv.org/abs/hep-th/9503055) (ecuaciones para D general) y [Dienes](https://arxiv.org/abs/hep-ph/0104274). Citan a Kutasov y Seiberg, que no he podido abrir.

## 2. El punto que falla en nuestras cuerdas

El paso 3 pide una función acotada. *Con un lado de 24 y otro de 12 no lo es.* El estado q⁻¹ crece como exp(2πy).

**Lo saben, y lo tratan como suposición:**

- Dienes, Moshe y Myers: lo rodean metiendo el espacio en una caja de volumen infinito.
- [Abel y Dienes](https://arxiv.org/abs/2106.04622): «suponiendo que podemos ignorar» ese estado, apoyados en la misma caja.
- [Angelantonj, Cardella, Elitzur y Rabinovici](https://arxiv.org/abs/1012.5091): no hay teorema. En D = 2 restan 8j, *que sí corrige el límite*. En D = 10 conjeturan la regla y avisan de que su precisión numérica es poca.

*La caja no basta:* hacer grande el volumen y aflojar el freno no se pueden intercambiar.

**La cuenta en D = 4, a mano.** Sea F = Z/y, que empieza por N q⁻¹/y.

1. Φ = E₄E₆/Δ = (1 − 264q…)(q⁻¹ + 24…) = q⁻¹ − 240 + … Tiene peso −2.
2. RΦ = 2i ∂Φ/∂τ − 2Φ/y no cambia con el observador. Empieza por (4π − 2/y) q⁻¹ + 480/y. Su integral es cero: es una derivada total. *Comprobado por código, 10⁻¹².*
3. J = q⁻¹ + 0 + 196884q + … Su media es 0 y su integral es −8π. *Comprobado igual.*
4. H = F + (N/2) RΦ − 2πN J ya no tiene q⁻¹. *Es acotada, y a ella sí se le aplica el teorema.*
5. Media de H = S/y + 240N/y. Tiende a (3/π)(I + 16π²N).

> **S(y) = −240 N + [(3/π) I + 48π N] · y + algo que se anula más deprisa**

**Segundo camino, para todo D.** Se suma la contribución de q⁻¹ cerca de cada fracción. Con a = 1/(c²y) y u = t + i, cada una es −2πi por el coeficiente de 1/u en (u² − 2iu)^m · exp(2πia/u). Las fracciones suman 1/ζ(2k). *Da el mismo −240 y el mismo 48π.* El factor 2 de los extremos lo fijé con D = 2 (24 por estado), y la primera vía y las pruebas lo confirman.

| D | Lo que aporta un estado q⁻¹ a S(y) |
|---|---|
| 2 | 24 |
| 4 | −240 + 150,80 y |
| 6 | 504 − 1507,96 y + 631,65 y² |
| 8 | −480 + 3166,73 y − 5684,89 y² + 1984,40 y³ |
| 10 | 264 − 3015,93 y + 11369,78 y² − 15875,21 y³ + 4987,35 y⁴ |

**Dónde entra el 24.** *Es el del primer paso:* el primer término es 24 + e, donde 24 viene de las 24 vibraciones (1/Δ = q⁻¹ + 24 + …) y e es el primer coeficiente de E₁₄₋D. En orden, de D = 4 a 10: 24 − 264, 24 + 480, 24 − 504, 24 + 240.

**¿Y el 24 de los artículos?** «Str M² = 24 (4π)² Λ/μ²» lleva un 24 que depende de las unidades: con 1/√α′ es 96π². Lo que hay detrás es el área π/3 = 8π/24. *Esa área es también la que obliga a la función η a empezar en q^(1/24).* El número tiene la misma raíz. Pero la regla sin q⁻¹ vale igual en cuerdas sin 24 vibraciones: ahí no cuenta nada de la cuerda.

**Qué vale N.** `core-flat` contó los mismos estados: N = 2 + n − 2 × (supersimetrías), en D = 4. Aquí n son los campos sin masa que acompañan al hermano del gravitón.

- Con una supersimetría y n = 0: N = 0, y todo da cero.
- *Sin supersimetría, N ≥ 2: la suma nunca es cero.*

## 3. La tabla por dimensión

| D | Sumas nulas según lo publicado | Cuál mide V | Cuerda 24 + 12 sin supersimetría: Str 1 |
|---|---|---|---:|
| 26 | – *(la bosónica tiene taquión: la suma diverge)* | – | – |
| 10 | 4: Str 1, M², M⁴, M⁶ | M⁸ | +2112 |
| 8 | 3 | M⁶ | −2880 |
| 6 | 2 | M⁴ | +2016 |
| 4 | 1: Str 1 | M² | **−480** |
| 2 | 0 | Str 1 | 0 por esta vía; queda (3/π) I |

- La segunda columna vale si no hay q⁻¹ neto, por ejemplo con lados 12 + 12. *Para 24 + 12 no se anula ninguna.*
- Última columna: N = D − 2, n = 0. Fórmula: 2D(D − 2)/B_D, con B_D el número de Bernoulli.
- **¿Es especial D = 4?** *No.* Lo único propio es que hay una sola suma por debajo de la que mide V. No elige nada.

**Con taquión físico** la suma crece sin límite y no hay regla. **Con otros estados no físicos** por debajo de −1/2 a la izquierda, la fórmula necesita más términos. No los he calculado.

## 4. Las dos comprobaciones

### 4.1 SO(16) × SO(16), D = 10

- **Control de la energía:** (2πα′)⁵ V = 0,03707. Publicado: 0,0371 ([Blum y Dienes](https://arxiv.org/abs/hep-th/9707148)).
- **Control de la suma, dos programas:** con niveles enteros exactos y con la media en x. En y = 0,1 dan 485,8217905779 los dos.
- Primeros niveles: −2112, +147456, −4713984, +98795520. *El signo alterna y el tamaño crece.* Si se corta en el nivel 64, con y = 0,1, aún se está en −5 · 10²⁷.

| y | S(y) | Con el q⁻¹ | Resto | Publicada |
|---|---:|---:|---:|---:|
| 0,2 | −24,618865 | −28,440198 | 3,8 | −1,11 |
| 0,1 | 485,821791 | 485,758426 | 0,063 | −0,069 |
| 0,05 | 1117,39478 | 1117,39393 | 0,00085 | −0,0043 |
| 0,03 | 1466,64225 | 1466,64221 | 0,000045 | −0,00056 |

El resto baja más deprisa que y⁴. El límite es 8 × 264 = 2112.

*Curiosidad:* los estados sin masa suman −2112, justo lo contrario. No sé si es casualidad.

### 4.2 M50 en el punto E₆, D = 4

- V = +0,11578/α′², el valor guardado (R11109). Sin masa: −672.
- Recta esperada: −480 − 43,05 y. *La publicada es −344,64 y.*

| y | 0,2 | 0,15 | 0,1315 | 0,115 | 0,1 | 0,087 | 0,075 | 0,066 | 0,057 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| S(y) | −488,3 | −487,6 | −495,3 | −493,1 | −489,8 | −477,5 | −473,7 | −483,8 | −489,5 |
| Resto | 0,4 | −1,2 | −9,7 | −8,2 | −5,5 | 6,3 | 9,5 | −0,9 | −7,0 |

- El resto oscila. Lo describen los dos primeros ceros de la función de Riemann, por y^(7/4), como predice la teoría. *Son cuatro números ajustados a nueve puntos: es un apoyo, no una prueba.*
- *El −480 queda claro. La pendiente −43 no se ve por encima de la oscilación:* se apoya en la cuenta a mano y en D = 10.

**M50-26** no la he calculado. Sus sectores girados empiezan en −1/6, así que la fórmula se le aplica *a mano*: −480 también.

## 5. Condición 3 a un lazo

Para una cuerda 24 + 12 en D = 4, sin taquión:

> **Str 1 = −240 N**, siempre
> **Str M² = 96π² α′ V − 48 N/α′**

1. *Espacio plano a un lazo:* V = 0. Es lo mismo que **Str M² = −48 N/α′, o sea −96/α′ si N = 2.** No es Str M² = 0.
2. Además V no debe tener pendiente en ningún campo sin masa. *Con V = 0, el dilatón ya no empuja a este orden.*
3. En M50, Str M² = +13,7/α′. Le sobran 109,7/α′.

**¿La cumple alguna cuerda conocida sin supersimetría?**

- Con lados 12 + 12, sí: [Kachru, Kumar y Silverstein](https://arxiv.org/abs/hep-th/9807076) y [Satoh, Sugawara y Wada](https://arxiv.org/abs/1512.05155). *Solo he leído los resúmenes.* Ahí no caben los quarks con sus fuerzas (`core-flat`).
- Con lados 24 + 12, no conozco ninguna. Anular término a término obliga a la supersimetría (R15620 y siguientes; [Groot Nibbelink y otros](https://arxiv.org/abs/1710.09237) para giros simétricos, resumen). *Queda la cancelación al integrar, no excluida.*

## 6. Qué gana y qué no gana la ley

- **Gana:** una consecuencia del 24 sobre todas las partículas, igual para toda cuerda 24 + 12 en D = 4, sin supersimetría y con las hipótesis de arriba. *Solo depende del gravitón y de la dimensión.*
- **No gana** un dato que se pueda medir, ni una razón para el 4, ni para el 2 y el 3.
- *Palabras que no hay que escribir:* «la suma de bosones menos fermiones es cero» para M50 o M50-26. *Palabras que sí:* «es −480 en toda cuerda de esta clase sin supersimetría».
- Con supersimetría (M1, M30, M56) N = 0 y las dos sumas son cero sin decir nada nuevo.

## 7. Límites

- Un autor. La sección 2 contradice una regla citada desde 1995. *He leído el texto de esos artículos, no el de Kutasov y Seiberg.* Puede que su definición trate q⁻¹ de otra forma.
- Los artículos podrían salvar la regla restando ese trozo a mano. Entonces la frase «todas las masas» ya no describe solo partículas.
- El teorema para funciones acotadas lo tomo de Angelantonj y otros, que lo citan. No lo demuestro.
- No comprobado: M50-26, cuerdas con líneas, otros estados no físicos, D = 6 y D = 8 con cuerdas concretas, y dos lazos.
- Ejecutado: `core_sumrule.py` entero y `ruff` sobre él. Ni pytest ni Lean.

## 8. Propuestas de registro

| ID | Claim (in English) | Status |
|---|---|---|
| R15600 | One-loop sum rule for closed strings without unphysical states of negative total energy: S(y) -> (3/pi) I y^(D/2-1); Str M^(2k) = 0 for k < D/2 - 1 and the next one measures V | literature (hep-th/9503055, hep-ph/0104274) |
| R15601 | In D = 4 a tachyon-free 24 + 12 string with N net states (left -1, right 0), and no other unphysical state of negative total energy, has S(y) = -240 N + [(3/pi) I + 48 pi N] y + o(y); so Str 1 = -240 N, against the published Str 1 = 0 | symbolic, by hand, two routes; uses the equidistribution theorem from the literature |
| R15602 | For D = 2, 4, 6, 8, 10 one such state adds to S(y) a fixed polynomial of degree D/2 - 1 with constant term 24, -240, 504, -480, 264 = 24 + (first coefficient of E_(14-D)) for D >= 4 | symbolic; checked numerically at D = 10 and D = 4 |
| R15603 | SO(16) x SO(16), D = 10: S(0.03) = 1466.64225 against 1466.64221 from R15602 and -0.00056 from the published limit; S(0.1) = 485.8217905779 by exact levels and by the tau1 mean | numerical |
| R15604 | M50 at the E6 point: S(y) stays within 10 of -480 - 43.05 y for nine values of y from 0.2 to 0.057, with an oscillation fitted by the first two Riemann zeros | numerical; the slope is not resolved |
| R15605 | Without spacetime supersymmetry N = 2 + n >= 2 in D = 4 (core-flat), so Str 1 never vanishes in this class; it is -480 when n = 0 | symbolic, uses R15601 and core-flat |
| R15606 | Flat space at one loop in this class: V = 0 is Str M^2 = -48 N/alpha' (-96/alpha' for N = 2), since Str M^2 = 96 pi^2 alpha' V - 48 N/alpha'; plus no slope in any massless field | symbolic, uses R15601 |
| R15607 | The sums do not single out D = 4: a fixed non-zero number exists for D = 4, 6, 8, 10 | symbolic |
| R15608 | The 24 in the constant term is the number of left vibrations (1/Delta = q^-1 + 24 + ...); the 24 in the published coefficient depends on units and comes from the area pi/3 | symbolic |
| R15609 | One-loop energy of SO(16) x SO(16): (2 pi alpha')^5 V = 0.03707, published 0.0371 | numerical, literature hep-th/9707148 |

R15610 a R15619 quedan libres. **Dependencias:** R15601 y R15602: ninguna. R15603 y R15604: R15602. R15605: R15601, R15620 y siguientes. R15606: R15601.

**Mapa.** Ninguna cuerda cambia de estado. M50: *laboratorio*, con Str 1 = −480.

**Siguiente paso.** Que otro lector rehaga los cinco pasos de la sección 2. *Lo que más sostiene:* que H es acotada, o sea, que no queda ningún otro estado que crezca.
