**Decisión en 4D que cambia: el 6 + 6 cae sin la frase «las cuerdas se unen en un punto», y ahora con fuente publicada. El 18 + 6 no: pasa esta prueba, y es lo que esa frase todavía compra.**

- **Eslabón de la ley:** la premisa P3 del paso 1 (condición 12 de core-law4).
- **Impuesto:** choques relativistas a orden más bajo, probabilidades positivas, finitas cuerdas por masa, y los dos espectros. *P3 no se usa.*
- **Deducido:** una partícula sin masa de giro 3/2, si la gravedad tira de ella, empareja también las cuerdas pesadas. En 6 + 6 falta una pareja; en 18 + 6, ninguna.
- **Seguir o cerrar:** *cerrado.* No hay más trabajo de esta línea sobre alternativas al 24 y al 12.

# core-review21: última lectura de las escapatorias del 24 y del 12

> **Nota del 31 de diciembre de 2026, integración 95.** Registrado como R15440 a R15446. Programa repetido, misma salida. El texto de la sección 4 está en [core-law4](core-law4.md), y las correcciones, en core-four66. *R15442:* en el título he añadido el par (0, 1), que da el programa y es el espejo de (1, 0).

## Una página para el propietario

**La pregunta.** La ley dice que cada lado de la cuerda tiene sitio 24 o 12. Sobre el papel quedaban dos escapatorias: 6 + 6 y 18 + 6. ¿Caen sin suponer que las cuerdas se unen en un punto?

**Paso 1. Qué es «emparejar».** Una partícula de giro 3/2 cambia el giro de otra en media unidad. Si existe una sin masa, y la gravedad tira de ella, *cada partícula tiene que tener compañeras con su misma masa y media unidad de giro más o menos.* Van en grupos fijos. Alrededor de un giro j:

> una de giro j + 1/2, una de giro j − 1/2, y dos de giro j

**Paso 2. Un ejemplo.** Con j = 3/2: una de giro 2, una de giro 1 y dos de giro 3/2.

**Paso 3. La cuerda 6 + 6.** Su cuerda más ligera con masa trae esto:

| Giro | 2 | 3/2 | 1 | 0 |
|---|---:|---:|---:|---:|
| Hay | 1 | 2 | **0** | 3 |
| Pide el giro 2 | 1 | 2 | **1** | 0 |

*Falta la de giro 1.* **6 + 6 cae.** Lo he recontado con otro programa y sale igual.

**Paso 4. ¿Vale para cuerdas pesadas?** Era la duda. *Sí.* Está publicado, y lo he deducido además por mi cuenta. **¿Y si la masa es igual a la carga?** Entonces los grupos son más cortos, pero *son estos mismos.* Sigue faltando la de giro 1.

**Paso 5. La cuerda 18 + 6.** También tiene dos partículas de giro 3/2. Pero *todas sus parejas están,* en las 25 combinaciones de niveles que he mirado. **Este camino no la quita.**

**Qué queda de la frase «se unen en un punto».**

- *Sigue puesta a mano.* La prueba del 24 y el 12 la usa.
- *Compra algo concreto:* sin ella, 18 + 6 sigue sobre el papel. Es una lista de partículas, no una cuerda que sepamos que funciona.

**Confianza.** *Emparejar cuerdas pesadas: resultado publicado, más una cuenta mía a mano. Los recuentos: por código exacto.* Lector de la misma línea que el autor, no de fuera. No explica el 4 ni el 1/6.

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15440 a R15446, propuestas. Leído sin fusionar: [core-four66 @ ebcbeffb](https://github.com/Eianex/4d-strings/blob/ebcbeffbec98f4610710bc4bf2d3dabc660b242f/agents/opus-5.5-high/reports/core-four66.md). Programa propio: [core_review21.py](../scripts/core_review21.py), sin importar los anteriores, exacto, segundos; salida: [core_review21.txt](../data/core_review21.txt).

**Notación.** λ = partícula sin masa de giro 3/2. H = todas las cuerdas de una masa M y unas cargas dadas. p = momento de H. s, t, u = los tres canales de λ + H → λ + H, con t = 0 el tirón a distancia. Q = lo que hace λ, muy blanda, sobre H; Q̄ = su conjugado. χ_j = grupo de giro j. ω = energía de λ.

## 1. Lectura hostil de 3.1

### 1.1 Mi deducción (R15440)

λ₁ y λ₂ blandas, de manos opuestas, sobre H de cualquier giro.

1. *Canales s y u.* A primer orden en ω, s − M² = −(u − M²) = 2p·q. Una λ blanda solo tiene polo si H pasa a H′ **de la misma masa**, y el vértice es (ε·p) q^α Q_α, con Q de giro 1/2 en el espacio de H. Las dos ordenaciones se suman en un anticonmutador:

       (ε₁·p)(ε₂·p) ⟨1|{Q, Q̄}|2] / (2p·q)

2. Elijo como referencia de cada una el momento de la otra: (ε₁·p)(ε₂·p) = ⟨1|p|2]²/t. *Aparece un polo en t = 0 que no estaba en ningún vértice.*
3. En t = 0 solo puede haber partículas sin masa. La gravedad da c (p·q)² × *la identidad en H*. La luz daría una potencia menos de ω, y pide que λ no tenga carga. Lo demás no llega a este orden.
4. Igualo en t = 0, donde |2] es proporcional a |1]:

       ⟨1|{Q, Q̄}|1] = c ⟨1|p|1]   para todo |1⟩

5. Eso fija la matriz 2 × 2 entera: **{Q_α, Q̄_β} = 2 p_αβ, sin nada más.** En reposo, 2M δ. *No es cero porque c no es cero.* ∎

**¿Puede el polo cerrarse sin una cuerda de la misma masa?** Es la pregunta final de core-four66. *No.* Con H sin giro la amplitud es ⟨1|P|2]³ F(s, t), sin otras estructuras. El residuo de F en t = 0 es κ²/(s − M²). Las singularidades de F están en rectas de s, t o u constante, y por el punto t = 0, s = M² solo pasan s = M² y u = M². Una cuerda de masa *casi* igual no sirve.

### 1.2 Lo que hay que corregir en 3.1 y 3.2

| Dónde | Problema | Arreglo |
|---|---|---|
| 3.1, punto 2: κ²⟨1\|P\|2]³/[t(s − M²)] | solo vale con H sin giro y todo el peso en s. En general a/(s − M²) − b/(u − M²), con a, b ≥ 0 y a + b = 1 | *no cambia nada:* a y b no pueden ser cero a la vez |
| 3.1, punto 3: «la probabilidad no es cero» | en s = M² la λ real tiene energía cero | decir «el acoplo no es cero» |
| 3.1, punto 4: {Q, Q} = 0 por R15241 | R15241 es heurístico | hay una vía directa, 1.3 |
| Página y 3.2: «3/4 de la probabilidad» | lo mismo | «3/4 de la fuerza con que λ blanda actúa» |
| Límite 1: «no he encontrado escrito el caso pesado» | *está escrito,* sección 5 | citarlo |

**Fuerza de la contradicción.** 1/4 y 3/4, confirmados con otra cuenta: ⟨2, 1|Q₂†Q₁|2, 2⟩ sale de [J₊, Q₂†] y vale M, contra una norma total 4M².

### 1.3 Una λ o dos: todos los casos (R15441)

*Las dos λ tienen carga no nula.* La gravedad tira igual de cada una, y el paso 5 vale para cada una por separado: {Q_a, Q̄_b} = 2M δ_ab. No hay una combinación de las dos que quede libre.

| Caso | Grupo mínimo | Los 16 estados piden | ¿Pasa? |
|---|---|---|---|
| una λ | χ_j × (χ_{1/2} + 2χ₀) | j = 3/2: 1; j = 0: 2; j = 1/2: **−1** | no |
| dos, masa = carga (cortos) | *el mismo* | lo mismo | no |
| dos, masa > carga | 16(2j + 1) estados | j = 1: 1; j = 0: 2; j = 1/2: **−2** | no |
| dos, sin carga | el mismo que arriba | lo mismo | no |

**Por qué los grupos cortos no salvan nada.** La carga central vive en {Q₁, Q₂}, *entre las dos.* Con una sola, {Q_α, Q_β} es simétrico en α, β y la carga central es antisimétrica: no cabe. *Todo grupo corto de dos es, visto por una, un grupo entero de una.* Luego basta una λ, y el momento en los círculos puede ser la carga que quiera.

**La única salida que he encontrado, y cómo se cierra.** Un {Q₁, Q₁} que gire como un tensor. Sobre |2, 2⟩ haría falta exactamente 4M² = |c|² + M², o sea c² = 3M². Se cierra de dos maneras:

- *Con λ + λ de la misma mano.* Q Q tendría que apoyarse en un mensajero sin masa en t = 0. Dos λ iguales no se juntan en uno de giro 1, porque son fermiones: el vértice es simétrico y tendría que ser antisimétrico. Queda un gravitón con un acoplo que lleva una masa, propio de un espacio curvado. Aquí es plano.
- *Con R15241,* o Coleman y Mandula: es un tensor conservado que conmuta con p.

### 1.4 Recuento propio y agujeros en los círculos (R15442, R15443)

- **Los 16 estados:** giros 2 (1), 3/2 (2), 0 (3). *Confirmado.* Fallan (0, 0) y (1, 0); los otros pares hasta 4, no.
- **El vector corto:** p_izq² + p_der² ≤ √32/π = 1,80, resta par, luego cero. *Rehecho, vale.*
- **R15364 decía demasiado.** Si el momento en los círculos lleva helicidad δ:

| δ | ¿Grupos de giro? | ¿Parejas? |
|---|---|---|
| 0 | sí | no |
| **1/2** | **sí**, y no estaba mirado | no: −1 sobre giro 0 |
| 1, 3/2, 2 | no | no |
| toro *hexagonal*, primera capa, δ = 1, 1, 0, 0, −1, −1 | **sí** | **sí** |
| el mismo, segunda capa, δ = 2, 1, 1, −2, −1, −1 | no | no |

*El hexagonal es el contraejemplo más pequeño a «un solo nivel basta para cualquier reparto del giro».* Es un cambio del espectro R15005, no el espectro, y cae en la capa siguiente si el toro es grande. **Con el giro propio de R15005, la prueba vale para cualquier tamaño.** Con un δ inventado queda probada en tamaños genéricos, no en todos los especiales.

- **¿Y otro interior de contenido 2 + 2 que vaya aparte?** (Límite 2 de core-four66.) Si no tiene corrientes extra, su campo más bajo pesa en total menos de 4/12 + 0,4737 = 0,807 (Hellerman). Es menos que 1, luego pesa lo mismo en los dos lados, como mucho 0,404. *Da los mismos 16 estados y la misma contradicción.*

## 2. Veredicto sobre el emparejamiento

**AGUANTA CON HIPÓTESIS (R15440).** Son estas, y ninguna es P3:

1. orden árbol, espacio plano, D = 4, choques relativistas con solo polos;
2. normas positivas y finitas cuerdas por masa;
3. λ sin masa *exacta*, y la gravedad tira de ella y de H según su momento, sin mezclar cuerdas de igual masa;
4. λ sin carga. *No hace falta ponerla: sale del paso 3 de 1.1 para toda fuerza que H sienta.*

## 3. El 18 + 6 (R15444)

**Espectro:** el lazo con E₇ de R15089, giro (3/2, 1/2). *Recontado con otra escritura de E₇,* ocho coordenadas de suma cero.

| Helicidad, sin masa | 2 | 3/2 | 1 | 1/2 | 0 |
|---|---:|---:|---:|---:|---:|
| Cuántos | 1 | **2** | 28 | 110 | 166 |

1. **Sí tiene λ:** dos, las dos con el giro en el lado de 18, (3/2, 0).
2. **Una λ: pasa en los 25 pares de niveles** de 0 a 4. El más ligero con momento: j = 3/2 (1), 1/2 (26), 0 (56). *Ningún número negativo.*
3. **Se ve sin contar.** La resta bosones − fermiones se parte en dos trozos, uno por lado, y cada uno contiene el factor 2 − y − 1/y de una λ. En el nivel cero:

       (y − 2 + 1/y)² (y² + 2y + 30 + 2/y + 1/y²)

4. **Dos λ:** los pares (n, 0) con momento solo caben en grupos *cortos*. **Piden que su masa sea igual a su carga.** *No es un fallo:* basta que la carga que leen las dos λ sea el momento del lado de 6. Pero alguna partícula de giro 1 sin masa tiene que leer ese momento, y no he comprobado cuál.
5. **Con lo que no pesa tampoco cae.** 28 fotones y 28 grupos de materia es el contenido del modelo «mágico octoniónico», 27 + 1 vectores y 28 (0712.2976). *Coinciden los números; no digo que sea la misma teoría.*

**Veredicto: este camino no cubre 18 + 6.** Sigue cayendo solo por R15082, que usa P2, P3 y el tirón, y por R15045, que usa P3, el lazo completo y el tirón.

**Controles.** 24 + 12 y 12 + 12 pasan en los 25 pares, con una λ y con dos.

## 4. Qué le hace a P3 (R15445)

| Escapatoria | ¿Cae sin P3? |
|---|---|
| 6 + 6, espectro R15005 | **sí**, con las cuatro hipótesis de la sección 2 |
| 18 + 6, lazo con E₇ | **no**, por ningún camino conocido |

**Texto exacto para core-law4, condición 12.** Sustituye a «No sale de que la gravedad quieta toque en puntos (2a): 6 + 6 lo cumple y no se une así»:

> No sale de que la gravedad quieta toque en puntos (2a): 6 + 6 lo cumple *a tres cuerdas* y no se une así. **Sigue impuesta, porque la prueba del 24 y el 12 la usa.** *Qué compra:* sin ella queda en pie el espectro 18 + 6 (R15089). El 6 + 6 cae solo: su partícula sin masa de giro 3/2 pide en cada masa una pareja que le falta (R15363, R15440). 18 + 6 es una lista de partículas; nadie conoce sus choques.

**En 1.3,** al lado de la fila «Quito 12»: «ejemplo sobre el papel: 18 + 6, no 6 + 6».

**Lo que no se debe escribir:** «P3 sobra»; «las dos escapatorias caen sin P3»; «18 + 6 es una cuerda que funciona».

**Correcciones propuestas**

- **core-four66:** las de 1.2. *Su propuesta para la condición 12 se cambia por la de arriba.*
- **R15362:** citar 2608.04080 y Grisaru y Pendleton. Puede subir a *literature* para una λ; el caso de dos, con 1.3.
- **R15363:** «3/4 of the strength of the soft spin 3/2 particle», no «of the probability». Vale también con masa = carga.
- **R15364:** añadir «for generic sizes of the circles», y δ = 1/2.
- **R15366:** 18 + 6 ya está mirado: no lo cubre.
- **R15243 y R15286:** el espectro más cercano que solo quita P3 es 18 + 6.

## 5. Fuentes abiertas

| Fuente | Leído | Qué da |
|---|---|---|
| Trott, [2608.04080](https://arxiv.org/abs/2608.04080) | resumen, 2.2.1 a 2.2.3 y principio de 2.2.4 | **el caso pesado, con cualquier giro:** una partícula de helicidad 3/2 sin masa obliga a compañeras de giro s ± 1/2 *de igual masa*; grupo: dos de giro s, una de s − 1/2 y una de s + 1/2. *Es la tabla del paso 3.* Con dos λ aparecen cargas centrales |
| Grisaru y Pendleton, 1977, [ficha](https://inspirehep.net/literature/118771) | *solo el resumen* | «all particles to which the fermions couple must display supersymmetry». *No dice «sin masa»* |
| Jain y Rudra, [1811.01804](https://arxiv.org/abs/1811.01804) | resumen, introducción y sección 6 | λ blandas sobre partículas de *cualquier masa y giro*; la carga central pide un fotón sin masa. *Supone la supergravedad,* no la deduce |
| McGady y Rodina, [1311.2938](https://arxiv.org/abs/1311.2938) | *solo el resumen* | el caso sin masa |
| Hellerman, [0902.2790](https://arxiv.org/abs/0902.2790) | *solo el resumen* | la cota 0,4737 de 1.4 |
| Bianchi y Ferrara, [0712.2976](https://arxiv.org/abs/0712.2976) | resumen y los pasajes con el recuento | 28 vectores y 28 grupos de materia |

*No reclamo novedad.* Trott supone compañeras de giro finito y choques con solo polos, como aquí. Su caso de dos λ no lo he seguido entero.

## 6. Impuesto, observado, deducido

- **Impuesto:** orden árbol, normas positivas, finitas cuerdas por masa, los dos espectros.
- **Observado en 4D y extrapolado:** relatividad de los choques; la gravedad tira según el momento.
- **Deducido:** el emparejamiento de cuerdas pesadas; 6 + 6 cae; 18 + 6 pasa.
- **No sale:** D = 4, 1/6, los primos 2 y 3.

## 7. Límites

1. La misma línea y el mismo modelo que core-four66. *No es una lectura de fuera.*
2. 1.1 es a mano. El programa comprueba recuentos, no 1.1.
3. 18 + 6: niveles 0 a 4 por lado y *un* espectro, el de E₇. Otros con 18 + 6 y sin λ no los toca nada de aquí.
4. No he hecho choques de 18 + 6, ni los haré: es el cierre pedido.
5. **Mi primer recuento salió mal:** había olvidado oscilaciones de los círculos. Lo delató un nivel sin grupos de giro completos. Corregido.
6. Ejecutado: `core_review21.py` y `ruff` sobre él. Ni pytest ni Lean.

## 8. Registro propuesto

- **R15440** (literature, arXiv:2608.04080 for one particle; own derivation by hand): At tree level in flat D = 4 a massless spin 3/2 particle pulled by gravity pairs every mass level, heavy ones included: {Q, Q+} = 2M on all states of that mass, with no use of pointlike joining
- **R15441** (symbolic, by hand and code): Short groups (mass = charge) do not rescue 6 + 6: the central charge lives between two spin 3/2 particles, so each short group is a full group of one of them, and all four cases of charges ask for a negative number of groups
- **R15442** (symbolic): Independent recount: the lightest 6 + 6 string with circle momentum has spins 2, 3/2 twice and 0 three times; one spin 3/2 particle fails only at levels (0, 0) and (1, 0) up to level 4; the same contradiction holds for any separate interior of content 2 + 2 without extra currents
- **R15443** (symbolic): R15364 holds for generic circles, helicity 1/2 per momentum included; on a hexagonal torus an invented helicity repairs the first shell and fails at the second
- **R15444** (symbolic; levels 0 to 4 on each side): The 18 + 6 spectrum of R15089 has two massless spin 3/2 particles and passes the pairing test at all 25 pairs of levels; with both particles its strings with the side of 6 at rest must have mass equal to charge
- **R15445** (heuristic): VERDICT on the escapes from 24 and 12: 6 + 6 falls without pointlike joining, 18 + 6 does not; the premise stays imposed, and what it still buys is the exclusion of the 18 + 6 spectrum
- **R15446** (conjecture, open): Which massless spin 1 particle of 18 + 6 reads the circle momentum of the side of 6, as two spin 3/2 particles demand

**Dependencias:** R15440 de ninguna; R15441 de R15440 y R15442; R15442 de R15005; R15443 de R15442; R15444 de R15089 y R15440; R15445 de R15082, R15441 y R15444; R15446 de R15444. Libres: R15447 a R15459.

## 9. Siguiente paso

*Ninguno sobre alternativas al 24 y al 12.* Quien integre: el texto de la sección 4 en core-law4 y las correcciones. R15446 queda anotada, sin asignar.

**Mapa:** ninguna cuerda cambia de estado. 6 + 6 y 18 + 6 no eran candidatas.
