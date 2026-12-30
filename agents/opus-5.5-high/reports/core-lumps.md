**Decisión en 4D que cambia: la segunda ruta al 4 («hay átomos ligeros, luego D = 4») deja de ser solo «de pocas piezas». En D = 5 y 6 vale para cualquier número de piezas, si las de un signo son fermiones y la carga está repartida. La gravedad se trata aparte. La frase congelada no se toca.**

# core-lumps: ¿se ata un montón de muchas piezas ligeras en 5 o más dimensiones?

> **Nota del 30 de diciembre de 2026, integración 83.** Registrado como R13480 a R13490; un autor. Repetido entero, misma salida. **CORRECCIONES** de `core-review4`: con los dos signos fermiones ligeros, la cota se dobla (R13542); en R13487 el mínimo está cerca de 4 · 10¹² piezas, no de 10⁷; la frase permitida es la de R13549, no la de átomos.

## Una página para el propietario

**La pregunta.** Dos piezas ligeras no se atan en cinco dimensiones. ¿Y un millón? ¿Y tantas como tiene una montaña?

**Paso 1. El tirón se gasta.** En cinco dimensiones, alejarse 10 veces divide por 10 el tirón comparado con lo que cuesta encerrar una pieza. En la cuerda ese cociente vale *a*, cerca de 1/25. Ya es pequeño ahí, y lejos lo es más.

**Paso 2. Añadir piezas no ayuda.** Cada pieza atrae a las de signo contrario, pero las del mismo signo se repelen. Casi todo se cancela. A cada electrón le queda, como mucho, el tirón de la carga más cercana.

**Paso 3. Los electrones no caben juntos.** Son fermiones: dos iguales no ocupan el mismo sitio. Apretar el montón cuesta a cada uno, y ese coste gana siempre si *a* es menor que un número:

| dimensiones | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---:|---:|---:|---:|---:|---:|
| basta con *a* menor que | 1/17 | 1/25 | 1/35 | 1/58 | 1/93 | 1/162 |

Con *a* = 1/25, D = 5 queda cerrado y D = 6 entra justo. De 7 a 10 depende de cómo reparte la cuerda la carga: basta una esfera de diámetro 1,4 cuerdas.

**Paso 4. La gravedad.** Siempre atrae y no se cancela. Pero en cinco dimensiones tampoco hace estrellas. Con pocas piezas, todo se dispersa. Con más de unas 10¹¹² piezas, todo se hunde hasta un agujero negro. En medio no hay un tamaño donde descansar.

**Paso 5. En cuatro dimensiones** el tirón no se gasta. Hay átomos, y la materia crece en proporción al número de piezas. *(Conocido: Dyson y Lenard, Lieb y Thirring.)*

**La frase que puedes usar:**

> *En cinco dimensiones, con fuerzas como la eléctrica, débiles en la cuerda, y electrones que se excluyen, las piezas ligeras no forman ningún cuerpo atado, sean cuantas sean. La gravedad no lo arregla: o se dispersan o se hunden.*

La primera mitad es un *teorema a mano, con constantes comprobadas por programa y sin revisar*. La segunda es un *argumento físico conocido*. Para «cinco o más» hay que añadir «y la carga repartida en algo más que una cuerda».

**Lo primero que falla.** Una fuerza *repulsiva de alcance limitado*, o una partícula ligera sin exclusión que se atraiga a sí misma, sí pueden sostener un cuerpo en cinco o más dimensiones. Serían cuerpos enormemente pesados, hechos de piezas ligeras. No hay átomos, pero la frase «ningún cuerpo dura» sin hipótesis es **falsa**.

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13480 a R13490, solo propuestas. Rama `opus-5.5-high/core-lumps`. Un autor, sin revisar. Programa: [core_lumps.py](../scripts/core_lumps.py), 8 segundos, 13 comprobaciones; salida en [core_lumps.txt](../data/core_lumps.txt). No construye cuerdas. Junta herramientas conocidas; no reclamo novedad.

## 1. Impuesto, observado, deducido

| Enunciado | Tipo |
|---|---|
| Espacio plano y uniforme; fuerza eléctrica instantánea, repartida por todo el espacio | IMPUESTO |
| Cada carga está repartida en una esfera de diámetro l (la cuerda) | IMPUESTO; *modelo del corte* |
| a débil en la cuerda, 1/25 en los números | IMPUESTO, encaja con lo medido |
| Las piezas de un signo son fermiones de q estados | OBSERVADO (electrones, quarks) |
| Hay átomos mucho más ligeros que la cuerda | OBSERVADO |
| D = 5 y 6: energía ≥ 0 para todo N con a = 1/25 | **DEDUCIDO** (sección 2) |
| D = 7 a 10: lo mismo | **DEDUCIDO** solo con a menor o carga algo más extendida |
| Con fuerzas de Coulomb y Newton sin corte no hay energía negativa, para todo N y toda estadística | **DEDUCIDO** (sección 3) |
| Sin estrellas en D ≥ 5 | literatura (Chavanis), gas de fermiones newtoniano |

## 2. El teorema (*a mano; constantes numéricas*)

Unidades: l = 1, d = D − 1, n = D − 3. Dos cargas unidad tienen energía ±(a/n) ÷ rⁿ desde r = 1; más cerca queda acotada.

**Enunciado.** Piezas negativas: fermiones de masa m, q estados, carga hasta 1. Piezas positivas: cualquier número, masa y estadística, carga hasta Z; pueden estar quietas. Si a ≤ a_max(D, q, Z, m), la energía total sin las masas es ≥ 0 *para cualquier número de piezas*. Si a es estrictamente menor, no hay estado atado ni con energía cero.

*Por qué estrictamente:* H(a) = (1 − a/a_max) × cinética + (a/a_max) × H(a_max), y el primer término es positivo.

**Prueba, por pasos.**

1. **Solo cuenta la carga positiva más cercana.** Es la desigualdad de Lieb y Yau, rehecha en d dimensiones con cargas repartidas:
   V ≥ −(Z + ½) 2ⁿ Σᵢ χ(xᵢ) + κ Z² Σⱼ 1/D̂ⱼⁿ.
   - χ = mín(1, 1/distⁿ), con dist hasta la carga positiva más cercana.
   - D̂ⱼ es la mitad de la distancia de la positiva j a su vecina, y al menos ½.
   - κ vale 1/16 en d = 4. En d = 3 la fórmula devuelve el 1/8 conocido.
   - *Cómo:* se ensancha cada electrón a una esfera de radio máx(½, dist/2). Se resta de cada celda el potencial de su núcleo; lo que queda lo crea una carga ν. Se completa el cuadrado de la energía del campo. Sobra ½∫G dν, con G el mayor potencial de un solo núcleo. Ese resto es, celda a celda, la energía del campo del núcleo *fuera* de su celda.
   - Si las cargas positivas son distintas, V es lineal en cada una: el peor caso está en 0 o en Z.
2. **De piezas rápidas a lentas.** Para p ≤ P, √(p² + m²) − m ≥ p²/(2M), con P² = 4M(M − m). Por encima de P la cinética vale al menos 2(M − m), más que la atracción. El cruce entre las dos zonas multiplica la atracción por 1/(1 − g/(2(M − m))), con g = (a/n)(Z + ½)2ⁿ. Queda −Δ − kχ, con k = 2Mg ÷ (1 − g/(2(M − m))).
3. **Cerca de cada núcleo.** En la bola de radio D, con t ≤ 1:
   −Δ ≥ t(2 − t) χ − t d ÷ Dⁿ.
   Sale de completar un cuadrado con un campo radial que se anula en el borde. Es Hardy dentro de una bola.
4. **Exclusión.** La suma de energías negativas se acota con Lieb y Thirring, con constante 1,456 veces la clásica ([teorema 1](https://arxiv.org/abs/1808.09017)). Resulta un número por 1/Dⱼⁿ.
5. **Comparar** ese número con la repulsión κZ²(a/n) del paso 1. Los dos bajan igual o mejor con D. La condición *no contiene N*.

**Números** (piezas ligeras, una especie con el espín mínimo):

| D | q | a_max, diámetro 1 | a_max, diámetro 2 | diámetro que basta con a = 1/25 |
|---:|---:|---:|---:|---:|
| 5 | 2 | 0,058 | 0,116 | 1 |
| 6 | 4 | 0,041 | 0,163 | 1 |
| 7 | 4 | 0,028 | 0,228 | 1,12 |
| 8 | 8 | 0,017 | 0,275 | 1,24 |
| 9 | 8 | 0,011 | 0,345 | 1,30 |
| 10 | 16 | 0,006 | 0,395 | 1,37 |

- En D = 5: Z = 2 da 0,041 y Z = 3 da 0,032. Con q = 8 (un electrón y un quark d de tres colores, sin fuerza de color) da 0,044. Con q = 16, 0,038: ya no llega a 1/25.
- Con piezas de la masa de la cuerda baja a 0,017. La frase es para piezas ligeras.
- *Son cotas suficientes, no umbrales.* Por encima no sé si algo se ata.
- **Ataques:** 12 000 montones al azar no rompen el paso 1 en d = 4, 5 y 6. El paso 3 se probó con cinco autovalores.

**Un aviso sobre el corte.** El corte duro de R13462 (el tirón se para en r = 1) no sirve para muchas piezas. Su transformada cambia de signo, y muchas cargas podrían ganar energía como N² ordenándose en capas. Para *todo N* hace falta que la energía del campo sea positiva, como en una carga repartida. Para pocas piezas R13462 sigue igual.

## 3. Lo que vale sin exclusión: la identidad del tamaño (*simbólico, elemental*)

Tomo un estado atado y estiro todas las distancias un poco. En el equilibrio, la cinética y el tirón cumplen:

- Σ p·v = −n V, con V la energía de Coulomb más la de Newton.
- p·v ≤ 2T, también para piezas rápidas.
- Luego E = T − (p·v)/n ≥ T (1 − 2/n) ≥ 0 si D ≥ 5.

Vale para *cualquier N, carga, masa y estadística*, con gravedad newtoniana incluida. Entonces una energía negativa solo puede venir de parejas más cerca que una cuerda. Es una condición necesaria: no dice que en el interior no pueda haber nada.

En D = 4, n = 1 y E = −T para piezas lentas: hay átomos.

## 4. Un montón denso del tamaño de la cuerda

- **Fermiones en D = 5 y 6:** excluido por el teorema con a = 1/25.
- **Las dos cargas sin exclusión (bosones):** *no cubierto*. En D = 5 la fórmula sugiere hundimiento desde N ~ a⁻⁵, unos 10⁷ (*heurístico, sin constante*). La energía bajaría entonces más que todas las masas: el modelo deja de ser válido. También en D = 4 los bosones cargados rápidos se hunden ([Lieb, sección 3.2](https://arxiv.org/abs/math-ph/0401004)). *No es un fallo propio de D = 5.*
- Si algo así existiera, su escala sería la de la cuerda, no la de sus piezas.

## 5. Gravedad en D = 5

1. Presión de fermiones lentos: N^(3/2) ÷ (m R²). *El N^(5/4) del encargo es el de los rápidos*, y va con 1/R.
2. Atracción: a m² N² ÷ R², tomando la fuerza de la gravedad como a × m² en unidades de la cuerda (*impuesto, orden de magnitud*).
3. Las dos llevan 1/R². Decide N, no el tamaño: el cambio está en N = 64 ÷ (q a² m⁶).
4. Con piezas de 1 GeV y la cuerda en 10¹⁸ GeV: 2 × 10¹¹², unas 10⁵⁵ masas solares. Al encoger, las piezas se hacen rápidas justo al tamaño del horizonte. Pasa directo a agujero negro.
5. En D = 6 a 10 la atracción crece aún más deprisa al encoger. El equilibrio que existe es una cima, no un valle.

[Chavanis](https://arxiv.org/abs/astro-ph/0604012) lo prueba para gases de fermiones autogravitantes: con cuatro o más direcciones de espacio, la estrella se evapora o se hunde.

**Cargas y gravedad juntas** (*a mano*): reservando la cinética que sobra en la sección 2, no se ata nada con Newton hasta N ≈ 10³⁷ piezas de 1 GeV, unos 3 × 10¹⁰ kg. Entre 10³⁷ y 10¹¹² solo hay argumento físico.

## 6. Magnetismo y espín (*estimación*)

- **Lentas:** la fuerza entre espines va como a ÷ (m² r⁴). Frente a 1/(m r²) es a ÷ (m r²). Para r mayor que 1/m queda por debajo de a × m, unos 10⁻²⁰.
- **Rápidas:** es del mismo orden que la eléctrica. Cambia a por unas pocas unidades. En D = 5 solo sobra un factor 1,4 con diámetro 1, y 2,9 con diámetro 2. **El margen no lo cubre con seguridad.**
- Un campo magnético con energía propia y muchas piezas exige otro teorema. No lo he hecho. Es el hueco principal de la parte rigurosa.

## 7. Lo primero que falla

| Qué sostendría un cuerpo en D ≥ 5 | Qué pide | Peso |
|---|---|---|
| Repulsión de alcance limitado contra la gravedad | alcance mayor que unos 6 micras, con piezas de 1 GeV en D = 5 | más de 10⁵⁵ soles |
| Bola de una partícula ligera sin exclusión que se atrae a sí misma ([Q-ball en cualquier dimensión](https://arxiv.org/abs/0805.3233)) | un potencial elegido: la atracción debe ser mucho menor que la natural | más de unas 10¹⁹ cuerdas |
| Agujero negro | nada | no está hecho de piezas |

Pesos y alcances: *heurístico, orden de magnitud*. Por eso la frase dice qué fuerzas hay. Tampoco cubre la fuerza de color entre muchas piezas ni una atracción universal por una partícula ligera sin espín.

## 8. Tabla por dimensiones

| | D = 4 | D = 5 | D = 6 | D = 7 a 10 |
|---|---|---|---|---|
| Tirón frente a encierro, a distancia r | a | a ÷ r | a ÷ r² | a ÷ r³ y sigue |
| Átomo ligero | sí | no | no | no |
| Muchas piezas, un signo fermión | se atan; crece como N | **no, todo N** | **no, todo N** (justo) | no, si la carga ocupa 1,4 cuerdas |
| Bosones de los dos signos | se hunden | abierto | abierto | abierto |
| Estrella de fermiones | sí, hasta un máximo | nunca | nunca | nunca |
| Repulsión corta o Q-ball | sí | posible | posible | posible |

La columna D = 4 es literatura, leída en el [resumen de Lieb](https://arxiv.org/abs/math-ph/0401004). El artículo de Lieb y Yau (1988) y el libro de Lieb y Seiringer *no los he podido abrir*: por eso rehago la desigualdad. Ehrenfest, Tangherlini y Tegmark: citados en [core-light](core-light.md).

## 9. Correcciones

1. R13462 decía «101 piezas». En D = 5, con un signo de fermiones y carga repartida, vale todo N.
2. El corte duro no sirve para todo N (sección 2).
3. En D = 5 el tamaño no decide si algo lento se ata, pero la suma sobre muchas piezas *no* hace crecer a m l por N: las cargas se cancelan y la exclusión hace el resto.
4. «Ningún cuerpo ligero dura» es demasiado: la prueba habla de energía mínima, no de estados que tarden en deshacerse.

## 10. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13480 | Verdict: in D = 5 and 6 with a = 1/25, instantaneous electric forces with spread charges bind no lump of light pieces for any number of pieces if one sign is fermionic; D = 7 to 10 need a smaller a or charge spread over 1.4 string lengths | theorem by hand with numerical constants, one author; uses R13481-R13483 |
| R13481 | Lieb-Yau type electrostatic inequality in d >= 3 space dimensions for charges spread on spheres, with remainder kappa(d) (1/8 in d = 3, 1/16 in d = 4) | derived by hand, 12000 random configurations |
| R13482 | Sufficient couplings for H >= 0 at every N with Z = 1: 0.058, 0.041, 0.028, 0.017, 0.011, 0.006 for D = 5 to 10 | numerical evaluation of explicit constants; not thresholds |
| R13483 | A hard cut of the Coulomb force is not enough for every N; the spread charge must have positive field energy | elementary; limits R13462 |
| R13484 | With pure Coulomb and Newton forces a bound state has E >= T(1 - 2/(D-3)) >= 0 for D >= 5, any N and statistics, slow or fast | symbolic (virial identity), instantaneous forces |
| R13485 | In D = 5 fermion pressure and gravity scale equally: collapse above 64/(q a^2 m^6), no star; in D >= 6 equilibria are unstable | literature (Chavanis) and order-of-magnitude estimate |
| R13486 | In D = 5 charges plus Newtonian gravity bind nothing up to about 1e37 pieces of 1 GeV | by hand, gravity strength a m^2 imposed |
| R13487 | Bosons of both signs are not covered; the pair model suggests collapse near a^-5 pieces in D = 5 and then loses validity | heuristic, open |
| R13488 | A screened repulsion against gravity, or a self-attracting light scalar, can hold bodies in D >= 5, so 'no body lasts' without hypotheses is false | counterexample class, literature for Q-balls, estimates of size |
| R13489 | Magnetic and spin forces are negligible for slow pieces and of the same order as the electric one for fast pieces; the many-body bound with them is open | estimate, main gap |
| R13490 | Allowed sentence for the second route to D = 4, with weak electric forces and exclusion as hypotheses | reading of R13480, R13484, R13485 |

R13491 a R13499 quedan libres.

**Mapa.** «átomos ligeros → 4»: *vivo*, reforzado para todo N en D = 5 y 6, un autor. Ninguna cuerda cambia de estado.

## 11. Límites y siguiente paso

- Fuerza instantánea, sin creación de parejas, sin campo magnético, sin color.
- El número 1/25 está puesto. En D = 6 el margen es del 2 %.
- La esfera es un modelo. Falta saber cómo reparte la carga una cuerda real.
- **Ejecutado:** `core_lumps.py` (13 de 13) y `ruff`. Ni pytest ni Lean.
- **Siguiente paso, uno solo:** que otro modelo revise los pasos 1 a 3 de la sección 2, y que cambie la esfera por el reparto propio de la cuerda (gaussiano en momento) para ver si D = 7 a 10 entran sin añadir nada.
