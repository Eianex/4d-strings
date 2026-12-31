**Decisión en 4D que cambia: «cada lado gira punto a punto» deja de ponerse a mano. «Cada lado se empuja punto a punto» sigue puesta, pero más corta. El 4 no sale de aquí.**

- **Eslabón de la ley:** pasos 1 y 2, su punto más débil (R14467).
- **Impuesto:** cuerda cerrada que interactúa poco, espacio plano, un solo vacío, probabilidades positivas, energías interiores separadas, y que la onda de gravedad toca la cuerda punto a punto.
- **Deducido:** el giro propio es una suma de trozos locales, y se parte en uno izquierdo y otro derecho.
- **Seguir o cerrar:** los giros se cierran. En los empujones queda una frase, y sin ella la lista (24 y 12) no sale.

# core-local: ¿por qué el giro vive punto a punto en la cuerda?

> **Nota del 31 de diciembre de 2026, integración 94.** Que la gravedad lea el giro total y ningún otro (T = J en R14521) deja de ser un supuesto: se deduce, con hipótesis (R15241).

> **Nota del 31 de diciembre de 2026, integración 92.** R14525 tiene ya un ejemplo explícito: contenido 8, coste 1/3 (R14881).

> **Nota del 31 de diciembre de 2026, integración 91.** **PRECISIÓN (R14625):** en D = 4, con solo vibraciones físicas, el argumento del gravitón está vacío. Lo sostiene cerrar la cuerda con un giro pequeño, que supone poder girar un trozo (R14626). El empujón es una hipótesis aparte (R14627).

> **Nota del 31 de diciembre de 2026, integración 90.** Registrado como R14520 a R14529. Programa repetido, misma salida. La pregunta de la sección 9 la responde `core-timelike2` (R14720), con hipótesis y a la espera de un segundo lector.

## Una página para el propietario

**La pregunta.** Para obtener 24 y 12 suponíamos que cada lado de la cuerda gira y se empuja punto a punto. ¿Se puede deducir?

**Respuesta corta.** *El giro, sí. El empujón, solo a medias.*

**El giro, paso a paso.**

1. **La gravedad deja girar cada lugar por su cuenta.** Es la idea de Einstein: en cada punto se puede elegir otra orientación.
2. **Una cuerda ocupa muchos lugares a la vez.** Una onda de gravedad larga gira un poco distinto cada trozo.
3. **Esa onda es ella misma una vibración de la cuerda,** y toca la cuerda en un punto. Lo que toca es *velocidad × giro propio*. Por tanto el giro propio está repartido punto a punto.
4. **Izquierda y derecha se separan solas.** Si un reparto así se conserva, con energías separadas y probabilidades positivas, cada mitad se conserva aparte.

**Una prueba que se puede ver con números.** Se calienta la cuerda y se mira cuánto fluctúa el giro. Si es suma de trozos, el doble de cuerda da el doble.

| Qué gira | Doble de cuerda | ¿Suma de trozos? |
|---|---:|---|
| pareja de espín | × 2 | sí |
| solo las vibraciones de dos posiciones | × 4 | no |

**¿Hay ejemplos en contra?** Sí, y enseñan qué hipótesis hace falta. Dos posiciones de las que solo se mira la velocidad giran sin tener reparto local. Pero en una cuerda completa eso deja de ser un giro permitido.

**¿Escapan las cuerdas fraccionarias?** No por aquí. Ponen una copia igual e independiente en cada dirección. Si además se puede girar de una a otra, solo caben dos copias: *una posición, de coste 1, o una pareja de espín, de coste 1/2.*

**El empujón.** Cambia el reloj de la cuerda, no solo su orientación, y el argumento de la onda no lo alcanza. Si su parte propia está repartida, sí se deduce lo demás: su tipo y que se separa por lados. *Que esté repartida sigue puesto a mano.*

**Frase que se puede usar:**

> *Si el gravitón es una vibración de una cuerda cerrada que interactúa poco, cada lado gira punto a punto. Si además se empuja punto a punto, cada lado es de 24 con coste 1 o de 12 con coste 1/2.*

**Confianza:** *argumento a mano, con piezas publicadas; un autor, sin revisar.* No digo que sea nuevo.

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R14520 a R14529, solo propuestas. Programa: [core_local.py](../scripts/core_local.py), menos de un segundo. Salida: [core_local.txt](../data/core_local.txt).

## 1. Primero: qué hacen los libros

1. En el camino covariante los giros y empujones actúan todos igual sobre Xᵘ. Sus corrientes, X^[μ ∂X^ν] + S^{μν}, son locales por construcción.
2. Se elige a mano una simetría de la superficie. Virasoro pide contenido 26; con una supersimetría, 15.
3. Quitando lo no físico: 26 − 2 = 24 y 15 − 3 = 12. *Los mismos números, por otro camino.*
4. ¿Es entonces nuestra lista «simetrías de la superficie con gravitón»? Sí como lectura, no como deducción: el camino covariante no dice qué simetrías hay que probar.

| | Covariante | Solo vibraciones físicas |
|---|---|---|
| Giros | locales por construcción | **deducidos aquí** |
| Empujones | locales por construcción | parte propia **impuesta** |
| Simetría de la superficie | **impuesta**, elegida de una lista abierta | deducida en D = 4 (R14466) |
| Probabilidades positivas | hay que probarlas | a la vista |

Un detalle une los dos caminos. En el covariante, S^{0i} crea estados de norma negativa. Virasoro solo no los quita, y hace falta otra simetría. *Allí se pone la simetría; aquí se pone el empujón local.* Cada camino paga una vez.

## 2. El teorema y sus hipótesis

**Enunciado (literatura).** En una teoría de dos dimensiones conforme, unitaria y compacta (energías separadas, un vacío), una corriente conservada cumple ∂̄J = 0 y ∂J̄ = 0 por separado. Fuente abierta: [arXiv:2003.02844](https://arxiv.org/abs/2003.02844), sección 2.1. Prueba de una línea: ‖L̄₋₁J‖² = 2h̄‖J‖² = 0.

**Lo que el teorema no da: que la corriente exista.**

- [arXiv:2610.31749](https://arxiv.org/abs/2610.31749), sección 3: para superficies no geométricas *no se sabe en general* si toda simetría continua trae corriente.
- [arXiv:2205.03412](https://arxiv.org/abs/2205.03412) separa dos versiones. *Débil:* la simetría se puede aplicar trozo a trozo. *Fuerte:* hay corriente. La débil no implica la fuerte; su ejemplo de la sección 5.1 es el de la página inicial.
- [math/0106051](https://arxiv.org/abs/math/0106051): en un solo lado racional esperan que toda simetría continua venga de corrientes; no lo demuestran, y dan contraejemplos si no es racional.
- [arXiv:0805.4037](https://arxiv.org/abs/0805.4037), sección 2.2, recoge el argumento de Banks y Dixon. La corriente se *supone*, y los giros del espacio no compacto son la excepción: la parte de posición no se separa en izquierda y derecha.

*Conclusión: «toda simetría tiene corriente» no sirve como teorema. La corriente la tiene que dar la cuerda.*

## 3. Giros

**Parte propia.** M = L + S, con L = giro de las X. M y L giran X igual, luego S conmuta con todas las X y actúa solo en el interior. *Usa que el espacio plano no se mezcla con el interior* (parte 131). Como L es local, S lo es si M lo es.

### 3.1 Camino A: la onda de gravedad (R14521)

1. Con un gravitón de momento q pequeño, el orden siguiente al dominante de cualquier amplitud es universal:
   −iκ ε_{μν} Σ k^ν q_ρ J^{μρ} / (k·q). Fuente abierta: [arXiv:1610.03481](https://arxiv.org/abs/1610.03481), ec. (1.10b), comprobado allí en supercuerdas. J es el giro *total*, con el propio dentro.
2. El polo 1/(k·q) nace cuando el punto z del gravitón se acerca al de la otra partícula. Su residuo es el modo cero de un operador local de peso (1, 1).
3. La parte propia de ese residuo es k^μ × S^{νρ}. Lo único de peso (1, 1) y lineal en k es
   ∂̄X^μ j^{νρ} + ∂X^μ j̄^{νρ}, con j de peso (1, 0) y j̄ de peso (0, 1).
4. Luego **S = j₀ + j̄₀**. Es el argumento de Banks y Dixon leído al revés, para la gravedad en vez de una carga.

**Hipótesis:** el gravitón se emite en un punto; límite q → 0 suave (energías separadas); superficie covariante con normas positivas al girar el tiempo a espacio. *Es a mano, no un teorema publicado.* En el lenguaje de solo vibraciones físicas y D = 4 no basta: con q⁺ = 0 las polarizaciones que quedan son puro cambio de coordenadas.

### 3.2 Camino B: cerrar la cuerda con un giro pequeño (R14522)

Se deja que la cuerda se cierre salvo un giro t, en vueltas. Es la misma idea que las «maneras de cerrar».

1. En una teoría compacta y completa, el espectro con giro t vuelve al normal cuando t → 0. El estado más bajo D_t tiene peso h(t) → 0.
2. Dar una vuelta alrededor de D_t gira cada campo según su espín. A primer orden en t esa dependencia es a log z + b log z̄, porque ‖∂∂̄D_t‖² = 4hh̄ es de orden superior.
3. Entonces ∂D_t / t tiende a un campo de peso (1, 0), y lo mismo en el otro lado: *la corriente aparece*. Su nivel es k = lím 2h / (2πt)².

| t | Coste, posiciones | Coste, espín propio |
|---|---:|---:|
| 1/100 | 99/20000 | 1/20000 |
| 1/50 | 49/5000 | 1/5000 |
| regla | t(1 − t)/2 | t²/2 |

**Coste con t²: hay corriente. Coste con t: no la hay.** El segundo caso es el de las posiciones. Hipótesis: existen las cuerdas cerradas con cualquier giro pequeño, y el cierre es consistente a un lazo. *Argumento físico, no prueba completa.* No depende de D ni usa el gravitón.

### 3.3 Lo que no hace falta (R14523)

- **«Peso 1»:** el giro propio no depende de p⁺. La integral de una densidad de peso w sobre una cuerda de longitud p⁺ va como (p⁺)^(1−w). Luego w = 1.
- **Niveles completos:** no se usan.

## 4. Empujones

**Lo automático.** Los empujones fáciles, J^{i+} y J^{+−}, solo mueven el centro. Del difícil, J^{i−}, la parte Σ(1/n) α₋ₙLₙ es un cambio de coordenadas de la cuerda hecho con la energía T, que es local. El término S^{ij}∂X^j lo fija el giro (R14460) y es local por la sección 3.

**Lo que se deduce si la parte propia tiene densidad W (R14524).**

1. *Peso 2.* J^{+−} obliga a J^{i−} a ir como 1/p⁺ en reposo. Por la cuenta de 3.3, w = 2. *R14467 lo daba por supuesto.*
2. *Un lado cada vez.* Sea O un trozo de W de peso (h, h̄), los dos positivos. Los modos O₋ₙ,₋ₙ cambian la energía, así que deben ser cero. Sobre el vacío tienen norma positiva: O = 0. Quedan (2, 0) y (0, 2), salvo derivadas totales.
3. La dependencia en x la fija [pʲ, J^{i−}]. El resto solo contiene ∂X.

**Lo que no se deduce (R14525).** Que W exista. El empujón inclina el tiempo de la superficie: no es una simetría interior ni conserva los puntos de unión. Los caminos A y B no lo alcanzan. En el camino covariante sí es local, pero hay que elegir la simetría de la superficie.

**Coste de quitarlo.** Con giros locales, gravitón y consistencia a un lazo quedan c = 24a y k ≥ 1/(2a), sin tope para k. Un lado con a = 1/3, c = 8 y k = 3/2 ya no se excluye. *Los empujones hacen trabajo real.*

## 5. Contraejemplos

| Intento | Resultado |
|---|---|
| **Dos posiciones, solo su velocidad** ([arXiv:2205.03412](https://arxiv.org/abs/2205.03412), 5.1) | giro continuo *sin corriente*. Tiene infinitos sectores y no es una cuerda completa. En la completa la corriente es X^[1 ∂X^2]: posición, no giro propio |
| **Girar solo una frecuencia** | conmuta con la energía libre; lo rompe la unión de cuerdas. *El espectro libre no basta* |
| **Giro llevado solo por estados torcidos** | con un número finito de clases las cargas suman módulo N: no hay giro continuo |
| **Corriente pegada a una línea** ([arXiv:2106.12577](https://arxiv.org/abs/2106.12577), 4.7 y 4.8) | familias continuas sin corriente local, pero sin inversa. *Todo giro tiene inverso:* no se aplica |
| **Los dos lados a la vez** | solo como suma j₀ + j̄₀. Una densidad (1/2, 1/2) tiene espín 0 y no es corriente |
| **Interior con energías continuas** | escapa: falla el teorema de la sección 2. Lo excluye «energías separadas» |

**Fraccionarias (R14526).** Con una copia igual e independiente por dirección, la invariancia bajo giros fija

    G₁₁₁₁ = G₁₁₂₂ + G₁₂₁₂ + G₁₂₂₁

La energía de cada copia exige un término 2h²/c en x². Sale solo así:

| Peso h | Contenido c por copia |
|---|---|
| 1/2 | 1/2 (fermión libre) |
| 1 | 1 (posición libre) |
| 2/5, 1/3, 2/7, 1/4, ... (K = 3 a 10) | ninguno finito |
| 3/2, 2, 5/2 | ninguno finito |

*Es el teorema de Maxwell sobre velocidades, en la superficie: independiente en cada eje y sin eje preferido obliga a ser libre.* No escapan ni quitando la hipótesis local. No cubre fraccionarias con copias que no sean independientes; y con campos de orden de cambio no abeliano es un argumento, no una prueba.

## 6. Impuesto, observado, deducido

| Frase | Tipo | Antes |
|---|---|---|
| Cerrada, interactúa poco, plano, un vacío, positiva | IMPUESTO (dos de ellas, observadas según la parte 131) | igual |
| Energías interiores separadas | IMPUESTO aquí; deducido con hipótesis en R13141 | igual |
| El gravitón es suyo y toca la cuerda en un punto | IMPUESTO; la segunda mitad, ahora dicha | implícito |
| Giro propio local, de peso 1, separado por lados | **DEDUCIDO**, con hipótesis | impuesto |
| Densidad del empujón: peso 2 y separada por lados | **DEDUCIDO** si existe | impuesto |
| La parte propia del empujón tiene densidad | **IMPUESTO** | impuesto |
| Gravedad, relatividad | OBSERVADO | igual |
| D = 4, 1/6, primos 2 y 3 | NO SALE | igual |

## 7. Comprobado y límites

- *Código:* fluctuaciones (nivel 1 y 3 con ⟨S²⟩ = k/β; posiciones, π²/(3β²)); coste de cierre, exacto; copias independientes, exacto.
- *A mano:* 3.1, 3.2, 3.3 y 4. No hay segunda derivación.
- *Fuentes:* leídas las secciones citadas, no los artículos enteros. Banks y Dixon (1988) no lo he abierto: lo cito a través de otros dos.
- Orden más bajo en la fuerza de la cuerda, salvo el cierre a un lazo en 3.2.
- No se han ejecutado pruebas generales.

## 8. Propuestas para el registro

- **R14520** (literature): In a compact unitary 2D conformal theory both parts of a conserved current are conserved separately; that every continuous symmetry has a current is not a theorem, and two positions seen only through their velocities are a counterexample
- **R14521** (heuristic): The universal soft graviton coupling, momentum times spin, with a local graviton vertex and separate interior energies gives own spin = j_0 + jbar_0 with j of weight (1,0) and jbar of weight (0,1)
- **R14522** (heuristic): If the string may close up to any small turn t, a cost of order t^2 signals a local current and a cost of order t signals its absence; own spin costs k t^2/2 and positions t(1-t)/2
- **R14523** (symbolic): Independence of p^+ fixes the weight of the own rotation density to 1
- **R14524** (symbolic): If the own part of the boost has a local density, its weight is 2 and it splits into (2,0) and (0,2), by the p^+ scaling and positive norms
- **R14525** (heuristic): The existence of that density is not deduced in light-cone language; without it the sides (1,0,24) and (1/2,1,12) are not the only ones left
- **R14526** (symbolic for local fields, heuristic otherwise): One independent equal copy per space direction with rotation invariance and an energy current allows only h = 1/2 with c = 1/2 and h = 1 with c = 1, so tensor-product fractional strings have no transverse rotations
- **R14527** (heuristic): Spin carried only by finitely many twisted classes, by a non-invertible family, or by both sides together gives no counterexample; an interior with continuous energies does escape
- **R14528** (literature, heuristic): Covariant and light-cone roads give the same 24 and 12; the first imposes the surface symmetry, the second the local boost
- **R14529** (numerical): Thermal spread of the turn: k/beta for a local current of level k, pi^2/(3 beta^2) for the vibrations of two positions

Dependencias: R14521 y R14522 de R14520; R14524 de R14460; R14525 de R14463. Enmienda a R14467: los giros salen de la frase; quedan los empujones. Quedan libres R14530 a R14539.

## 9. Siguiente paso

Cerrar los giros. Para los empujones, una sola pregunta útil: *en el camino covariante, ¿obligan las normas negativas de S^{0i} a una supersimetría de la superficie, y solo a una?* Si es así, el empujón local sobra y la lista sale sin él.

**Mapa:** ninguna cuerda cambia de estado.
