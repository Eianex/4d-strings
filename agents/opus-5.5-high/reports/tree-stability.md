# Estabilidad a nivel árbol: el muro del punto racional y el potencial de los escalares que condensan

Tarea `tree-stability`, 22 de diciembre de 2026.

## 1. Resultado

1. **El punto racional es inestable en los 25 modelos de tres familias comprobados** (13 desplazamientos de la órbita 5 y 12 de la órbita 0). Cualquier movimiento pequeño de los 16 módulos del toro crea un taquión. No hay ninguna dirección segura.
2. **La razón es una simetría exacta, no una casualidad de δ.** En ese punto el giro derecho θ_R, aplicado solo al lado derecho, es un automorfismo de la red. Empareja cada escalar cuya masa² sube con otro cuya masa² baja lo mismo. Vale en las seis órbitas comprobadas (0, 2, 3, 4, 5 y 6) y para cualquier δ.
3. **El punto no es un mínimo del potencial de árbol, sino una silla.** El término cúbico es distinto de cero y es impar, así que toma valores negativos.
4. **La condensación no lleva a la región sin taquiones.** Baja a V < 0, y esa región tiene V = 0. A dónde lleva no está decidido.
5. **En la región sin taquiones desaparecen todos los trilineales permitidos entre escalares sin masa** (en un punto genérico). La inestabilidad cúbica no se repite allí. Falta el signo del cuártico.
6. **Dos correcciones a `yukawa-610`:** su argumento contaba estados que θ² elimina, y las cuatro direcciones seguras del 42 no lo son.

**La prueba es local.** Que no haya dirección segura en el punto racional no excluye una región segura en otro sitio. La del 610 está confirmada con el espectro exacto en R6057–R6059.

## 2. Masas en función de los módulos

θ actúa como −1 sobre 8 direcciones izquierdas y 2 derechas (el bloque B). Los módulos son los empujes ε, matrices de 8 × 2, que las mezclan. Sean x e y las partes de p_L y p_R en B.

| sector | condición | α′m² |
|---|---|---|
| h | p_L² − p_R² = 1 | 2 (p_R² − 1) |
| θ²h | p_L² − p_R² = 5/3 | 2 (p_R² − 1/3) |

Al mover ε,

p_R²(ε) = p_R² + 2 x·ε·y + |εᵀx|² + |εy|² + O(ε³).

* El primer orden es lineal, con tensor **t = x ⊗ y**.
* El segundo orden nunca es negativo. No ayuda: cerca del punto gana el término lineal.
* Control: con un empuje exacto, el resto baja como ε³ (0,81 ε³ y 0,80 ε³ con ε = 0,02 y 0,01).
* Los demás sectores no pueden tener taquiones. Los pares en h son los del modelo supersimétrico. En θh y θ³h las masas no dependen de ε.

**Qué estados quedan tras proyectar.** Si p_R está entero en B, θ² deja p fijo y solo sobrevive si 2 p·h_θ es entero. El informe `yukawa-610` decía que cada órbita de θ da un estado, y eso es falso. En el 610 se eliminan 316 de los 1792 vectores del sector h. Con la regla corregida el recuento es 192 + 56 + 32 + 10 = 290 escalares, los del motor exacto. También salen 284 en el 607 y 302 en el 42.

## 3. Demostración

**Paso 1.** Sea R = (1, θ_R): no toca p_L y gira p_R como θ. La matriz de R en la red es entera, conserva la forma y conmuta con θ (aritmética exacta). δ y h_θ son puramente izquierdos, luego R conserva cada sector y la condición de proyección. Sobre las dos direcciones derechas de B vale −1. Por tanto t → −t: **los tensores vienen en parejas opuestas**.

**Paso 2.** Si t·ε ≥ 0 para todos los t, entonces también −t·ε ≥ 0, y t·ε = 0 para todos. El conjunto seguro a primer orden es exactamente {ε : t·ε = 0}, de dimensión 16 − rango.

**Paso 3.** El rango exacto, con enteros, es 16. No queda ninguna dirección. Como las direcciones de longitud 1 forman un conjunto compacto, hay un entorno completo del punto donde solo el propio punto carece de taquiones.

| modelos | vectores h / θ²h con t ≠ 0 | tensores distintos | rango | dimensión segura |
|---|---|---:|---:|---:|
| 610, 611, 656, 678, 3039, 3076 | 1264 / 96 | 128 | 16 | **0** |
| 607, 614, 632 | 1248 / 120 | 128 | 16 | **0** |
| 42, 44 | 1360 / 144 | 156 | 16 | **0** |
| 629 | 1696 / 72 | 168 | 16 | **0** |
| 3099 | 960 / 192 | 128 | 16 | **0** |
| órbita 0: 109, 685, 1325, 194, 898, 1091, 258, 408, 429 | 0 / 192 | 96 | 16 | **0** |
| órbita 0: 211, 915, 1342 | 544 / 168 | 132 | 16 | **0** |

* En la órbita 5 la lista es la de `/tmp/good5.pkl`.
* El sector θ²h es necesario: con h solo quedan 4 direcciones en el 42 (el error de `yukawa-610`) y 2 en el 3099 (dato del barrido). En nueve modelos de la órbita 0 todo el efecto viene de θ²h.
* La masa² cae al menos como α′m² = −0,97 |ε| y a lo sumo como −3,76 |ε| en 20000 direcciones al azar del 610. Es *numerical*.

## 4. El potencial de árbol

**Término cúbico, exacto para los módulos.** Sale de derivar la masa:

V₃ = (4/α′) Σ_p (x·ε·y) |χ_p|².

Para los otros escalares sin girar φ (corriente izquierda A, dirección derecha i), la covariancia gauge da la misma forma: V₃ ∝ Σ φ^{iA} p_R^i χ*T_A χ. Es la función de tres puntos del álgebra de corrientes izquierda por la carga derecha p_R. Tres campos del sector h no se acoplan, porque h es de orden 2.

**Silla.** Todos los campos tienen masa cero, así que V empieza en V₃. Como V₃(−ε, χ) = −V₃(ε, χ) y V₃ ≠ 0, V baja en alguna dirección. No depende del cuártico.

**Con los módulos fijados.** Para un escalar, V = m²(ε)|χ|² + λ|χ|⁴ + …

* Si λ > 0, el mínimo en χ da V = −m⁴/(4λ) < 0 en cuanto m² < 0.
* Si λ ≤ 0, este orden no frena la caída.
* En la dirección del propio vector, si |x| = |y| = 1, α′m² = 2(e^{−2s} − 1): baja sin volver a subir, hacia −2. Si |x|² = 1 e |y|² = 1/3, baja hasta −2/3 y después vuelve a subir.

**Qué se puede decidir.**

| pregunta | respuesta | estado |
|---|---|---|
| ¿mínimo local? | no, silla | *symbolic* para V₃; *numerical* para los estados |
| ¿puede bajar V solo con escalares pares en h? | no: sus amplitudes de árbol son las del modelo supersimétrico, con V ≥ 0 | *heuristic* (argumento estándar) |
| ¿lleva la condensación a la región sin taquiones? | no como final de un descenso. Allí χ = 0 y V = 0, el mismo valor que en el punto de partida, y el descenso da V < 0 | *symbolic* a orden bajo; *heuristic* en general |
| ¿se llega allí moviendo solo ε, con χ = 0? | el camino es plano, pero cruza el muro de taquiones. Por la sección 3 no hay camino que lo evite | *numerical* |
| ¿el final es otro vacío plano con la misma carga central? | no se espera. Un flujo que baja reduce la carga central interna, y entonces el dilatón tiene un potencial de árbol negativo | *heuristic* (teorema c, supone teoría interna compacta y unitaria) |
| ¿el potencial completo no está acotado, o tiene otro punto crítico? | **sin decidir** | *conjecture* |

Para decidir lo último hacen falta el cuártico de los campos χ y los órdenes siguientes. Si λ > 0, el punto crítico aparente está en ε de orden 1, donde el desarrollo ya no vale.

**¿Forman χ y los módulos una representación del álgebra derecha?** No en el modelo. Haría falta un vector con p_L = 0 y p_R² = 1 en Γ + δ. En 610, 607 y 42 el menor p_L² es 1. Para un solo p sí hay un esquema parecido, con V₃ proporcional al determinante de una matriz 3 × 3, pero mezcla el lado izquierdo con el derecho y vectores distintos no comparten la misma. Lo que sí organiza los módulos es el lado izquierdo: son componentes neutras de los adjuntos de los grupos de nivel 2. Por eso 6 de los 16 rompen color o débil, y quedan 10 que conservan el Modelo Estándar.

## 5. En la región sin taquiones

He contado por sectores los 9496 trilineales que permiten las reglas de `yukawa-610`:

| sectores (a, al) | número |
|---|---:|
| (0,0) (0,1) (0,1) | 1898 |
| (0,1) (3,0) (3,1) | 5498 |
| (0,1) (1,0) (5,1) y conjugado | 672 |
| (2,1) o (4,1) con otros dos | 1428 |
| **sin ningún escalar de (0,1), (2,1) ni (4,1)** | **0** |

Dentro de la región todos los escalares de esos tres sectores tienen masa. Los que siguen sin masa en un punto genérico no llevan momento en B, y sus acoplos no cambian con ε. **No queda ningún trilineal entre ellos.** Es *numerical* y hereda las reglas de selección. No dice nada del cuártico de los escalares de θh y θ³h, ni de puntos especiales con más estados sin masa.

**Comprobación independiente** en un punto racional de la región que conserva color y débil: el motor exacto da 0 taquiones en los ocho sectores y 0 escalares en (0,1) y (2,1). Hay 376 fermiones de Weyl, la violación de anomalías es 3 · 10⁻¹⁴ y el contenido neto es 3 × (Q + uᶜ + dᶜ + L + eᶜ). Las familias, las cargas y la ausencia de taquiones coinciden con R6057, obtenido con otro código. **Aviso añadido al integrar:** este punto es especial, no genérico. Tiene 84 escalares sin masa en el sector (2,0), que exigen y² = 1/3 exacto, y por eso quedan 376 fermiones y no 280 o 288. El recuento de cero trilineales de esta sección no lo cubre. El plano está en `data/e6_tree_stability.json`.

## 6. La prueba barata

En un punto dado:

1. Enumerar los escalares sin masa de los sectores h y θ²h que sobreviven a θ, y formar t = x ⊗ y.
2. **Si no hay ninguno con t ≠ 0**, el punto tiene un entorno abierto sin taquiones.
3. Si los hay y (1, θ_R) es automorfismo, la dimensión segura es 16 − rango.
4. Si (1, θ_R) no lo es, un programa lineal decide si existe ε con t·ε ≥ 0 para todos.

Cuesta unos segundos por modelo. **Es solo local.** Para buscar en otros puntos hay que repetirla allí o maximizar f = mín(p_R² − umbral), que también está en el script.

**Aplicada a los modelos: ninguno sobrevive en el punto racional.** Búsqueda rápida en otros puntos, con seis inicios al azar por caso. Se da cuántos acaban con f > 0, es decir, sin taquiones y con margen:

| modelo | los 16 módulos | solo los que conservan todo el grupo gauge (número) |
|---|---:|---:|
| 610 | 3 de 6 | 0 de 6 (6)* |
| 629 | 4 de 6 | 2 de 6 (2) |
| 3099 | 4 de 6 | 0 de 6 (4) |
| 607 | 4 de 6 | 2 de 6 (6) |
| 42 | 3 de 6 | 1 de 6 (2) |
| órbita 0, 109 | 3 de 6 | 1 de 6 (6) |
| órbita 0, 211 | 6 de 6 | 1 de 6 (6) |

\* En una tanda anterior de ocho inicios sí apareció uno, y R6057–R6059 lo confirman. **Todos los modelos mirados tienen, por tanto, regiones sin taquiones a distancia finita**; en el 3099 no he encontrado ninguna que conserve todo el grupo. Solo la del 610 está comprobada con el espectro exacto; el resto es *numerical* con la tabla de clases.

## 7. Razón general (punto 4)

Un punto racional donde el giro derecho es una simetría por sí solo tiene siempre parejas ±t. Solo puede ser seguro si **ningún** escalar sin masa de h o θ²h se acopla a los módulos, sea cual sea δ. Hay dos salidas: moverse a un punto sin esos escalares, como la región del 610, o no tener módulos, que es tarea de `frozen-moduli`.

Hay una segunda razón para los módulos que son adjuntos de un grupo no abeliano sin romper. La suma de los t es entonces un vector invariante gauge, y es cero.

## 8. Correcciones propuestas para la nota

**Sección 48**, tras la tabla de los doce modelos:

> En los doce, el punto racional está en el borde de una región con taquiones: cualquier movimiento de los 16 módulos crea uno a primer orden. «Sin taquiones» se refiere solo a ese punto.

**Sección 48, «Taquiones».** El texto dice «que ningún módulo del toro puede quitar». La prueba solo consideró los 4 módulos del bloque (2, 2). Hay otros 12, que rompen los su(3) de nivel 2 y podrían dar momento derecho a alguno de esos estados. El 1605 lo he comprobado: su taquión sigue ahí con los 16 módulos. Los demás desplazamientos descartados no los he mirado:

> …que ninguno de los 4 módulos del bloque (2, 2) puede quitar. Con los 16 módulos, que rompen parte del grupo gauge, la lista de descartados podría ser más corta; solo está comprobado que el taquión del 1605 es permanente.

**Sección 49.** El aviso ya añadido es correcto. En el título de R6050 conviene cambiar «*vacuum*» por «*tree-level model at one point of moduli space*».

**Sección 52 y `yukawa-610.md`, apartado 5.** Quitar «salvo un subespacio de 4 de las 16» y «cada órbita de θ da un estado invariante».

## 9. Estado y límites

| afirmación | estado |
|---|---|
| fórmula de masas, primer y segundo orden | *symbolic*, con control numérico |
| (1, θ_R) es automorfismo en las órbitas 0, 2, 3, 4, 5 y 6 | *symbolic* (matrices exactas) |
| parejas ±t y rango 16 en los 25 modelos | *numerical* para la lista de vectores; el rango es exacto |
| silla a orden cúbico | *symbolic*, dada la lista de estados |
| sin trilineales en la región | *numerical* (reglas de selección) |
| destino de la condensación | *conjecture* |

* No se ha calculado ningún cuártico de χ.
* La búsqueda de regiones es local, con pocos inicios al azar. Que no encuentre una región no demuestra que no exista.
* Todo es a nivel árbol. Un error mío: la primera versión de la tabla de clases perdía parte del sector θ²h. Se detectó con el taquión conocido del 1605 y está corregido; ahora la tabla reproduce los tensores de la enumeración directa en los ocho modelos usados.

## 10. Para el registro

*"At the rational point of the transposition orbits the right twist alone is a lattice automorphism, so the first-order mass shifts of the h and theta^2 h scalars under the 16 torus moduli come in opposite pairs; in the 25 three-family models checked (13 shifts of orbit 5, 12 of orbit 0) they span all 16 directions: no safe direction exists and the point is a saddle of the tree potential already at cubic order"*. Estado: `numerical`.

*"In the tachyon-free region of model 610 no cubic coupling among massless scalars is allowed at generic points: each of the 9496 trilinears allowed at the rational point contains a scalar of the sectors h or theta^2 h"*. Estado: `numerical`.

## 11. Reproducir y siguiente paso

[`e6_tree_stability.py`](../scripts/e6_tree_stability.py): `CACHE` hace la prueba local (1 min), `--region N` busca regiones y `--exact` calcula el espectro en el punto de la sección 5. Datos en [`e6_tree_stability.json`](../data/e6_tree_stability.json). `--checks` repite la simetría en las seis órbitas, el recuento de trilineales por sectores y el control de segundo orden (añadido al integrar; medio minuto). El dato «el menor p_L² es 1» de la sección 4 y la comprobación del 1605 con los 16 módulos se hicieron con código auxiliar que no está en el repositorio.

**Siguiente paso exacto:** el cuártico de árbol de los escalares de (1,1) y (3,1), que son los únicos impares en h sin masa dentro de la región. Si no es negativo en ninguna dirección, la región es estable a nivel árbol salvo direcciones planas.
