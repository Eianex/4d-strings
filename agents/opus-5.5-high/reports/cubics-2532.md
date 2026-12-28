# El 2532 no tiene cúbicos, pero cae por un término cuártico

> **Nota (integración 37, 28 de diciembre de 2026).** Matiz a R6103: «en ningún punto de la región» debe leerse «en ningún punto donde no haya un escalar de h o θ²h sin masa». En el 610 y el 607 uno de cada seis podría ser ligero en lugares delgados del interior (R9062); en el 2532 no se ha mirado.

Tarea `cubics-2532`, opus-5.5-high (Opus 5.6), 22 de diciembre de 2026.

> **Corrección del 23 de diciembre.** Los valores de λ de la primera versión estaban mal: un signo en el canal A·B dejaba fuera un intercambio entero. En el punto con 202 fermiones λ(23, 227) es −19,48, no −10,93. La tabla de la sección 3 lleva ya los valores corregidos, y el criterio λ < −1 se queda corto. Los cúbicos no cambian. Detalle y comprobaciones: [`endpoint-2532.md`](endpoint-2532.md).

## 1. Resultado

1. **Los 22 acoplos cúbicos del punto con 226 fermiones son todos cero.** Las reglas de selección los permiten, pero dos argumentos independientes los anulan.
2. **No hay ningún cúbico entre escalares sin masa en toda la región sin taquiones**, tampoco en puntos especiales. Es la propiedad que se buscaba: un abierto sin supersimetría, con el contenido del Modelo Estándar y sin caída a orden cúbico.
3. **A cuarto orden sí es una silla, en los seis puntos calculados.** Hay un término −|A|²|B|² que gana a los términos D. A y B son neutros bajo SU(3) × SU(2) × U(1)_Y; A lleva B − L.
4. **La causa es local.** Lo produce el intercambio de los escalares de θ²h, que son los que dan los taquiones al otro lado del muro. Junto al muro el término crece sin límite.
5. **Las direcciones D-planas de los B solos son planas a cuarto orden.** Al añadir A, la energía baja.

| pregunta | respuesta |
|---|---|
| ¿silla a orden cúbico dentro de la región? | **no**, en ningún punto |
| ¿silla a orden cuártico? | **sí** en los seis puntos calculados; cerca del muro, siempre |
| ¿hay un abierto sin cuártico negativo? | no lo he encontrado; no está demostrado que no exista |
| ¿puede el lazo hacer del origen un mínimo local? | sin decidir: depende de las masas a un lazo |

## 2. Por qué no hay cúbicos

Llamo E a los escalares de θᵃ con a par, A a los de θᵃ con a impar, B a los de θᵃh con a impar y H a los de θᵃh con a par. Dentro de la región todos los H tienen masa.

**Primer argumento.** Se conservan la potencia de θ y la paridad de h. Sin H solo caben tres tipos de cúbico.

| cúbico | grupo que generan sus sectores | gravitinos de ese grupo |
|---|---|---:|
| E E E, E A A | ⟨θ⟩ | 2 estados, uno de cada helicidad |
| E B B | ⟨θh⟩ | 2, distintos de los anteriores |

* ⟨θh⟩ también es supersimétrico: h = (−1)^F·e(p·δ) cambia el signo de los gravitinos, y dos con θ = −1 pasan a ser invariantes. Son r = ±(−½, ½, ½, −½). Los dos grupos no comparten ninguno; por eso el 2532 no tiene supersimetría.
* Una amplitud en la esfera solo depende del grupo que generan sus sectores. Es la misma que en un modelo con N = 1.
* En N = 1, V = |∂W|² + D²/2. Con todos los escalares sin masa, W empieza en grado 3 y V en grado 4. **El cúbico es cero.**

El argumento no usa el punto: vale en toda la región. *Estado: symbolic.*

**Segundo argumento, término a término.** Cada cúbico necesita una componente ψᵢ en un plano i. El vértice de imagen 0 de un campo que no está torcido en ese plano y no lleva allí momento no contiene ψᵢ. Como la amplitud no depende de qué campo se pone en la imagen 0, basta con un campo así. Lo hay en los 22.

| sectores | términos | plano que falta | campo que lo anula |
|---|---:|---|---|
| (0,0) (2,0) (4,0) | 12 | 1 o 2 | (0,0) |
| (1,1) (2,0) (3,1) y conjugado | 3 + 3 | 2 | (3,1) |
| (2,0) (5,1) (5,1) y conjugado | 2 + 2 | 3 | (2,0) |

*Estado: symbolic, dada la lista de estados (numerical).*

**Control.** La misma regla no anula ninguno de los 2544 tríos permitidos en el punto racional con 280 fermiones. Todos llevan un H. Entre ellos están los de los módulos, cuyo valor no nulo se conoce (R6060).

**Qué método sobrevive fuera del punto racional.** Los planos 1 y 2 no cambian con los módulos: sus amplitudes de giro valen en todas partes. En el bloque de 8 direcciones izquierdas y el plano 3, la amplitud es 2^(−x²−y²) con los momentos nuevos x, y. La exponencial con el elemento de Coxeter completo solo sirve en el punto racional, porque el plano 3 deja de estar en una red puramente derecha.

| punto | fermiones | escalares reales | complejos neutros en E, A, B | cúbicos permitidos | no nulos |
|---|---:|---:|---|---:|---:|
| racional interior | 226 | 320 | 12, 3, 34 | 22 | **0** |
| interior | 202 | 296 | 6, 3, 34 | 0 | **0** |
| genérico | 194 | 284 | 0, 3, 34 | 0 | **0** |

Los módulos del toro no se cuentan entre los neutros.

## 3. El cuártico

**Dentro de cada mitad es positivo.** E y A solos, o E y B solos, tienen el potencial de un modelo N = 1: V₄ = |∂W|² + D²/2 ≥ 0. *Estado: symbolic.*

**Lo que queda es A A\* B B\*.** Aquí no protege ninguna supersimetría. Se intercambia un H con masa:

V ⊃ −g² (8λ₃²/α′m_H²) |A|²|B|².

λ₃ es el acoplo cúbico A B H, el mismo de R6086: λ₃² = 1/6 o 1/12 en el muro. g es el acoplo de un grupo de nivel 2, con D²/2 = (g²/2)(Σ q|φ|²)².

**Cálculo completo.** He calculado la amplitud de cuatro puntos entera, con toda la torre de estados, para A en (5,0) y B en (3,1). Script: [`e6_mixed_quartic.py`](../scripts/e6_mixed_quartic.py). Con |A| = |B| = φ y cargas de longitud 1,

V₄ = g² (1 + λ) φ⁴. Con dos campos solos es negativo si λ < −1. Con pares D-planos de B basta menos ([`endpoint-2532.md`](endpoint-2532.md), sección 3).

| punto | A, B | α′m² del H más ligero de cada canal | q_A·q_B | **λ** |
|---|---|---:|---:|---:|
| interior, 202 fermiones | 23, 227 | 0,116 y 0,116 | 0,0 | **−19,48** |
| interior, 202 fermiones | 27, 228 | 0,128 y 0,128 | 0,0 | **−17,23** |
| interior, 202 fermiones | 25, 231 | 0,207 y 0,207 | 0,0 | **−9,35** |
| interior, 202 fermiones | 25, 239 | 0,116 y ninguno ligero | 0,5 | **−5,20** |
| genérico, 194 | 23, 227 | 0,109 y 0,109 | 0,0 | **−20,82** |
| genérico, 194 | 27, 228 | 0,110 y 0,110 | 0,0 | **−20,71** |
| genérico, 194 | 25, 239 | 0,066 y ninguno ligero | 0,5 | **−6,67** |
| genérico, 194 | 25, 241 | 0,186 y 0,186 | 0,0 | **−10,71** |
| racional, 226 | 25, 241 | 0,083 y 0,083 | 0,0 | **−28,52** |
| racional, 226 | 27, 248 | 0,083 y ninguno ligero | 0,5 | **−7,44** |
| racional, 226 | 27, 228 | 0,333 y 0,333 | 0,0 | **−4,46** |
| racional, 226 | 23, 241 | 0,333 y ninguno ligero | 0,5 | **−1,46** |
| silla de la energía a un lazo | 25, 241 | 0,150 y 0,150 | 0,0 | **−14,22** |
| silla de la energía a un lazo | 23, 241 | 0,081 y ninguno ligero | 0,5 | **−4,93** |
| mayor masa de H hallada | 25, 239 | 0,365 y ninguno ligero | 0,5 | **−2,54** |
| intercambio más débil hallado | 25, 239 | 0,430 y ninguno ligero | 0,5 | **−1,67** |
| intercambio más débil hallado | 27, 248 | 0,348 y ninguno ligero | 0,5 | **−1,10** |
| intercambio más débil hallado | 23, 241 | 0,605 y ninguno ligero | 0,5 | **−0,81** |

Los controles, incluidos los que descubrieron el error, están en `endpoint-2532.md`, sección 2. Uno de los de la primera versión, comparar s con t dentro de cada canal, se cumple también con el signo equivocado.

**¿Hay un sitio lo bastante lejos del muro?** Hubo dos búsquedas locales, guiadas por la estimación con un solo canal.

* **Mayor masa del H más ligero.** De 24 arranques, 14 acaban en α′m² = 1/3 y uno llega a 0,365.
* **Intercambio más débil.** Desde ese punto, con pasos al azar.

Ninguna sale de la zona inestable. Sus guiones no están en el repositorio; los dos puntos sí, en los datos (`frames`).

**Cerca del muro** no hace falta el cálculo completo: el intercambio diverge y lo demás es finito. *Estado: symbolic, dado que λ₃ ≠ 0.*

**Qué rompe.** A lleva B − L = ±1, W = ∓1 y T = ±6. B no lleva ninguna de las tres. Al encenderse se rompen B − L y varios U(1) ocultos. Color, fuerza débil e hipercarga quedan intactos.

**Vida del origen.** Recalculada en `endpoint-2532.md`, sección 5: S ≈ 5,5/g², muy lejos de los 400 que hacen falta. *Estado: heuristic.*

## 4. Clasificación y lista para las masas a un lazo

Campos complejos en un punto genérico:

| campos | número | potencial de árbol |
|---|---:|---|
| 16 módulos del toro (reales) | 16 | plano exacto hasta el muro |
| B neutros (3,1): 16 y (1,1): 18 | 34 | V₄ ≥ 0 entre ellos; las direcciones D-planas son planas a cuarto orden, salvo términos de W |
| B con carga: 3 dᶜ, 2 uᶜ, 2 eᶜ de (3,1); 3 dᶜ y 6 dobletes de (1,1) | — | igual entre ellos; mezcla con A |
| **A neutros (1,0)** | **3** | **cuártico negativo con B** |
| E de (0,0): 18, con un octeto, un triplete débil y estados cargados | 18 | V₄ ≥ 0 con A y con B por separado |
| A con carga de (1,0): 3 copias de uᶜ, dᶜ, L, eᶜ | — | igual, con pares que tienen H ligero |
| A con carga (3,0): 3 Q y 2 dobletes | — | mezcla con B, sin calcular |

En la columna de cargas no distingo un campo de su conjugado.

**Los que deciden el lazo, por orden** (índices de `e6_region_masses.example(2532, ·, "generic").S`):

1. A = 23, 25, 27: los tres neutros con B − L.
2. B = 227, 228, 231, 239, 241, 248: los neutros de (3,1) que forman los pares de la tabla.
3. Las combinaciones D-planas de los B neutros. Allí el árbol no da nada a cuarto orden, y decide el signo del lazo.

Si m² < 0 para A o para uno de esos B, el origen cae a segundo orden. Si todas son positivas, hay que comparar con las sumas D-planas de `endpoint-2532.md`.

## 5. Estado y límites

| afirmación | estado |
|---|---|
| cero cúbicos en toda la región | symbolic, dado que los H sin masa están en el muro (numerical en los tres puntos) |
| V₄ ≥ 0 dentro de E + A y de E + B | symbolic |
| λ de la tabla | numerical, un par por fila; en los tres primeros puntos y la silla, los pares de intercambio más fuerte |
| cuártico negativo junto al muro | symbolic, dado λ₃ ≠ 0 |
| silla en toda la región | conjecture |
| vida del origen | heuristic |

* No he calculado los pares mixtos (3,0)(3,1), (3,0)(1,1) ni (1,0)(1,1).
* Los pares con q_A·q_B = 1/6 piden otra combinación de puntos fijos; ya están en la tabla completa de los datos.
* No he minimizado V₄ con muchos campos a la vez. Eso solo puede hallar valores más bajos.
* Los coeficientes de la red del plano 1 los fijo con una fase de operador; la coincidencia de los dos canales y la univaluación la comprueban.
* Todo es a nivel árbol. No incluyo el término D del U(1) anómalo ni las masas a un lazo.

## 6. Para el registro

> *Model 2532 has no cubic coupling among massless scalars anywhere inside its tachyon-free region. Without the scalars of h and theta^2 h, massive there, every cubic lives in the orbifold by <theta> or by <theta h>, both supersymmetric with different gravitini. The 22 cubics allowed by the selection rules at the point with 226 fermions vanish, also by a direct picture-changing argument.* — symbolic given the numerical list of states.

> *Model 2532 is a saddle at quartic order at the points computed: the term g^2 lambda |A|^2 |B|^2 between a Standard-Model-neutral scalar of theta with B-L = +-1 and one of theta^3 h, from the full four-point sphere amplitude (corrected on 23 December), is negative along D-flat directions of the second kind. It comes from the exchange of the scalars of theta^2 h. Quartics within each supersymmetric half are non-negative.* — numerical; near the wall symbolic.

R6062 dice lo mismo para el 610 solo con reglas y en puntos genéricos. El primer argumento de la sección 2 lo extiende a toda su región si ⟨θh⟩ es también supersimétrico allí; el giro es el mismo. *Conviene comprobarlo.*

## 7. Reproducir y siguiente paso

`e6_cubics_2532.py CACHE` (un minuto). `CACHE` necesita `orb0.pkl` y `energy2532.pkl`. Datos: [`e6_cubics_2532.json`](../data/e6_cubics_2532.json). Los λ: `e6_endpoint_2532.py`.

**Siguiente paso:** el de `endpoint-2532.md`.
