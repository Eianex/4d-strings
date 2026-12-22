# El 2532 no tiene cúbicos, pero cae por un término cuártico

Tarea `cubics-2532`, opus-5.5-high (Opus 5.6), 22 de diciembre de 2026.

## 1. Resultado

1. **Los 22 acoplos cúbicos del punto con 226 fermiones son todos cero.** Las reglas de selección los permiten, pero dos argumentos independientes los anulan.
2. **No hay ningún cúbico entre escalares sin masa en toda la región sin taquiones**, tampoco en puntos especiales. Es la propiedad que se buscaba: un abierto sin supersimetría, con el contenido del Modelo Estándar y sin caída a orden cúbico.
3. **A cuarto orden sí es una silla, en los seis puntos calculados.** Hay un término −|A|²|B|² que gana a los términos D. A y B son neutros bajo SU(3) × SU(2) × U(1)_Y; A lleva B − L.
4. **La causa es local.** Lo produce el intercambio de los escalares de θ²h, que son los que dan los taquiones al otro lado del muro. Junto al muro el término crece sin límite.
5. **En las direcciones D-planas neutras bajo el Modelo Estándar no hay cuártico negativo.** La caída usa direcciones que no son D-planas.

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

V₄ = g² (1 + λ) φ⁴. **Es negativo si λ < −1.**

| punto | A, B | α′m² del H más ligero | q_A·q_B | intercambio de H | **λ** |
|---|---|---:|---:|---:|---:|
| interior, 202 fermiones | 23, 227 | 0,116 | 0,0 | −11,51 | **−10,93** |
| interior, 202 fermiones | 27, 228 | 0,128 | 0,0 | −10,38 | **−9,72** |
| interior, 202 fermiones | 25, 231 | 0,207 | 0,0 | −6,34 | **−5,38** |
| interior, 202 fermiones | 25, 239 | 0,116 | 0,5 | −6,07 | **−5,39** |
| genérico, 194 | 23, 227 | 0,109 | 0,0 | −12,21 | **−11,56** |
| genérico, 194 | 27, 228 | 0,110 | 0,0 | −12,16 | **−11,48** |
| genérico, 194 | 25, 239 | 0,066 | 0,5 | −7,54 | **−6,84** |
| genérico, 194 | 25, 241 | 0,186 | 0,0 | −7,07 | **−6,09** |
| racional, 226 | 25, 241 | 0,083 | 0,0 | −16,18 | **−15,74** |
| racional, 226 | 27, 248 | 0,083 | 0,5 | −8,53 | **−7,72** |
| racional, 226 | 27, 228 | 0,333 | 0,0 | −3,78 | **−2,34** |
| racional, 226 | 23, 241 | 0,333 | 0,5 | −2,50 | **−1,37** |
| silla de la energía a un lazo | 25, 241 | 0,150 | 0,0 | −8,84 | **−8,11** |
| silla de la energía a un lazo | 23, 241 | 0,081 | 0,5 | −5,88 | **−5,04** |
| mayor masa de H hallada | 25, 239 | 0,365 | 0,5 | −4,34 | **−3,02** |
| intercambio más débil hallado | 25, 239 | 0,430 | 0,5 | −3,02 | **−2,03** |
| intercambio más débil hallado | 27, 248 | 0,348 | 0,5 | −1,62 | **−1,24** |
| intercambio más débil hallado | 23, 241 | 0,605 | 0,5 | −1,40 | **−0,90** |

Todos los pares de la tabla son neutros bajo el Modelo Estándar. El error numérico de λ es de 0,1 a 0,2. La primera fila de cada punto es la del intercambio más fuerte entre los pares neutros.

**Controles del cálculo**

| prueba | resultado |
|---|---|
| bloques con giro ½ frente a funciones theta | 2 · 10⁻¹⁶ |
| el factor derecho supersimétrico es una derivada total; de ahí sale el término D conocido, λ = q_A·q_B | 10⁻⁸ |
| las dos expansiones de la misma amplitud (canales s y t), con una sola constante √3 | coinciden a 10⁻⁴ en x = 0,2, 0,3 y 0,5 |
| el polo del H ligero frente a λ₃² de R6086 | 0,1666 y 0,16660 |
| λ con cortes 0,1, 0,2 y 0,25 | interior: −10,98, −10,92, −10,90; mayor masa: −3,18, −3,01 |

**Error corregido por el camino.** La primera versión solo continuaba analíticamente el término de la identidad en x = 0. Faltaban los momentos neutros cortos, que también divergen allí. En el punto de mayor masa daba λ = −32, un valor absurdo frente a un intercambio de −4,3. Con todos los términos da −3,0 y ya no depende del corte. Recalculé toda la tabla: las filas con H ligero cambian menos de 0,3; las otras, hasta 0,6.

El cuarto control une dos cálculos distintos: el cúbico exacto y la amplitud de cuatro puntos.

**¿Hay un sitio lo bastante lejos del muro?** He hecho dos búsquedas locales.

* **Mayor masa del H más ligero.** De 24 arranques, 14 acaban en α′m² = 1/3 y uno llega a 0,365. Allí λ = −3,02.
* **Intercambio más débil.** Bajo el máximo |intercambio| entre pares neutros, desde ese punto y con pasos al azar. Se estanca en −3,02. Allí λ = −2,03.

Ninguna sale de la zona inestable. Además, la segunda solo mira pares neutros: en ese mismo punto un par con carga del Modelo Estándar tiene un H con α′m² = 0,062 y un intercambio de −5,98 (estimado, sin λ exacta). Las dos búsquedas son locales y no excluyen un abierto con λ > −1 en todos los pares. Sus guiones no están en el repositorio; los dos puntos sí, en los datos (`frames`).

**Cerca del muro** no hace falta el cálculo completo: el intercambio diverge y lo demás es finito. *Estado: symbolic, dado que λ₃ ≠ 0.*

**Qué rompe.** A lleva B − L = ±1, W = ∓1 y T = ±6. B no lleva ninguna de las tres. Al encenderse se rompen B − L y varios U(1) ocultos. Color, fuerza débil e hipercarga quedan intactos.

**Vida del origen.** Si el lazo diera masas positivas a A y a B, el origen sería un mínimo local. La acción del rebote con este cuártico es S ≈ 32π²/(3g²|1 + λ|) ≈ 105/(g²|1 + λ|). Para la edad del universo hace falta S ≈ 400. En el punto interior, con λ ≈ −11, pide g² ≲ 0,026. *Estado: heuristic.*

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

Si m² < 0 para A o para uno de esos B, el origen cae a segundo orden. Si todas son positivas, hay que comparar con |1 + λ| de la tabla.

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
* Con q_A·q_B = 1/6 la fórmula no se aplica (otra combinación de puntos fijos). Los pares que quedan fuera son más débiles que los de la tabla: intercambio de −2,7 como mucho en los dos últimos puntos.
* No he minimizado V₄ con muchos campos a la vez. Eso solo puede hallar valores más bajos.
* Los coeficientes de la red del plano 1 los fijo con una fase de operador; la coincidencia de los dos canales y la univaluación la comprueban.
* Todo es a nivel árbol. No incluyo el término D del U(1) anómalo ni las masas a un lazo.

## 6. Para el registro

> *Model 2532 has no cubic coupling among massless scalars anywhere inside its tachyon-free region. Without the scalars of h and theta^2 h, massive there, every cubic lives in the orbifold by <theta> or by <theta h>, both supersymmetric with different gravitini. The 22 cubics allowed by the selection rules at the point with 226 fermions vanish, also by a direct picture-changing argument.* — symbolic given the numerical list of states.

> *Model 2532 is a saddle at quartic order at the points computed: the term g^2 lambda |A|^2 |B|^2 between a Standard-Model-neutral scalar of theta with B-L = +-1 and one of theta^3 h, from the full four-point sphere amplitude, has lambda < -1, where the D-terms give +1. It comes from the exchange of the scalars of theta^2 h. Quartics within each supersymmetric half are non-negative.* — numerical; near the wall symbolic.

R6062 dice lo mismo para el 610 solo con reglas y en puntos genéricos. El primer argumento de la sección 2 lo extiende a toda su región si ⟨θh⟩ es también supersimétrico allí; el giro es el mismo. *Conviene comprobarlo.*

## 7. Reproducir y siguiente paso

`e6_cubics_2532.py CACHE` (un minuto) y `--quartic` (unos diez minutos). `CACHE` necesita `orb0.pkl` y `energy2532.pkl`. Datos: [`e6_cubics_2532.json`](../data/e6_cubics_2532.json).

**Siguiente paso exacto:** con `Quartic` y `e6_mixed_quartic.quartic`, repetir la búsqueda del intercambio más débil con λ exacta y desde muchos arranques. Decide si existe un abierto con λ > −1. Falta también la fórmula para q_A·q_B = 1/6. Después, combinar con las masas a un lazo de la rama `scalar-masses-2532`.
