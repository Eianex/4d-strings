# ¿Sale la escala de supercompañeras de un SU(3) oculto del mismo contenido?

> **Nota (integración 33, 28 de diciembre de 2026).** (1) D5399B351EE1 tampoco sirve con su SU(3): si se conserva, tres antiquarks d y tres dobletes H_u forman tripletes suyos sin pareja y quedan sin masa (visto al integrar, con sus cargas guardadas). Se añade a la corrección de R8750. (2) «D = 0 imposible» en ese contenido vale solo para su SU(3): con un SU(2) oculto sí se puede ([hidden-index.md](hidden-index.md), R8828). (3) R8782 y R8785 se registran como *numerical*: son cuentas finitas de un programa. (4) El siguiente paso ya está hecho en hidden-index.

Tarea `hidden-su3`, `opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs propuestos R8780 a R8791; solo propuestas. Continúa [high-scale.md](high-scale.md) y [relations-4.md](relations-4.md).

**Notación.** «Vev» es el valor de un campo en el vacío. W es el superpotencial: de él salen las masas y los Yukawas. F = 0 y D = 0 son las condiciones para que la supersimetría no se rompa. K es la función que fija los términos cinéticos. M_s ≈ 5,4·10¹⁷ GeV es la escala de la cuerda, x la inversa de su acoplo (crece si el acoplo baja), m_S la masa común de las supercompañeras. T y T̄ son un triplete y un antitriplete del SU(3) oculto. «Margen» es el número de incógnitas menos el de ecuaciones F independientes, a todo orden; si es negativo, sobran ecuaciones.

# Resultado

**1. Ninguno de los cinco contenidos cumple todo, y hay una razón común.** La simetría Z₃ que deja ligera la pareja Q obliga a que **al menos una pareja T T̄ del SU(3) oculto quede sin masa de W, a cualquier orden**. No es mala suerte de cada contenido: es la misma regla para la Q y para T.

**2. Con esa pareja, la coincidencia de tres escalas se pierde.** Una pareja ligera debilita la condensación. La m_S calculada baja de unos 10⁹ GeV a entre 10⁴ y 10⁷ GeV.

**3. Un contenido se queda a un solo fallo: 1AC4FB002B50.** Tiene D = 0, margen +9, tres familias con matrices de rango completo y toda la materia extra pesada, salvo la Q y esa pareja T T̄. Encontré vacíos que cumplen las 32 ecuaciones F y D = 0. En ellos las fuerzas fallan: con la m_S que da su propio grupo oculto, el error es de **4,6 a 4,7 unidades de 1/α** en el punto que he seguido.

**4. El dilatón se escapa.** En estos vacíos W vale exactamente cero a todo orden perturbativo. Un solo condensado no puede fijar entonces el acoplo.

| pregunta del encargo | respuesta | estado |
|---|---|---|
| ¿hay un contenido que pase los enteros? | no; el fallo común es una pareja T T̄ | *symbolic*, comprobado en enteros |
| ¿es cosa de estructura? | sí: C_eff ≡ 2 (mód. 3) | *symbolic* |
| ¿ceros reales con SU(3) sin romper por los vevs? | sí en 1AC4FB002B50; no los encontré controlados en M15 | *numerical*, coeficientes sorteados |
| ¿sale la m_S que piden las fuerzas? | no en los puntos encontrados | *heuristic* sobre punto *numerical* |
| ¿se fija el dilatón? | no | *heuristic* |

## 1. La regla: por qué siempre queda una pareja

**De dónde sale.** Cada grupo de fuerza tiene un número C_eff. Cuenta el N del grupo menos las parejas que W no puede hacer pesadas:

    C_eff = N − n₀ − 2 n₁

n₀ es el número de parejas cuya carga total es la clase 0, y n₁ el de las que suman −t. W tiene la clase t, de orden 3, y por eso no puede contener ninguna de ellas. Las anomalías de la Z₃ deben ser iguales para todos los grupos, salvo el nivel k con que cada grupo entra en la cuerda:

    C_eff ≡ k · s   (mód. 3),   con el mismo s para todos.

**La cuenta.** El color tiene N = 3, k = 2 y una pareja Q ligera, que pesa como dos tripletes:

    C_eff = 3 − 2 = 1 = 2s   →   s = 2.

Un SU(3) oculto de nivel 1 cumple entonces C_eff ≡ 2, es decir

    n₀ + 2 n₁ ≡ 1 (mód. 3):   puede ser 1, 4, 7…, pero **nunca 0**.

**Otros casos.** Con una u y una d ligeras sale lo mismo. Con una L y una e ligeras sale s = 0, y el SU(3) sí puede quedarse sin materia; pero esos contenidos no cierran las fuerzas (high-scale).

**Comprobación** ([`hidden_su3_anomaly.py`](../scripts/hidden_su3_anomaly.py)). La igualdad entre color y fuerza débil se cumple en 14 997 de 14 997 caracteres, y la del grupo oculto con el color en 8008 de 8008. Otros 43 706 casos no se aplican, porque ese carácter no conmuta con el grupo oculto. La cuenta debe incluir los gauginos de las raíces rotas que llevan carga del Modelo Estándar; sin ellos falla. Solo miré los 52 contenidos con archivo de cargas.

**¿Se puede escapar con otro vev?** Un vev fuera de la clase 0 podría dar masa a T T̄. En los diez conjuntos estudiados, ese mismo vev permite también la masa del Higgs, la de la Q y los términos udd y QdL. Se pierde lo que protegía la simetría.

## 2. La tabla de enteros

Exijo vevs neutros bajo SU(3) y de clase 0. Los márgenes incluyen todos los términos de W, a cualquier orden, permitidos por las reglas de selección.

| contenido | conjuntos | ¿D = 0? | margen | parejas T T̄ sin masa (n₀, n₁) | qué falla |
|---|---:|---|---:|---|---|
| D5399B351EE1 | 6 | **imposible** | – | – | D |
| 16379E18B17C | 3 | sí | −5, −11, −8 | – | **el SU(3) no es oculto** |
| 2F95BE78E13E | 1 | sí | −6 | (1, 3) | F y T T̄ |
| DC325ED092F7 | 2 | sí | −18, −6 | (2, 1), (0, 5) | F y T T̄ |
| **1AC4FB002B50**, conjunto 0 | 1 | sí | **+9** | **(1, 0)** | **solo T T̄** |
| 1AC4FB002B50, los otros | 2 | sí | −9, −18 | (1, 3), (1, 0) | F y T T̄ |
| *extra:* M15 (3D9BBDB6B447), conjunto 0 | 1 | sí | +9 | (1, 0) | solo T T̄ |
| *extra:* M16 (B5D572C08D8E) | 2 | sí | −6, −18 | (0, 2), (1, 3) | F y T T̄ |

M15 tiene además un conjunto 1 con margen −6. Un margen negativo no demuestra que no haya solución: dice que solo la habría con relaciones entre coeficientes que no conozco.

- **D5399B351EE1.** Hay un certificado exacto. Una misma combinación de cargas es mayor o igual que cero en todos los campos permitidos, y ninguna suma positiva de ellos compensa el término de la anomalía. Con singletes fuera de la clase 0 sí se podría.
- **16379E18B17C.** Su SU(3) lleva parte de la hipercarga, y dos de las tres copias del quark u están en un triplete suyo. No es un sector oculto. **Corrige la lista de R8750.** Lo mismo pasa en 3992656066ED.
- **1AC4FB002B50, conjunto 0.** 58 vevs, 40 incógnitas, 32 ecuaciones F y una identidad. Las tres matrices de familias tienen rango 3. Los nueve pares d, los dos e y los ocho L pueden tener masa.

En los conjuntos que admiten D = 0 se rompen las 12 cargas; la excepción es uno de 16379E18B17C, con 11.

## 3. Qué escala da el condensado

**La masa de la pareja.** W la prohíbe, pero K puede darla cuando se rompe la supersimetría: m = c · m_S, con c un número de orden uno que no conozco. Supongo también que m_S es la masa del gravitino.

**La consecuencia.** m_S aparece a los dos lados, y se resuelve. Con un W₀ constante puesto a mano, lo que hacía R8750, m_S cae con x como exp(−2πx/3). Con la pareja ligera y sin W₀ cae como exp(−πx), más deprisa.

| x | con la pareja, sin W₀ | con la pareja, W₀ a mano | sin pareja, W₀ a mano (R8750; **prohibido**) |
|---:|---:|---:|---:|
| 8 | 10^6,7 | 10^9,0 | 10^11,9 |
| 9 | 10^5,3 | 10^7,7 | 10^11,0 |
| 10 | 10^3,9 | 10^6,3 | 10^10,1 |
| 12 | 10^1,1 | 10^3,7 | 10^8,4 |

Valores en GeV con c = 1. La sensibilidad es de **1,4 décadas por unidad de x**; variar c de 0,01 a 10 mueve otras 1,5.

**Antes de buscar vacíos**, deslizo las masas extra dentro de un suelo (la masa mínima, en unidades de M_s) y tomo m_S de esa curva. En esta tabla el vev no reduce el condensado (factor P = 1).

| contenido | fallo, suelo 10⁻² | m_S (GeV) | fallo, suelo 10⁻³ | m_S (GeV) |
|---|---:|---:|---:|---:|
| 1AC4FB002B50 | 1,77 | 10^6,5 | 0 | 10^7,0 |
| M15 | 1,21 | 10^5,8 | 0,02 | 10^6,1 |
| M16 | 0,99 | 10^5,8 | 0 | 10^6,4 |
| DC325ED092F7 | 0 | 10^6,4 | 0 | 10^8,2 |
| 2F95BE78E13E | 2,53 | 10^5,8 | 1,04 | 10^6,5 |

Así que la aritmética no prohíbe cerrar con masas extra pequeñas. Pero no lo hace en 10⁹ GeV, y DC325 y 2F95 fallan antes, en las ecuaciones F.

**Una grieta interna.** El propio condensado da un vev a T T̄. Con c = 1 y sin W₀ sale una raíz de unas dos veces M_s: el SU(3) se rompería a SU(2) en la escala de la cuerda, donde la teoría de campos deja de valer. Hace falta c de 5 o más para que quede por debajo de M_s. «SU(3) sin romper» no se sostiene solo.

## 4. Vacíos de 1AC4FB002B50

**Qué es exacto y qué se sorteó.** Los tamaños de los cúbicos son exactos. **Las fases y todos los términos superiores son números sorteados.** No usé ningún valor cerrado de grado 6. Son vacíos de un modelo con las reglas de selección correctas, no del modelo de cuerdas con sus coeficientes verdaderos.

**Búsqueda declarada.** Tres sorteos de coeficientes, grado 7, vevs de hasta 0,45. En el primero, 18 de 20 puntos de partida acaban en un cero. Desde cuatro partidas por sorteo moví después las direcciones libres del vacío para acercar las fuerzas. Son números ajustados.

| los 12 puntos finales | número | fallo de las fuerzas |
|---|---:|---:|
| todos | 12 | 2,55 a 5,31 |
| con el protón por encima de los límites | 5 | 4,61 a 5,31 |

El de 2,55 deja pares d a 10⁻¹⁰ M_s, y su protón viviría 25 a 30 órdenes de magnitud menos de lo permitido. No sirve.

**El punto seguido** (sorteo 3, partida 2; el de menor fallo de los cinco con protón seguro):

| cantidad | grado 7 | grado 8 | grado 9 |
|---|---:|---:|---:|
| V, en precisión alta | 2·10⁻¹³⁷ | 1·10⁻¹³⁴ | 2·10⁻¹³⁹ |
| vev mayor | 0,33 | 0,33 | 0,30 |
| x | 7,7 | 7,7 | 7,7 |
| m_S propia, c = 1 | 4,6·10⁴ GeV | 4,3·10⁴ GeV | 4,2·10⁴ GeV |
| fallo de las fuerzas | 4,61 | 4,68 | 4,65 |
| vida del protón / límite | 2 | 60 | 1200 |

- **Banda.** Con c de 0,01 a 10, m_S va de 1,5·10⁴ a 7,6·10⁴ GeV y el fallo de 5,1 a 4,4. Con W₀ a mano llega a 9,5·10⁵ GeV y el fallo baja a 3,3.
- **Elegir m_S no lo arregla.** Entre los valores probados, el menor fallo es 2,0, con 10⁹ GeV. En este punto las masas extra tampoco cierran.
- **El vacío es estable al añadir grados, pero la serie no cae.** Las contribuciones de grado 3 a 9 son 1,5; 0,03; 0,33; 1,4; 0,53; 0,52; 1,1. Entre grados, algún vev cambia hasta 2,15 veces. Falta control.
- **Direcciones planas.** Quedan 18 reales, el doble del margen 9, como predicen los enteros.
- **Higgs.** Con esa m_S, su masa pide tan β entre 3,3 y 6,0, y entonces y_b/y_t de 0,05 a 0,1. El punto tiene de 2,8 a 3,5, y su Yukawa mayor de tipo up es 0,07 a 0,09 en lugar de unos 0,36. **Falla**, igual que en los otros once.

**M15.** Los enteros también lo permiten, pero en 20 partidas con vevs de hasta 0,45 no hubo ceros. Con 0,6 aparecen unos pocos, pegados a la cota y sin control de la serie. Es una búsqueda local, no una prueba de que no existan.

## 5. El dilatón

Todos los vevs tienen clase 0 y W tiene clase t. Por tanto **W = 0 exactamente en esos vacíos, a todo orden perturbativo**. Consecuencias:

1. No hay W₀ con el que equilibrar el condensado; el W₀ a mano de R8750 está prohibido con estos vevs.
2. Un solo condensado empuja el acoplo hacia cero.
3. Un segundo grupo de nivel 1 no ayuda si es SU(2), SU(3) o SU(4): su C_eff mínimo también es 2, así que lleva el mismo exponente. Además, en 1AC4FB002B50 no queda otro grupo oculto sin romper.

Haría falta una de estas cosas: un SU(5) con C_eff = 5, un grupo de nivel 2 con otro cociente C_eff/k, una estabilización por K, o romper la Z₃. No he resuelto ninguna.

## 6. Qué es elegido, ajustado, reproducido y predicho

| tipo | qué |
|---|---|
| **elegido** | el contenido, el conjunto de vevs, la clase 0, m = c·m_S, m_S igual a la masa del gravitino, el umbral de las parejas |
| **sorteado** | fases de los cúbicos y todos los coeficientes de grado 4 o más |
| **ajustado** | las direcciones libres de cada vacío, para acercar las fuerzas; en una parte de los ajustes, también el protón y los Yukawas |
| **compatible, no predicho** | tres familias de rango completo; protón por encima de los límites en 5 de 12 puntos |
| **no reproducido** | las tres fuerzas; tan β y y_b/y_t |
| **predicho** | dentro de estos supuestos, que nunca se vacía el SU(3) oculto de nivel 1 si solo la Q es ligera |

La coincidencia de escalas era una pista, no una prueba, y ya se había publicado sin cuerdas en 1206.2655 y 1312.6695. Los abrió la tarea high-scale; yo no los he vuelto a abrir. No afirmo novedad.

## 7. Límites

- Solo los caracteres guardados que dejan ligera una pareja Q, con un máximo de dos parejas dejadas a K en la selección. No es un barrido de todas las simetrías.
- La masa de cada pareja en los puntos se calcula con términos de hasta cinco vevs. Las fuerzas del punto van a un lazo.
- La fórmula del condensado es de teoría de campos, y la uso fuera de su terreno seguro cuando ⟨T T̄⟩ supera M_s.
- Búsqueda local y acotada: que no aparezca un punto mejor no prueba que no exista.
- Un solo autor, sin revisión independiente.

**Test dirigido.** [`hidden_su3_test.py`](../scripts/hidden_su3_test.py), con archivos del repositorio: regla de anomalías, conjuntos de M15 y 1AC4FB002B50 rehechos, certificado de D5399B351EE1 en fracciones, el cero de grado 7 con sus 32 ecuaciones y la fórmula del condensado. **Pasa entero (4 de 4).** No ejecuté otros tests.

# Registro propuesto

| ID | título propuesto | estado |
|---|---|---|
| R8780 | With one light Q pair the Z3 anomaly forces C_eff = 2 mod 3 on every level-one hidden group, so a hidden SU(3) keeps at least one triplet pair without mass from W | symbolic |
| R8781 | The anomaly rule holds in all 14997 colour-weak and 8008 applicable hidden-colour checks on 52 contents | numerical |
| R8782 | In the ten class-zero sets, a vev that gives mass to the last hidden triplet pair also allows mu, the Q mass, udd and QdL | symbolic |
| R8783 | D5399B351EE1 has no D-flat vacuum on class-zero singlets of the hidden SU(3) for the stored characters (exact certificate) | symbolic |
| R8784 | The SU(3) of 16379E18B17C and 3992656066ED carries hypercharge and up quarks; it is not hidden (corrects R8750) | symbolic |
| R8785 | 1AC4FB002B50 and M15 admit SU(3)-neutral sets with D = 0, margin +9, rank-three families and only the forced triplet pair light | symbolic |
| R8786 | With the forced triplet pair the condensate scale falls as exp(-pi x), to 1e4-1e7 GeV on the line of the forces | heuristic |
| R8787 | With c of order one and no constant in W, the triplet condensate reaches the string scale and breaks the hidden SU(3) to SU(2) | heuristic |
| R8788 | 1AC4FB002B50 has zeros of all 32 F equations with D = 0, followed from degree 7 to 9 with drawn higher coefficients | numerical |
| R8789 | At the followed zero the superpartner scale from its own hidden group misses the forces by 4.6 to 4.7 at c = 1 and does not give the Yukawa ratio asked by the Higgs mass | heuristic |
| R8790 | In 20 bounded local starts M15 gives no SU(3)-neutral zero with vevs up to 0.45 | numerical |
| R8791 | On class-zero vevs W vanishes at every perturbative degree, and one condensate leaves the dilaton without a minimum | heuristic |

R8792 a R8799 quedan libres. **R8750** debe corregirse en dos puntos: sale 16379E18B17C, y no se puede suponer que toda la materia del SU(3) oculto pese ni que haya un W₀ constante.

# Siguiente paso exacto

Buscar en los contenidos guardados con archivo de cargas un **segundo grupo oculto con otro C_eff/k** (SU(5) de nivel 1 o un grupo de nivel 2), con los mismos vevs de clase 0. Es una cuenta de enteros. Si no hay ninguno, la carrera de dos condensados queda excluida en esa lista y solo queda K. No recomiendo más sorteos en 1AC4FB002B50 antes de esa cuenta.

**Línea para el mapa:** SU(3) oculto → la Z₃ que deja ligera la Q deja también una pareja T T̄ → m_S baja a 10⁴–10⁷ GeV → la coincidencia en 10⁹ GeV no se sostiene; el dilatón sigue libre.
