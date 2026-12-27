# μ = 0 por simetría, todo lo extra con masa, rangos 3, 3, 3 y F = D = 0: ¿caben a la vez en la clase A₂³?

Tarea `protected-f`, `opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. Rama `opus-5.5-high/protected-f`. IDs propuestos R8110 a R8119 (solo propuestas). Sin PR. Un autor.
Partida: 65 contenidos con conjunto completo de `local-mu-nogo`. M1 (551D40AD725A) y M4 (C14C91A0588D) quedan fuera: los hace `m1-m4-lists`.
Código: `scripts/protected_f*.py`. Datos: `data/protected_f.json`. Prueba dirigida: `scripts/protected_f_test.py` (PASA).

## Resultado

**1. No he encontrado ningún contenido que cumpla las cuatro cosas. Tampoco he probado que sea imposible.** *Numerical, búsqueda no exhaustiva.*

**2. El más cercano es el contenido 52. Falla en dos pares.** Tiene un conjunto de 52 vevs con H_u 23.0 (top cúbico) y H_d 17.0 en el que:

| condición | estado en ese conjunto |
|---|---|
| (a) μ = 0 a todo orden | sí, por cargas, con todos los L y no solo con el H_d elegido |
| (b) todos los pares extra con masa | **no**: queda sin masa **un par e y un par L–H_u**; los demás la tienen |
| (c) rangos 3, 3, 3 | sí; top cúbico |
| (d) F = D = 0 | **sí desde grado 6**, con 2 direcciones planas complejas. Rompe los 7 U(1); el contenido no tiene grupo oculto no abeliano, así que queda solo el Modelo Estándar |

Hay un **cero explícito** a grado 6: V = 4,5·10⁻¹⁴³ con 80 cifras. Es para **un sorteo** de los coeficientes, no para los de la cuerda. Demuestra que el sistema tiene solución, no es un vacío certificado de la cuerda.

**3. Si se exigen (a), (b) y (c) completas, a F = 0 le faltan al menos 3 condiciones en lo mejor que he encontrado.** Antes faltaban entre 6 y 56 con todos los vevs encendidos. Buscar con la cuenta de F dentro ayuda mucho, pero no llega a cero. La tabla está en la sección 3.

**4. Dos errores de cuenta, corregidos aquí. Uno afecta a un resultado ya registrado.**
* **Pares comidos (código anterior, `zero_scan.py` y `mu_nogo_certificates.py`).** Un vector roto R y su conjugado se comen entre los dos **un** par; esos programas restaban dos. De los 33 contenidos afectados entre los 65, 30 siguen completos con la cuenta buena. **52, 64 y 77 dejan de estarlo** con su conjunto guardado: al 52 y al 64 les falta una masa L–H_u y al 77 un rango de los leptones cargados. Los 65 de R7893 pasan a ser **62**; R7370 hay que releerlo igual.
* **Direcciones gauge (código mío de esta tarea).** Contaba solo los generadores ocultos que conservan el conjunto. Hay que contar todas las direcciones de la órbita oculta que caen dentro. Con la cuenta vieja el contenido 9DAE2598541C parecía cumplirlo todo con margen +3; la prueba de rango dio 4 condiciones sin resolver y con la cuenta buena el margen es −3.

## 1. Qué se cuenta

Para un conjunto S de vevs, a grado arbitrario y con coeficientes generales:

margen = (vevs de S) − (direcciones gauge dentro de S) − (condiciones F) + (identidades gauge entre ellas)

* Una condición F_i existe si algún producto de vevs de S cierra las cargas del campo i, con la torsión y la regla m_i ≥ 0. Se decide con enteros.
* Margen ≥ 0 es **necesario, no suficiente**. También hace falta que ninguna condición dependa de un solo producto (no se podría anular) y que pase la prueba de rango.
* La búsqueda camina sobre S y recalcula en cada paso μ, D = 0 (parte de Cartan), masas, rangos y margen.
* **Prueba de rango:** un coeficiente libre por invariante oculto; se comprueba que la variación de F al mover los vevs cubre la variación al mover los coeficientes. Si la cubre, F = 0 tiene solución para un conjunto abierto de coeficientes.

## 2. El contenido 52

78 en la lista de `a2cubed`; 98 campos neutros, 7 U(1) y ningún grupo oculto no abeliano. Los pares extra tienen todos cargas del Modelo Estándar.

**Prueba de rango del conjunto de 52 vevs** (43 condiciones, 7 direcciones gauge, margen +2):

| grado de W | condiciones F que faltan | direcciones planas | rango que falta en E |
|---|---|---|---|
| 5 | 1 | – | 2 |
| **6** | **0** | 2 | 2 |
| 7 | 0 | 2 | 1 |
| 8 | 0 | 2 | 1 |

Al par L–H_u le falta la masa a los grados 7 y 8 comprobados y también en la cuenta a todo orden. Al par e, igual.

**El cero explícito** (semilla 1; tamaño de los coeficientes 2,235^(k−3) a grado k, fases al azar):

* 7 de 8 arranques llegan a cero. V = 4,5·10⁻¹⁴³.
* Vevs entre 3,9·10⁻⁴ y 0,55, mediana 0,044, en unidades de la cuerda.
* Rango 93 de 104 incógnitas reales. Las 11 que sobran son 7 fases gauge y 4 direcciones planas reales.
* Valores propios más pequeños de las masas que existen a grado 6: d 0,036, L 0,033, u 0,086, e 0,064. Up 3,98 el mayor.
* **Elegido:** contenido, S, H_u, H_d y los coeficientes. **Reproducido:** nada numérico del mundo real; solo existencia y rangos.

**Protón.** No hay paridad de materia. Con estos vevs están permitidos los operadores peligrosos de dimensión 4, contando todas las componentes, también las pesadas:

| operador | combinaciones permitidas hasta 6 vevs (3 en los de dimensión 5) | la más baja |
|---|---|---|
| u d d | 278 de 455 | 1 vev |
| Q d L | 424 de 546 | cúbico |
| L L e | 429 de 945 | cúbico |
| Q Q Q L | 71 de 140 | 1 vev |
| u u d e | 365 de 1755 | 1 vev |
| L H_u | 0, a todo orden | – |

No he calculado la vida del protón ni he proyectado a los tres quarks y leptones ligeros. Además `a2cubed-filters` ya daba que las fuerzas del 52 no encajan con el filtro rápido.

**Otros conjuntos del 52.** Dos tienen el par e completo, con margen 0, pero les falta la masa L–H_u y una condición F depende de un solo producto: 106.0 = 44.0·123.0·147.0 en uno (49 vevs, H_d 26.0). La prueba de rango hasta grado 9 confirma que esa condición no se resuelve.

## 3. El mejor margen de cada contenido con (a), (b) y (c) completas

Son cotas inferiores de lo que se puede conseguir: caminatas cortas, de 10 segundos a unos minutos por contenido (C4FEBEC13A70 y ADE85C047396 llegaron a −21 y −10 en una pasada anterior cuyos conjuntos no están en los datos). «Un solo producto»: condiciones que no se pueden anular aunque la cuenta salga.

| contenido | H_u / H_d | vevs | condiciones F | margen | de un solo producto |
|---|---|---|---|---|---|
| 4BD66A524590 | 54.0 / 133.0 | 49 | 49 | **−3** | 0 |
| 9DAE2598541C | 58.0 / 19.0 | 86 | 89 | **−3** | 0 |
| 5AFAC9B1DAB2 | 34.0 / 35.0 | 62 | 62 | **−4** | 0 |
| B8CDD4279DA2 | 29.0 / 97.0 | 88 | 89 | **−5** | 0 |
| 07470AADEA6B | 18.1 / 0.0 | 51 | 55 | **−5** | 0 |
| A3A0047BA838 | 77.1 / 36.0 | 77 | 83 | **−5** | 0 |
| 01C01F2198B8 | 15.1 / 4.0 | 56 | 60 | **−6** | 0 |
| 022BEBAAA3B9 | 8.0 / 19.0 | 56 | 60 | **−6** | 0 |
| DA77FD62786F | 22.0 / 30.0 | 68 | 74 | **−6** | 0 |

Margen mejor que −7 pero con condiciones de un solo producto, así que tampoco sirven: D6119D648693 (+1, con 6), 2A7FED02C057 (−2, con 5), 12 (−4, con 4), 2AD64AE1B09D (−1, con 6), 68A6F7787814 (−6, con 7).

Los otros 47 van de −7 a −49. Están en los datos. Son 61 contenidos en total; 52, 64 y 77 no tienen ahora ningún conjunto completo, y M4 no se ha mirado aquí.

**9DAE2598541C** (lista `wide2`, SU(2)³ × SU(4) oculto) sirve de ejemplo de por qué la prueba de rango es obligatoria. Con la cuenta vieja: 85 vevs, margen +3, todas las masas y rangos 3, 3, 3. La prueba de rango:

| grado | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|
| condiciones sin resolver (conjunto de 86 vevs) | 29 | 29 | 17 | 9 | 4 | 4 |

Los campos de carga cero fijan 28 direcciones y dejan sin romper SU(2) × U(1). Los siguientes tienen 37 incógnitas, menos 4 de gauge, para 37 condiciones: faltan 4. D = 0 con **todos** los generadores ocultos sí tiene solución en ese conjunto (en los puntos probados, tras rotar). El fallo es solo F.

## 4. Por qué sale negativo

* **Lo que sí se deduce** (*symbolic*, con las hipótesis de la identidad de la suma neutra): si una sola carga protege a H_u frente a todos los L, la suma de esa carga sobre los campos neutros es negativa. Los vevs han de tener carga ≥ 0 y las condiciones F caen en los campos de carga ≤ 0. La identidad empuja, por tanto, a tener más condiciones que vevs.
* **Lo que no se deduce:** la identidad pesa por la carga, no cuenta campos. No prohíbe un margen positivo; el 52 lo tiene (+2) cuando se perdonan dos masas. **No hay demostración de imposibilidad.**
* **Un atajo que tampoco funcionó:** una simetría R de orden 3, con W = 0 idénticamente, más una sola carga protectora y rangos completos. El programa entero lo da imposible en todas las clases preguntadas de los contenidos 52, 77, 0 y 30 programas de M2. Es solo para una carga protectora y un corte numérico de 0,02.

## 5. Límites

* Caminatas: que no aparezca un conjunto no prueba que no exista. Los contenidos de grupo oculto grande se han mirado poco.
* D = 0 se exige en la búsqueda solo para la parte de Cartan. En el 52 eso es todo.
* Los coeficientes son sorteados, uno por invariante. No se han usado los calculados de la cuerda.
* El signo de intercambio de dobletes débiles en un mismo multiplete oculto no está tratado en `protected_f_rank.py`. No afecta al 52, que no tiene grupo oculto.
* La cuenta «a todo orden» del margen es de cargas; la prueba de rango llega a grado 8 o 9.
* Los datos de rango guardados del 52 en los campos `short` usan la cuenta vieja de pares comidos: hay que añadir una masa L–H_u. Lo dice una nota en el archivo.

## 6. Títulos propuestos

* **R8110** (numerical): *Content 52 has a set of 52 vevs with the top H_u free of mu at every order, Yukawa ranks 3, 3, 3 and F = 0 solvable from degree 6 with two flat directions, but one e pair and one L-H_u pair stay massless*
* **R8111** (numerical, one draw of the coefficients): *Explicit zero of F and D on that set at degree 6, V = 4.5e-143, only the Standard Model left; not a certified string vacuum*
* **R8112** (numerical, walks): *In the A2^3 contents searched, every set found with mu forbidden, all pairs massive and ranks 3, 3, 3 has at least 3 F conditions too many or conditions fed by a single product*
* **R8113** (symbolic, checked by charges in 52): *A broken vector R and its conjugate eat one pair, not two; three of the 65 complete sets of R7893 (contents 52, 64, 77) lose one rank*
* **R8114** (numerical): *Gauge directions inside a set of vevs must be counted at a general point of the hidden orbit; counting only generators that keep the set overstates the margin of 9DAE2598541C by 5 or 6*
* **R8115** (symbolic): *If one covector forbids H_u L for every L, its sum over the neutral fields is negative; this disfavours F = 0 but does not forbid it*
* R8116 a R8119 quedan libres.

## 7. Siguiente paso exacto

1. Corregir `eaten` en `zero_scan.py` y la línea `lost` de `mu_nogo_certificates.py` (restar uno por cada pareja R, R conjugado) y releer los 72 conjuntos de R7370.
2. Contenido 52: buscar con la cuenta de F dentro y las dos masas que faltan como única condición nueva. Punto de partida: los tres conjuntos guardados. Un programa entero (`protected_f_program.py`) no decidió en 45 segundos por pareja; hace falta más tiempo por pareja.
3. Repetir la caminata, más larga y ya con la cuenta buena, en 9DAE2598541C, 4BD66A524590 y 5AFAC9B1DAB2.
