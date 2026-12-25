# Contenido 28: ¿Higgs ligero a todo orden y las tres familias con masa?

Tarea `a2cubed-28-cone`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Parte de `z3xz6-2790` @ 467fa478, `model/opus-5.5-high` @ e2ed46ac y `a2cubed-28` @ 4ccab8b5 (solo lectura).

IDs propuestos: R7020 a R7025. Programa: `scripts/a2cubed_28_cone.py`. Datos: `data/a2cubed_28_cone.json`.

Palabras. «Vev» es el valor de un campo neutro en el vacío. «Orden k» es un término hecho con k vevs. μ es la masa que junta H_u con H_d; H_u es siempre el del acoplo cúbico del top.
«Protegido» quiere decir que un vector de cargas prohíbe μ con cualquier número de vevs.

# Veredicto

| pregunta | respuesta | estado |
|---|---|---|
| ¿H_u protegido a todo orden, con todos los pares pesados y Yukawas de rango 3? | **No** | *numerical* |
| ¿Lo mismo si el H_u ligero es una mezcla de varios? | **Abierto**: no encontrado, siempre falta algo | *numerical*, búsqueda |
| ¿H_u suficientemente protegido (μ ≤ 10¹² GeV) y rango 3, con D = 0? | **Sí** | *numerical* |
| ¿Y además con F = 0? | **Sí**, en el vacío ya resuelto por `a2cubed-28`: μ ≈ 1,6·10¹⁰ GeV | *numerical*; F solo hasta grado 6; el tamaño, *heuristic* |

El 28 **no muere** según los criterios de abajo, porque queda un μ aceptable. Pero pierde la protección a todo orden por cargas: μ es pequeño porque entra tarde, no porque esté prohibido.

# 1. Protección a todo orden

**No hay ningún conjunto de vevs, tenga los términos que tenga, con estas cosas a la vez** (*numerical*, propuesta R7020):

* un vector de cargas que prohíbe μ del H_u del top a todo orden;
* up de rango 3 y down de rango 3;
* los nueve pares d y los cuatro pares extra de Higgs con masa;
* D = 0.

No hacen falta ni los leptones ni los pares e.

**Cómo se demuestra.** Hay 30 casos: 6 maneras de emparejar Q con u, por 5 columnas del H_d ligero. En cada uno, un programa entero busca los vevs y el vector de cargas.
Un término cuenta como posible si las cargas lo permiten a algún orden, que es lo más generoso. Los 30 casos terminan en «imposible», en unos 4 minutos.
Solo cuesta trabajo un emparejamiento: (68,180), (100,76), (136,190). Los otros cinco caen en segundos.

**Por qué me lo creo.**
* Se repite con otra semilla y con el margen numérico diez veces menor.
* El mismo programa **acepta** los conjuntos conocidos cuando se le pide el rango de up que de verdad tienen: 2 en `parity_light_higgs_31` y 1 en otro mío.
* Por separado, el recocido encontró siempre un mínimo de **dos** cosas que faltan, nunca una ni cero.

**Qué le falta.** Es aritmética en coma flotante de HiGHS. **No tengo el certificado exacto en fracciones** que pedían mis criterios, así que se queda en *numerical*.
El programa supone además que el vector se puede normalizar con |y| ≤ 1 y y·(H_u + L) ≥ 10⁻⁴.

**Con pocos vevs basta con menos.** Con todos los términos a 6 vevs o menos, y D = 0 y los pares extra de Higgs como siempre (*numerical*, R7021):

| se pide además de protección y up de rango 3 | hasta 6 vevs | a cualquier orden |
|---|---|---|
| nada más | posible | posible |
| los nueve pares d | imposible | abierto por separado |
| down de rango 3 | imposible | abierto por separado |
| las dos cosas | imposible | **imposible** |

**Qué familia se queda sin masa** (R7022). En `parity_light_higgs_31` up y down tienen rango 2 a cualquier orden: **un quark up y uno down no tienen masa nunca**. Leptones, 3.
Otros conjuntos protegidos cambian el fallo de sitio: up de rango 1 y todo lo demás permitido por cargas, o up de rango 2 y un par d sin masa.

**Lo que este «no» no cubre: los huecos.** Mi exclusión usa solo vectores de cargas. Puede ocurrir que ningún vector prohíba μ y que, aun así, ningún producto de vevs llegue nunca a su carga: por la red de cargas, por el momento H o por los sectores.
**No he descartado esa protección.** En los dos conjuntos de la sección 2 no se da: μ aparece a 8 vevs.

**H_u mezcla** (R7023). Si el H_u ligero mezcla los cinco H, protegerlo exige un bloque de ceros en la matriz de Higgs. Hay 126 bloques. Los recorrí todos con recocido, 14 s por bloque, y más tiempo en cinco de los mejores.
Lo mejor es **una** sola cosa que falta: una pareja de dobletes sin masa, o un quark up. Nunca cero. Es una búsqueda, no una prueba, y no calculé cuánto pesa el H_u del top en la mezcla: **abierto**.

# 2. ¿Cuánto se puede retrasar μ?

Cambio la pregunta: μ puede aparecer, pero tarde. Todo lo demás se exige: los 25 pares con masa, rango 3 en up, down y leptones, D = 0 y un miembro por doblete oculto.

| todo lo demás a | μ ausente hasta | ¿con ecuaciones F? | resultado |
|---|---|---|---|
| ≤ 5 vevs | 7 | no | **posible**: 30 vevs, μ entra a 8 |
| ≤ 6 vevs | 7 | no | **posible**: 33 vevs, μ entra a 8 |
| ≤ 5 vevs | 8 | no | abierto (500 s) |
| ≤ 6 vevs | 8 | no | abierto (cortado a los 40 min) |
| ≤ 5 vevs | 6 | sí, hasta 5 vevs | **imposible** (350 s) |
| ≤ 6 vevs | 7 | sí, hasta 5 vevs | abierto (40 min) |

«Con ecuaciones F» pide algo necesario pero no suficiente: ninguna ecuación F puede tener un solo producto de 5 vevs o menos, porque nada lo cancelaría.

**Mis dos conjuntos no son vacíos.** Tienen dos o tres términos del superpotencial hechos solo de tres vevs, y ecuaciones F con un único término. Sirven para saber qué permiten las masas y μ, no para usarlos. A `parity_light_higgs_31` le pasa lo mismo.
**El que sí cumple F, hasta grado 6, es `vacuum_degree6_24of25`** (`a2cubed-28` @ 21927a2b). Mis órdenes para él: up de rango 3 a 6 vevs, down a 7, leptones a 6, todos los pares a 7, y μ entra **a 7 vevs**. Es el que recomiendo.

**Tamaño de μ, con la unidad corregida** (R7024). Escala 1/√α′ = 1,22·10¹⁸ GeV · g_st, que da 1,36·10¹⁸ GeV con 1/α_st = 10. Coeficientes 1 (*heuristic*).

| μ entra a | v = 0,1 | v = 0,2 | v = 0,3 | μ ≤ 10¹² GeV si |
|---|---|---|---|---|
| 7 vevs (vacío con F) | 1,4·10¹¹ | 1,7·10¹³ | 3,0·10¹⁴ | v ≤ 0,13 |
| 8 vevs (solo D) | 1,4·10¹⁰ | 3,5·10¹² | 8,9·10¹³ | v ≤ 0,17 |

**El criterio cambió de unidad.** Escribí M_s = 5·10¹⁷ GeV. `local-units-rerun` (R6960–R6963) mostró que los vevs se miden en 1/√α′ y no en esa escala. El umbral, 10¹² GeV, es el mismo.
Los tamaños suben por 2,7. La respuesta no cambia, porque el criterio pide que valga para algún v entre 0,1 y 0,3, y vale en v = 0,1 con las dos unidades.

**En el vacío resuelto.** `a2cubed-28` resolvió F = D = 0 con números y dio μ = 6·10⁹ GeV de mediana, entre 10⁹ y 6·10¹⁰, con la unidad vieja (dato suyo, no lo he repetido).
Pasado a la unidad nueva con el mismo factor 2,7: **1,6·10¹⁰ GeV, entre 3·10⁹ y 1,6·10¹¹**. Pasa el umbral.
Equivale a un tamaño común v ≈ 0,07, aunque el vev mayor de esos sorteos va de 0,26 a 0,63: los vevs que entran en μ son los pequeños. Con todos a 0,3, μ no pasaría.

# 3. Cruce con otras tareas

* **`a2cubed-28-joint` @ 0c5ad748.** Su límite (Yukawas a ≤ 4 vevs, pares a ≤ 5, μ ausente hasta 7, F hasta 5) es compatible con el mío. El mío pide menos en Yukawas y en μ (≤ 5 vevs y ausente hasta 6), pero exige además sextete y triplete a ≤ 5 y vevs de |v|² ≥ 0,02 en la unidad del programa. No es una repetición.
* **Regla de profundidades de `mu-nogo`.** Mis dos conjuntos protegidos la cumplen como igualdad entera exacta, **con un término más, −6·p_S, del par de sextetes** (p_S es la profundidad de su masa). Su lista no lo trae y en el 28 hace falta (R7025, *symbolic*: es una identidad entre cargas, vale para todo vector).
  La regla no explica mi exclusión, que es más fuerte: usa también la matriz up y qué campos pueden tener vev.
* **Puntos 3 y 4** de los criterios (identidad del 2790 y otros contenidos): retirados por el coordinador, los hace `mu-nogo`. No los calculé. Solo digo que `parity_light_higgs_31` da masa a los nueve pares d con H_u protegido, así que en el 28 no hay una identidad que lo prohíba.

# Límites

* Coeficientes genéricos: un rango es el máximo posible, no un valor medido. No doy masas de quarks.
* Todo dentro de la paridad de materia de `a2cubed-28`. Sin ella no he mirado nada.
* F no entra en la sección 1 (el «no» sale sin usarla) y entra a medias en la 2. Protón y fuerzas, sin mirar.
* D = 0 está comprobado con programación lineal, no en fracciones.
* Lo cortado por tiempo es «abierto», no «imposible».

# Títulos propuestos para el registro

* R7020 (numerical): Content 28: no D-flat vacuum has the cubic top's H_u protected by charges at all orders together with rank-3 up and down matrices and all nine d pairs massive.
* R7021 (numerical): Content 28: with terms of at most six vevs, a protected top H_u and a rank-3 up matrix exclude both nine heavy d pairs and a rank-3 down matrix.
* R7022 (numerical): Content 28: parity_light_higgs_31 has up and down matrices of rank two at every order.
* R7023 (numerical): Content 28: annealing over all 126 zero blocks finds no protected mixed H_u with all masses; the best sets miss one.
* R7024 (numerical, sizes heuristic): Content 28: D-flat sets with all 25 pairs and rank-3 Yukawas at five vevs have the mu term first at eight; they are not F-flat.
* R7025 (symbolic): Content 28: the depth rule for mu needs the sextet term -6 p_S and then holds as an integer identity.

# Siguiente paso exacto

Seguir resolviendo F en `vacuum_degree6_24of25` con los términos de grado 7 y 8, y ver si μ sigue por debajo de 10¹² GeV y si el H_u ligero sigue siendo el del top (`a2cubed-28-joint` ve que en sus conjuntos deja de serlo).
Después, el certificado exacto de la sección 1: ramificar a mano los cinco casos difíciles y cerrar cada hoja con una cota en fracciones.

---

# Criterios, escritos antes de calcular

A = conjunto de campos neutros con vev, todos pares bajo la paridad de materia de `a2cubed-28`. «Orden k» = k vevs. H = el H_u del único acoplo cúbico Q u H_u (id 73).
y = vector de cargas con y·q ≥ 0 en todo A. Un término X · (vevs) solo puede existir si y·q(X) ≤ 0; está prohibido a todo orden si y·q(X) > 0.

**0. Control.** 263 componentes sin diferencia con la exportación; un solo Q u H_u cúbico; el vector guardado con `parity_light_higgs_31` tiene que cumplir y·q ≥ 0 en sus 31 vevs e y·(H + L) > 0 en los doce L.

**1. ¿Son compatibles?** Se piden a la vez:
* *Protección:* y·(H + L) > 0 para todo L par. Los L impares ya los prohíbe la paridad.
* *(a)* emparejamiento completo de los 9 d, los 8 L restantes y los 7 e. Sextete y triplete débil: se dice si pueden pesar; no se exige.
* *(b)* rango 3 en up, down y leptones de las familias ligeras, contando la mezcla con los pares pesados impares y usando solo los H_d que el Higgs ligero puede contener.
* *(c)* D = 0 exacto con Fayet–Iliopoulos, rango de cargas 11 (solo queda el Modelo Estándar) y como mucho una componente de cada doblete oculto.

*Sí:* un conjunto explícito, con D = 0 en fracciones, y entero, y los rangos comprobados con las reglas completas hasta un orden que se dice. Que las cargas lo permitan sin ese conjunto se llama «no excluido».
*No:* el programa entero termina en «imposible» **y** hay certificado exacto en fracciones que cubre todos los emparejamientos. Sin el certificado se queda en numerical. Lo cortado por tiempo es «abierto».
Para `parity_light_higgs_31`: rango de cada matriz a todo orden, con cota superior por cargas y valor alcanzado con las reglas completas.

**2. Si (b) y protección chocan:** qué matriz y qué familia; el orden k más alto al que se puede retrasar el μ con (a), (b) y (c), y su tamaño M_s v^k con M_s = 5·10¹⁷ GeV y v = 0,1, 0,2 y 0,3. *Aceptable* si μ ≤ 10¹² GeV para algún v entre 0,1 y 0,3.
H_u mezcla: lo mismo con un bloque de ceros de u filas y 6 − u columnas en la matriz 5 × 5 de H_u L pares, con H entre las filas. Se da el peso de H en el Higgs ligero.

**3. Identidad del 2790.** ¿Hay Σ aᵢ (d̄ᵢ + dᵢ) = Σ cⱼ (H + Lⱼ), a, c ≥ 0, para todos los emparejamientos de los nueve d? Si no para todos, para cuántos pares sueltos.

**4. Los otros contenidos** con top cúbico de rango uno, menos el 5: la misma prueba 1 solo con cargas, sin paridad y con todos los neutros. *Descartado* solo si es imposible con el programa terminado. Se para si pasa de unos minutos por contenido.

**Muerte del 28:** 1 y 2 imposibles, también con mezcla y sin μ aceptable.

IDs reservados: R7020 a R7029.
