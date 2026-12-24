# Contenido 28: ¿puede una simetría R dar el vacío y el Higgs ligero?

Tarea `a2cubed-28-rsym`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Parte de `a2cubed-28` @ 0de24d98, `a2cubed-28-challenge` @ a5ea5d0a y `z3xz6-yukawas` @ f427b939.

## Resultado

**No hay candidato que pase los cuatro criterios.** Las R exactas quedan descartadas y las R de un solo lado dan vacíos con pares sin masa.
**Lo más útil salió de paso, sin ninguna R:** un conjunto de 20 vevs, `S20`, donde QQQL baja a entre 3·10⁻⁴ y 3·10⁻³ en 1/M_s. Al protón le bastarían por ese lado supercompañeras de 5·10⁷ a 4·10⁸ GeV, frente a unos 10¹² GeV en el vacío de `a2cubed-28`.

1. **R exacta y paridad de materia: imposible.** Se han recorrido las 354 294 simetrías R de orden 3 y ninguna deja a la vez masas para los pares d, e y L y matrices up, down y leptones de rango 3. Eso basta para cualquier orden (sección 1). *Numerical, recorrido completo.*
2. **R exacta sin la paridad, con los 99 campos: tampoco sirve.** Hay 18 con D = 0, rango (3, 3, 3), μ prohibido y top cúbico. Todas permiten la desintegración rápida del protón (dimensión 4) con cualquier elección de los Higgs. *Numerical, recorrido completo del orden 3; aquí los órdenes mayores no se siguen de él.*
3. **Hay otra clase de protección, las R de un solo lado,** que vale a todo orden sin que los vevs la conserven. *Symbolic, salvo una regla que no cubre.*
4. **Con ella hay vacíos supersimétricos resueltos en números.** En `W16` la superpotencial de los vevs es cero a todo orden y no aparece ninguna ecuación F hasta 10 vevs; el Higgs ligero es el del top. Pero deja sin masa 3 pares d, 1 e y 4 L o Higgs, y el quark up. *Numerical.*
5. **El conjunto `parity_light_higgs_31` no se puede reparar** conservando su protección: con F = 0 se quedan en 14 de 24 los pares con masa. *Numerical, óptimo probado.*
6. **`S20`: D = 0 resuelto y ninguna ecuación F hasta 6 vevs.** Pesan 8 de los 9 pares d y los 7 e, y siguen ligeros el sextete, el triplete débil y el Higgs del top. Falla más arriba: hay una ecuación F de un solo término con 7 vevs y cuatro con 8 o 9. *Numerical.*
7. **Con esas dos condiciones, 15 filas d y e es el máximo** sobre los 67 campos, y 14 si una R de un solo lado hace W = 0 a todo orden (sección 5). *Numerical, óptimo probado.*

**Lo abierto:** si alguna R de un solo lado admite los 9 pares d y los 7 e con F = 0. El programa entero con los 67 campos no terminó.

## 1. R exactas

Las simetrías de los operadores forman U(1)¹¹ × Z₃ y W solo lleva carga bajo el Z₃. Por eso toda R exacta que sobrevive a un vacío de rango 11 tiene orden 3ᵃ·m.
Si a = 1, contiene una R de orden 3. Si a > 1, contiene una simetría ordinaria de orden 3. Pedir masas solo se vuelve más difícil al añadir simetrías, así que basta con recorrer el orden 3. *Symbolic, dado el grupo.*

| filtro, 67 campos pares | R de orden 3 | ordinarias de orden 3 |
|---|---:|---:|
| todas | 354 294 | 177 146 |
| cuentan bastantes masas | 23 458 | 13 310 |
| pares d, e y L con masa | 1 158 | 736 |
| rango de cargas 11 | 1 140 | 644 |
| D = 0 | 384 | 170 |
| rango (3, 3, 3) | **0** | **0** |

**Qué condición lo mata:** el rango de las matrices de Yukawa. Doce R se quedan a una sola masa: ocho pierden un leptón y cuatro un quark down. En las ocho siguen sin masa el sextete y el triplete débil, que es lo que piden las fuerzas. Las doce permiten QQQL. Además, los vacíos que miré con ellas dejan muchos pares sin masa hasta 7 vevs y tienen ecuaciones F de un solo término.

## 2. R de un solo lado

Cada término de W tiene siete números de osciladores h_a que son ≥ 0 en todos los campos y cuya suma debe llegar al menos a K = (1/3, 2/3, 1/3, 2/3, 1/3, 1/3, 1/3).
Sea R = g·q + c·h, con q las cargas y c ≥ 0. Todo término cumple entonces R ≥ c·K. Si los vevs tienen R ≤ 0, no pueden formar ningún término de W, tengan los que tengan.
Lo mismo sirve para μ, para cada masa y para cada operador del protón.

* W = 0 sobre un conjunto a todo orden si y solo si hay una R exacta o una de estas (lema de Farkas). *Symbolic; no cubre la regla de los momentos impares, que podría prohibir algún término más.*
* En 200 conjuntos al azar no hay contradicción: 45 tienen un término y ninguno de ellos tiene certificado. *Numerical.*
* El vector con que la tarea hermana protege el Higgs de `parity_light_higgs_31` **no es una R**: es una carga gauge ordinaria rota. Prohíbe μ, no W. En ese conjunto W tiene 5 términos hasta grado 7, tres de ellos cúbicos.
* Los dos vacíos de `a2cubed-28` (grados 6 y 7) no tienen certificado para W ni para μ. Es coherente con que fallen al subir de grado.

## 3. Vacíos resueltos

Coeficientes cúbicos exactos y los demás al azar; dos sorteos por conjunto. Masas en unidades de M_s.

| | S19 | W16 | S20 |
|---|---|---|---|
| vevs, campos libres tras D | 19, 8 | 16, 5 | 20, 9 |
| W = 0 a todo orden | sí | sí | no; ningún término hasta 7 vevs |
| μ del H_u del top | prohibido a todo orden | ausente hasta 10 vevs; prohibido a todo orden con 3 de los 5 H_d | primer término a 8 vevs |
| ecuaciones F | 3, resueltas | ninguna hasta 10 vevs | ninguna hasta 6 vevs; **cinco de un término con 7 a 9** |
| residuo relativo | F y D ~10⁻¹⁵ | D ~10⁻¹⁶ | D ~10⁻¹⁵ |
| mayor \|v\| | 0,28 y 0,32 | 0,26 | 0,29 y 0,30 |
| pares d pesados, de 9 | 7 | 6 | 8 |
| pares e pesados, de 7 | 7, varios a ~5·10⁻⁶ | 6 | 7 |
| L y Higgs extra sin masa | 4 | 4 | 5 |
| sextete, triplete débil | 0; 2·10⁻⁷ a 5·10⁻⁶ | 0; 0 | 0; 0 |
| up con el H_u del top | 0,79; 7·10⁻⁵; 0 | 0,79; 0,006; 0 | 0,79; 10⁻⁴; 0 |
| QQQL sin top, tripletes **pesados** | 7·10⁻⁴ a 0,13 | 0,9 a 7 | **3·10⁻⁴ a 3·10⁻³** |
| m_S que pide QQQL, GeV | 10⁸ a 2·10¹⁰ | 2·10¹¹ a 10¹² | **5·10⁷ a 4·10⁸** |
| uude por tripletes pesados, sin y con top | 0,02; 5 | ~0; ~0 | 0,2 a 9; 8 a 21 |
| acoplo de los tripletes **sin masa** a QQ y a QL | 0,79; 0,06–0,26 | 0,03–0,07; 0,002 | 3·10⁻⁶; 0,004 |

Los pares se cuentan con masas de hasta 8 vevs, 7 en S20. La m_S es coeficiente/(6·10⁻¹² GeV), la cota lineal de `a2cubed-28-challenge`. Los valores de QQQL y uude juntan los sorteos guardados y otros nuevos de los coeficientes.

**En S19 y W16 esa m_S no salva nada:** no cuenta los tripletes sin masa, que se acoplan a QQ y a QL. Su intercambio sería mucho mayor. *Heuristic: no está calculado.* S19, además, pasa un poco de |v| = 0,3 en uno de los dos sorteos.

**Por qué S20 es mejor.** Hasta 6 vevs, todos los QQQL y todos los QLd con tripletes pesados llevan un mismo doblete L, que es pesado. Los leptones ligeros solo entran ahí a 7 y 8 vevs, y eso es lo que da la tabla (órdenes hasta 8).
El par d sin masa casi no se acopla a QQ (3·10⁻⁶) ni a udd (10⁻¹⁴), así que por sí solo no desintegra el protón a los órdenes mirados.

**Lo que le falta a S20:**

* F = 0 solo está resuelto con los términos de W hasta grado 7. Hay que añadir vevs que equilibren cinco ecuaciones.
* uude no es pequeño. Su efecto pasa por higgsinos y Yukawas de t y τ, que lo rebajan mucho; no lo he calculado.
* El quark up no tiene masa hasta 8 vevs y el charm sale ligero (10⁻⁴).
* Quedan 5 dobletes sin masa además del Higgs, y las fuerzas fallan por 5,8.

**W y μ pequeños.** En los dos conjuntos W no aparece a ningún orden, así que no dan un W pequeño distinto de cero. El μ de S19 solo puede venir de romper la supersimetría; el de W16 podría aparecer con 11 vevs o más y con dos de los H_d.

## 4. Reparación de `parity_light_higgs_31`

Se pueden añadir seis campos conservando el certificado, solos o juntos (posiciones 4, 6, 23, 51, 56 y 62). Coincide con `local-skeptic-3`. El máximo sobre todos los subconjuntos de esos 37, cada uno optimizado por separado:

| | sin pedir F = 0 | con F = 0 |
|---|---:|---:|
| filas d, con la parte de color del sextete | 9 | **5** |
| pares e | 7 | 7 |
| pares d, e y L, de 24 | 24 | **14** |
| rango up, ≤ 4 vevs | 1 | 1 |

Hipótesis: masas con 6 vevs o menos, F hasta grado 7, y cada término de F con otro que tenga a lo sumo un vev más. Lo que falla son las ecuaciones F contra las masas de los d. El rango up ya falla sin ellas.

## 5. Cuántos pares caben

Aquí «sin F» quiere decir que ningún término de W aporta una ecuación F con 6 vevs o menos, que es más fuerte que F = 0. Masas con 6 vevs o menos, los 67 campos, programa terminado:

| condición | máximo de filas d más pares e | conjunto |
|---|---:|---|
| sin F | **16** | 9 filas d (una es el sextete) y 7 e; el Higgs del top pesa a primer orden |
| sin F y sin μ del top hasta 6 vevs | **15** | S20: 8 d y 7 e, sextete ligero |
| lo mismo y W = 0 a todo orden por una R de un solo lado | **14** | los 9 d y 5 e, sextete ligero |

La tercera fila supone además que la carga R tiene coeficientes entre −1 y 1 y un margen de 0,01. Contando también L y Higgs extra, con las condiciones de la segunda fila, el programa se cortó por tiempo: lo mejor visto es 7 d, 6 e y 6 de los 8 dobletes. *Numerical, no es un máximo.*

Las filas d son 10: los 9 pares y una parte de color del sextete. Con F = 0 por cancelación entre términos podría caber alguno más: `a2cubed-28` tiene 24 de 25 pares así, hasta grado 6.

Las búsquedas por vecindades grandes, que **no dan máximos**, llegan a:

| condición | d | e | L y Higgs extra | up, down, lepton |
|---|---:|---:|---:|---|
| R de un solo lado para W, F = 0 | 6 | 6 | 4 | 2, 3, 3 |
| sin pedir ninguna R, F = 0 | 7 | 6 | 3 | 2, 3, 3 |

Salen casi iguales, así que en esta búsqueda la R cuesta poco y F = 0 cuesta más. En los máximos probados de arriba la R cuesta una fila, de 15 a 14. Sin las ecuaciones F, una sola R para W permite que pesen los 27 pares con 35 vevs.

## 6. Fuerzas

Con un lazo y una sola masa común m_S para los estados ligeros, sextete, triplete débil y 2 o 3 pares L a 5·10⁸–2·10⁹ GeV dejan un fallo de 0,84 a 0,86 en 1/α. Sin extras el fallo es 3,48.
Un par e ligero lo empeora mucho: 2,8 en el mejor caso y normalmente más de 3,5. S19 y W16 fallan por unos 8 y S20 por 5,8. *Numerical, un lazo.*
`local-a2cubed-two-loops` corrige estos umbrales (los escalares van a m_S, no a la masa del fermión), así que la tabla solo sirve para comparar conjuntos.

## Qué se supone

* Reglas de selección, cúbicos y numeración de campos de `a2cubed-28`. Los coeficientes de orden alto no se conocen: un orden es cota inferior y un rango es máximo.
* Un solo miembro con vev en cada doblete oculto.
* F resuelta con los términos encontrados hasta el orden que se dice. En W16 y S19 pueden aparecer otras ecuaciones F más arriba: las cargas no las prohíben todas.
* No he corrido pytest, Lean ni nada en GitHub Actions.
* **El paso 1 no se ha aplicado a otros contenidos.** La prueba de cargas para los demás es el punto 4 de `a2cubed-28-cone`; la parte de R exactas sigue sin hacer.

## Correcciones durante el trabajo

* Dije en un borrador que S19 prohibía QQQL del todo. Era falso: había usado dos componentes de Q con el mismo isospín débil. Corregido y rehecho.
* Un conjunto de 20 vevs parecía resoluble y no lo era, porque la prueba contaba términos muy por encima del orden dominante. La prueba actual solo cuenta los dominantes.
* Otro conjunto con 8 pares d y 6 e no se pudo resolver (residuo 1) y no se incluye en los datos.

## Títulos propuestos para el registro

* R6760 (numerical): In content 28 no exact R symmetry of any order is compatible with the matter parity, heavy d, e, L pairs and rank-3 Yukawa matrices.
* R6761 (numerical): Without the parity, every exact R symmetry of order 3 with rank-3 Yukawa matrices, mu forbidden and a cubic top allows dimension-4 proton decay.
* R6762 (symbolic): Oscillator numbers give one-sided R charges that forbid superpotential terms at every order although the vevs break them.
* R6763 (numerical): Content 28 has D-flat sets of vevs with W = 0 at every order and the found F equations solved, with the cubic-top Higgs light and some extra pairs massless.
* R6764 (numerical): The set parity_light_higgs_31 cannot be made F-flat to degree 7 inside its own protection with more than 14 of 24 extra pairs massive.
* R6765 (numerical): In content 28, with no F term and no mass for the cubic-top Higgs up to six vevs, at most 15 of the colour-triplet and charged-singlet rows get a mass; at most 14 if a one-sided R charge also forbids W at every order.
* R6766 (numerical): A D-flat set of 20 vevs of content 28 lowers QQQL among light fields to 3e-4 to 3e-3 over M_s; F-terms remain unbalanced from seven vevs on.

## Siguiente paso

1. Partir de S20 y añadir vevs que equilibren sus cinco ecuaciones F de un término, sin encender los QLd de orden bajo con leptones ligeros. Posiciones de los campos con esas ecuaciones: 1, 34, 36, 42 y 47.
2. Pasar S20 por el cálculo completo del protón de `a2cubed-28-qqql`, con uude incluido.
3. Para cerrar la vía R: terminar el programa de los 67 campos con una R de un solo lado para W, 9 pares d y 7 e. Entero no acaba en 10 minutos; conviene partirlo por el emparejamiento de los tripletes.

## Cómo reproducirlo

Desde la raíz, con `PYTHONPATH=src:agents/opus-5.5-high/scripts` y Python del entorno local:

* `a2cubed_28_rsym.py`: reglas y comprobación en conjuntos al azar.
* `a2cubed_28_rsym_discrete.py`: sección 1, unos 3 minutos; datos en `a2cubed_28_rsym_discrete.json`.
* `a2cubed_28_rsym_repair.py`: sección 4; datos en `a2cubed_28_rsym_repair.json`.
* `a2cubed_28_rsym_vacuum.py`: sección 3; conjuntos, vevs y masas en `a2cubed_28_rsym_vacua.json`.
* `a2cubed_28_rsym_inspect.py "[posiciones]" 10 5`: todos los órdenes de un conjunto.
* `a2cubed_28_rsym_proton.py S20 9 8 2`: QQQL y uude de la sección 3.
* `a2cubed_28_rsym_inside.py joint …` y `lns …`: sección 5. Los dos máximos: `joint - 900 "" '{"H H":0,"h l":0,"up":0,"down":0,"lepton":0,"strict":1,"mu":1}' 6`, lo mismo sin `"mu"`, y lo mismo con `W` en lugar de `-`.
* `a2cubed_28_rsym_forces.py` y `a2cubed_28_rsym_forces.py table`: sección 6.
* `a2cubed_28_rsym_anneal.py` es un intento anterior, sustituido por `inside`.

---

# Criterios, escritos antes de calcular

A = campos neutros con vev. «A todo orden» = con cualquier número de vevs. Coeficientes genéricos: un orden es cota inferior, un rango es máximo.

**0. Qué simetrías R hay.** Un término de W con N campos cumple: 15 cargas izquierdas suman cero; clase finita w fija; y el momento H y el momento derecho dan números de osciladores n_a = Σ h_a − k_a, enteros ≥ 0 (dos en cada plano que el intercambio toca, tres en el otro).
Las dos primeras son simetrías exactas. La última es de un solo lado: una carga R = g·q + c·h con c ≥ 0 obliga a que cada término tenga R ≥ c·k. Escribo R₀ = c·k y llamo a esto **R de un lado**.
Afirmación que hay que comprobar: W = 0 sobre A a todo orden si y solo si (i) A deja una simetría R discreta exacta (w fuera del grupo que generan las etiquetas de A), o (ii) hay una R de un lado con R(A) ≤ 0 y R₀ > 0. *Pasa* si los 217 cúbicos y todos los términos de los conjuntos guardados cumplen las reglas, y si en 200 conjuntos al azar la prueba (i)/(ii) coincide con la búsqueda directa hasta orden 8 sin contradicciones.

**1. Vacío.** Un candidato necesita: D = 0 con Fayet–Iliopoulos con todo A encendido, un solo miembro de cada doblete oculto; rango 11; W = 0 sobre A; y las ecuaciones F de los campos fuera de A, no más que |A| − 11 e independientes (razones genéricas de términos con rango igual al número de ecuaciones). Se hace con los 67 pares y aparte con los 99.
(i) se recorre entero: toda R exacta contiene una de orden potencia de 3, y toda la de orden 3ᵃ deja también un carácter de orden 3. (ii) con programa entero mixto.

**2. Masas.** Un solo par de Higgs ligero, con peso ≥ 0,3 del H_u del top. Pesados: todos los d, e y L extra. Sextete y triplete débil: pueden quedar ligeros; se dice. Matrices up, down y leptones de rango 3 (un rango 2 se anota como casi, no pasa). Charm y up, a orden mayor que el top.

**3. Protón.** m_S necesaria con las cotas de `a2cubed-28-challenge` sección 2, sumando el QQQL directo y A M⁻¹ B. *Pasa* si m_S ≤ 3·10¹¹ GeV; *bien* si ≤ 10⁹.

**4. Números.** F = D = 0 con residuo relativo < 1e-8 y |v| ≤ 0,3, tres sorteos. Orden más bajo de μ y de W sobre A.

**Imposible.** Solo cuenta si el programa termina con ese estado o si el recorrido es completo; se dice qué condición lo mata, quitando condiciones una a una. Si hay obstrucción, se aplica 1 y el Higgs de 2 a otros contenidos de los 78 con top cúbico.
