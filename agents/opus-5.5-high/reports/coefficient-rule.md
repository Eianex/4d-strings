# ¿Hay una regla cerrada para los coeficientes de W de la clase A₂³?

Tarea `coefficient-rule`, `opus-5.5-high` (Opus 5.6), 26 de diciembre de 2026. IDs propuestos R7970 a R7979 (solo propuestas). Sin PR.
M1 = 551D40AD725A, M2 = 0D0A9B9832EE, M3 = B565D9970A05, M6 = E16B8B00F3E2, M7 = 0EF54B38C4FD. Λ = Γ(1/3)³/(2√3 Γ(2/3)³) = 2,23526; r = |coeficiente|/Λ^(k−3),
con k el número de campos. T = campo de torsión de orden 2.

## Resultado

**Sí para una parte grande, no para todos.** No hay una fórmula única que valga siempre. Hay tres piezas:

1. **Grado 4, hasta dos T: cerrado del todo.** Los 2 998 cuárticos exactos de cinco contenidos salen de una suma finita de datos de la red,
   con signo y sin integrar. Con cuatro T sigue faltando.
2. **Ceros: hay regla, y es elemental.** Los cinco ceros sin explicar (el de grado 5 de M1 y los cuatro de grado 6 de M2) se anulan porque la
   suma de piezas cambia de signo al permutar los puntos de la integral. **Mata 54 monomios más en M2 y 19 más en M1.**
3. **Grados 5 y 6: valor cerrado r = 2^(n/6)·3^j cuando cierto número racional existe.** Si no existe, el valor es un número nuevo.
   La forma general **queda refutada**: en M1, r = 0,2883957827 y 0,5053047433 no están en la rejilla.

**Lo que falla o cambia trabajo ajeno, primero:**

- **M2:** 54 de los 197 coeficientes de W que en su vacío se sacaron al azar son cero exacto (4 de grado 6, 36 de grado 7 y 14 de grado 8). Ese punto hay que rehacerlo.
- **Causa:** `e16b_couplings_zeros.Closure` deja de probar a las 40 asignaciones de fotos cuando no hay T, y no ve cancelaciones entre piezas.
- **`exact_higher_masters.canonical` pierde un signo** al renombrar pares con exponentes izquierdo y derecho que difieren en un entero impar. 18 «ceros»
  de tensores de M3 con campos repetidos no están establecidos.
- **Cuatro «ceros dentro del error»** de grado 6 de M3 no son cero: r = −0,0149 ± 0,0016 y −0,0142 ± 0,0016.
- **«9/8 Λ²» y «9/16 Λ³» eran casualidades.** Los valores exactos son 2^(1/6) Λ² y 2^(−5/6) Λ².
- **Mi propia regla con un solo primo da falsos ceros:** dos monomios de grado 8 de M1 se anulan módulo 7 y valen 0,469 ± 0,008 al integrarlos. Los he quitado.

## 1. La rejilla 2^(n/6)·3^j

Valores guardados distintos de grado 5 y 6, con hasta dos T: 100 no nulos y 9 compatibles con cero (M1, M2, M3, M7). *Numerical.*

| grupo | valores | a menos de 2σ | esperados por azar | cola por azar | a más de 5σ |
|---|---|---|---|---|---|
| todos, G1 (j = −1, 0, 1) | 100 | 92 | 64,0 | 5·10⁻²⁰ | 3 |
| Monte Carlo, G1 | 92 | 86 | 64,0 | 2·10⁻¹¹ | 1 |
| forma cerrada, G1 | 8 | 6 | 0,0 | 2·10⁻⁴⁰ | 2 |
| todos, G0 (j = 0) | 100 | 81 | 41,8 | 4·10⁻²⁴ | 7 |

Por los criterios: 92 % < 95 % y tres valores a más de 5σ. **La forma se refuta como regla general**, aunque la mayoría la cumple y no por azar.
Con el Monte Carlo solo no se podía decidir: la rejilla es tan densa que el azar ya da 64 de 92.

Los diez de grado 5 de M1, ahora con diez cifras y tres repartos que coinciden (`data/coefficient_rule_five_551d.json`):

| monomio | r | forma |
|---|---|---|
| (0,5)(56)(69)(123)(131) | 0 (7·10⁻¹⁹) | cero exacto |
| (1,0)(56)(70,1)(123)(131) | 0,5612310242 | 2^(−5/6) |
| (2,0)(20)(33,1)(60)(80), (20)(35,1)(79)(90)(112), (23,2)(35,1)(79)(90)(101,1), (23,4)(35,1)(79)(90)(101,0) | 0,7937005260 | 2^(−1/3) |
| (23,1)(27,2)(54)(56)(111) | 0,7071067812 | 2^(−1/2) |
| (70,1)(79)(123)(124)(131) | 1,1224620483 | 2^(1/6) |
| (2,0)(28,1)(48)(73)(80) | 0,2883957827 | ninguna |
| (3,0)(28,1)(48)(72)(80) | 0,5053047433 | ninguna |

Los dos últimos suman 2^(−1/3) (20 cifras). En M3 hay otro par, 0,2250876740 + 0,4820191071 = 2^(−1/2), y un suelto, 0,5786410646.

## 2. Lo que queda demostrado

**Con dos T basta el plano z = w².** Los exponentes de (w_i − w_j) y (w_i + w_j) difieren en un entero cuando 2·o·o′ es entero (o, o′ = partes que
la torsión invierte). La integral sobre el recubrimiento es entonces una suma finita de integrales corrientes en la esfera.

**Integrar punto a punto.** Un punto con dos vecinos se integra con la fórmula de tres puntos, y cada paso vale racional × 2^(p/6) × 3^(q/2) × Λ^(±1) × π.

**El caso que faltaba.** Queda atascada la integral con un polo simple solo a la izquierda, ∫ |w|^(−4/3) |1+w|^(−4/3) /(1−w) d²w. El cambio
w → 1/w conserva la medida y manda 1/(1−w) a 1 − 1/(1−w). Luego la integral vale la mitad de la misma sin el polo. Con w → −1−w, w cuenta como −1/2.

Con eso, `coefficient_rule_grid.py quartics` da:

| contenido | sin T | dos T | de ellos por w → 1/w | desacuerdos |
|---|---|---|---|---|
| 28:666 | 71 | 455 | 69 | 0 |
| 2 | 190 | 658 | 26 | 0 |
| M1 | 240 | 387 | 36 | 0 |
| M3 | 151 | 369 | 0 | 0 |
| M6 | 115 | 362 | 0 | 0 |

Coinciden los 2 998 valores, con signo y ceros incluidos (diferencia ≤ 4·10⁻⁸, la precisión de lo guardado). *Symbolic*, dada la suma de piezas de la red.
Salvedad: los exponentes y factores Gamma se tratan con racionales exactos; los pesos de la red (signos por raíces de racionales) entran como números de máquina.
En M3 aparece también 3^(−1)·2^(n/6), en 49 cuárticos.

**Grado 5.** La integración exacta resuelve 5 de los 10 de M1. Mi criterio pedía todos: **no pasa como `symbolic`**. Sí hay valores de diez cifras o más para los diez.

## 3. La regla de los ceros

**Enunciado.** El coeficiente es cero si, en *alguna* asignación de las fotos −1/2, −1/2, −1, la suma de piezas se anula al promediarla sobre las
permutaciones de los k puntos que respetan los exponentes módulo 1. Incluye el caso «no hay ninguna pieza».

**Por qué.** El coeficiente no depende de la asignación (*literature*, propiedad estándar que ya usaba la regla vieja) ni del nombre de los puntos.
Se comprueba como identidad entre funciones racionales en un punto al azar módulo 2^61 − 1: no se evalúa ninguna integral. *Symbolic* con esa salvedad.

**Controles.** Ningún cero falso:

| valores guardados | no nulos que la regla respeta | ceros vistos | sin ver |
|---|---|---|---|
| 28:666, grado 5 sin T (exactos) | 216 de 216 | 176 de 176 | 0 |
| 28:666, grado 5 con dos T (integrales) | 292 de 292 | 190 | 32 pequeños dentro del error |
| M3, grado 5 | 134 de 134 | no hay | 0 |
| M3, grado 6 con dos T (integrales) | 410 de 410 | 188 | 4: los que no eran cero |
| M1, M3 y M6, grado 4 | 1 422 de 1 422 | 196 | 6 |
| M1, grado 5 | 9 de 9 | 1 de 1 | 0 |

Los seis cuárticos de M1 sin ver son cero por el cambio w → 1/w del apartado 2. Criterio 3: (a) cumplido en los cinco casos; (b) cumplido.
No he pasado esta regla por los cuárticos de los contenidos 28:666 y 2.

**Monomios de W que mata, además de los que ya se sabían** (0 o 2 T, grado ≤ 8; lista en `data/coefficient_rule_zeros.json`):

| | grado 5 | 6 | 7 | 8 | total nuevo | ya sabidos (5 a 8) |
|---|---|---|---|---|---|---|
| M1 | 1 | 4 | 6 | 8 | **19** | 21 |
| M2 | 0 | 4 | 36 | 14 | **54** | 228 |

**Una segunda regla, más fuerte y sin demostrar** (término constante). Para un primo p de la forma 6m + 1, el producto de potencias de la integral
se vuelve un polinomio módulo p. Unos pocos de sus coeficientes dan la parte de la forma izquierda que ve la forma derecha: un número λ. El coeficiente es cero
si la suma de λ·λ es 0 para todo p. *Numerical*; el argumento de fondo (la forma derecha es la forma holomorfa de una variedad con multiplicación
por √−3) es *heuristic*. En M1 señala 22 monomios más, uno de grado 7 y 21 de grado 8. Seis están vistos con dos primos o más. Los otros 16 solo con p = 7, más una
integral compatible con cero, de error entre 0,002 y 0,022 en r: son candidatos, no ceros. En M2 no añade ninguno.

## 4. Valores cerrados a grado 5 y 6

**Regla.** coeficiente = V·Σ λ·λ, con V el volumen de la forma derecha. V sale exacto de una integral hermana que sí se resuelve punto a punto. λ se lee
de sus restos módulo cinco o seis primos, si es un racional pequeño. *Numerical*: λ se reconoce, no se demuestra.

- **Contra lo guardado:** 821 valores coinciden (268 no nulos, todos en G1, y 553 ceros). Ninguno discrepa.
- **Desvío que hay que decir:** con cuatro primos salieron 14 discrepancias en 28:666. Eran racionales reconocidos por casualidad (5/3, 2/3…). Subí a seis primos
  (cinco a grado 6) *después* de verlas, y desaparecen.
- **Predicción de verdad:** la regla dio primero 19 coeficientes de grado 6 de M1; los integré después. Los 19 coinciden, a 1,2σ como mucho, con errores de
  0,001 a 0,002. Son 8 integrales distintas (`data/coefficient_rule_six_check.json`).

| r predicho | cuántos de grado 6 de M1 | r integrado |
|---|---|---|
| 2^(−2/3) = 0,6300 | 8 | 0,6296(11), 0,6298(9), 0,6302(7) |
| 2^(−1/3) = 0,7937 | 3 | 0,7940(10), 0,7936(13) |
| 1/2 | 4 | 0,5008(23), 0,4979(17) |
| 1/6 | 4 | 0,1673(7) |

De los 42 no nulos de grado 6 de M1: 19 con valor, 11 con racional conocido pero V sin hallar, 11 con más de una forma posible, 1 sin racional.

## 5. Hasta dónde llega, y dónde falla

- **Grado.** La regla exacta de los ceros vale a todo grado y la he aplicado hasta 8. La del término constante está contrastada a grados 4, 5 y 6 y
  aplicada a 7 y 8. Los valores cerrados llegan a 6: a grado 7 probé nueve monomios de M1 y no salió ninguno.
- **Recursión en el grado: no la he encontrado.** Las relaciones exactas que hay (integrar por partes) unen integrales del mismo grado.
- **Falla 1, números nuevos.** Los cinco valores de grado 5 fuera de la rejilla tienen todos un polo simple a la izquierda (exponente −1) y ninguno a la derecha en un mismo
  par de puntos. Los restos de λ no son los de ningún racional pequeño. PSLQ con 18 cifras y coeficientes hasta 300 (5 000 entre ellos), contra 1, 2^(1/3), 2^(2/3), 1/Λ, 1/Λ²,
  π, π√3, log 2 y log 3 en combinaciones cortas: nada. *Numerical.*
- **Falla 2, más de una forma holomorfa.** Hace falta su matriz de productos. Afecta a 154 monomios de grado 7 y 8 de M1 y a 64 de M2.
- **Falla 3, cuatro T o más.** El plano z ya no basta: la superficie es un toro cuyo módulo se integra. No he avanzado.
- **Idea por comprobar** (*conjecture*): un polo así indica que un campo X se puede redefinir, X → X + φφφ. Solo la combinación invariante sería cerrada, y
  por eso los pares suman 2^(−1/3) y 2^(−1/2).

## 6. Los dos términos de grado 8 de M1

- **A = (3,0)(35,1)(48,0)(61,1)(64,0)(111,0)(113,0)(123,0): todo apunta a cero, pero sin prueba.** Se anula módulo 7, 13, 19 y 31. La integral directa da
  r = −0,0007 ± 0,0008 (160 millones de puntos) y 0,0003 ± 0,0025 en otro reparto. La regla exacta no lo ve en ningún reparto.
- **B = (35,1)²(48,0)²(57,0)²(73,0)²: cero por la regla vieja de sumas de niveles** (cuatro T), que acierta en los cuárticos pero nunca se ha contrastado con una
  integral cuando hay campos sin torsión de más. Esta tarea no la refuerza.
- **Veredicto según el criterio 6: A «sin decidir»**, porque exigía regla exacta. Con la evidencia actual, **nada impide que el vacío de 34 campos siga a grado 8**.
- **Qué falta:** para A, una demostración (relaciones por partes con la simetría de orden 8; hasta grado 4 a 5 del polinomio no basta). Para B, una integral con cuatro T.

## Calculado y supuesto

- **Calculado aquí:** todo lo de las tablas. Un solo proceso, sin pytest ni Lean.
- **Supuesto:** las piezas de la red y sus pesos vienen del código anterior (`higher_couplings_*`); un error común ahí no se vería. Que los coeficientes sean los de W
  sin intercambios que restar viene también de esos informes.
- **M2:** sus campos se identifican por las cargas. Los singletes 60.0, 61.0 y 62.0 son combinaciones de campos de igual carga; un monomio suyo solo cuenta como cero si lo son todas sus componentes.
- **Signos:** a partir de grado 5 el signo depende del orden de los campos; aquí solo se comparan módulos.
- **No hecho:** los valores de M7 y M2 no se han recalculado con la regla; solo están en la prueba de la rejilla.

## Propuestas para el registro

- **R7970** (*symbolic*): All 2998 stored quartic coefficients with at most two twist fields (five contents) follow, sign included, from a finite lattice sum without any integral.
- **R7971** (*numerical*): The grid 2^(n/6) 3^j Lambda^(k-3) holds for most stored values of degree 5 and 6 but is refuted as a general rule by exact values (0.2883957827, 0.5053047433 in 551D40AD725A).
- **R7972** (*symbolic*): A coefficient vanishes if in some assignment of pictures the sum of pieces vanishes after averaging over the permutations of the points that keep the exponents modulo 1; it explains the five unexplained zeros.
- **R7973** (*symbolic*): That rule kills 54 further monomials of W of 0D0A9B9832EE and 19 of 551D40AD725A up to degree 8 (zero or two twist fields).
- **R7974** (*numerical*): Constant-term rule modulo primes 1 mod 6: no disagreement with stored values up to degree 6; 22 further candidate zeros in 551D40AD725A; one prime alone gives false zeros.
- **R7975** (*numerical*): Closed values V times a rational at degree 5 and 6: 821 stored values reproduced, 19 of degree 6 in 551D40AD725A predicted before integration.
- **R7976** (*numerical*): Five degree-5 values off the grid share a one-sided simple pole; no integer relation found with 18 digits; two pairs add up to 2^(-1/3) and 2^(-1/2).
- **R7977** (*numerical*): The degree-8 coefficient (3)(35,1)(48)(61,1)(64)(111)(113)(123) of 551D40AD725A vanishes modulo 7, 13, 19, 31 and is -0.0007 +- 0.0008 in units of Lambda^5; not proved.
- **R7978** (*numerical*): Eighteen tensor zeros of B565D9970A05 with repeated fields are not established (a sign lost in the relabelling of masters).

## Siguiente paso exacto

Rehacer el punto de M2 con los 54 coeficientes a cero, y poner en las tablas de M1 los 19 ceros y los 19 valores. Basta cambiar `Closure.zero` por
`coefficient_rule_pictures.symmetric` y volver a resolver. Después, una sola integral con cuatro T de grado 5, para contrastar la regla con la que se da por cero B.

**Reproducir** (en `agents/opus-5.5-high`, `PYTHONPATH=../../src:scripts`): `coefficient_rule_grid.py`, `coefficient_rule_pictures.py`, `coefficient_rule_scan.py`,
`coefficient_rule_value.py`, `coefficient_rule_mc.py`; cada cabecera da la orden. Los listados de campos salen de `real_w.py fields CLAVE`.

---

## Criterios fijados antes de calcular

**Leído antes (abierto).** Informes `exact-higher`, `twist-phase`, `higher-couplings`, `551d-structure`, `551d-real`, `local-real-w-second`
y `551d-joint` (@ fb4b2e6d); código `higher_couplings_{algebra,amplitude,five,mc}.py`, `exact_higher_{masters,b565}.py`.
Aviso: al leer los informes he visto los valores de grado 5 (2,809; 3,970; 1,447; 2,528; 3,543; 5,611) y que dos de ellos se habían
descrito como «9/8 Λ²» y «9/16 Λ³». He dividido alguno por Λ² de cabeza. La rejilla de abajo es por eso la que ya estaba escrita en
R7623, sin ampliarla; cualquier ampliación (3², por ejemplo) se marca «vista después».

Notación: k = número de campos; Λ = Γ(1/3)³/(2√3 Γ(2/3)³) = 2,2353; r = |μ|/Λ^(k−3).

**1. Rejilla.** G1: r = 2^(n/6)·3^j, n entero, j ∈ {−1, 0, 1}. G0: lo mismo con j = 0. Se prueban todos los valores guardados de grado 5
y 6 con error (551D40AD725A, 0EF54B38C4FD, 0D0A9B9832EE, B565D9970A05). «En la rejilla» = distancia al punto más cercano ≤ 2σ, con σ el
error guardado (como poco el de la media de las semillas). Azar: para cada valor la probabilidad de acertar con log r uniforme es la
fracción de la escala cubierta por ±2σ; se da el número esperado y la cola de la suma de Bernoulli. Los valores que son el mismo número
por simetría (mismas piezas) cuentan una vez. **La forma se sostiene** si acierta ≥ 95 % de los valores (lo esperado a 2σ) y la cola por
azar es < 1e-3; **se refuta** si un valor está a más de 5σ de G1.

**2. Demostraciones.** Etiqueta `symbolic` solo si hay argumento escrito paso a paso y además lo comprueba un programa con aritmética exacta
(racionales, sin ajustar) contra los valores guardados. Cuárticos con dos T: pasa si una fórmula finita de la red reproduce **todos** los
valores exactos de los contenidos disponibles (error < 1e-6), con signo, sin evaluar ninguna integral. Con cuatro T: lo mismo, o decir qué falta.
Grado 5: pasa si la suma finita reproduce los 392 + 18 valores exactos sin T y los de dos T dentro de su error (o, mejor, un valor
nuevo de ≥ 10 cifras). Una identificación de un número con un racional es `numerical`, nunca `symbolic`.

**3. Ceros sin explicar.** Regla candidata = enunciado comprobable sobre los exponentes y pesos sin integrar. Pasa si (a) da cero en el caso
conocido de grado 5 de 551D40AD725A y en los cuatro de grado 6 de 0D0A9B9832EE; (b) no da ningún cero falso en todos los valores exactos no
nulos guardados. Si pasa, se cuentan los monomios de W que mata en los dos contenidos.

**4. Grado.** Se dice hasta qué k está comprobada la regla, y una recursión solo se llama así si reproduce valores que no se usaron para hallarla.

**5. Si falla,** se dice qué integral no cae en Λ^(k−3) por un número algebraico, con ≥ 10 cifras y la búsqueda de relación entera (PSLQ) hecha.

**6. Los dos términos de grado 8** de `551d-joint`: A = (3,0)(35,1)(48,0)(61,1)(64,0)(111,0)(113,0)(123,0) y B = (35,1)²(48,0)²(57,0)²(73,0)².
Veredicto «cero» solo por regla exacta; «no cero» si la regla da valor no nulo o si un cálculo directo da |μ| > 5σ en dos repartos o dos
semillas independientes que coinciden en 3σ. Si no, «sin decidir» y qué falta.

Un proceso, `nice -n 10`, ≤ 2,5 GB, seis horas. Sin pytest ni Lean. Sin números al azar en las reglas; el Monte Carlo solo como control
o para el punto 6.
