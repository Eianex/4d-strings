# M11 (5FFD60EB0115): sin Z₃ exacta, pero con paridad de materia y sin obstáculo conocido

> **Nota de integración (26 de diciembre de 2026).** El siguiente paso del apartado 7 ya tiene respuesta: con los 65 campos encendidos no hay F = D = 0 a grado 6 para coeficientes generales (R7874). Los subconjuntos siguen abiertos.

`opus-5.5-high` (Opus 5.6), tarea lean-fine, empezada el 25 y cerrada el 26 de diciembre de 2026. IDs R7858 a R7865, solo propuestas (R7350 a R7359 no se usan). M11 = 5FFD60EB0115; M5 = E62FC0CF2572.

# Resultado

1. **La disputa queda resuelta, y los dos estudios tenían parte de razón.** Ninguna Z₃ exacta que proteja al protón en M11 es compatible a la vez con D = 0 y con todos los vectores de más con masa: 0 de 162 caracteres. El estudio que lo daba por bueno (R7310, R7313) no miraba los vectores con hipercarga.
2. **M11 no cae: cambia de simetría protectora.** Con **paridad de materia** hay 224 caracteres, y en 56 todos los vectores pueden tener masa. Hay puntos con D = 0 donde queda solo el Modelo Estándar.
3. **Una clase de paridades (24 caracteres, 65 campos encendidos) no encuentra ningún obstáculo**: todos los pares de más pueden pesar, las tres matrices de masas pueden tener rango 3, μ no aparece antes de cinco vevs, y las ecuaciones F admiten todos los campos encendidos desde grado 6. Es «nada lo prohíbe», **no un vacío**.
4. **Las fuerzas se unen a dos lazos con una masa elegida**, además de ε y m_S: tres elegidas contra tres condiciones, y el 89 % de 1000 contenidos inventados hace lo mismo. No predice nada.

# 1. Por qué la Z₃ no puede ser exacta (R7858)

Tres vectores de más llevan la carga eléctrica de un electrón (6Y = ±6). Un vector que gana masa «se come» un campo con sus mismas cargas, y con D = 0 necesita dos: uno con 6Y = +6 y otro con −6, porque las dos amplitudes son iguales (|Xv| = |X†v|).

* En todas las trialidades y en todas las Z₃ de B + L − 2Y, dos de los tres vectores tienen la misma carga Z₃, y en un signo de la hipercarga hay **un solo** campo sin masa con esa carga. Una combinación de los dos queda sin masa.
* Dos cálculos: recuento de cargas (`lean_goldstone.py`, exacto; 0 de 162, 76 de ellos con la parte de Cartan de D = 0 posible) y matrices del grupo oculto sobre los multipletes enteros (`lean_m11.py`; rangos genéricos 3 y 2 donde hacen falta 3 y 3, o peores). Comparten la lista de campos. El recuento de 162 coincide con el de `wide2-filters`, hecho con otro programa.
* Lo que queda entonces es, como poco, un SU(2) de más que contiene parte de Y. En los puntos D = 0 de la clase de 53 campos quedan cuatro generadores, los de SU(2)_R × U(1): un modelo izquierda-derecha.
* **Salida que no se descarta:** si D ≠ 0, los 76 caracteres pueden dar masa a los tres vectores. Eso pide romper ese SU(2)_R a la escala de las supercompañeras, no a la de la cuerda. No se ha estudiado (*heuristic*).

**Por qué el otro programa decía que sí:** `a2cubed_filters_dflat.py`, línea de `operators`, quita de la lista las raíces con hipercarga. Lo mismo la parte de Cartan del programa conjunto. No es un error de sus números, sino una comprobación que falta.

# 2. Los otros contenidos con esa misma duda (R7859)

| contenido | caracteres | con la parte de Cartan de D = 0 | de ellos, todos los vectores pueden pesar |
|---|---|---|---|
| M5 (E62FC0CF2572) | 36 | 36 | 36 |
| F7127FEAD9A5 | 18 | 14 | 14 |
| EE9FA312E5A0 | 6 | 2 | 2 |
| B8CDD4279DA2 (control, sin vectores de más) | 56 | 48 | 48 |

La duda sobre EE9FA312E5A0 (sección 167) se cierra: por este lado no hay problema. Lo que ya se sabía contra él y contra F7127FEAD9A5 no cambia.

# 3. Paridad de materia (R7860, R7861)

224 paridades, el mismo número que `wide2-filters`; 168 con D = 0 de Cartan y todas las U(1) rotas, y **56 con los tres vectores masivos**. Se reparten en cuatro clases, cada una con su top cúbico (y_t = 1,122 g). He calculado una paridad de cada clase, con todos sus campos pares encendidos, tensores ocultos exactos y hasta ocho vevs:

| clase (campos; caracteres) | pares de más sin masa | rango posible up, down, leptones | μ del H_u del top desde | F = 0 con W ≠ 0 en el vacío: excluida hasta grado |
|---|---|---|---|---|
| **A** (65; 24) | ninguno (el último, un Q, a 7 vevs) | 3, 3, 3 | 5 vevs | 5; **libre a grado 6 y 7** |
| B (69; 24) | ninguno (Q a 7) | 3, 3, 3 | 5 vevs | 7, lo mirado |
| C (65; 6) | ninguno (d a 6) | 2, 3, 3 | 2 vevs | 7, lo mirado |
| D (69; 2) | ninguno (d a 8) | 2, 3, 3 | 2 vevs | 7, lo mirado |

* **Qué significa «excluida».** Hay un peso racional con el que todo término de W hasta ese grado pesa uno. Entonces F = 0 obliga a W = 0, y con coeficientes genéricos eso no puede pasar con algún término encendido (Euler y Bertini). Es la condición fuerte del programa que quedó a medias, con fracciones exactas. Que valga con todos los campos encendidos la hace válida para cualquier subconjunto.
* **Tiene una salida, y está abierta en las cuatro clases:** los conjuntos donde ningún término de W está encendido. Los hay de 54 a 61 campos, hasta grado 7, con la parte de Cartan de D = 0, las 14 U(1) rotas y los tres vectores masivos. Quedan 8 a 11 ecuaciones F, las de los campos apagados; en 9 de los 12 conjuntos guardados todas tienen dos términos o más, así que ninguna es imposible por un término suelto (en los tres de la clase A sí hay tres ecuaciones de un solo término). **Por tanto ninguna de las cuatro clases queda descartada.**
* En esa rama las masas llegan tarde: en los seis conjuntos evaluados (hasta 6 u 8 vevs) siempre queda algún par de más sin masa o una matriz de rango menor que 3. El mejor en masas, B con 59 campos, deja solo un Q sin masa hasta ocho vevs, con rangos 2, 2 y 1. Son pocos conjuntos, elegidos por tamaño y no por sus masas; no excluye nada. El primero de C no terminó a ocho vevs.
* **Clase A con los 65 campos encendidos:** a grado 6 (623 términos) y a grado 7 (1325) el peso ya no existe y ninguna ecuación F tiene un solo término. Es la rama buena: ahí valen las masas y rangos de la tabla.
* **D = 0 con todos los generadores**, incluidas las raíces ocultas: un punto por clase, en las cuatro, deja sin romper solo la hipercarga (40 de 41 generadores rotos, residuo de 10⁻¹⁵ a 10⁻¹⁴, doble precisión). Son ejemplos de D = 0, no vacíos.
* Neutrinos, clase A: L H_u N llega a rango 3 con 1, 2 y 3 vevs, y hay masas N N desde un vev. El balancín está permitido. La escala no está calculada.
* Los siete pares d (órdenes 1 a 4 en la clase A) son tripletes de color: con paridad sola nada prohíbe que intercambien y rompan el protón (R7316). **No está calculado.**

# 4. Fuerzas a dos lazos (R7862, R7863)

Umbrales de cuerda de M11 (fórmula cerrada, b del espectro = b de la función de partición a 5·10⁻¹³): Δ/k = −4,04759; −3,94559; −5,21783. El control B8CDD4279DA2 repite −7,79886; −7,59485; −7,98617. Masa de cada par = U ε^k con su orden mínimo.

| clase | sin elegir ninguna masa (fallo en 1/α) | con una masa elegida |
|---|---|---|
| A y B | 1,41 a 1,13 (m_S de 10³ a 10¹² GeV): no pasa el corte 0,5 | 0,0 en todo m_S |
| C | 0,73 a 0,11; pasa desde m_S = 10⁶ GeV | 0,0 |

* Ejemplo de la clase A, m_S = 10³ GeV: octete a 1,1·10¹⁴ GeV, ε = 0,37, 1/α = 9,3. Los tripletes d quedan entonces en 2·10¹⁶ GeV o más.
* **Cuenta: tres elegidas (ε, m_S, una masa) contra tres condiciones.** De 1000 contenidos inventados (semilla 7350), 892 quedan en 0,5 con una masa elegida y 203 sin ninguna. En la clase C, 193 sin ninguna, y 17 igual de bien o mejor que ella; pero en C el quark up no tiene masa hasta ocho vevs.
* m_t y m_h dan m_S central de 7·10⁸ a 6·10¹⁰ GeV, y hasta 1,3·10¹² con todos los errores hacia arriba (y_t = 1,122 g, tan β ajustado); con tan β libre baja hasta 10⁴ GeV. Esos m_S caben en las fuerzas con la masa elegida.
* A m_S de 10⁸ a 10¹⁰ GeV el mejor ajuste de A pone un triplete en 10⁷ a 2·10⁹ GeV. Con paridad sola eso es peligroso para el protón; hay otras cinco elecciones que también ajustan y no las he separado.

# 5. Qué cambia respecto al criterio del día 25

* Los pares de más y los números elegidos **ya no eliminan**; se cuentan. Solo cuentan experimento y consistencia matemática.
* Que un vector cargado pese sigue siendo obligatorio: es experimento.
* Los demás puntos no se han repetido para M5 y F7127FEAD9A5: M5 ya tiene puntos resueltos y revisados por otras tareas (R7450 a R7458, R7540 a R7547) y F7127FEAD9A5 está estudiado en R7313.
* Tampoco hace falta el cálculo a dos lazos con Z₃ de los commits anteriores: su premisa (Z₃ exacta con D = 0) no se cumple en M11.

# 6. Estado de cada afirmación y límites

| ID | título propuesto | estado |
|---|---|---|
| R7858 | In 5FFD60EB0115 (M11) none of the 162 protecting Z3 characters can be exact with D = 0 and every broken vector massive: two of the three vectors with 6Y = 6 share a Z3 charge and only one massless field can be eaten | symbolic (exact count), plus numerical check with matrices |
| R7859 | The hypercharged broken vectors of E62FC0CF2572 (36 of 36), F7127FEAD9A5 (14 of 14) and EE9FA312E5A0 (2 of 2) can all be massive with the exact Z3 | numerical (necessary count, one code) |
| R7860 | M11 keeps 56 matter parities with every broken vector massive at D = 0, and D-flat points where only the Standard Model group is left | numerical, one code |
| R7861 | In one class of 24 parities of M11 selection rules allow masses for all 20 extra pairs, three rank-3 Yukawa matrices, a seesaw and, from degree 6, F equations with all 65 fields on; the other three classes have no F = 0 with W different from zero up to degree 7 for generic coefficients | numerical (weights in exact fractions), one parity per class, one code |
| R7862 | String thresholds of M11: Delta/k = -4.04759, -3.94559, -5.21783 | numerical |
| R7863 | With natural masses the forces of M11 meet at two loops with one chosen pair mass besides eps and m_S, as in 89 per cent of invented contents | numerical, no prediction |

| R7864 | All four classes of parities of M11 have sets of 54 to 61 fields with W = 0 term by term up to degree 7, Cartan D = 0 and every broken vector massive, with 8 to 11 F equations left; every set evaluated leaves a pair massless or a Yukawa matrix below rank 3 | numerical (HiGHS, floating point), 12 sets, 6 evaluated |

R7865 sin usar.

**Correcciones a pedir:** R7313, quitar «DISPUTED»: 5FFD60EB0115 pasa allí porque faltan los vectores con hipercarga. R7310: M11 pasa de la lista (a) a la (b): 2, 20 y 3 en vez de 3, 19 y 3.

**Límites.** Una torsión. Z₃ y Z₂ que dejan W neutra y tratan igual a las tres familias; ni simetrías R ni orden 9. Una paridad por clase: no he comprobado que las 24 sean equivalentes. Los órdenes son cotas inferiores, no masas. W → −W no se ha mirado en M11. «Genérico» supone coeficientes sin relaciones: con los valores reales puede haber ceros que quiten términos. Los coeficientes de W **no se han usado ni sorteado** en ningún punto de los apartados 1 a 3.

# 7. Siguiente paso

Buscar un cero de F y D en la clase A con los 65 campos y W a grado 6, usando los coeficientes exactos hasta grado 5. Antes, lo barato: qué términos de grado 6 deshacen el bloqueo, y si `coefficient-rule` dice que no son cero. Si faltaran los que hacen falta, a la clase A solo le quedaría la rama W = 0 a ese grado. Después, el protón por intercambio de tripletes en ese punto.

**Mapa:** M11 (5FFD60EB0115): **abierto** (antes en disputa); sin Z₃ exacta a D = 0, con paridad de materia y sin obstáculo de reglas de selección hasta grado 7 en una clase de 24 paridades; falta el vacío.

# Datos y programas

`data/lean_m11.json` (todo lo citado). `scripts/lean_goldstone.py`, `lean_m11.py`, `lean_m11_parity.py` (nuevos o usados aquí), `lean_forces.py` (umbrales de M11 añadidos), `lean_fterm.py`; `lean_orders.py`, `lean_symmetry.py` y `lean_bound.py` son de la primera parte y no se han usado para estas cifras. Los programas cortan la memoria a 119 MB, límite de la otra máquina; aquí se ejecutaron con 2300 MB (uso real, 0,64 GB). Comprobaciones: solo las ejecuciones citadas y `ruff check`; ni pytest ni Lean.

# Criterio de aceptación del día 25, escrito antes de calcular

**Leído antes de escribirlo.** `wide2-filters` @ 48d359a6 (parcial, `numerical`): los tres tienen Z₃ exacta, top cúbico, fuerzas a un lazo con dos copias elegidas y D = 0. E62FC0CF2572: B + L − 2Y, 36 caracteres con recuento neto de N = 3.
F7127FEAD9A5: B + L − 2Y, 4 caracteres con neto 3 y 8 con neto 21. 5FFD60EB0115: trialidad bariónica, 2 caracteres, neto 27. Espectros con dos motores (`wide-check-all` @ c2567065). Todo eso es entrada, no hallazgo.

**Reglas y unidades: las de b8-hidden @ e6925535 y alist-hidden @ c27e1a94, sin cambios.** ε es el tamaño común de los vevs en 1/√α′ = 1,22·10¹⁸ g_st GeV; x = 1/α de la cuerda; m_S, la masa de las supercompañeras; «fallo», la mayor diferencia en 1/α; «orden k», un término con k vevs.
Programas de esas dos tareas sin reescribirlos; solo se añaden las entradas de los tres contenidos y las piezas que aquellos no tenían (vectores rotos con la carga de L, sextete, triplete débil, factor oculto SU(4)).
**Los órdenes salen de reglas de selección: son cotas, no masas.** Ningún vacío con esa simetría puede tener órdenes menores; puede tenerlos mayores.

**Control previo.** B8CDD4279DA2: Δ/k = −7,79886; −7,59485; −7,98617 a 10⁻⁵, sus órdenes de masa (d 2, 2, 2, 3, 7; L 1, 1, 2, 3, 3, 4; e 1, 1, 2; Q 1, 3; u 2) y su fallo a dos lazos con 0, 1 y 2 copias a mano a 10³ y 10¹⁰ GeV. Si algo no sale, no sigo.

**Clases.** Un representante por (tipo de Z₃, número de campos invariantes, neto de N). Deciden las de neto 3 en B + L − 2Y y todas las de trialidad. Las de neto 21 se dan como dato.

1. **Masas, lo primero.** Órdenes menores con todos los campos invariantes encendidos, hasta seis vevs, y hasta ocho lo que falte. Dos lecturas: H_u ligero cualquiera, y H_u ligero = uno del top cúbico. Los vectores rotos se comen sus pares.
   *Pasa* si todo par extra pesa con ocho vevs o menos en la segunda lectura. Cada par sin masa cuenta como una cantidad elegida.
2. **Neutrinos.** Recuento neto de N con el carácter usado. Con B + L − 2Y y neto 3: Dirac. Se da el orden menor de L H_u N y cuántas entradas independientes hay a cada orden, con el H_u del top.
   Un vacío serviría si el acoplo apareciera solo desde el orden k con ε^k ≤ 3·10⁻¹³ (m_ν ≤ 0,05 eV); se da ese k. *Avisa*, no elimina: el vacío puede apagar lo que la regla permite.
   En 5FFD60EB0115: a qué orden pesan los 27 singletes de más (N N′), cuántos quedan sin masa hasta el orden calculado, y si las reglas permiten masas de neutrinos por balancín. *Elimina* solo si quedan sin masa a todo orden más estados cargados bajo el ME; singletes sin masa son *aviso*.
3. **Umbrales.** Fórmula cerrada con sus controles internos (b del espectro = b de la función de partición a 10⁻⁶; regla quirales–vectores). Integral directa si cabe en memoria.
4. **Fuerzas a dos lazos** con esos umbrales, g_st ≤ 1,5, m_S de 10³ a 10¹² GeV, suelos 2,5 TeV con color y 1 TeV sin él, vectores rotos con masa U ε (orden uno, a un lazo).
   **Cuentan como elegidas** ε, m_S, cada copia puesta a mano y cada par sin masa permitida. *Pasa* con fallo ≤ 0,5 y tres elegidas o menos además de x.
   Se da la lista exacta de lo elegido, y 1000 sorteos de coeficientes entre 1/3 y 3 a un lazo. También una masa libre por tipo, que no decide. Con tres condiciones y tres elegidas un acierto no predice nada.
5. **Grupos ocultos.** Grupos, niveles, materia; máximo de condensados sin simetría; con cada clase, qué subgrupos regulares SU(2), SU(3) se pueden conservar con D = 0 y todo lo demás roto, y qué materia suya queda.
   *Hay carrera* si quedan a la vez dos factores que condensan con exponentes distintos. Informa; no elimina.
6. **m_t y m_h.** y_t = 2^(1/3) g en los dos primeros y 2^(1/6) g en el tercero según `wide2-filters`; lo recalculo. *Coincide* si el intervalo central de m_S toca un m_S que pase el punto 4; si solo con todos los errores, «en el borde».
7. **El grupo mayor de E62FC0CF2572 (y de F7127FEAD9A5).** Qué factor contiene a SU(2)_L o a Y; k_Y = 10/3 exacto como norma de la dirección que queda; qué vectores se hacen pesados, con qué carga y a qué escala (g|v| de los campos que los rompen, orden de ε);
   qué pares se comen; si los vevs que rompen el grupo son neutros bajo la Z₃ (combinada con el centro y el Cartan del grupo mayor), de modo que la Z₃ sobreviva; y si quarks y leptones ligeros vienen de multipletes mezclados.
8. **¿Es especial?** 1000 contenidos inventados por contenido, semilla 7350, 11 a 20 pares, tipos y órdenes sorteados de las listas propias, un lazo. Más del 10 % igual de bien: no distingue.

**Veredicto por contenido.** *Sobrevive* si pasa 1 y 4 y 6 coincide. *Sobrevive a medias* si pasa 4 con una hipótesis que digo. *No pasa* en otro caso. Vale para la torsión publicada y hasta ocho vevs; no dice que exista un vacío.
Si 1 y 4 eliminan un contenido, los puntos 5 a 8 se hacen solo si son baratos, y se dice.

**No se mira:** F = 0, vacíos concretos, ranking y cotas conjuntas de Yukawas (wide2-filters), otras torsiones, contenidos anteriores salvo el control.
