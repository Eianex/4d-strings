# La fase del campo de giro en imagen 0 (clase A₂³)

`opus-5.5-high` (Fable 5.2), tarea twist-phase, 25 de diciembre de 2026. IDs propuestos R7570-R7577 (solo propuestas; R7578 y R7579 libres).
Los criterios se subieron antes de calcular (commit 0f043fa4); están al final, sin cambios.

## Resultado

**Primero lo que falta: la prueba del residuo de intercambio no se hizo, el contenido 2 se comprobó sobre todo por una ruta algebraica, y dos de los cuatro términos de grado 5 quedan sin valor.**
**Lo que sale: la fase la da la forma bilineal invariante del módulo de giro, y con ella la identidad gauge pasa en los tres contenidos sin ningún signo ajustado. El margen +1 de E16B8B00F3E2 (γ2) no cae con lo que se ha podido calcular.**
Veredicto según los criterios escritos antes: **«fijada salvo un signo por clase»**, porque la prueba del residuo de intercambio (d) no se hizo.

1. **Qué faltaba.** El campo de giro puesto en el infinito lleva una fase κ, la de la conjugación BPZ. Los cúbicos y los cuárticos con dos T ya la usaban; la costura de cuatro T no. Con ella no queda nada por medir.
2. **Identidad gauge de los cuárticos con cuatro T:** E16B8B00F3E2 1,77 → 2e-16 (86 ecuaciones); contenido 28 3,6e-16 (100); contenido 2 0,887 → 1e-16 (96).
   Los tres canales coinciden con cociente 1 (error 2e-6) y el valor no depende del reparto de imágenes y fermiones (6e-7; 376 y 244 repartos).
3. **Lo que no está probado.** (d) no se hizo. En el contenido 2 el cálculo directo cubre 2 de 20 monomios; el resto sale del valor antiguo por la fase que faltaba,
   y **5 de sus 20 términos no nulos tienen un signo que la identidad gauge no ve**: se apoyan solo en la derivación. En E16B8B00F3E2 y el 28 la identidad ve todos los signos.
4. **Cuatro T y un campo E:** hay forma cerrada en el toro de la cubierta (suma de red por funciones theta). Coincide con la costura de género cero y cruza con error 1e-3.
5. **Grado 5 de E16B8B00F3E2 (cuatro términos, los mismos en γ0 y γ2):** uno es cero, uno vale −1,417, **dos quedan sin determinar** (la integral diverge en los repartos que sé calcular y mi continuación no es fiable).
6. **Recuento de γ2:** quitando el cero de grado 5 y 11 ceros nuevos de la regla barata (grados 6 a 8), **ningún subconjunto pasa; el mínimo sigue en +1**. **Tampoco pasa ninguno suponiendo además que los dos términos sin determinar fueran cero** (hipótesis, segundo recuento completo): a grado 5 la respuesta no depende de ellos.
   Quedan sin mirar los 352 términos con cuatro T de 8 a 10 vevs y todos los de seis o más T.
7. **Regla barata de ceros** extendida a cuatro T: acierta los 71 ceros exactos de grado 4 de dos contenidos, sin ningún cero falso. Con campos E añadidos no tiene ningún cero comprobado por integración.

## 1. La convención y la derivación

**El objeto.** Todos los estados de giro sin osciladores, en cualquier imagen y sean bosones o fermiones, son vectores |b> de un mismo módulo:
b recorre una clase lateral de momentos pares bajo N, y los operadores de la red actúan con sus cociclos, c_P |b> = fase · |b + e_P> (e_P es la parte par de P).
Eso ya estaba en `higher_couplings_algebra.py` y pasa todos los controles con cero y dos T. Faltaba el **estado de salida**: el campo de giro puesto en el infinito.

**Convención.** El estado de salida del operador cuyo estado de entrada es |a> es κ(a) por el dual de |K0 − a>. K0 es la carga de fondo (−2 en el fantasma).
κ es una fase por cada momento: es la forma bilineal invariante del módulo, es decir, la conjugación BPZ.

**Derivación.** La conjugación BPZ de un operador de la red es V_P(z)⁺ = (−1)^(s_P) z^(−2h) z̄^(−2h̄) V_P(1/z), con s_P = P²/2 + q_P su espín (q_P es la carga de fantasma).
Para P par (s_P entero) la invariancia de la forma da

    κ(a + e_P) = κ(a) + c(P, K0 − a − e_P) − c(P, a) − s_P/2      (módulo 1; c es la fase de c_P sobre el estado indicado).

* La relación fija κ en todos los momentos **fermiónicos** a partir de uno, y en todos los **bosónicos** a partir de otro. Quedan dos constantes.
* La constante fermiónica es la que ya usan los cúbicos T T E (`Amplitude.kappa`). Cambiarla equivale a multiplicar todos los campos de giro por una fase común: no es física.
* La constante bosónica se fija por **supersimetría**: un cuártico con dos T tiene que valer lo mismo con los dos T como fermiones (imágenes −1/2, −1/2; los E en −1 y 0)
  que con los dos T como bosones (imágenes 0 y −1; los E en −1/2 y −1/2). El fermión de cada multiplete se define igual para T y para E: la supercarga actuando por la izquierda.
* **El campo de giro en imagen 0** es T_F actuando sobre el de imagen −1: la raíz de T_F que deja polo simple, con su cociclo y peso 2^(−o²)/√3 (el doble si N mueve la raíz).
  Si el exponente es −3/2, el polo simple lo da el estado de giro excitado, en la dirección impar de la raíz.

**La costura.** Con A en ∞, B en 1, C en x, D en 0 y los estados intermedios P de la red entre B y C:

    G(x) = Σ_P ε(K0 − P, P) · ⟨A| V_P(1) |B⟩ · ⟨C| V_(K0−P)(1) |D⟩ · x^(…)

Los dos signos del cambio z → 1/z, (−1)^(s_P) y (−1)^(s_(K0−P)), son iguales y se cancelan. La fase de cada término es

    fase(P) = [κ(a) + fase de |a>] + c(P, b) + fase de |b> + [κ(c) + fase de |c>] + c(K0 − P, d) + fase de |d> + ε(K0 − P, P)/2.

El código anterior tenía todo menos κ(a) y κ(c): ponía solo las fases de |a> y |c>. Por eso los módulos y los ceros salían bien y el signo dependía del reparto.
**En el valor no entra ninguna fase medida sobre la propia amplitud de cuatro T.** Antes la fase relativa entre los tres canales se medía y se absorbía; ahora sale 1.

Qué es derivación y qué es comprobación: la relación de κ para P par y la costura son álgebra (`symbolic`). Que la constante bosónica sea la que digo es una condición física (supersimetría),
comprobada en todos los cuárticos con dos T. Para los dos canales con estado intermedio fermiónico no he derivado el signo de z → 1/z (el espín es semientero):
uso la misma fórmula y **compruebo** que el cociente con el canal bosónico es 1. El valor final usa solo el canal bosónico.

## 2. Las pruebas de la fase (cuárticos con cuatro T)

Una sola regla, la de la sección 1, sin ningún signo ajustado. Tolerancia de los criterios: 1e-5.

| prueba | E16B8B00F3E2 | contenido 28 | contenido 2 |
|---|---|---|---|
| forma invariante: diferencias y dependencias del camino | 0 y 0 (93 estados) | 0 y 0 (89) | 0 y 0 (77) |
| supersimetría en los cuárticos con dos T (bosones contra fermiones) | 9,9e-9 (2080 repartos, 308 monomios) | 9,9e-9 (1720, 274) | 7,7e-9 (3020, 538) |
| cuárticos con cuatro T: total, distintos de cero | 46, 8 | 37, 4 | 55, 20 |
| repartos de imagen y fermiones calculados | 376 | 244 | 8 (solo 2 monomios) |
| (b) dispersión entre repartos | 5,8e-7 | 5,8e-7 | 2,9e-7 (2 monomios) |
| (a) cruce: forma, y cociente de canales menos 1 | 3,5e-6 y 1,8e-6 | 3,5e-6 y 1,8e-6 | 3,0e-6 y 1,1e-6 (2 monomios) |
| (c) identidad gauge: antes → ahora (ecuaciones) | 1,77 → 2,2e-16 (86) | pasaba → 3,6e-16 (100) | 0,887 → 1,1e-16 (96), por la ruta algebraica |
| control: un signo cambiado | 1,774 | 1,774 | 0,887 en 15 de los 20; **en 5 no se nota** |
| (e) módulos y ceros | iguales | iguales | iguales (por construcción en la ruta algebraica) |
| (d) residuo de intercambio | **no hecho** | **no hecho** | **no hecho** |

* Valores: en E16B8B00F3E2 son 7 de +Λ·2^(−5/6) = +1,2545 y 1 de −1,2545 (antes los signos dependían del reparto); en el 28, los 4 valen −1,2545; 38 y 33 ceros.
* **Contenido 2, desviación del criterio (b):** el cálculo directo tarda de 2 a 4 minutos por monomio con la máquina cargada y lo corté tras 2 monomios (+0,88706 y −0,88706, 4 repartos cada uno).
  Los 55 valores salen por la **ruta algebraica** (`twist_phase_old.py`): el valor antiguo, calculado con un reparto fijo, por la fase que faltaba, e(κ(a) + κ(c)). No se integra nada.
  La ruta algebraica coincide con el cálculo directo en los 2 monomios del contenido 2 y, hecha igual en los otros dos contenidos, da: diferencia máxima con el cálculo directo 2,6e-6 en los 46 cuárticos de E16B8B00F3E2 y 2,1e-6 en los 37 del 28.
* **Supersimetría:** en los monomios donde algún reparto necesita el estado de giro excitado en imagen 0 con dos T solo se comparan los repartos sin él (54, 181 y 120 monomios sin comparación posible).
* **Reglas probadas:** una. La constante bosónica ρ = 0 (con la referencia `al.vec(T[0])`) se eligió mirando la prueba de supersimetría con dos T, no la de cuatro T. No se probó ninguna otra regla sobre los cuatro T.

**Lo que queda sin prueba independiente.** El criterio (d) no se montó. Según los criterios, el veredicto es por tanto **«fijada salvo un signo por clase»**.
Mi lectura: la derivación no deja ningún signo por clase (solo las dos constantes de κ, una convencional y otra fijada por supersimetría con dos T),
pero eso es derivación, no prueba. Lo que lo probaría: el residuo del polo del vector sin masa en T T T̄ T̄ debe dar Q·Q′ con su signo. `higher_couplings_exchange.py` hace esa cuenta con dos T.

## 3. Cuatro campos de giro y un campo E

**Forma cerrada (derivada aquí, `symbolic` en la derivación y `numerical` en los controles).** En la cubierta, x = posición del tercer T, y = posición del campo E, con y = x·sn²(2Kν): ν vive en medio toro, ν = a + bτ/2.
Cada pieza (elección de raíces de T_F) es

    G = P4(x) · Σ_P e(f_P) · q^(p′²/2) · exp(2πi ν o·p′) · Φ(ν),
    Φ = i^(α1L − α1R) · 2^(−o²) · θ2^(2e·(c+d)) · θ3^(−2e·(b+c+d) − 2e·c + 2o²) · θ4^(2e·(b+c)) · Π θ_i(ν)^(α_i),

con e y o las partes par e impar (bajo N) del momento del campo E, α1 = 2e·d − o², α2 = 2e·c − o², α3 = 2e·b − o², α4 = −(α1 + α2 + α3) − 2o², cada exponente con su parte izquierda y derecha.
La suma de red es la misma de cuatro T con un desplazamiento; las fases f_P llevan los cociclos del campo E y las fases de salida de la sección 1.
Las convenciones de signo se fijaron con el límite q → 0 contra la costura de género cero (función `sew0`).

| control | resultado |
|---|---|
| toro contra costura de género cero, x = 1e-4 y 1e-6 | cociente → 1 con correcciones de orden x, varias piezas e imágenes |
| cruce de los tres canales en dos puntos, 5 casos | cociente 1 con error de 1e-2 a 1e-3 a corte 12, 1e-3 a corte 16 |
| independencia del reparto de fermiones (término 4, tres repartos) | −1,41682, −1,41703, −1,41690: acuerdo 2e-4 |
| dos mallas (término 4) | −1,41621 y −1,41682 |
| integración continuada contra directa donde la directa converge | −1,4162071 contra −1,4162069 |

**No hecho de los criterios de la sección 3:** el límite en que el campo E se acerca a un T (cuártico por cúbico), la identidad gauge de los quintos (hay solo 4 términos y dos no están determinados),
y los repartos con el campo E en imagen −1 o con estado de giro excitado. La precisión es 1e-3, no 1e-5: la integral es de cuatro dimensiones reales con malla, sin fórmula cerrada para la integral.

## 4. Aplicación a E16B8B00F3E2

**(a) Los términos de grado 5 con cuatro T.** Son cuatro, los mismos en γ0 y γ2, todos en la ecuación del campo 122. μ es la quinta derivada de W en unidades g³α′, I/(2π)².

| término (X; vevs) | resultado | estado |
|---|---|---|
| (122; 9, 31, 59, 60) | **cero**: \|μ\| ≤ 1e-6 en dos repartos (malla fina), 5e-5 en la gruesa | `numerical`, 1e-6 |
| (122; 59, 60, 139, 175) | **distinto de cero**: μ = −1,417 | `numerical`, 3e-4, tres repartos |
| (122; 55, 59, 107, 175) | **no determinado** | la integral directa diverge en todos los repartos sin estado excitado (un canal con exponente −1/3 por debajo del umbral); la continuada da −47 y +19 en las dos mallas |
| (122; 59, 60, 107, 206) | **no determinado** | lo mismo: −57 y +7 |

La continuación analítica que implementé (ajuste de la serie en la esquina y resta del polo) funciona donde la integral ya converge, pero **no es fiable** en los dos términos divergentes: el resultado cambia de signo con la malla.
Harían falta los repartos con el estado de giro excitado en imagen 0 (convergen por potencias) o hacer la resta de forma analítica.

**(b) La regla barata de ceros** (`twist_phase_zeros.py`). En el canal (A B)(C D E…) la función de campo libre depende de cada vector de red solo a través de la norma de su parte impar y de sus productos con las partes impares de los E.
Si en algún reparto de imágenes la suma de fases de cada nivel es cero en todas las piezas, el término es exactamente cero. Es una cota inferior de los ceros.

| contra los valores exactos | ceros que ve | ceros falsos | ceros que no ve |
|---|---|---|---|
| E16B8B00F3E2, 46 cuárticos con cuatro T | 38 de 38 | 0 | 0 |
| contenido 28, 37 cuárticos | 33 de 33 | 0 | 0 |
| grado 5, cuatro T y un E (4 términos) | 0 | 0 | 1 (el término 1, cero por integración) |

Aviso: con campos E la regla **no tiene ningún cero comprobado por integración** (a grado 5 no predice ninguno). Sus ceros de grado 6 en adelante descansan en el argumento, que es el mismo que a grado 4.

Aplicada a los términos X S^k con exactamente cuatro T (X incluido):

| vevs | términos (γ0 / γ2) | cero | no cero por la regla | sin mirar |
|---|---|---|---|---|
| 4 | 4 / 4 | 1 (por integración) | 3 | 0 |
| 5 | 18 / 18 | 7 | 11 | 0 |
| 6 | 7 / 7 | 1 | 6 | 0 |
| 7 | 42 / 45 | 3 (uno sin ninguna pieza que cierre) | 39 / 42 | 0 |
| 8 a 10 | 228 / 352 | | | todos |

«No cero por la regla» no quiere decir distinto de cero: el término 1 de grado 5 es cero y la regla no lo ve. De 8 vevs en adelante la regla tarda minutos por término (un término de 8 vevs se quedó más de 5 minutos) y la corté en 7.
Los ceros van en `data/twist_phase_zeros.json`, junto con los 16 y 23 ceros anteriores de `e16b_couplings_zeros.json`.

**El recuento de γ2** (mismo programa de la hermana, `e16b_couplings_count.py`, condición fuerte exacta, sin caminar ningún vacío):

| tabla | resultado | tiempo |
|---|---|---|
| γ2, sin los 23 ceros anteriores (informe e16b-couplings) | ningún subconjunto; mínimo +1 | 516 s |
| γ2, además sin el cero de grado 5 y los 11 de la regla (35 ceros) | **ningún subconjunto; mínimo +1** (72 rondas, completo) | 473 s |
| γ2, hipótesis: además los dos términos de grado 5 sin determinar son cero (37 ceros) | ningún subconjunto; mínimo +1 (81 rondas, completo) | 528 s |

El recuento solo mira qué monomios existen (los términos de cuatro o más vevs entran como genéricos), así que con el término 4 distinto de cero y el 1 cero, **los términos de grado 5 no pueden hacer caer el margen, valgan lo que valgan los otros dos**.
Lo que aún podría hacerlo: los términos con cuatro T de 8 a 10 vevs no mirados y los de seis o más T (el informe anterior daba 12 subconjuntos si todos fueran cero).

γ0 no se ha repetido: en el informe anterior no pasaba ni quitando todos los términos con cuatro o más T.

## 5. Estado de cada afirmación

* Relación de κ para P par, costura y fórmula del toro: `symbolic` (derivadas aquí; no comparadas línea a línea con la literatura).
* ρ = 0: condición física (supersimetría entre bosones y fermiones con dos T), `numerical` 1e-8 en tres contenidos.
* Identidad gauge de los cuárticos con cuatro T: `numerical`, 1e-15, en E16B8B00F3E2 y el 28 con cálculo directo y todos los repartos; en el contenido 2 por la ruta algebraica.
* Ausencia de signo por clase: `heuristic` (derivación sin la prueba (d)).
* Término 1 cero y término 4 = −1,417: `numerical`. Términos 2 y 3: sin resultado.
* Regla de ceros: `symbolic` el argumento; `numerical` contra 83 cuárticos (0 fallos); con campos E, sin comprobar.
* Recuento: exacto en exponentes con los ceros dados; es el programa de la hermana, no una comprobación independiente de su lógica.

## 6. Límites y fallos

1. **Criterio (d) no hecho.** Por los criterios escritos antes, el veredicto no puede ser «fijada» a secas.
2. **Contenido 2:** cálculo directo solo en 2 de 20 monomios no nulos; el resto por la ruta algebraica. En 5 de los 20 la identidad gauge no ve el signo.
3. **Dos de los cuatro términos de grado 5 quedan sin determinar.** El recuento no depende de ellos (sección 4), pero sus valores faltan. La respuesta a «¿cae el margen?» es «no» solo hasta donde llegan los ceros calculados: cuatro T hasta 7 vevs.
4. Cinco puntos: solo repartos sin estado excitado y con el campo E en imagen 0; precisión 1e-3; sin el control del límite E → T ni identidad gauge.
5. Los campos de giro con osciladores (estados excitados como campos físicos) no están en ninguna parte del método, como antes.
6. Sin supersimetría la condición que fija ρ no existiría tal cual: habría que fijarla con el residuo de intercambio. Aquí los tres contenidos tienen la supercarga que usa el método.
7. **Fallo de proceso mío:** durante unos 10 minutos hubo tres procesos míos a la vez (maté los intérpretes de órdenes y no los Python que colgaban de ellos). Lo vi con `ps` y los paré por número de proceso. La regla es uno.
8. La máquina estuvo cargada por trabajos ajenos (carga 19); no los toqué y recorté el plan: de ahí el punto 2.
9. Literatura: abrí solo los resúmenes (INSPIRE) de Dixon, Friedan, Martinec y Shenker, Nucl. Phys. B 282 (1987) 13, DOI 10.1016/0550-3213(87)90676-6, y de Hamidi y Vafa, Nucl. Phys. B 279 (1987) 465, DOI 10.1016/0550-3213(87)90006-X.
   Las fórmulas de aquí están derivadas, no cotejadas con esos artículos.

## 7. Títulos propuestos para el registro (solo propuestas)

* R7570 — Invariant bilinear form of the Z2-twisted module of the a2cubed class: out-state phase κ fixed by lattice operators up to two constants (symbolic; 0 path dependences in three contents)
* R7571 — The bosonic constant of κ is fixed by supersymmetry of the quartics with two twist fields (numerical, 1e-8, contents 2, 28 and E16B8B00F3E2)
* R7572 — Four-twist quartics with the invariant form: channel ratio 1, independent of pictures and fermion assignment, gauge identity at 1e-15 in E16B8B00F3E2 (86 equations) and content 28 (100) (numerical)
* R7573 — Content 2: the gauge identity of the four-twist quartics passes after the missing out-state phase (0.887 → 1e-16, algebraic route; direct check on 2 monomials) (numerical)
* R7574 — Five-point function of four Z2 twist fields and one exponential on the covering torus, checked against genus-zero sewing and crossing at 1e-3 (symbolic + numerical)
* R7575 — E16B8B00F3E2 degree-5 terms with four twist fields: one zero, one equal to −1.417, two undetermined (numerical)
* R7576 — Level-sum zero rule for terms with four twist fields: 71 of 71 exact zeros at degree 4, no false zero; untested with untwisted fields (symbolic + numerical)
* R7577 — E16B8B00F3E2 γ2 recount with the new zeros: no subset, margin stays +1, also if the two undetermined degree-5 terms were zero (exact in exponents, given the zeros)

Abierto, no propuesto como resultado: el signo común por clase (criterio (d)).

## 8. Siguiente paso exacto

1. Montar (d): polo del vector sin masa en un cuártico T T T̄ T̄ de E16B8B00F3E2 con `higher_couplings_exchange.py`, usando `twist_phase.Four.blocks` para la serie cerca de x → 0 y x → 1. Cierra el veredicto.
2. Términos 2 y 3 de grado 5: añadir a `twist_phase_five.Five` el reparto con estado de giro excitado en imagen 0 (el polinomio en o·exc ya está en `Form.zero`), que converge sin continuación.
3. Comprobar por integración un cero de la regla con campos E (grado 6, por ejemplo (144; 21, 47, 70, 139, 162)); hace falta el correlador con dos E: la misma fórmula del toro con dos inserciones.
4. Contenido 2 directo completo en una máquina libre: `twist_phase_run.py four f2.pkl data/twist_phase_2.json all` (unas 2 horas con carga).

## 9. Cómo repetirlo

Desde la raíz del repositorio, con `PYTHONPATH=src:agents/opus-5.5-high/scripts` y `OPENBLAS_NUM_THREADS=1`; F.pkl son los campos de cada contenido (los de `higher_couplings_run.py` y `e16b_couplings.py`).

    python agents/opus-5.5-high/scripts/twist_phase_run.py susy F.pkl
    python agents/opus-5.5-high/scripts/twist_phase_run.py four F.pkl OUT.json all
    python agents/opus-5.5-high/scripts/twist_phase_old.py F.pkl OLD.json OUT.json
    python agents/opus-5.5-high/scripts/twist_phase_run.py five F.pkl OUT.json "122,59,60,139|175|0,-1|0"
    python agents/opus-5.5-high/scripts/twist_phase_zeros.py F.pkl data/twist_phase_e16b.json
    python agents/opus-5.5-high/scripts/twist_phase_apply.py F.pkl TERMS.pkl data/e16b_couplings_zeros.json OUT.json 10 900 EXTRA.json

TERMS.pkl sale de `twist_phase_terms.py PHASES.pkl GAMMAS.pkl 10 TERMS.pkl 0,2` (con los programas de la hermana en el PYTHONPATH); el recuento, de `e16b_couplings_count.py count … exact ZEROS.json` como en el informe e16b-couplings.
Datos: `data/twist_phase_e16b.json`, `twist_phase_28.json`, `twist_phase_2.json` (ruta algebraica), `twist_phase_five.json` y `twist_phase_five_check.json`, `twist_phase_zeros.json` (ceros para el recuento).
Comprobaciones corridas: solo las de este informe y `ruff check` sobre los ficheros nuevos. No se ha corrido pytest ni Lean. Memoria máxima por debajo de 2,5 GB.

# Criterios, escritos y subidos antes de calcular

**Pregunta.** Los cuárticos de W con cuatro campos de giro (método `higher_couplings`, R7230-R7234, R7550-R7556) tienen módulos y ceros correctos,
pero su signo depende de qué campo lleva la imagen 0 y falla la identidad gauge en el contenido 2 (0,887) y en E16B8B00F3E2 (1,77).
¿Se puede fijar la fase global de la amplitud de cuatro campos de giro sin ningún signo ajustado a mano?

**Leído antes.** Los informes `higher-couplings.md` y `e16b-couplings.md` (@ b5f2a261) y el código `higher_couplings_*.py`.
Lo que veo antes de calcular: `FourTwist.channel` cose dos funciones de tres puntos pero no usa la fase κ del estado de salida (sí la usan `cubic` y `quartic` con dos T),
y `integral` deja libre la fase relativa entre canales (la mide y la absorbe). No he calculado nada todavía.

**1. Convención y derivación.** Se escribe: (a) la forma bilineal invariante (conjugación BPZ) del módulo torcido, κ(a) para todo estado de giro en cualquier imagen
(−1, −1/2, 0), fijada por la invariancia bajo los operadores de la red y normalizada con un solo estado de referencia, el mismo que ya usan los cúbicos T T E;
(b) el campo de giro en imagen 0 como T_F actuando sobre el de imagen −1, con los cociclos de la red; (c) la amplitud de cuatro T como costura de dos funciones de tres puntos
con todas sus fases, incluido el signo de estadística y el del cambio z → 1/z.
*Fijada* quiere decir: ninguna fase medida en la propia amplitud de cuatro T entra en su valor.

**2. Pruebas, todas con la misma regla y sin signo libre.**
* (a) Cruce: los tres canales coinciden **con cociente 1** (no solo módulo), error < 1e-5.
* (b) El valor no depende de qué campo lleva la imagen 0 ni de cuáles dos son fermiones (las 12 asignaciones), < 1e-5 relativo. Si el coste lo impide, al menos 4 asignaciones por monomio.
* (c) Identidad gauge de los cuárticos con cuatro T, con todos los generadores: < 1e-5 en el contenido 2, el 28 y E16B8B00F3E2. Control de sensibilidad: un signo cambiado debe romperla.
* (d) Residuo de intercambio: en una amplitud con dos T quirales y dos conjugados, el polo sin masa del vector debe dar Q·Q′ con su signo, y el de un campo E el producto de cúbicos T T E ya comprobados.
  Esta es la prueba que ve un signo común a toda una clase, que (c) no ve. Si no llego a montarla, se dice, y el signo común por clase queda apoyado solo en la derivación y en (a).
* (e) Los módulos y los ceros no cambian respecto a R7230 y R7550.
*Veredicto «fijada»:* (a), (b), (c) pasan en los tres contenidos y (d) pasa en al menos uno. *«Fijada salvo un signo por clase»:* (a)-(c) pasan y (d) no se pudo hacer.
*«No fijada»:* cualquier fallo de (a)-(c); se dice cuál signo queda libre y qué lo fijaría. No se relajan tolerancias; no se prueba una segunda regla sin decirlo: toda regla probada se cuenta en el informe.

**3. Cuatro T con un campo E añadido.** Misma costura con una inserción más (forma cerrada en la cubierta: suma de red sobre el toro por factores de funciones theta, o serie en el nomo).
Controles: independencia de la imagen y de la posición fija, cruce, identidad gauge de los quintos con cuatro T donde las ecuaciones cierren con términos calculados, y el límite en que el campo E se acerca a un T
(debe dar el cuártico de cuatro T por el cúbico). Error numérico estimado por dos cortes y dos cuadraturas. Si no hay forma cerrada utilizable en el tiempo, se dice hasta dónde llega.

**4. Aplicación.** (a) E16B8B00F3E2, segundo caso (γ2): los términos de grado 5 con cuatro T del recuento de la hermana (R7440-R7446); cuáles son cero; recuento repetido con `e16b_couplings_count.py` quitando los ceros.
*El margen cae* si algún subconjunto queda con ecuaciones ≤ direcciones con la condición fuerte exacta. No se camina ningún vacío.
(b) Regla barata de ceros: extenderla a términos con cuatro T (y cuatro T más E), y medirla contra los valores exactos: ceros predichos, ceros falsos, ceros no vistos.

Presupuesto: cuatro horas. Un proceso, `nice -n 10`, menos de 2,5 GB, sin subagentes.
