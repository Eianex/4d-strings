# ¿Tiene un vacío bueno el modelo Z6-I sin supersimetría con SU(4)₂?

> **Resuelto el 24 de diciembre de 2026** en [`z6i-stability.md`](z6i-stability.md): con f(z) corregida la pendiente neutra es −2,3 (−1,7 con los errores en contra) en vez de −5,35, y el modelo **sigue sin vacío neutro cerca del origen** (R6284). Dos de los tres dobletes (2,0) pasan de −28,8 a −8,4. La regla del Casimir de la sección 6 se retira: la sustituye la suma sobre estados sin masa (R6281). Vacíos con vevs del tamaño de la escala de cuerda no están cubiertos.
>
> **Aviso anterior, del mismo día. El veredicto de cierre estaba en suspenso.** La función `flat` de `e6_z6i_even.py` llevaba un factor i de más, que borraba la parte con un giro θ impar en los escalares sin torcer y de θ² con p_perp² = 1. Afecta a los dobletes (2,0) de −27 a −29, a los (6,2) y (2,0) con carga corta y a la dirección neutra de pendiente −5,35. El código está corregido (comprobado aparte: z·f(z) → 1); **los números de este informe y de `e6_z6i_su4.json` son los de antes**. Siguen en pie el espectro, el singlete cargado de −73,4 y los multipletes 4 de SU(4) taquiónicos en los sectores con θ impar, y la energía de vacío, que no usa esa función. Por tanto **el origen no es un vacío**, pero «no hay vacío cerca del origen» (punto 4) no está demostrado. Lo recalcula la rama `z6i-stability`.


Tarea `z6i-su4`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Continúa `z6i-class.md`.

## Resultado

**Veredicto: cerrado como vacío cercano al origen.** El modelo SU(4)₂ × SU(2)₂ × SU(3)₁ × U(1)⁸ es consistente, pero a un lazo no tiene ningún vacío con vevs pequeños.

1. **El punto de partida es correcto.** Tres familias netas, cero taquiones a nivel árbol en los doce sectores, un solo U(1) anómalo, y un segundo método da el mismo espectro. *Numerical.*
2. **La cinemática permite romper al Modelo Estándar.** Hay escalares neutros de sobra. *Numerical.*
3. **En el origen hay taquiones con color y con carga eléctrica a un lazo.** El origen no es un vacío. *Numerical.*
4. **Los vevs neutros no lo arreglan con el potencial calculado.** Ese potencial baja sin límite a lo largo de una dirección neutra en la que se anulan todos los términos D y F cúbicos. Es convexo en los |vev|², así que no tiene ningún mínimo. *Numerical, más un argumento.*
5. **La energía de vacío en el origen es positiva:** +0,0180 M_s⁴, y empuja el dilatón hacia acoplo débil. *Numerical la energía; heuristic el empuje.*

**Lo que no está cerrado:** un vacío con vevs del tamaño de la escala de cuerdas. Ahí mandan términos que no he calculado.

**Regla útil para los demás modelos** (*heuristic, un solo modelo*): la parte no-D de la masa de un escalar crece con su carga no abeliana. Los que solo son dobletes débiles salen siempre negativos. Los multipletes grandes salen positivos o casi nulos. No he encontrado una razón general que fije el signo de los escalares con color.

## 1. Punto de partida (paso 0: pasa)

| comprobación | resultado |
|---|---|
| fermiones de Weyl levógiros | 336 |
| vectores | 34 = 14 neutros + 20 raíces, todos del sector sin torcer |
| escalares reales sin masa | 440 |
| taquiones, 12 sectores | 0 |
| anomalía | una dirección, \|Tr q\| = 60,40; defecto de Green-Schwarz 2·10⁻¹⁴; Tr Y = 0 |
| hipercarga | Y² = 5/3, la normalización de SU(5) |
| segundo método (`verify_z6i_su4.py`) | 0 diferencias en los 8 sectores independientes |

θ³ no aporta bosones de fuerza. El segundo método suma estados con la proyección explícita, sin funciones modulares.

## 2. Qué vevs hacen falta (paso 1: pasa)

«Neutro» es sin carga bajo SU(3) × SU(2) × U(1)_Y. Hay 54 pesos neutros sin masa. *Numerical.*

- **Términos D.** 53 de los 54 entran en combinaciones con Σ|φ|²q = 0, que anulan los D a la vez, incluido el anómalo.
- **Qué queda.** El Modelo Estándar y un U(1) de más. Ese U(1) se solapa con el anómalo y toma masa por Green-Schwarz.
- **Términos F.** En los sectores con k par (los que no llevan el giro de orden 2) hay 72 términos cúbicos permitidos por cargas. **Ninguno une tres neutros.** El potencial a nivel árbol no baja en esas direcciones, y tampoco sube.

El último punto es la raíz del problema: el árbol deja planas esas direcciones y decide el lazo.

## 3. Masas a un lazo en el origen (paso 2)

Unidad: g_a² M_s²/(48π²), con g_a² = g²/2. Cada masa² tiene dos partes:

- **polo**: la fuerza D generada a un lazo, Σ r_i q·D_i. En una teoría supersimétrica es el término de Fayet-Iliopoulos. Aquí D₁ = D₂ ≠ D₃, y ninguno es −Tr q.
- **suave**: el resto, una integral de la función de dos puntos sobre el toro.

| campo (sector θᵃhᵏ) | carga | polo | suave | total | error |
|---|---|---:|---:|---:|---:|
| singlete (3,0) | Q = ±1 | −16,8 | −56,6 | **−73,4** | 1,8 |
| singlete (3,0) | neutro | +1,8 | −55,0 | −53,2 | 1,8 |
| dobletes (2,0), 3 estados | Y = −1/2 | −2,0 | −25 a −27 | **−27 a −29** | 0,7 |
| doblete (3,0) | Y = −1/2 | −14,2 | −14,1 | **−28,3** | 1,0 |
| dobletes (1,1), 4 estados | Y = −1/2 | −0,8 | −22,4 | **−23,2** | 1,0 |
| dobletes (1,0), 2 estados | Y = +1/2 | −9,8 | −6,3 | **−16,1** | 0,6 |
| **4 de SU(4)** (1,0), 2 estados | anti-d + neutro | −2,5 | −5,9 | **−8,4** | 0,7 |
| **4 de SU(4)** (1,0) | d + neutro | +1,5 | −6,0 | **−4,5** | 0,2 |
| **4 de SU(4)** (1,1), 4 estados | d + neutro | +4,5 | −7,3 | **−2,8** | 0,6 |
| 6 de SU(4) (3,0) | d, u | +1,8 | −1,6 | +0,2 | 0,4, **no decidido** |
| (4,2) de SU(4) × SU(2) (3,1) | Q + doblete | 0 | +0,7 | +0,7 | 0,5 |
| (6,2) sin torcer, 3 estados | Q | +9 a +12 | +1 | +10 a +13 | 1,5 |

«d» indica la carga (3, 1) de tipo d, no que el campo sea un quark ligero. La tabla completa está en [e6_z6i_su4.json](../data/e6_z6i_su4.json).

- **Los taquiones con color no son un artefacto.** Están a entre 4,8 y 28 errores de cero.
- **Los 4 de SU(4) llevan dentro un neutro con la misma masa.** Un vev de un solo 4 puede girarse hasta el neutro. El taquión con color de un solo 4 no obliga, por sí mismo, a romper el color.
- **El singlete con Q = ±1 y −73,4 sí es un problema directo**: ningún neutro comparte su multiplete.

**Error.** Es la mayor diferencia entre cuatro formas de tratar la cola de la integral. No incluye el error de la malla de 23 puntos en τ, que no he medido con una segunda malla.

## 4. ¿Lo arreglan los vevs neutros?

**Con el potencial calculado, no hay ni siquiera un punto de reposo.** Para vevs pequeños,

V / g_a² = Σ μ_i |φ_i|² + ½ |Σ |φ_i|² q_i|² + términos F,

donde μ_i son las masas de la tabla y q_i las cargas. La búsqueda lineal da una dirección con estas propiedades:

| vevs neutros (sector) | peso | μ |
|---|---:|---:|
| sin torcer | 1/7 | −16,9 |
| sin torcer | 2/7 | −16,4 |
| sin torcer, del triplete de SU(3)₁ | 1/7 | −13,5 |
| (2,0), dos campos | 1/7 + 1/7 | −5,0 y −5,0 |
| (2,0), del triplete de SU(3)₁ | 1/7 | +35,8 |

- **Todos los términos D son cero**, también los que mezclan componentes de un mismo triplete: solo uso una componente de cada multiplete.
- **Ningún término F cúbico actúa**, por la sección 2. Todos los campos son de k par, donde la regla es completa.
- **La pendiente es −5,35.** Con todos los errores en contra sigue en −4,65.

En los |φ|², V es convexo para los vevs neutros de k par. Una función convexa que baja sin límite no tiene mínimo ni ningún otro punto de reposo. Por tanto **no hay vacío neutro cerca del origen**. Si admito también los campos de k impar, la pendiente es −6,64, pero para ellos los cuárticos no están calculados.

**¿Y los cargados a lo largo de esa dirección?** Los D son nulos, así que solo cambian los que tengan un acoplo cúbico con un neutro.

- Los dobletes (1,0) y (3,0) sí lo tienen y pueden subir.
- El singlete Q = ±1 de −73,4, los 4 de SU(4) taquiónicos y los dobletes (1,1) no lo tienen: **siguen taquiónicos a este orden**.
- Se puede añadir un D no nulo para subirlos. Los que no tienen color podrían quedar todos positivos o casi (+0,7 ± 0,5). Con los de color no: dos 4 de SU(4) y dos dobletes de cargas opuestas suman −37,7, y ningún D puede cambiar esa suma. La única salida es que tengan vev justo esos 4 de SU(4).

La regla escrita pedía minimizar solo con neutros y mirar los cargados. No hay mínimo, así que **la segunda oportunidad falla** y el paso 4 no se hace.

## 5. Energía de vacío (paso 3, información)

- Integral de un lazo: V = **+0,0180147 M_s⁴** en el origen. Dos cuadraturas coinciden a 10⁻⁶. N_b − N_f = −160 sin masa. *Numerical.*
- En unidades de Planck V crece con g⁴ a este orden: empuja a acoplo débil y no fija el dilatón. *Heuristic.*
- A lo largo de la dirección de la sección 4 la energía baja. No sé hasta dónde.

## 6. Qué decide el signo

**La parte D** no tiene signo fijo: es Σ r_i q·D_i y depende de la carga de cada campo.

**La parte suave** sigue la carga no abeliana. C₂ es el Casimir del grupo no abeliano; vale 3/4 para un doblete de SU(2)₂ y 15/8 para el 4 de SU(4)₂.

| C₂ | campos | parte suave |
|---|---|---|
| 0 | singletes no abelianos | de −57 a +26, sin orden |
| 3/4 | solo doblete débil | siempre negativa, de −27 a −2 |
| 15/8 | 4 de SU(4)₂ | −7 a +6 |
| 2,5 a 3,25 | 6, (4,2), (6,2) | −2 a +1 |
| 8/3 | triplete de SU(3)₁ oculto | siempre positiva, +7 a +38 |

Es lo que se espera en teoría de campos: los lazos de bosones de fuerza suben la masa y los de Yukawa la bajan. La correlación con C₂ es solo 0,46. *Numerical en este modelo; heuristic como regla.*

**Consecuencia para la cola de candidatos.** Un triplete de un factor SU(3)₂ puro, sin carga oculta, tiene C₂ = 4/3, entre el doblete y el 4. La regla sugiere que los tripletes de tipo d de la fila 169 son candidatos a taquión tanto o más que aquí. *Conjecture.* Los que llevan además carga de un SU(2) oculto (C₂ = 25/12) están mejor.

**No hay razón general que cierre la clase.** Lo que sí es general es el criterio: si no hay cúbicos entre neutros, basta una dirección neutra sin D y con Σ|φ|²μ < 0 para que no haya vacío cerca del origen. Con muchos neutros y masas de los dos signos eso es fácil que ocurra.

## 7. El programa, para otros modelos

`e6_z6i_stability.py FILA` hace todos los pasos. FILA es `3` (tabla de `z6i-class`) o `Y169` (entrada 169 de `e6_z6i_yukawa_orders.json`, con su red, h, δ y torsión).

| comprobado en | espectro y anomalía | covarianza de las funciones de dos puntos | masas |
|---|---|---|---|
| fila 3 | sí | seis grupos de sectores, 10⁻¹³ | sí |
| Y169 | sí: 232 Weyl, 14 raíces, 0 taquiones | seis grupos de sectores, 6·10⁻¹² | no |
| Y114 | sí: 272 Weyl, 12 raíces, 0 taquiones | solo (1,0) | no |

**Tiempo por modelo, un proceso.** Unos 20 minutos los pasos previos. Las masas:

- Fila 3: **3,5 horas** medidas, con 0,3 GB.
- Y169: unas **14 a 18 horas**, estimadas. Tiene 4 veces más términos, y un punto que en la fila 3 tarda 107 s no acabó en 450 s.
- Y114: unas **30 horas**, estimadas (9 veces más términos).

Los seis grupos de sectores son independientes y se pueden repartir. Conviene empezar por los de k par, 0.0 y 2.0: aquí bastan para la dirección de la sección 4.

**Tipo I (SU(5)₂), interrumpido.** Pasa el paso 0: 344 Weyl, 42 vectores, 0 taquiones, segundo método con 0 diferencias, V = +0,01422 M_s⁴. No calculé sus masas porque falla la tabla de Yukawas.

## 8. Reglas escritas antes de calcular (sin cambios)

Modelo: fila 3 de `e6_z6i_class.json` (tipo II). «Neutro» es sin carga bajo SU(3) × SU(2) × U(1)_Y. Las masas van en g²M_s²/(48π²).

- **Paso 0, pasa si:** cero taquiones en los doce sectores; Green-Schwarz con una sola dirección; tres familias netas; bosones de fuerza = Cartan + raíces de la tabla, sin otros en θ³ ni neutros escondidos; un segundo método da el mismo espectro.
- **Paso 1, pasa si:** hay un conjunto de escalares neutros sin masa cuyos vevs dejan exactamente el Modelo Estándar, que anula todos los términos D no anómalos, y la energía a nivel árbol no baja en esas direcciones. Se dirá si queda algún U(1) de más.
- **Paso 2, pasa en el origen si:** a un lazo, FI incluido, ningún escalar con color, con carga eléctrica o doblete débil sin pareja neutra tiene masa² negativa, y algún neutro sí la tiene o el FI lo empuja.
- **Paso 2, segunda oportunidad:** si un cargado es taquiónico, se minimiza el potencial (árbol + masas) solo con neutros encendidos y se calculan las masas² de los cargados. Pasa si todas son positivas más allá del error. Si una es negativa por más que el error, el vacío queda **cerrado** en esa aproximación.
- **Errores:** cada masa lleva el intervalo de dos cortes de integración distintos. Un signo dentro del intervalo se llama «no decidido».
- **Paso 3** es información, no criterio. **Paso 4** solo si pasa el 2.
- Si el tipo II falla, los pasos 0 a 2 en la fila 0 (tipo I).

## 9. Comprobaciones hechas y límites

- **Funciones de dos puntos:** invariantes bajo τ → −1/τ, τ → τ + 1 y las traslaciones de z, con defectos de 10⁻¹³ o menos. Un signo mal puesto entre los 144 pares las rompe (`verify_z6i_masses.py`).
- **Los pares supersimétricos se anulan** (3·10⁻¹⁰ sobre 10⁵) y las funciones de partición son las del motor.
- **D_i:** dos cortes de integración coinciden en cuatro decimales; invariancia modular 4·10⁻¹³.
- **No hay segundo cálculo independiente de las masas.** Las normalizaciones de las dos partes las derivé a mano y concuerdan con R6124 y R6125.
- **Fuera del cálculo:** cuárticos de los sectores de k impar, cuárticos a un lazo, términos de orden mayor, y mezcla entre campos de igual carga más allá de comprobar que es cero en θ².
- **Supuesto:** los cuárticos a nivel árbol entre escalares de k par son los del modelo N = 1 del que sale este. Los fijan las mismas amplitudes de esfera.

## 10. Registros propuestos

| ID | título | estado |
|---|---|---|
| R6230 | Z6-I SU(4)_2 model without supersymmetry: spectrum by two methods, one anomalous U(1), no tree-level tachyon | numerical |
| R6231 | Two-point functions of all massless scalars of a Z6-I model from free fields with shifts: modular covariant | numerical |
| R6232 | One-loop scalar masses of the SU(4)_2 model at the origin: coloured and electrically charged tachyons | numerical |
| R6233 | No vacuum with small neutral vevs in the SU(4)_2 model: a D-flat and cubic-F-flat neutral direction with negative slope | numerical |
| R6234 | One-loop vacuum energy of the SU(4)_2 model at the origin: +0.0180 M_s^4 | numerical |
| R6235 | The smooth part of the scalar masses grows with the nonabelian Casimir in the SU(4)_2 model | heuristic |

R6236 a R6249 quedan libres.

## 11. Siguiente paso exacto

Para la fila 169, los grupos `0.0` y `2.0` de `e6_z6i_masses.py`, y después `flat` de `e6_z6i_vacuum.py` solo con neutros. Si ya hay una dirección plana con pendiente negativa, el modelo queda cerrado cerca del origen sin calcular el resto. Antes conviene mirar, solo con cargas, **si el modelo tiene cúbicos entre tres neutros**: sin ellos nada frena esas direcciones. Es una prueba de segundos y se puede pasar a los 45 espectros.
