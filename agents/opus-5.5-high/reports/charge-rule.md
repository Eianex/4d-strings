# Elegir primero las cargas eléctricas: un modelo con una región sin taquiones

Tarea `charge-rule`, opus-5.5-high, 22 de diciembre de 2026.

## 1. Resultado

1. **Hay un modelo de tres familias que no está pegado a los taquiones.** Es el desplazamiento **2532 de la órbita 0, con ε = −1**. En el punto racional tiene 4 direcciones seguras entre los 16 módulos del toro. Al avanzar por ellas se llega a un punto con un entorno abierto sin taquiones: ocho pasos al azar en las 16 direcciones no crean ninguno. Los modelos 610 y 629 no tienen ninguna dirección segura.
2. **También es más limpio.** El grupo es SU(3) × SU(2) × U(1)_Y como factores propios, con un SU(3) oculto neutro. No tiene el exótico (3,2) con |6Y| = 5. Cumple k_Y/k_2 = 5/3 y tiene cargas eléctricas estándar a toda masa.
3. **En la órbita 5, los desplazamientos que faltaban no dan nada mejor.** Se han mirado todas las clases compatibles con F, con las dos torsiones. Solo una de las clases nuevas tiene tres familias, y su espectro es el del 629.
4. **Lo que sí faltaba en la órbita 5 era ε = −1.** El desplazamiento **945 con ε = −1** da tres familias con 240 fermiones y 13 parejas sobrantes, frente a 41 en el 610. Tiene una pareja (3,2) con |6Y| = 5, ninguna dirección segura y el SU(2) débil dentro de un SU(3) sin romper.
5. **Solo las órbitas 0, 1 y 5 tienen un F así.** En las órbitas 2, 3, 4 y 6 no existe ninguno con k_Y/k_2 = 5/3.

Todo es a nivel árbol. **No está demostrado que haya un vacío estable:** falta la energía a un lazo, que decide hacia dónde se mueven los módulos y el dilatón.

## 2. Método

R6052: Q + t/3 = p·F es entero en todos los sectores si F está en I y F·h_θ, F·δ son enteros. F es la suma de tres vectores ortogonales: la parte de color (norma 2k₃/3), la raíz débil (norma k₂/2) e Y (norma k_Y/2). Con niveles (2, 2) y k_Y = 10/3, F² = 4.

1. Se listan los F de I con F² = 4 y F·h_θ entero.
2. Se toma un representante por clase de Weyl de la lista completa de δ. Conjugar por el grupo gauge da el mismo modelo.
3. Se guardan los δ con F·δ entero y con color y raíz débil sin romper.
4. Se calcula el espectro con la enumeración sector a sector de `verify_610_hamiltonian.py`: entre 3 y 15 segundos por modelo.

**Control de la enumeración.** Coincide con los fermiones del motor exacto en 15 modelos guardados (8 de la órbita 5 y 7 de la 3). Los modelos 945 y 2532 se han repetido enteros con el motor exacto: mismos fermiones, ningún taquión, covarianza modular 5·10⁻¹⁴ (8 pares) y 3·10⁻¹³ (8 pares).

**Corrección del script.** Con 2δ·h_θ impar, la acción de θ en los sectores torcidos por h necesita e((p − δ)·h_θ), no e(p·h_θ). En el 610 δ·h_θ es entero, así que R6051 no cambia; repetido, siguen saliendo cero diferencias.

## 3. En qué órbitas existe F

Enumeración completa de los vectores con F² ≤ 6 y F·h_θ entero, con color en un SU(3) y el débil en una raíz de otro factor:

| órbita | niveles de los SU(3) | F² = 4 con k_Y/k_2 = 5/3 | otras posibilidades con F² = 4 |
|---:|---|---|---|
| 0, 1 | 2, 2, 2 | **sí** | – |
| 2, 6 | 1, 2, 2, 2, 2, 1 | no | k_Y/k_2 = 7/3 con niveles (1, 2); 13/3; 17/3 |
| 3 | 2, 1, 2, 1 y dos SU(2) | no | las mismas |
| 4 | 1, 2, 2, 1 | no | las mismas |
| 5 | 2, 2, 2, 2, 1 | **sí** | 7/3 con (1, 2); 13/3 con (2, 1) |

Con niveles (1, 2), (2, 1) o (1, 1), la proporción 5/3 pide F² = 10/3, 8/3 o 2. Los dos primeros no son enteros pares; el tercero sería una raíz que mezcla color y débil. Por tanto, **en las órbitas 2, 3, 4 y 6 todo modelo de este tipo con k_Y/k_2 = 5/3 tiene cargas fraccionarias en algún nivel de masa**, sea cual sea δ. *Estado: numerical (enumeración entera) más un argumento corto.* No cubre un SU(2) débil diagonal entre dos factores.

## 4. Órbita 5 completa

132 vectores F; 223 de las 255 clases de δ admiten alguno, y entre ellas las 18 que `admissible` no toca. De los 446 casos (δ, ε), 111 no tienen taquión, con 15 espectros distintos. **Los 111 tienen dimensión segura 0.**

| tres familias | casos | fermiones | escalares reales | N_b − N_f | parejas Q, uᶜ, dᶜ, L, eᶜ | (3,2)₅ | SU(2) débil |
|---|---:|---:|---:|---:|---|---:|---|
| **945, ε = −1** | 9 | 240 | 720 | 316 | 1, 0, 6, 5, 0 | 1 | dentro de un SU(3) |
| 629 | 6 (2 en una clase nueva) | 392 | 1208 | 508 | 1, 4, 12, 13, 4 | 3 | dentro de un SU(3) |
| 610 | 12 | 400 | 1084 | 352 | 2, 2, 14, 20, 2 | 1 | factor propio |

No hay ningún modelo de tres familias sin (3,2)₅ en la órbita 5.

**Por qué no se había visto el 945.** Hay vectores de red que podrían dar un taquión, y antes se descartaba el modelo por eso. Con ε = −1 la proyección por θ los elimina. Con ε = +1 quedan 8 taquiones. **ε no es siempre una imagen especular.** Son los casos «sin decidir» de `no-susy-sweep`; en la órbita 5 quedan resueltos para los δ compatibles con F.

## 5. El modelo 2532 de la órbita 0

d = (1,1,0,0,0,0,1,1,0,0,0,0,0,0), representante (3,1,0,0,0,0,1,1,0,…,0), ε = −1. Color es el factor 2 y débil el factor 0.

F = (0,1,−2,−1,−1,−1,−1,−1,0,0,0,0,0,0), con F·h_θ = 1 y F·δ = 0.

6Y = (0,4,−8,−3,−3,−2,−2,−6,0,0,0,0,0,0).

| | punto racional | punto interior |
|---|---|---|
| grupo gauge | SU(3)_c × SU(2)_w × SU(3) × U(1)⁹ | SU(3)_c × SU(2)_w × U(1)¹¹ |
| fermiones izquierdos | 280 | 202 |
| escalares reales | 560 | 296 |
| N_b − N_f (sin masa) | 60 | −60 |
| Q, uᶜ, dᶜ, L, eᶜ | 7+4, 4+1, 9+6, 8+5, 5+2 | 4+1, 4+1, 6+3, 8+5, 5+2 |
| (3,2) con 6Y = ±5 | ninguno | ninguno |
| otras parejas | una (6,1) con 6Y = ∓4 y una (1,3) con 6Y = ±6 | las mismas |
| reales | octete 1, triplete débil 2, singletes neutros 89 | 1, 2 y 65 |
| dobletes de Higgs complejos (escalares) | 11 | 11 |

Los U(1) incluyen Y. En los dos puntos la relación de Green y Schwarz se cumple (violación 5·10⁻¹⁴ en el interior; en el racional solo se ha exigido menos de 10⁻⁶) y Tr Y = 0.

El mismo espectro aparece en 6 casos: el 2532 y el 2454 en la órbita 0, y cuatro clases de la órbita 1 (1862, 3191, 2302 y una que no está en la lista antigua). Con ε = +1 el 2532 tiene taquiones.

### La región sin taquiones

* Un taquión nace de un escalar sin masa con p_R ≠ 0. Un movimiento ε de los módulos cambia p_R² en 2 t·ε más un término de segundo orden **positivo**, con t = p_L ⊗ p_R. Si t·ε = 0 para todos, esos escalares ganan masa.
* En el sector h no hay escalares de ese tipo. En θ²h hay 85 tensores distintos, de rango 12. Quedan 16 − 12 = **4 direcciones seguras**. La idea del cálculo es de la rama `yukawa-610`.
* **Comprobación a distancia finita.** Con el movimiento completo y todos los sectores: en tres direcciones seguras al azar no aparece ningún taquión para longitudes 0,05, 0,15, 0,3 y 0,6. A longitud 1 dos de las tres sí tienen. Una dirección cualquiera los crea ya a 0,05.
* **Punto interior** (longitud 0,65). El menor p_R² peligroso supera el umbral en 0,058. Ocho pasos al azar de longitud 0,01 y ocho de 0,02 en las 16 direcciones dan cero taquiones. Como la desigualdad es estricta y solo intervienen un número finito de vectores cercanos al umbral, hay un entorno abierto.
* La red no cambia al mover los módulos, así que la regla de cargas eléctricas sigue valiendo.

*Estado: numerical. El entorno abierto usa además el argumento corto anterior.*

## 6. Órbitas 0 y 1: muestra

| | clases con F | calculadas | casos sin taquión | tres familias | dimensión segura |
|---|---:|---:|---:|---|---|
| órbita 0 | 1119 | 103 | 65 de 206 | 2 | 4 en 8 casos, entre ellos los dos de tres familias; 0 en el resto |
| órbita 1 | 1119 | 60, al azar | 12 de 120 | 4 | 4 en los cuatro de tres familias; 0 en el resto |

En la órbita 0 la muestra son 40 clases al azar más las clases de R6048 sin candidato a taquión permanente que admiten F (66). Incluye las 22 que faltaban: ninguna da tres familias completas con F.

**Quedan sin mirar 1016 clases de la órbita 0 y 1059 de la 1.**

## 7. Un error más en R6048

El texto dice que 262 desplazamientos (765 en la lista completa) «no tienen taquión permanente» y da por perdidos los demás. Lo que se cuenta son **candidatos**: vectores de red que podrían dar un taquión. La proyección por θ elimina algunos. El 2532 está entre los descartados y no tiene taquiones con ε = −1. De 37 clases descartadas que he calculado, 5 son buenas. Hay que cambiar «sin taquión permanente» por «sin candidato a taquión permanente» en R6048, en la sección 48 de la nota, en PROGRESS y en DIVULGACION. R6049 vale para sus doce modelos, pero no para toda la órbita 0.

## 8. Estado de cada afirmación

| afirmación | estado |
|---|---|
| espectros y ausencia de taquiones de 2532 y 945 en el punto racional | numerical, dos métodos |
| punto interior del 2532: espectro y pasos al azar | numerical, un método |
| entorno abierto sin taquiones | numerical y argumento corto |
| cargas eléctricas estándar a toda masa | symbolic (R6052 con estos F) |
| órbitas 2, 3, 4 y 6 sin F | numerical, enumeración completa |
| los seis casos del 2532 son el mismo modelo | conjecture: coinciden el espectro bajo el Modelo Estándar y la dimensión segura |
| el 2532 es un vacío estable | **no estudiado** |

## 9. Límites

* Nivel árbol. Los módulos no están fijados, y en el punto interior tampoco. El signo de N_b − N_f cambia entre los dos puntos, pero la energía del vacío no se deduce solo de los estados sin masa.
* Los escalares sin masa pueden recibir masa² negativa de los lazos.
* Solo k_Y = 10/3 con color y débil a nivel 2, y el débil en una raíz.
* Las dimensiones seguras cubren los 16 módulos del toro, no los escalares cargados.
* No se han mirado Yukawas ni protón en el 2532.
* Qué candidatos a taquión elimina θ depende de las fases de los sectores θ² y θ³; el motor exacto las confirma en 945 y 2532 en el punto racional.

## 10. Propuesta de registro (en inglés)

1. *Non-supersymmetric model with three net Standard Model families and an open tachyon-free region: transposition orbit 0, shift 2532, eps = -1. Gauge group SU(3)_c x SU(2)_w x SU(3) x U(1)^9 at the rational point, 280 left-handed fermions, k_Y/k_2 = 5/3, no fractional charges at any mass level, no (3,2) with |6Y| = 5. Four of the 16 torus moduli are safe at first order; along them there is a point with three families, 202 fermions and no tachyon in a neighbourhood. Tree level.* Estado: `numerical`. Depende de R6048 y R6052.
2. *An F vector with F^2 = 4 and k_Y/k_2 = 5/3 at levels (2, 2) exists only in the transposition orbits 0, 1 and 5. In orbit 5 all the compatible shifts give three spectra with three families, all without safe directions.* Estado: `numerical`.

## 11. Siguiente paso exacto

1. Energía del vacío a un lazo del 2532 (órbita 0, ε = −1) en el punto racional y a lo largo de las 4 direcciones seguras, para ver si la región interior atrae o expulsa. Hace falta la suma de red con los módulos movidos (`e6_charge_rule.boosted`).
2. Reglas de selección de los Yukawas del 2532 en el punto interior, donde quedan 4+1 dobletes Q y 4+1 uᶜ.
3. Corregir R6048 como se dice en la sección 7.

## Reproducir

* [`e6_charge_rule.py`](../scripts/e6_charge_rule.py): búsqueda. Órbita 5 completa en 40 min con un proceso.
* [`e6_charge_rule_model.py`](../scripts/e6_charge_rule_model.py): los dos modelos y el punto interior, 4 min. Datos en [`e6_charge_rule.json`](../data/e6_charge_rule.json).
* La muestra de la órbita 0 usa `--sample 40 --extra` con los 765 desplazamientos de `survivors`; la de la órbita 1, `--sample 60`. La repetición con el motor exacto se hizo con código auxiliar sobre `e6_no_susy.sector` y `Split.closure`.
