# Revisión del modelo 2532 y su energía del vacío

Tarea `model-2532`, opus-5.5-high, 22 de diciembre de 2026.

## 1. Resultado

1. **No he podido romper el modelo.** Tres familias, k_Y/k_2 = 5/3, cargas eléctricas estándar a toda masa, ningún (3,2) con |6Y| = 5 y ningún taquión. El espectro sale igual con dos métodos en tres puntos.
2. **La proyección que elimina los taquiones es correcta.** Hay seis candidatos, siempre los mismos, y θ vale −1 sobre los seis. Tres pruebas independientes fijan ese signo.
3. **La energía del vacío a un lazo es positiva: V = +0,016748 M_s⁴** en el punto racional y +0,020553 M_s⁴ en el interior. En el 610 era negativa en el punto racional.
4. **No es un vacío estable.** En las cuatro direcciones seguras V sube al entrar en la región, así que la fuerza devuelve al borde. Los diez descensos terminan en el muro de taquiones. El único punto estacionario encontrado es una silla. Con V > 0 el dilatón se va hacia acoplamiento débil.
5. **Aquí no hay borde supersimétrico.** Ninguna forma del toro aligera un gravitino. La región sin taquiones es acotada, al contrario que la del 610.

## 2. Comprobaciones

Script: [`verify_2532.py`](../scripts/verify_2532.py).

| prueba | resultado | estado |
|---|---|---|
| ocho sectores, punto racional, enumeración directa contra motor exacto | iguales estado a estado (879 estados) | numerical |
| lo mismo en un punto racional **dentro** de la región | iguales, 0 taquiones | numerical |
| punto interior de `charge-rule` | 202 fermiones, 296 escalares, 0 taquiones | numerical, un método |
| carga eléctrica, un solo signo de la trialidad | 0 fallos en 280 fermiones y 560 escalares; 0 en 202 y 296. Con el signo opuesto, 138 y 300; 84 y 120 | exacto |
| F = t/3 + T₃ + Y como vectores; F² = 4; F·h_θ = 1; F·δ = 0 | sí | exacto |
| k_Y = 10/3, niveles 2 y 2; Y ortogonal a las raíces sin romper | sí | exacto |
| Green y Schwarz en las 14 cargas, con fracciones | se cumple en los dos puntos | exacto |
| Tr Y, Tr Y³ | 0, 0 | exacto |
| anomalía global de SU(2) en los siete SU(2) de raíces | par en todos | exacto |
| covarianza modular en los 144 pares | violación máxima 6 · 10⁻¹³ con ε = −1 y con ε = +1 (usa el motor exacto) | numerical |

**El nombre.** «2532» es el índice en la lista antigua `admissible`, d = (1,1,0,0,1,0,0,1,0,…). El d guardado, (1,1,0,0,0,0,1,1,0,…), es otro miembro de la misma clase de Weyl y no está en esa lista. He calculado los dos: mismo espectro, con ε = −1 en ambos.

## 3. Los taquiones que θ elimina

Los seis candidatos están en el sector θ²h. Tienen p_R = 0, r = (0, 1/3, −1/3, 0) y α′m² = −2/3. θ deja fijo cada uno de ellos, con valor propio +1 si s = +1 y −1 si s = −1 (s es la torsión discreta). Con s = −1 no queda ninguno. No llevan momento en el toro, así que esto no cambia al moverlo.

Que el signo sea ese se comprueba de tres maneras:

1. **Transformación modular directa.** La traza de θ en los sectores h, θ²h y θ³h tiene que ser la transformada de la traza de h en el sector θ. En τ = 0,13 + 1,07i la diferencia relativa es 1 · 10⁻¹⁴, 3 · 10⁻¹³ y 6 · 10⁻¹³. Solo queda libre un signo común, ε. Este d tiene 2δ·h_θ = 7, impar: sin la corrección de fase e(−δ·h_θ) de `charge-rule` el signo saldría al revés.
2. **Las anomalías.** Si se cambia el signo de θ solo en h, la relación de Green y Schwarz falla en 12. Solo en θ²h, falla en 6,7. Solo en θ³h, las multiplicidades dejan de ser enteras. El mismo operador que elimina los taquiones es el que da los fermiones correctos.
3. **El motor exacto** con ε = −1 da cero taquiones en los ocho sectores, y la función de partición completa no tiene término taquiónico (2 · 10⁻⁷).

Con ε = +1 los seis taquiones sobreviven. **ε no es aquí una elección de espejo.**

## 4. Por qué se salva de R6049

R6049 dice que tres familias de quarks obligan a un triplete débil quiral con Y = −1. En los modelos de R6049 recalculados aquí (109, 211 y 1325) los tres dobletes de quarks netos vienen del sector θ³, y hay un solo triplete neto con carga.

En el 2532 los tres dobletes vienen del sector **θh**. Hay cuatro tripletes:

| 6Y | sector | cargas bajo los U(1) |
|---:|---|---|
| −6 | h | T |
| +6 | h | −T, exactamente |
| 0 | h | otra |
| 0 | θ³ | ninguna |

Los dos primeros son conjugados bajo **todas** las cargas. La identidad de R6049 no se cumple: el mejor ajuste deja un residuo 0,44. El triplete con Y = −1 sigue ahí, pero con su pareja, y ninguna simetría gauge prohíbe su masa. *Estado: numerical.* No es una demostración de cuándo aparece la pareja.

## 5. Espectro completo

Fermiones de Weyl izquierdos; «a + b» son a multipletes y b conjugados.

| | punto racional | punto interior | plano racional interior |
|---|---:|---:|---:|
| grupo | SU(3)_c × SU(2)_w × SU(3) × U(1)⁹ | SU(3)_c × SU(2)_w × U(1)¹¹ | igual que el interior |
| fermiones | 280 | 202 | 226 |
| Q | 7 + 4 | 4 + 1 | 5 + 2 |
| uᶜ | 4 + 1 | 4 + 1 | 4 + 1 |
| dᶜ | 9 + 6 | 6 + 3 | 7 + 4 |
| L | 8 + 5 | 8 + 5 | 8 + 5 |
| eᶜ | 5 + 2 | 5 + 2 | 5 + 2 |
| (3,2) con 6Y = ±5 | 0 | 0 | 0 |
| (6,1) con 6Y = −4, y conjugado | 1 + 1 | 1 + 1 | 1 + 1 |
| (1,3) con 6Y = ±6 | 1 + 1 | 1 + 1 | 1 + 1 |
| octete, triplete neutro, singlete neutro | 1, 2, 89 | 1, 2, 65 | 1, 2, 71 |
| familias netas | 3 | 3 | 3 |
| escalares reales | 560 | 296 | 320 |
| dobletes complejos tipo Higgs | 11 | 11 | 11 |
| escalares complejos (3,2) con 6Y = 1 | 9 | 3 | 3 |
| escalares complejos dᶜ, uᶜ, eᶜ | 21, 11, 25 | 9, 5, 7 | 11, 5, 7 |
| triplete débil y octete escalares, reales | 2, 2 | 2, 2 | 2, 2 |
| singletes escalares reales neutros | 144 | 96 | 108 |
| N_b − N_f | 60 | −60 | −84 |

El grupo incluye Y entre los U(1). Uno de ellos es anómalo. **Quedan escalares con color y carga sin masa**, que pueden mediar la desintegración del protón; no lo he estudiado.

## 6. Energía del vacío

Script: [`e6_vacuum_2532.py`](../scripts/e6_vacuum_2532.py). Convención de R6053: V = −(M⁴/2) I, M = M_s/2π.

**Una diferencia con el 610.** Z = C(τ) + Σ_c F_c(τ) Θ_c. C recoge las trazas con una potencia impar de θ y no depende del toro. En el 610 es cero. Aquí no: vale −6 en el nivel de los taquiones y −48 en el nivel sin masa. F₀ contiene +6 taquiones, y solo la suma es finita. El código de R6053 aplicado sin más da −∞; hay que integrar F₀ + C juntos.

| control | resultado |
|---|---|
| invariancia modular de Z, T y S | 2 · 10⁻¹¹, 1 · 10⁻¹² |
| mismo orbifold sin h | 4 · 10⁻¹² |
| I en el punto racional: integral directa de Z / suma por clases | −52,20624 / −52,206 |
| N_b − N_f a partir de Z / contando estados | 60 y −60 / 60 y −60 |

| punto | I | V/M_s⁴ | \|dV\|/M_s⁴ | escalar vigilado más ligero, α′m² |
|---|---:|---:|---:|---:|
| racional | −52,206 | +0,016748 | en el borde | 0 |
| interior | −64,066 | +0,020553 | 0,0060 | 0,116 |
| plano racional interior | −63,714 | +0,020440 | 0,0037 | 0,083 |
| silla | −63,233 | +0,020286 | < 10⁻⁵ | 0,058 |

* **Direcciones seguras.** En tres direcciones al azar de las cuatro, V sube de 0,0167 a unos 0,020 entre longitud 0 y 0,7. Después aparece un taquión. *La región no atrae: expulsa hacia el punto racional, que está en su borde.*
* **Descensos.** Uno en las 16 direcciones y nueve en las diez direcciones que conservan SU(3)_c × SU(2)_w, todos hasta el muro, donde V vale entre 0,0185 y 0,0208.
* **Punto estacionario.** Doce inicios en las diez direcciones que conservan SU(3)_c × SU(2)_w, la mitad subiendo V antes de aplicar Newton. Siete acaban en el mismo punto, V = +0,020286, donde se anula el gradiente en las 16 direcciones. Los otros cinco acaban en el muro. V sube en tres direcciones y baja en trece. **Es una silla.**
* **Signo.** V > 0 en todos los puntos calculados, entre 0,0167 y 0,0220. No está demostrado para toda la región.
* **Dilatón.** V_E = (V/M_s⁴) g⁴ M_P⁴/16. Con V > 0 la energía baja al bajar g: la teoría se va a acoplamiento débil. No hay solución estática a este orden.

## 7. No hay borde supersimétrico y la región es acotada

**Ningún gravitino ligero.** Un gravitino necesita p_L = 0. Su momento tendría que ser un vector de Γ + δ sin componente en I. La componente de Γ en I recorre I\*, así que haría falta δ ∈ I\*. Pero δ·e₉ y δ·e₁₀ valen 1/2 módulo 1, con e₉ y e₁₀ de la base de I (fracciones exactas). Por tanto no hay gravitino en ningún punto del espacio de módulos del toro, ni en sus límites. En el 610, δ sí está en I\*. *Estado: symbolic.*

**Región acotada.** Sea w ≠ 0 un vector de N (la red donde θ = −1) con w² = 0, y p uno de los seis candidatos. También p ± w cumplen el ajuste de niveles, y θ los intercambia. De cada pareja sobrevive una combinación, valga θ lo que valga en p. Su masa es

α′m² = 2 (w_R² − 1/3).

Si w_R² < 1/3 hay un taquión. Luego **en toda la región sin taquiones w_R² ≥ 1/3 para todo vector nulo de N**. Al ir a infinito en el espacio de módulos siempre se acorta algún vector nulo (criterio de compacidad de Mahler, con N de forma entera). La región tiene, pues, cierre compacto módulo dualidades. *Estado: symbolic, con el criterio de Mahler como resultado conocido.*

Dos consecuencias:

* No hay una salida hacia V → 0 como en el 610.
* V es finita y continua hasta el muro, así que alcanza su mínimo en el cierre de la región: en un punto estacionario interior o en el muro. Todo lo calculado apunta al muro. *No está demostrado.*

**Tamaño.**

| medida | valor |
|---|---:|
| radio garantizado alrededor del punto interior, ½ ln(1 + α′m²/2) | 0,028 |
| distancia al muro en 60 direcciones al azar | 0,070 a 0,224, mediana 0,093 |
| desde el punto racional, 40 direcciones seguras al azar | 0,56 a 2,49, mediana 0,66 |
| menor w_R² en el punto interior | 1,62 |

Es una región pequeña.

## 8. Límites

* Nivel árbol para el espectro y un lazo para V. No están los escalares cargados ni su potencial.
* La red, el giro y h_θ son los de R5031. No se han vuelto a deducir.
* La búsqueda de puntos estacionarios es local, y solo en las direcciones que conservan SU(3)_c × SU(2)_w.
* En el punto racional hay un término cúbico no nulo (los tensores t vienen en parejas, R6060, con rango 12), así que ese punto es una silla a nivel árbol, igual que los de R6061.
* No se han mirado Yukawas, masas de exóticos ni protón.
* El cálculo lo ha hecho la misma línea que propuso el modelo. Falta una revisión externa.

## 9. Propuesta de registro (en inglés)

1. *Independent check of model 2532...* con el espectro, la proyección y los puntos.
2. *One-loop vacuum energy of model 2532 is positive...*
3. *Model 2532 has no supersymmetric boundary and its tachyon-free region is relatively compact.* `symbolic`.

## 10. Siguiente paso exacto

Reglas de selección de masas y Yukawas del 2532 en el punto interior, empezando por la pareja de tripletes con 6Y = ±6, la pareja de sextetes y las parejas sobrantes 1 Q, 1 uᶜ, 3 dᶜ, 5 L y 2 eᶜ. Después, qué escalares con color acoplan a dos familias (protón).
