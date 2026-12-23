# Masas exactas de P2: el veredicto en contra se mantiene

Tarea `exact-masses-p2`, opus-5.5-high, 23 de diciembre de 2026. Continúa [`fi-sign-p.md`](fi-sign-p.md) y comprueba un punto de `models-p2-p3.md` (PR #854). m₃/₂ es la masa del gravitino, M_s² = 1/α'. Las masas al cuadrado van en unidades g²M_s²/(48π²).

**Vocabulario.** Las cuatro dimensiones salen de un segmento de cinco. Hay escalares en sus dos **extremos** y escalares en el **interior**. FI es la masa que da la carga del U(1) anómalo; T₀ y T₁ son los trozos de esa traza en cada extremo. φ es el escalar neutro que cancela T₀ + T₁.

## Resultado

1. **P2 sigue descartado.** `models-p2-p3.md` decía, con teoría de campos, que un escalar del interior siente q·(T₀ − T₁), que φ no cancela. La función de un punto de cuerda lo confirma en signo y tamaño. A m₃/₂ = 0,316 M_s:

   | Escalar del interior | Teoría de campos | Cuerda (función de un punto) |
   |---|---:|---:|
   | Neutro | −18 | **−16,80** |
   | Con color (tipo Q y d̄) | −6 | **−4,42** |

2. **¿Siguen positivos todos los cargados? No, por los del interior con color.** En los extremos, los cargados del sector θ³ sí son positivos a 0,25, 0,316 y 0,35 M_s, con las cinco colas probadas. Los del sector θ, donde está el más bajo de la fórmula (+2,17), **no están calculados**.
3. **La fórmula de orden dominante aguanta en θ³ hasta 0,35 M_s**, casi en la pared del taquión (0,354 M_s). Los cargados cambian menos de 0,5 y los neutros hasta 2. φ queda más negativo: −11,7 en vez de −10,4 a 0,316 M_s.
4. **El método queda listo para otros modelos**, con un ingrediente que faltaba: la torre de estados ligeros del círculo, que lleva el término FI del otro extremo.

## 1. El escalar del interior

**Por qué basta la función de un punto.** El orbifold de P2 contiene dos orbifolds supersimétricos, uno por extremo: el que genera θ y el que genera θ·(−1)^F·h.

* En cada uno, un lazo solo da a un escalar sin masa el término FI. Ese término es exactamente el polo Σᵢ rᵢ q·Dᵢ, con Dᵢ la función de un punto de la corriente por ψᵢψ̄ᵢ y rᵢ el momento derecho del escalar.
* Las demás parejas modulares sin θ dependen del toro y van con m₃/₂². Las que mezclan un giro impar con h se anulan sin inserciones.
* Un escalar del interior, r = (−1, 0, 0), (0, −1, 0) o (−2/3, −1/3, 0), es quiral para la primera supersimetría y antiquiral para la segunda. De ahí sale el signo menos entre T₀ y T₁.

El cálculo suma todas las parejas a la vez, sin usar este argumento. *numerical para Dᵢ; el argumento es heuristic*

| m₃/₂ / M_s | 0,2 | 0,25 | 0,316 | 0,349 | q·(T₀ − T₁) |
|---|---:|---:|---:|---:|---:|
| Neutro | −17,45 | −17,18 | −16,80 | −16,59 | −18 |
| Con color, Q y d̄ | −5,38 | −5,02 | −4,42 | −4,05 | −6 |
| Sus conjugados, Q̄ y dᶜ | 6,62 | 6,98 | 7,58 | 7,95 | 6 |
| Neutros de θ⁴ (6) | 17,9 | 17,8 a 17,9 | 17,7 a 17,9 | 17,5 a 17,8 | 18 |
| Neutros del sector sin giro (3) | 18,55 | 18,82 | 19,20 | 19,41 | 18 |

La diferencia con la última columna baja con m₃/₂, como debe hacer una corrección por rotura de supersimetría.

**Con φ encendido.** Sumo los otros dos trozos de `models-p2-p3.md`: φ con w = 10,35, y la parte de un lazo con los vectores sin masa. Quedan unos −10,3 para el neutro (antes −11,5) y −6,8 para el de color (antes −8,4). *heuristic: esos dos trozos no son una amplitud de cuerda.* Haría falta una corrección de +7 en el de color para cambiar el veredicto.

**Lo que falta:** la parte lisa de la función de dos puntos del escalar del interior no está calculada. La teoría de campos le da entre +1 y +5.

## 2. Los escalares de los extremos, sector θ³

La masa exacta es polo + ∫ sobre el dominio fundamental. En cada fila, primero la fórmula y luego la integral con cola estándar; entre corchetes, el intervalo de las cinco colas.

| Escalar | 0,25: fórmula | exacta | 0,316: fórmula | exacta | 0,349: fórmula | exacta |
|---|---:|---|---:|---|---:|---|
| Q̄ (248) | 2,88 | 2,95 [1,5; 3,5] | 4,72 | 5,01 [4,2; 5,9] | 5,81 | 6,22 [6,1; 7,4] |
| Q (264), d̄ (275) | 3,20 | 3,25 [2,2; 3,7] | 5,11 | 5,34 [4,8; 6,1] | 6,24 | 6,51 [6,5; 7,6] |
| Q̄ (316) | 5,57 | 5,50 [4,0; 5,5] | 7,14 | 7,21 [6,5; 7,7] | 8,07 | 8,16 [8,1; 9,1] |
| Q̄ (263) | 9,48 | 9,29 [6,8; 9,3] | 11,52 | 11,29 [10,1; 11,5] | 12,70 | 12,38 [12,3; 13,5] |
| **φ** (256) | −10,89 | −11,24 [−21,6; −11,2] | −10,35 | −11,65 [−17,1; −11,7] | −10,06 | −12,02 [−12,0; −10,1] |
| Neutro (318, 329) | −5,16 | −5,45 [−8,4; −5,5] | −2,86 | −3,59 [−5,4; −3,5] | −1,51 | −2,46 [−2,8; −1,8] |
| Neutro (259) | 0,96 | 0,68 [−1,7; 0,7] | 1,53 | 0,82 [0,0; 0,9] | 1,87 | 0,95 [0,9; 1,5] |
| Neutro (314) | 3,02 | 2,65 [0,5; 2,7] | 3,12 | 2,32 [1,8; 2,3] | 3,21 | 2,18 [2,2; 2,6] |
| Neutro (251) | 8,34 | 8,05 [5,3; 8,1] | 9,90 | 9,24 [7,8; 9,3] | 10,86 | 9,92 [9,8; 11,0] |
| Neutro (323) | 9,96 | 9,52 [5,8; 9,5] | 10,53 | 9,77 [8,9; 9,8] | 10,87 | 9,89 [9,9; 10,4] |

Son masas en el origen, con φ apagado. *numerical*

**Cómo leer los corchetes.** La integral directa llega hasta τ₂ = 2,36. Más allá uso la forma de la fórmula: tres colas con su amplitud teórica y dos con la amplitud ajustada a los datos.

* **A 0,349 y 0,316 es una prueba real**, más débil a 0,316. Ahí la integral directa pesa.
* **A 0,25 apenas lo es, y a 0,2 no lo es.** Casi toda la masa viene de τ₂ mayores, así que la coincidencia es en gran parte de entrada. A 0,2 las colas ajustadas dan valores absurdos, de hasta −40, porque la señal queda bajo el ruido. Están en los datos, pero no los uso.
* Elegí la cola estándar porque su amplitud está deducida, no por el resultado.

**Qué condensa.** En θ³, φ y el neutro 318/329. La fórmula da ya esos dos signos. No he vuelto a minimizar el vacío con las masas exactas. Con q_φ² = 1, φ solo iría a w ≈ 11,7 en vez de 10,35, con un intervalo de 11,7 a 17. No he evaluado con masas exactas ningún escalar que rompa el SU(3) débil: los candidatos están en θ. `models-p2-p3.md` ya da que en P2 ningún vev neutro D-plano puede romperlo.

## 3. El término FI del otro extremo

El polo solo da el trozo de FI del extremo propio. El otro sale de la zona z → 0, donde se intercambia la torre del círculo ligero. Sus vectores nulos tienen p² = 4k²y_n², con y_n² = m₃/₂²/(2M_s²). Cada uno entra con un coeficiente pequeño, pero la suma integrada no lo es:

2π Σⱼ Cⱼ Σₖ (−1)ᵏ (μⱼ r)^(4k²y_n²) → −π Σⱼ Cⱼ.

Si el FI es T₀ + T₁, debe salir Σⱼ Cⱼ = −3 q·T_otro/(2F π² τ₂). A τ = 0,25 + 1,2i:

| | 248 | 251 | 256 | 264 | 314 | Esperado |
|---|---:|---:|---:|---:|---:|---:|
| \|Σ C / q·T_otro\| | 396 | 398 | 393 | 398 | 399 | 395 |

Los cuatro escalares con q·T_otro = 0 no tienen torre. **Es la primera comprobación con una amplitud de un lazo de que un escalar de un extremo siente T₀ + T₁.** *numerical*

**En la tabla del apartado 2 esa suma está impuesta, no ajustada**, porque los tres Cⱼ son casi indistinguibles entre sí. Por tanto, el FI total de esa tabla no es una prueba independiente: la prueba es esta.

**El modelo 2532 (R6124) no usa esta torre.** Allí el vector nulo más corto tiene p² = 3/2, así que en principio no la necesita. No lo he recalculado.

## 4. El método para θ: campos de giro de orden 6

La función de dos puntos en el toro **sí es factible** con resultados conocidos: las diferenciales con cortes de Atick, Dixon, Griffin y Nemeschansky (Nucl. Phys. B298 (1988) 1, SLAC-PUB-4273, abierto, ecs. 3.3 a 3.29). Está programada en [`e6_scalar_masses_theta.py`](../scripts/e6_scalar_masses_theta.py):

* cada carga tiene un solo punto fijo, y las 36 parejas (θᵃ, θᵇ) son imágenes de una sola función bajo z → z + m + nτ;
* cumple las dos transformaciones modulares y z → −z con error 10⁻¹², en cuatro escalares de θ y θh;
* con orden 2 reproduce el código de θ³, con error de 10⁻⁹ a 3·10⁻⁷. *numerical*

**No he hecho su integral en τ.** Paré al cerrarse la tarea. Costaría unas 3 horas con la máquina libre.

## 5. Fallos encontrados por el camino

* **Puntos de cuadratura.** Los puntos en z heredados de 2532 no respetan las reflexiones. Los niveles no físicos, de tamaño e^(2πτ₂), no se cancelaban, y el error superaba a la señal desde τ₂ ≈ 1,5. Con puntos simétricos la cancelación es exacta. En 2532 se usaron los puntos antiguos con τ₂ < 3: **conviene repetir algún nodo alto de 2532** antes de apoyarse en R6124.
* **La torre del apartado 3** faltaba en la primera versión.
* **Los dos nodos de τ₂ = 3,5** se pierden por redondeo: hay que cancelar 10¹⁰ contra 10³. No se usan.

## 6. Límites

* Un lazo, con m₃/₂ y el toro fijados a mano. El toro es el del valle de `fi-sign-p.md`; al cambiar m₃/₂ solo muevo y_n.
* Los errores de los corchetes son diferencias entre colas, no cotas.
* Sin calcular: sector θ, parte lisa de los escalares del interior, y P3.
* La función de un punto se ha calculado solo en P2. El argumento del apartado 1 vale igual en P y P3, pero allí no hay número de cuerda.

## 7. Títulos propuestos para el registro

1. *In model P2 the exact one-loop string one-point functions give the massless 5D scalars the pole mass q.(T_0 − T_1) up to corrections that vanish with m_3/2: −16.80 (neutral) and −4.42 (coloured) at m_3/2 = 0.316 M_s, in units g² M_s²/(48 pi²).*
2. *The torus two-point function of a theta³ scalar of P2 contains the Fayet-Iliopoulos term of the opposite end, through the tower of the light circle at z → 0, with the coefficient of T_0 + T_1 within 1.2 %.*
3. *Theta³ scalars of P2: the leading formula in m_3/2 agrees with the torus integral within 0.5 for charged and 2 for neutral scalars up to m_3/2 = 0.349 M_s; tail beyond tau_2 = 2.36 modelled.*

## 8. Siguiente paso exacto

Buscar valles sin hipermultipletes ligeros en el interior, usando la función de un punto como filtro. Antes, repetir con puntos simétricos los nodos de τ₂ > 1,5 de 2532, que es lo único ya registrado que puede verse afectado.

## Archivos

[`e6_scalar_masses_p2.py`](../scripts/e6_scalar_masses_p2.py) (órdenes `model`, `tadpole`, `build`, `tower`, `report`), [`e6_scalar_masses_theta.py`](../scripts/e6_scalar_masses_theta.py), datos [`e6_scalar_masses_p2.json`](../data/e6_scalar_masses_p2.json). Los campos se numeran como en `x.states.S`.
