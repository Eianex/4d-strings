# El signo del término de Fayet-Iliopoulos en P y sus parientes

Tarea `fi-sign-p`, opus-5.5-high, 23 de diciembre de 2026. Continúa [`valley-p.md`](valley-p.md) y [`parent-first.md`](parent-first.md). m₃/₂ es la masa del gravitino, M_s² = 1/α'. Las masas al cuadrado van en unidades g²M_s²/(48π²) y las amplitudes en w = 48π²|φ|²/M_s². Valle: m₃/₂ = 0,316 M_s.

## Resultado

1. **El signo es el estándar.** El término de Fayet-Iliopoulos (FI) de `valley-p.md` era correcto en signo y en tamaño. No hay rescate por ese lado.
2. **P, leído como hasta ahora, no sobrevive.** En el valle condensan un eᶜ y dobletes con hipercarga: se rompe el electromagnetismo. Ocurre en los siete valores de m₃/₂ calculados, de 0,05 a 0,35 M_s.
3. **El mismo punto de cuerda admite otra lectura que sí pasa esta prueba, de 0,05 a 0,35 M_s.** El color es uno de los dos SU(3) y el SU(2) débil está dentro del otro. El condensado es neutro y todo escalar cargado tiene masa² positiva.
4. **Hay dos parientes mejores: P2 y otro que llamo P3.** En los dos, un único campo neutro tiene carga exactamente −T/12 y anula casi todo el término FI. Los escalares cargados quedan en +2,17 (P2) y +1,69 (P3) o más.
5. **Ningún pariente carece de U(1) anómalo:** 0 de las 556 combinaciones de tres familias tienen T = 0. Pero en 218 basta un solo campo neutro para cancelar el término.

**El precio.** En las lecturas buenas (P, P2 y P3) el grupo del valle es del tipo SU(3) de color × SU(3) × U(1), con el SU(2) débil dentro del segundo SU(3). Falta romper ese SU(3). Tampoco está fijada m₃/₂.

## 1. El signo y el tamaño

**El signo es el estándar, el que ya usaba `valley-p.md`, y no el opuesto.** Un escalar de carga q_A recibe

m²_A = + g² M_s²/(48π²) · q_A·T,  T = Tr q sobre los fermiones levógiros sin masa en 4D (M_s² = 1/α').

Un escalar cuya carga tiene el signo de la traza gana masa positiva; el de carga opuesta la gana negativa y es el que condensa. 

| Comprobación | Resultado | Estado |
|---|---|---|
| Atick-Dixon-Sen (SLAC-PUB-4235, ec. 3.66) y Sen (SLAC-PUB-4344, ec. 18), abiertos | m² = g h Σ q c con c = (g/192π²) Σ n q h: mismo signo y mismo tamaño | literatura |
| Bucle de campo con ∫_F d²τ/τ₂² = π/3 | g² M_s²/(48π²) q_A·T, positivo | heurístico |
| Consistencia de Green-Schwarz: integrar una pareja con masa λφ | ξ = + g² M_s² Tr Q/(192π²) | simbólico, a mano |
| Traza de carga en el nivel izquierdo 1 de 9 modelos supersimétricos | 0 exacto, con sectores sueltos de hasta 316: la integral de cuerda es la traza sin masa por π/3 | numérico |
| 12 Σ q_a q_b q_c = T_a g_bc + permutaciones, 14 padres × 36 desplazamientos | se cumple con coeficiente positivo, error 1e-12 | numérico |

**Dos extremos del segmento.** El término es la suma de dos trozos locales, T = T_0 + T_1, uno en cada extremo. Un escalar de cualquiera de los dos extremos ve la suma: el modo cero de D distingue los extremos, pero el intercambio de los modos masivos restituye T. Lo comprueba el cuártico a nivel árbol entre extremos opuestos, con el código corregido: a m_{3/2} = 0,158 M_s vale q_A·q_B con error menor que 0,001 en las seis parejas calculadas (0,7497 por 0,75; −0,7503 por −0,75).

**Prueba débil, dicha como tal.** De 503 modelos supersimétricos con T ≠ 0, 489 tienen una dirección D-plana con el signo correcto; 14 no la tienen con los campos del toro genérico, y no se ha mirado si aparece en puntos especiales. Con el signo contrario siempre la hay, trivialmente, así que esta cuenta no decide el signo. Lo deciden las otras cinco filas.

**No abierto.** Los artículos de Dine-Seiberg-Witten y Dine-Ichinose-Seiberg no se pudieron descargar; solo se leyó el resumen del primero.

## 2. El valle de P con el término fijado

**¿Anulaba `valley-p.md` el término FI exactamente? No.** Con campos neutros queda sin anular el 94 % en el valle, porque anularlo del todo cuesta más que dejarlo:

| m₃/₂ / M_s | 0,02 | 0,05 | 0,1 | 0,2 | 0,316 |
|---|---:|---:|---:|---:|---:|
| V con FI anulado por neutros | 0,36 | 2,33 | 10,1 | 37,4 | 84,9 |
| V sin encender nada | 24 | 24 | 24 | 24 | 24 |

El término FI solo domina por debajo de m₃/₂ ≈ 0,155 M_s. En el valle, las masas de orden m₃/₂² pesan más.

**Con el FI anulado exactamente siguen los negativos.** Tienen masa² negativa eᶜ (hasta −8 (m/0,316)² con m pequeña), L, dᶜ, uᶜ y Q. Todos van con m₃/₂², así que bajar m₃/₂ no los cura. Con m₃/₂ = 0,02 probé 60 vacíos neutros al azar: 50 eran D-planos y los 50 tenían un uᶜ negativo. *numerical*

**En el mínimo entre campos neutros** quedan negativos eᶜ (−1,32), un doblete (−2,84) y L (−0,14). *numerical*

**El mínimo con todos los campos**, vevs complejos y todos los términos D, incluidos los de las raíces:

| m₃/₂ / M_s | V | eᶜ encendido (w) | menor masa² cargada, lectura de P | menor masa² cargada, otra lectura |
|---:|---:|---:|---|---:|
| 0,2 | 9,45 | 6,9 a 7,3 | electromagnetismo roto | +0,24 |
| 0,25 | 12,51 | 3,4 a 4,1 | electromagnetismo roto | +0,26 |
| 0,316 | 14,90 | 2,3 a 3,7 | electromagnetismo roto | +0,61 |
| 0,35 | 15,39 | 1,7 a 3,7 | electromagnetismo roto | +0,78 |

Hay 8 generadores rotos y 8 modos sin masa, como debe ser en un mínimo.

**La otra lectura.** El grupo del valle es SU(3) × SU(3) × SU(2) × U(1)⁹. P usa el SU(2) suelto como débil. Hay 22 maneras de colocar el Modelo Estándar con tres familias netas: 4 usan ese SU(2) y fallan; 18 ponen el débil dentro de un SU(3) y pasan. El pariente (4, 31, 0) es ese mismo punto de cuerda: coinciden todos los productos de cargas de sus escalares.

* Con ese condensado las reglas de selección permiten Yukawas de rango 3 para down, de 2 o 3 para up y de 3 o más para leptones, según la lectura. *symbolic*
* **El protón no queda protegido:** al menos dos de los cuatro operadores probados están permitidos a algún orden. Sin vevs están los cuatro prohibidos. No he calculado a qué orden aparecen. *symbolic*

**Una corrección a `valley-p.md`.** La energía del término FI sin anular es 24 unidades, 1,07 · 10⁻⁴ g²M_s⁴, unas diez veces más de lo que decía.

## 3. Los parientes de P

De las 556 combinaciones, T² va de 48 a 1296. Se han pasado las pruebas a siete:

| Modelo (padre; i, j, k) | T² | Valle | Fermiones en el valle | Condensado | Menor masa² cargada | Cuártico D-plano |
|---|---:|---|---|---|---:|---:|
| P | 48 | sí | — | rompe el electromagnetismo | falla | −0,117 |
| (0,165; 4, 31, 0) = P releído | 48 | sí | Q 3, u 4+1, d 6+3, L 7+4, e 6+3 | neutro | +0,61 | −0,118 |
| **P2 (0,165; 4, 6, 0)** | 144 | sí | Q 4+1, u 3, d 7+4, L 6+3, e 5+2 | un neutro, w = 10,35 | **+2,17** | 0 con neutros, −0,042 con cargados |
| **P3 (0,165; 4, 3, 35)** | 144 | sí | Q 3, u 3, d 7+4, L 7+4, e 5+2 | dos neutros, w = 9,41 y 0,23 | **+1,69** | −0,031 |
| (0,194; 1, 4, 21) | 144 | sí | Q 3, u 3, d 10+7, L 5+2, e 6+3 | V baja sin límite en esta aproximación | falla | 0 |
| (0,165; 4, 3, 0) | 48 | una vez de tres | Q 3, u 3, d 7+4, L 7+4, e 5+2 | sin calcular | sin calcular | sin calcular |
| (0,165; 0, 30, 8) | 144 | no en 3 arranques | — | — | — | — |

«7+4» significa 7 campos y 4 de carga opuesta. Ningún modelo de la tabla tiene un (3,2) exótico. La última columna es la menor Σλ|B|² en direcciones D-planas, estimada por el polo más ligero; negativa es peor.

**Por qué funcionan P2 y P3.** Tienen un escalar neutro φ con q_φ = −T/12 y q_φ² = 1. Como T² = 144, φ solo ya cumple w q_φ = −T con w = 12. No necesita compañeros, su término D anula el FI en todas las direcciones a la vez y ningún otro campo queda empujado hacia abajo. En P hacen falta varios campos y el coste es mayor.

| m₃/₂ / M_s | 0,1 | 0,2 | 0,25 | 0,316 | 0,35 |
|---|---:|---:|---:|---:|---:|
| P2: menor masa² cargada | 0,22 | 0,89 | 1,39 | 2,17 | 2,60 |
| P3: menor masa² cargada | 0,19 | 0,74 | 1,13 | 1,69 | 1,93 |

**Comprobaciones de P2 y P3.**

* Sin taquiones; Green-Schwarz exacto; k_Y/k_2 = 5/3; Tr Y = Tr Y³ = 0; ninguna carga eléctrica rara. *symbolic y numerical*
* En ambos, los 14 módulos con m₃/₂ fija tienen segunda derivada positiva (la menor, 1,6 · 10⁻⁴ en P2 y 1,3 · 10⁻⁴ en P3). En P2, otros ocho arranques dan tres valles más altos (uno por dos caminos; otro, con una dirección casi plana), un punto de silla y tres caídas hacia un borde. *numerical*
* **Cuártico exacto entre φ y los escalares de una clase del otro extremo**, con toda la torre intercambiada: los cargados no bajan de +2,1 en P2 ni de +2,8 en P3. En P2 un neutro pasa a −0,35, es un doblete del SU(2) sobrante y se enciende un poco (w ≈ 0,35). El vacío sigue siendo neutro bajo el Modelo Estándar. *numerical*
* **Protón, solo con cargas gauge y φ encendido:** QQQL, uude y QQu\*e\* están prohibidos; QLu\*d\* no. Es una condición necesaria: faltan las reglas de cuerda, que piden etiquetas que P2 y P3 aún no tienen. *symbolic*
* Con φ solo no hay Yukawas de up ni de leptones, y en P3 tampoco de down. Harían falta más vevs neutros, que pueden abrir operadores del protón.

## 4. Límites

* **m₃/₂ no está fijada** en ningún modelo: V sigue bajando al crecer m₃/₂. Todo se ha calculado con m₃/₂ impuesta. Con m₃/₂ muy pequeña el coste del condensado, que va con m₃/₂², empuja en sentido contrario. *heuristic*
* **El toro se minimizó sin el condensado.** Su energía es 18 y 28 unidades en P2 y P3, un 1 a 2 % de V con g² = 0,5. Como el módulo más blando es poco rígido, el valle podría moverse. Hay que rehacerlo.
* **El vacío usa términos D y masas a un lazo.** El cuártico exacto entre extremos falta para las parejas θ con θh y θ³ con θ³h, que el código no da sin ambigüedad.
* **La F-planitud solo está mirada por cargas.** En P ningún cúbico neutro entre escalares de los extremos contiene dos campos encendidos; no he mirado los que llevan campos del interior. En P2 y P3, φ solo no forma invariantes.
* **El criterio cuártico de P y P3 falla débilmente.** Según `quartic-ec`, en P esa parte cae exponencialmente al bajar m₃/₂. No lo he comprobado en P3.
* El SU(3) débil sigue sin romper y las parejas extra siguen sin masa.
* Un fallo encontrado: la búsqueda se paraba en algunos planos racionales por pérdida de precisión al invertir una matriz. Corregido en `e6_fi_search.py`; el código ajeno no se ha tocado.

## 5. Título propuesto para el registro

1. *The Fayet-Iliopoulos mass of a brane scalar in the Scherk-Schwarz models of the 331 line is +g² M_s²/(48π²) q.Tr q, the sum of the two ends; no three-family model among 556 parent-first pairs has Tr q = 0.*
2. *At fixed gravitino mass 0.316 M_s, P condenses e^c and doublets and breaks electromagnetism, while P2 (0,165;4,6,0) and P3 (0,165;4,3,35) cancel the term with a neutral scalar of charge −Tr q/12 and keep all charged brane scalars at positive one-loop mass².*

## 6. Siguiente paso exacto

Hacer las etiquetas de P3 (`e6_model_p.py`, como para P) y calcular con ellas el protón, los Yukawas y las masas de d 4, L 4 y e 2 con vevs neutros. P3 antes que P2, porque no tiene Q extra. A la vez, repetir su valle con la energía del condensado incluida.

## Archivos

[`e6_fi_sign.py`](../scripts/e6_fi_sign.py) (punto 1), [`e6_fi_vacuum.py`](../scripts/e6_fi_vacuum.py) y [`e6_fi_331.py`](../scripts/e6_fi_331.py) (punto 2), [`e6_fi_relatives.py`](../scripts/e6_fi_relatives.py), [`e6_fi_search.py`](../scripts/e6_fi_search.py), [`e6_fi_readings.py`](../scripts/e6_fi_readings.py) y [`e6_fi_p2.py`](../scripts/e6_fi_p2.py) (punto 3). Datos: [`e6_fi_sign.json`](../data/e6_fi_sign.json), [`e6_fi_relatives.json`](../data/e6_fi_relatives.json), [`e6_fi_p2_quartic.json`](../data/e6_fi_p2_quartic.json).
