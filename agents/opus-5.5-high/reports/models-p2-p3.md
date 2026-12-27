# P2 y P3 de cerca: el espectro pasa, el valle no

Tarea `models-p2-p3`, opus-5.5-high, 23 de diciembre de 2026. Continúa [`fi-sign-p.md`](fi-sign-p.md). m₃/₂ es la masa del gravitino, M_s² = 1/α'. Las masas al cuadrado van en unidades g²M_s²/(48π²) y las amplitudes en w = 48π²|φ|²/M_s². Salvo aviso, m₃/₂ = 0,316 M_s.

**Vocabulario.** Cuatro dimensiones salen de un segmento de cinco: hay campos que viven en uno de sus dos **extremos** y campos que viven en el **interior**. Cada extremo conserva una supersimetría distinta. El término de Fayet-Iliopoulos (FI) es la masa que recibe un escalar por llevar carga del U(1) anómalo. φ es el escalar neutro que lo cancela.

## Resultado

1. **Ni P2 ni P3 tienen un mínimo con el grupo del Modelo Estándar en los valles conocidos.** Fallan por dos motivos independientes:
   * **El grupo no es el del Modelo Estándar.** Queda SU(3) de color × SU(3) débil. Todos los escalares que podrían romper el segundo tienen masa² positiva. En P2, además, ningún valor de vacío (vev) neutro y D-plano puede romperlo, con ninguna de sus 18 lecturas.
   * **Los valles no son mínimos.** Faltaban los escalares del interior. Uno neutro tiene masa² −11,5 en P2 y −18,6 en P3, y un campo **con color** tiene −8,4 y −1,3.
2. **La causa es general.** Un escalar de un extremo ve la suma de los dos trozos del FI, T₀ + T₁, y φ la cancela. Uno del interior ve la resta, T₀ − T₁, que φ no cancela. Esa masa no baja con m₃/₂.
3. **Sin contar el interior, P3 sí era un mínimo** en los 10 módulos que conservan el grupo y en los escalares de los extremos, con m₃/₂ entre 0,25 y 0,39 M_s y g² hasta 1. **P2 también, entre 0,2 y 0,25 M_s.** A 0,316 M_s solo aguanta hasta g² = 0,25: con 0,3 el condensado empuja el toro fuera del valle.
4. **Los espectros son correctos**, por tres métodos.
5. **El condensado no cambia el signo de dV/dm₃/₂.** V sigue bajando cuando m₃/₂ crece. No aparece ningún punto estacionario en el intervalo calculado.
6. **El protón:** con φ solo, los cuatro contactos peligrosos están prohibidos, pero tampoco hay masas de quarks ni leptones. Con los vevs que dan esas masas, en P3 los cuatro quedan permitidos y en P2 tres.

7. **Otros valles, igual de mal.** Busqué más con 13 arranques en P3 y 6 en P2. Salen 12 puntos, entre valles y sillas, uno de ellos ya conocido, y **en todos baja algún escalar del interior**. En P2 hay uno con el grupo del Modelo Estándar por un SU(2) oculto, sin SU(3) débil, pero ahí el color baja aún más (−12). No es un censo.

## 1. Espectros

Repetido en el punto del valle como se hizo con P. *numerical, con cargas exactas*

| Prueba | P2 | P3 |
|---|---|---|
| Enumeración de Hamilton contra el motor modular, 8 sectores | 0 diferencias | 0 diferencias |
| Tercer método (giro derecho escrito como traslación) | 0 diferencias | 0 diferencias |
| 144 parejas modulares | todas bien | todas bien |
| Taquiones | 0 | 0 |
| Green-Schwarz; k_Y/k₂ | exacto; 5/3 | exacto; 5/3 |
| Tr Y, Tr Y³, dobletes impares | 0 | 0 |
| Cargas eléctricas raras, a cualquier masa | ninguna | ninguna |
| Espín 3/2 más ligero, y el siguiente | 0,316 y 0,949 M_s | igual |
| Fermiones de Weyl, escalares reales, vectores | 138, 376, 28 | 136, 372, 28 |
| Parejas extra | Q 1, d 4, L 3, e 2 | d 4, L 4, e 2 |

El grupo del valle es SU(3) × SU(3) × SU(2) × U(1)⁹ en los dos. El SU(2) suelto es oculto.

## 2. Toro y condensado a la vez, solo con los escalares de los extremos

V = V₁(toro; m₃/₂) + energía de los vevs, minimizado en todo junto. Dos mejoras sobre `fi-sign-p.md`:

* las masas de un lazo son funciones suaves de los módulos;
* φ entra a todos los órdenes en su vev. La aproximación lineal no vale, porque el vector que engorda φ pesa unas seis veces más que m₃/₂.

| | g² | V (10⁻³ M_s⁴) | w de φ | Menor segunda derivada (10⁻⁴) | Menor masa² del resto de los extremos |
|---|---:|---:|---:|---:|---:|
| P2, m = 0,316 | 0 | −2,959 | — | 1,65 | — |
| | 0,1 | −2,952 | 10,7 | 1,74 | +0,44 |
| | 0,25 | −2,943 | 10,9 | 1,96 | +0,36 |
| | 0,3 | **se pierde** | | | |
| P2, m = 0,25 | 1,0 | −1,091 | 11,3 | 0,19 | +0,15 |
| P2, m = 0,2 | 1,0 | −0,434 | 11,6 | 0,01 | +0,08 |
| P3, m = 0,25 | 0,5 | −1,112 | 10,8 | 0,22 | +0,12 |
| P3, m = 0,316 | 0 | −2,980 | — | 1,31 | — |
| | 0,5 | −2,918 | 9,7 | 1,14 | +0,13 |
| | 1,0 | −2,865 | 9,9 | 0,98 | +0,15 |
| P3, m = 0,35 | 0,5 | −4,423 | 8,8 | 1,91 | +0,08 |
| P3, m = 0,39 | 0,5 | −6,857 | 7,4 (y otro, 0,06) | 2,80 | +0,56 |

En P2 el valle ya no existe a 0,35 ni a 0,39 M_s, con o sin condensado. En P3 no lo encuentro a 0,2 M_s, tampoco sin condensado. *numerical; un lazo, módulos que conservan el grupo*

**El criterio cuártico.** Las parejas θ con θh y θ³ con θ³h no están calculadas para P2 y P3: las primeras solo tienen estimación y las segundas dependen de un signo abierto. La inestabilidad de la sección 3 es más fuerte y no depende de ellas.

## 3. Los escalares del interior

**El argumento.** Un hipermultiplete del interior tiene dos escalares, h y h̃, de cargas opuestas. En el extremo 0 el compañero quiral es h; en el extremo 1, que conserva otra supersimetría, es h̃. Escribo ρ₀ = T₀ + Σ w q para los campos del extremo 0, ρ₁ igual para el 1, y ρ_h para los del interior, todos nombrados como en el extremo 0. Los términos D dan

V = ½|ρ₀ + ρ₁|² + ρ_h·(ρ₀ − ρ₁) + ½|ρ_h|².

Por tanto

* escalar de un extremo: masa² = q·(ρ₀ + ρ₁). Es lo que `fi-sign-p.md` comprobó con el cuártico entre extremos;
* escalar del interior: masa² = **q·(ρ₀ − ρ₁)** más una parte de un lazo de orden m₃/₂² (entre +1 y +5).

Si φ cancela la suma, ρ₀ + ρ₁ = 0, la resta vale 2ρ₀ y no se anula. *Es una deducción de teoría de campos, no una amplitud de cuerda: heuristic.*

**Comprobación de T₀ y T₁.** Deben ser la mitad de las trazas de los dos padres supersimétricos, con signo contrario en el segundo. Las normas coinciden exactamente; con el signo cambiado, no.

| | \|T₀\|², \|T₁\|², T₀·T₁ | Con el signo contrario |
|---|---|---|
| P | 144, 144, −120 | 26,7, 26,7, −2,7 |
| P2 | 144, 144, −72 | 48, 48, 24 |
| P3 | 144, 192, −96 | 42,7, 58,7, 21,3 |

**En un punto general del toro no pasa nada malo.** Todos los escalares del interior sin masa tienen q·(T₀ − T₁) ≥ 0 en los tres modelos. El problema lo traen los valles: allí hay hipermultipletes completos que se quedan sin masa, con las dos cargas, q y −q. Una de las dos siempre baja.

| Masa² en el valle, con el condensado | Neutro | Con color, (3,3) |
|---|---:|---:|
| P2 | **−11,5** | **−8,4** |
| P3 | **−18,6** | **−1,3** |
| P, otra lectura | **−11,5** | no hay |

*numerical, dado el potencial de arriba.* Con m₃/₂ = 0,39 M_s las tres neutras siguen por debajo de −10.

Un hipermultiplete así es estable solo si pesa bastante: M² > g²|q·(ρ₀ − ρ₁)|/(48π²), unos 0,1 a 0,16 M_s con g² = 0,5.

**Otros valles.** V₁ minimizado desde 19 arranques, con el condensado en el extremo 0, que es donde está φ en los dos modelos, y g² = 0,5:

| Modelo | V₁ (10⁻³ M_s⁴) | Factores no abelianos | Peor neutro | Peor con color |
|---|---:|---|---:|---:|
| P3 (el conocido) | −2,980 | SU(3)² × SU(2) | −19,0 | −5,2 |
| P3 | −2,938 | SU(3)² × SU(2) | −19,0 | −3,1 |
| P3 | −2,903 | SU(3)² × SU(2) | −19,0 | +5,7 |
| P3 | −2,729 | SU(3)² | −21,8 | −6,3 |
| P3 | −2,656 | sin determinar | −22,4 | −6,5 |
| P3 | −2,625 | SU(3)² | −7,0 | +0,4 |
| P2 | −2,726 | SU(3)² × SU(2) | −11,0 | −1,2 |
| P2 | −2,557 | SU(3) × SU(2)² | −18,5 | −12,2 |
| P2, casi plano | −2,699 | SU(3) × SU(2)² | −16,0 | −14,6 |

Los otros tres son sillas de V₁: dos en P3 (−2,840 y −2,964) y una en P2 (−2,704). El valle conocido de P2 no salió en esta búsqueda. Los números son una cota rápida: φ cancela el FI exactamente y el lazo solo cuenta la parte abeliana; por eso no coinciden con los de la tabla anterior. En siete puntos de P3 y dos de P2 minimicé además todos los escalares ligeros a la vez, con 60 arranques en cada uno y sin F-términos: siempre se escapan. *numerical, con el potencial de arriba.*

**¿Adónde caen?** Seguí solo los campos neutros, con los módulos fijos:

* **P2** llega a un punto con el neutro del interior en w = 17,5. Allí tienen masa² negativa Q, d, L, H_u, e y u (entre −1,2 y −2,7).
* **P3 y P** se van a vevs enormes. A nivel árbol V no está acotado: con ρ₁ = −ρ₀ y ρ_h = −2ρ₀ vale −2|ρ₀|². Allí la aproximación ya no sirve, así que no sé dónde acaban. *heuristic*

## 4. El SU(3) débil

* **En el valle no se rompe.** Los escalares neutros que lo romperían a SU(2), conservando Y y k_Y/k₂ = 5/3, tienen masa² entre +2,3 y +3,6 en P2 y entre +1,6 y +4,4 en P3. No son planos. Haría falta otro ajuste. *numerical*
* **P2: imposible con vevs neutros D-planos.** Los seis candidatos están fuera de toda dirección D-plana, en las 18 lecturas y también si se añade el interior. *numerical, programa lineal*
* **P3 y P:** en 12 de las 18 lecturas, cinco de los ocho candidatos caben en una dirección D-plana. En las otras seis, ninguno.

## 5. Yukawas, parejas extra y protón

Reglas de selección de cuerda completas, con todos los estados etiquetados. Lo prohibido es exacto; lo permitido es una cota superior. *symbolic*

| | φ solo | P2, todos los vevs D-planos (41) | P3, todos los vevs D-planos (48) |
|---|---|---|---|
| Rango up, down, leptones | 0, 0, 0 | 3, 4, 5 | 3, 3, 5 |
| Con un solo vev | 0, 0, 0 | 2, 2, 3 | 1, 3, 3 |
| Parejas extra con masa | ninguna | Q 1, d 1, L 0, e 2: **quedan 3 d y 3 L** | todas |
| SU(3) débil | sin romper | sin romper | roto |
| QQQL | no | no | sí |
| uude | no | sí | sí |
| QQu\*e\* | no | sí | sí |
| QLu\*d\* | no | sí | sí |

Los rangos mayores que 3 cuentan también las parejas extra.

* **Simetrías discretas que protejan el protón.** Miré todos los caracteres de orden 2 y 3 de la red de cargas. De orden 2, ninguno que deje dar masa a las parejas prohíbe un solo contacto. De orden 3, en P3 hay 6 que prohíben los cuatro, pero ninguno admite vevs D-planos que den esas masas; en P2 no hay ninguno. No miré los órdenes 4 y 6.
* **B−L en P3.** Hay un B−L sin anomalía con tres neutrinos dextrógiros. Ningún vev neutro D-plano de los extremos lo rompe, así que su fotón queda sin masa. R6127 ya excluye uno así por 24 órdenes de magnitud. Los campos del interior podrían romperlo.
* **Higgs.** No hay ningún doblete escalar cerca de cero en el valle: el más bajo tiene +2,2 en P2 y +1,6 en P3.

## 6. m₃/₂ y el dilatón

| | dV/d ln m₃/₂ sin condensado | con g² = 0,5 (P2: 0,25) |
|---|---:|---:|
| P2, m = 0,316 | −0,01217 | −0,01221 |
| P3, m = 0,316 | −0,01214 | −0,01198 |
| P2, m = 0,2 (g² = 0,5) | −0,001853 | −0,001819 |
| P3, m = 0,35 | −0,01825 | −0,01804 |
| P3, m = 0,39 | −0,02780 | −0,02754 |

En M_s⁴. El condensado sube la energía entre un 1 y un 6 % y apenas toca la pendiente. *numerical*

Con el condensado proporcional a m₃/₂² y V₁ a m₃/₂⁴ habría un punto estacionario a m₃/₂ pequeña, pero sería un **máximo**. Extrapolando con g² = 0,5 saldría cerca de 0,03 M_s, fuera de lo calculado; la segunda derivada menor del valle de P2 ya es casi cero a 0,2 M_s. No lo cuento como resultado. *conjecture*

El dilatón tampoco queda fijo: V₁ es negativo y el condensado positivo, y no hay punto donde se anulen a la vez las dos derivadas en m₃/₂ y en g con esas dos potencias. *heuristic*

## 7. Comparación

| | P, otra lectura | P2 | P3 | S5c |
|---|---|---|---|---|
| Supersimetría | rota en el borde | rota en el borde | rota en el borde | N = 1, rotura no fijada |
| Grupo en el vacío estudiado | color × SU(3) débil | color × SU(3) débil | color × SU(3) débil | Modelo Estándar × oculto |
| Mínimo con los escalares de los extremos | sí, toro sin rehacer | sí: g² ≤ 1 a 0,2-0,25 M_s; g² ≤ 0,25 a 0,316 | sí, g² ≤ 1 | no aplica |
| Con los del interior | **no**, neutro −11,5 | **no**, neutro y color | **no**, neutro y color | no aplica |
| SU(3) débil rompible con vevs D-planos | sí, 12 de 18 | **no** | sí, 12 de 18 | no hace falta |
| Yukawas up, down, leptones | 2-3, 3, ≥ 3 | 3, 4, 5 | 3, 3, 5 | dos familias; y_top calculado |
| Parejas extra | sin recalcular | quedan 3 d y 3 L | todas con masa | pares D y H con masa; octetes al nivel de m₃/₂ |
| Protón | al menos 2 de 4 permitidos | 3 de 4 | 4 de 4 | QLd con un vev, sin paridad |
| Otro fotón | sin recalcular | ninguno extra; queda parte del SU(3) débil | B−L | ninguno forzado |

**Mi lectura:** S5c va por delante. Los tres modelos con supersimetría rota en el borde comparten el mismo defecto y habría que buscar valles sin hipermultipletes ligeros.

## 8. Límites

* La masa FI del interior está deducida con teoría de campos en cinco dimensiones. Falta la amplitud de cuerda, por ejemplo el cuártico entre un escalar de θ² y uno de cada extremo: debe dar +q·q con uno y −q·q con el otro.
* Un lazo, m₃/₂ y dilatón fijados a mano.
* En las masas de un lazo del interior solo entran los vectores sin masa.
* Las F-planitudes solo están miradas por reglas de selección; no hay cúbicos entre escalares.
* **Un fallo corregido** en `e6_valley_p_masses.py`: contaba todos los escalares de θ⁴ como quirales del primer extremo, y dos de los de P3 lo son del segundo. No cambia P ni P2. En P3 el segundo neutro, que `fi-sign-p.md` daba encendido (w = 0,23), queda apagado a 0,316 M_s, y las masas de los extremos cambian como mucho unas décimas.

## 9. Títulos propuestos para el registro

1. *Models P2 and P3 at their valleys: spectra by three methods, exact charges and Green-Schwarz; gauge group with an unbroken weak SU(3), which in P2 no D-flat neutral vev can break.*
2. *P2 and P3 with torus moduli and brane scalars minimised together, all orders in the condensate: P3 is a minimum for m_3/2 = 0.25-0.39 M_s and P2 for 0.2-0.25 M_s, g² ≤ 1; at 0.316 M_s P2 is lost between g² = 0.25 and 0.3; dV/dm_3/2 keeps its sign.*
3. *A 5D scalar feels the difference of the two local Fayet-Iliopoulos terms, which the condensate does not cancel: the valleys of P, P2 and P3 are saddles, with coloured tachyons in P2 and P3.*
4. *Selection rules of P2 and P3: Yukawas, extra pairs, B−L and proton contacts.*

## 10. Siguiente paso exacto

Calcular el cuártico de esfera entre el escalar neutro de θ² que baja en P2 (carga con q·(T₀ − T₁) = −18) y un escalar neutro de cada extremo, con los bloques de `e6_mixed_quartic.py`. La predicción es +q·q con el extremo 0 y −q·q con el 1. Si se cumple, buscar valles en los que todo hipermultiplete del interior pese más de 0,16 M_s; si no, los valles de la sección 2 vuelven a estar abiertos.

## Archivos

[`e6_models_p23.py`](../scripts/e6_models_p23.py) (1), [`e6_joint_valley.py`](../scripts/e6_joint_valley.py) (2 y 6), [`e6_bulk_scalars.py`](../scripts/e6_bulk_scalars.py) (3), [`e6_weak_su3.py`](../scripts/e6_weak_su3.py) (4), [`e6_models_p23_rules.py`](../scripts/e6_models_p23_rules.py) (5). Datos: [`e6_joint_valley.json`](../data/e6_joint_valley.json), [`e6_bulk_scalars.json`](../data/e6_bulk_scalars.json), [`e6_weak_su3.json`](../data/e6_weak_su3.json), [`e6_models_p23.json`](../data/e6_models_p23.json).
