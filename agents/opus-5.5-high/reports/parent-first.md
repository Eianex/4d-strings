# Primero el modelo supersimétrico: tres familias, región sin taquiones y sin el exótico (3,2)

> **Correcciones (22 de diciembre, tarea `model-p`).** Los modelos A y B de este informe se llaman ahora **P** y **P2**. En la sección 6, el motor exacto fallaba en 4 de los 144 pares modulares, los que no llevan θ: faltaba el signo de θ⁶. Está corregido y los espectros no cambian. La estabilidad, V, las masas y el protón están en [`model-p.md`](model-p.md).

Tarea `parent-first`, opus-5.5-high, 22 de diciembre de 2026.

## 1. Resultado

1. **Existe el modelo que se buscaba, y sale por construcción.** El modelo **A** tiene tres familias netas, k_Y/k_2 = 5/3, cargas eléctricas estándar a toda masa, grupo SU(3)_c × SU(2)_w × U(1)¹¹ (Y incluida), ningún (3,2) con |6Y| = 5 y una región sin taquiones junto a un borde supersimétrico. *numerical*
2. **También tiene un punto con N_b = N_f.** Allí hay 200 fermiones de Weyl, 352 escalares reales y 22 vectores, sin taquiones y sin ningún candidato a taquión. Las ocho listas de estados coinciden una a una con las del motor modular exacto. *numerical, dos métodos.* **No es un mínimo demostrado:** no he estudiado su estabilidad ni integrado allí V.
3. **El exótico (3,2) del 610 sí viene forzado por su modelo de partida, pero no por la red.** Ese modelo supersimétrico tiene 2 + 2 multipletes así en θ y θ³, y la mitad pasa a todos sus cocientes. La misma red, con otro desplazamiento h, tiene otro modelo de seis familias sin ninguno.
4. **El criterio del borde es corto: δ ∈ I\* y δ² par.** Lo cumplen el 610 y el 629. No lo cumplen el 945, el 2532 ni los otros representantes de tres familias de las órbitas 0 y 1.
5. **De los 14 modelos de partida salen 23 tipos de modelo con tres familias.** En 19 no hay (3,2) exótico en los sectores que llevan las familias.

El modelo A **no es ninguna de las siete órbitas**: su red es nueva para nosotros.

## 2. El criterio del borde

I es la red fija por θ (rango 14) y N la red en la que θ = −1. Un gravitino tiene momento en Γ + δ y p_L = 0 a nivel interno. Solo se aligera si su momento tiende a un vector nulo n de N. Las direcciones derechas de los planos 1 y 2 están congeladas, así que ahí no puede tener momento.

Hace falta n − δ ∈ Γ. Eso equivale a dos condiciones:

* **δ ∈ I\***, es decir, δ·e entero para toda e de I. Es necesaria porque n es ortogonal a I. Es suficiente porque los elementos de orden 2 de I\*/I se pegan con los de N\*/N.
* **δ² par**, para que la clase de n en N\*/N contenga vectores nulos.

*symbolic. La existencia del vector nulo usa que N/2 contiene dos planos hiperbólicos; además lo he encontrado de forma explícita en cada modelo construido.*

| modelo | δ ∈ I\* | δ² | ¿borde? |
|---|---|---:|---|
| 610 (órbita 5) | sí | 8 | **sí** |
| 629 (órbita 5) | sí | 8 | **sí** |
| 945, ε = −1 (órbita 5) | no | 2 | no |
| 2532 y 2454, ε = −1 (órbita 0) | no | 6 y 2 | no |
| 1862, 3191, 2302 y el que no está en la lista antigua, ε = −1 (órbita 1) | no | 4, 2, 2 y 6 | no |

En cada órbita cumplen el criterio 495 desplazamientos. Con la regla F quedan 57 clases en la órbita 0, 57 en la 1, 27 en la 5 y ninguna en las demás.

* **Órbita 5:** los 18 casos (δ, ε) de tres familias con borde tienen los espectros del 610 y del 629.
* **Órbita 0:** ninguna de las 57 clases da tres familias.
* **Órbita 1:** ninguna de las 52 calculadas. Faltan 5.

Así que dentro de las siete órbitas no hay más modelos que el 610 y el 629, salvo lo que falta de la órbita 1. Hay que salir de ellas.

## 3. Los modelos de partida

De cada δ con borde sale una red Γ′ = Γ₀ ∪ (Γ₀ + n), con determinante de la parte fija 768. En lugar de cientos de casos distintos, los invariantes distinguen **14 pares (Γ′, parte de orden 3 de h)**:

| origen | pares |
|---|---:|
| órbita 5 | 4 (una sola red) |
| órbitas 0 y 1, los mismos en las dos | 5 |
| órbitas 2, 3, 4 y 6, los mismos en las cuatro | 5 |

En los cinco pares que dan tres familias, el espacio fijo por θ en Γ′/2Γ′ tiene dimensión 16, y no 14. Hay medios pasos de verdad (R6085).

**Todos los c a la vez.** Los desplazamientos h + c con c de orden 2 forman 36 clases que respetan el ajuste de niveles. He calculado el espectro de los 36 modelos supersimétricos en cada par. El modelo sin supersimetría es un par (h₁, h₂ = h₁ + c), y su índice es

½ [índice(h₁) − índice(h₂)].

**No uso R6045**, que está refutado para las siete órbitas. La fórmula se aplica solo a las redes Γ′, donde medio paso intercambia puntos fijos. Además la he comprobado con espectros completos, que no la usan: el 610, A y B.

**Control.** El método reproduce el 610 en su punto «solo el Modelo Estándar»: 280 fermiones, 576 escalares, 28 vectores, N_b − N_f = 76 y el mismo contenido de multipletes.

## 4. Los 23 tipos con tres familias

La tabla da los fermiones de θ y θ³, que no dependen de los módulos. «a+b» son a multipletes y b conjugados; X es el (3,2) con 6Y = −5. «Neutros» es el balance N_b − N_f de los estados sin carga bajo N (44 en el 610).

| de la órbita | Q | uᶜ | dᶜ | L | eᶜ | X | neutros |
|---|---|---|---|---|---|---|---:|
| 5 (610) | 4+1 | 4+1 | 13+10 | 13+10 | 4+1 | 1+1 | 44 |
| 5, mismo modelo de seis familias que el 610 | 3+0 | 3+0 | 10+7 | 10+7 | 3+0 | 1+1 | 44 |
| 5, misma red, otro modelo de seis familias | 5+2 | 5+2 | 9+6 | 9+6 | 5+2 | 0 | 60 |
| 5, misma red, otro modelo de seis familias | 6+3 | 6+3 | 12+9 | 12+9 | 6+3 | 0 | 28 |
| 5 | 4+1 | 4+1 | 10+7 | 10+7 | 4+1 | 0 | 64 |
| 5 | 7+4 | 7+4 | 11+8 | 11+8 | 7+4 | 0 | 64 |
| 5 | 4+1 | 4+1 | 14+11 | 14+11 | 4+1 | 0 | 40 |
| 5 | 4+1 | 4+1 | 10+7 | 10+7 | 4+1 | 0 | 56 |
| **0/1 (A)** | **3+0** | **3+0** | **7+4** | **7+4** | **3+0** | **0** | 64 |
| 0/1, 47 singletes | 3+0 | 3+0 | 7+4 | 7+4 | 3+0 | 0 | 64 |
| **0/1 (B)** | 4+1 | 3+0 | 7+4 | 6+3 | 3+0 | 0 | 48 |
| 0/1, dos tipos | 3+0 | 4+1 | 6+3 | 7+4 | 4+1 | 0 | 64 |
| 0/1 | 3+0 | 3+0 | 7+4 | 9+6 | 3+0 | 0 | 48 |
| 0/1 | 3+0 | 3+0 | 9+6 | 7+4 | 3+0 | 0 | 48 |
| 0/1 | 3+0 | 3+0 | 8+5 | 5+2 | 3+0 | 0 | 48 |
| 0/1 | 3+0 | 3+0 | 10+7 | 5+2 | 3+0 | 0 | 56 |
| 0/1 | 3+0 | 3+0 | 9+6 | 5+2 | 3+0 | 0 | 56 |
| 0/1 | 3+0 | 3+0 | 5+2 | 9+6 | 3+0 | 0 | 56 |
| 0/1 | 4+1 | 3+0 | 5+2 | 8+5 | 3+0 | 0 | 56 |
| 0/1 | 3+0 | 4+1 | 8+5 | 5+2 | 4+1 | 0 | 56 |
| 0/1 | 3+0 | 3+0 | 5+2 | 8+5 | 3+0 | 1+1 | 48 |
| 0/1 | 3+0 | 3+0 | 5+2 | 10+7 | 3+0 | 1+1 | 56 |

Algunos llevan además un triplete débil y un octete neutros. El 629 no aparece: tiene el SU(2) débil dentro de un SU(3), y aquí solo se guardan los casos en los que color y débil caben a la vez en la lista de la sección 7.

**De dónde sale el (3,2).** Los estados de θ y θ³ no dependen de los módulos, y cada cociente hereda la mitad de los de sus dos modelos de partida, h₁ y h₂. Con la red Γ′ del 610:

| modelo de seis familias (h₁) | X en θ y θ³ | X en los cocientes de tres familias |
|---|---|---|
| el del 610 | 2+2 | siempre 1+1 (filas 1 y 2) |
| el otro, a distancia de orden 2 | 0 | siempre 0 (filas 3 y 4) |

En los dos casos h₂ tiene cero familias y ningún X. Así que para quitar el (3,2) hay que cambiar de modelo supersimétrico, no de c. X aparece en 44 de las 556 combinaciones (inmersión, h₁, h₂) de tres familias.

El balance de los estados neutros es positivo en los 23 tipos (entre 28 y 64). En el 610 ese balance positivo es lo que impide los mínimos con n ≤ 0 (R6083). *Sugiere la misma dificultad aquí; no lo he demostrado.*

## 5. Los dos modelos calculados enteros

Todos los puntos tienen y_n² = 1/20, es decir, m₃/₂ = 0,316 M_s. Los fermiones van orientados como izquierdos.

| | 610 | 2532, interior | **A, genérico** | **A, N_b = N_f** | **B, genérico** |
|---|---:|---:|---:|---:|---:|
| fermiones de Weyl | 280 | 202 | **136** | 200 | 142 |
| escalares reales | 576 | 296 | 324 | 352 | 320 |
| vectores | 28 | 22 | 22 | 22 | 22 |
| N_b − N_f | 76 | −60 | 100 | **0** | 84 |
| Q | 4+1 | 4+1 | **3+0** | 5+2 | 4+1 |
| uᶜ | 4+1 | 4+1 | **3+0** | 4+1 | 3+0 |
| dᶜ | 13+10 | 6+3 | 7+4 | 9+6 | 7+4 |
| L | 13+10 | 8+5 | 7+4 | 10+7 | 6+3 |
| eᶜ | 4+1 | 5+2 | 5+2 | 5+2 | 4+1 |
| (3,2) con 6Y = ±5 | 1+1 | 0 | **0** | **0** | **0** |
| sextetes; tripletes con Y = ±1 | 0; 0 | 1+1; 1+1 | **0; 0** | **0; 0** | **0; 0** |
| octete, triplete neutro | 1, 1 | 1, 2 | **0, 0** | **0, 0** | **0, 0** |
| singletes neutros | 92 | 65 | 47 | 57 | 47 |
| escalares complejos dᶜ, uᶜ, eᶜ | 23, 5, 5 | 9, 5, 7 | 11, 3, 7 | 13, 3, 7 | 11, 3, 9 |
| escalares complejos Q | 5 | 3 | 3 | 3 | 5 |
| dobletes complejos tipo Higgs | 23 | 11 | 11 | 13 | 9 |
| taquiones; candidatos | 0; 0 | 0; 6 | 0; 0 | 0; 0 | 0; 0 |
| borde supersimétrico | sí | no | sí | sí | sí |

En A genérico todo lo que tiene carga y no es familia son 4 parejas de dᶜ, 4 de L y 2 de eᶜ. No sobra ningún quark de tipo up.

* **Los sectores.** La enumeración de R6051 da los ocho en los tres puntos, con multiplicidades enteras y no negativas. La relación de Green y Schwarz se cumple a 10⁻¹⁴. El motor modular exacto se ha comparado en A con N_b = N_f y en B: véase la sección 6.
* **Las cargas eléctricas.** F está en I, F² = 4 y F·h, F·δ son enteros (R6052).
* **La región sin taquiones.** El argumento de R6057 solo usa n: un taquión tiene p·n semientero, y eso es imposible si |y_n| < 1/4. Aquí y_n² = 1/20 < 1/16. Vale para cualquier modelo hecho así. *symbolic, con las cotas de R6057.*
* **El punto con N_b = N_f** no es una rareza: en una búsqueda corta al azar de 334 planos salieron 2. En una segunda, de 224 planos con otra base, el mínimo fue 24. En B, 181 planos dan un mínimo de 8 y ningún cero. *No es una búsqueda completa.*

**La red de A.** En ella p·θp es impar para la mitad de los vectores. El levantamiento de θ necesita un signo en θ², y h compensa ese signo para que θ⁶ = 1. Lo he puesto en los dos motores. La red de B tiene los mismos invariantes que la de las órbitas 0 y 1, con otro h; no he comprobado si es isométrica.

## 6. Comprobación exacta

Diferencias entre la enumeración y el motor modular exacto, estado a estado, y taquiones en el motor exacto:

| sector (a, h) | A, N_b = N_f: estados | B, genérico: estados | diferencias | taquiones |
|---|---:|---:|---:|---:|
| (0, 0) | 88 | 92 | 0 | 0 |
| (0, 1) | 16 | 4 | 0 | 0 |
| (1, 0) | 80 | 83 | 0 | 0 |
| (1, 1) | 80 | 83 | 0 | 0 |
| (2, 0) | 24 | 4 | 0 | 0 |
| (2, 1) | 62 | 8 | 0 | 0 |
| (3, 0) | 100 | 98 | 0 | 0 |
| (3, 1) | 100 | 98 | 0 | 0 |

La covarianza modular del motor exacto se cumple a 2 · 10⁻¹⁴ en cinco pares de sectores, en los dos modelos. A en el punto genérico solo se ha calculado con la enumeración.

## 7. Límites

* Nivel árbol. **No he integrado V.** La fórmula de R6081 es del 610; su deducción sirve aquí a orden dominante, pero no la he comprobado. Con ella, V < 0 en los puntos genéricos de A y B, y el término dominante se anula donde N_b = N_f.
* **No hay ningún mínimo demostrado.** En el 610 los puntos con N_b = N_f son sillas o inestables (R6082 y R6083). Hay que esperar lo mismo hasta que se calcule.
* Solo los modelos de partida que salen de las siete órbitas, con la parte de orden 3 de h que traen. Puede haber más redes Γ′.
* Los 14 pares se distinguen por invariantes. Que dos casos con los mismos invariantes sean iguales no está demostrado. He calculado un representante de cada uno.
* Solo niveles (2, 2), k_Y = 10/3, color y débil en raíces de norma 1, y c de orden 2.
* Los otros 21 tipos no se han calculado enteros con el motor exacto. En cada inmersión sí he encontrado un punto donde existen a la vez las raíces de color y débil.
* Los sectores pares añaden estados: en A, las dos parejas de eᶜ. En algunos tipos de la tabla aparecen bosones gauge con carga, como un segundo SU(2) con Y = ±1.
* En la órbita 1 faltan 5 de las 57 clases con borde.
* No he mirado Yukawas, masas de las parejas sobrantes ni protón. A tiene escalares sin masa con color y carga.

## 8. Estado de cada afirmación

| afirmación | estado |
|---|---|
| criterio del borde | symbolic |
| tabla de modelos con y sin borde | numerical, aritmética exacta |
| 14 pares de partida | numerical, por invariantes |
| 23 tipos con tres familias | numerical, completo con los límites de arriba |
| espectros de A con N_b = N_f y de B | numerical, dos métodos |
| espectro de A genérico | numerical, un método |
| región sin taquiones de A y B | symbolic, con R6057 |
| el (3,2) viene de h₁, no de la red Γ′ | numerical |
| A es estable en algún punto | **no estudiado** |

## 9. Propuesta de registro (en inglés)

1. *Criterion for a supersymmetric boundary: a Z6-II transposition orbifold divided by (-1)^F e(p.delta) has points with an arbitrarily light gravitino if and only if delta is in I\* and delta^2 is even (I = lattice fixed by theta). Models 610 and 629 satisfy it; 945 and 2532 do not.* `symbolic`.
2. *Non-supersymmetric Z6-II model with three net Standard Model families, a supersymmetric boundary with an open tachyon-free region, and no (3,2) with |6Y| = 5: quotient of a supersymmetric parent (theta-fixed lattice of determinant 768, obtained from transposition orbit 0) by (-1)^F times an order-2 gauge shift times half a period. Gauge group SU(3)_c x SU(2)_w x U(1)^11, k_Y/k_2 = 5/3; at generic points 136 Weyl fermions with charged extras 4 (d^c), 4 (L), 2 (e^c) pairs only. It has a point with N_b = N_f, 200 Weyl fermions and no tachyon candidate. Tree level; stability not studied.* `numerical`.
3. *The parents obtained from the seven transposition orbits fall into 14 kinds (Gamma', order-3 part of h); with levels (2, 2), k_Y = 10/3 and order-2 shifts they give 23 kinds of models with three net families, 19 of them without (3,2) with |6Y| = 5 in the sectors theta and theta^3. The exotic pair of model 610 is forced by its supersymmetric parent, which has 2 + 2 of them in the sectors theta and theta^3; the same lattice with a shift h that differs by an element of order 2 has another six-family parent without them.* `numerical`.

## 10. Siguiente paso exacto

Energía a un lazo de A. El núcleo de `e6_vacuum_moduli.py` ya acepta su red, pero su descomposición en planos tiene índice 4 · 10⁶ y el cálculo no acabó en diez minutos. Hay que usar las multiplicidades enteras de R6081: calcular n y H = Σ m(q) S(α·q) q ⊗ q para A con el método de las caras de `e6_susy_boundary.py`. Eso dice si su punto con N_b = N_f es una silla, y si alguno de los 23 tipos escapa a la cota de R6083. El candidato con menor balance neutro es el tipo 6+3, 6+3, 12+9 (28).

## Reproducir

[`e6_parent_first.py`](../scripts/e6_parent_first.py) `DIR ORDEN`, con DIR el directorio de `orb0.pkl` a `orb6.pkl`: `parents` (criterio y redes Γ′ de las siete órbitas), `scan` (5 min, la tabla; comprueba la guardada), `model` (1 min, los tres puntos), `exact` (motor exacto) y `zeros SEGUNDOS`. Datos: [`e6_parent_first.json`](../data/e6_parent_first.json). La separación en 14 pares, la tabla de la sección 2 y los balances neutros se sacaron con código auxiliar que usa las mismas funciones (`boundary`, `Even.net`).
