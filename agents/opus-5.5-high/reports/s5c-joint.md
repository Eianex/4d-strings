# ¿Hay un punto de S5c que lo pase todo a la vez?

> **Corrección del 24 de diciembre de 2026. El punto 3 cae.** La revisión [`s5c-point3.md`](s5c-point3.md) encontró un factor 2 de más en el término propio de los dos vevs que hacen la masa del top (R6202). En el mismo vacío δ es 0,85 y no 0,50, y y_t es 0,30 y no 0,39. Al volver a elegir los vevs con δ < 0,5, y_t no pasa de 0,17. Los puntos 1 y 2 caen por lo mismo. Lo de abajo se deja como se escribió: los números de δ y de y_t corregido son los viejos. `e6_s5c_joint.py` y `e6_s5c_search.py` ya usan el factor bueno; los datos guardados no se han rehecho.


Tarea `s5c-joint`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Continúa [`s5c-top.md`](s5c-top.md) y [`six-couplings.md`](six-couplings.md).

«Vev» es el valor de un campo en el vacío. «Orden n» es un acoplo con n vevs. z son los cuatro módulos complejos del toro del plano 3. m_S es la masa común de las superpartículas y m₃/₂ la del gravitino. Masas y vevs, en unidades de 1/√α′.

## 1. Resultado

**Sí lo hay. S5c sigue.** He encontrado un toro que pasa a la vez todas las pruebas escritas antes de calcular (§10): top, charm, bottom, tau, pares, fuerzas y control, con la corrección de Kähler y su error incluidos. *Numerical.*

| prueba | límite | punto 3 |
|---|---|---:|
| y_t(M_s) con la corrección | ≥ 0,3 | **0,39 ± 0,06** |
| tamaño δ de la corrección | < 0,5 | 0,499 |
| charm / top | ≤ 0,1 | 0,051 |
| bottom / top | 0,0055–0,089 | 0,034 |
| tau / top | 0,0088–0,145 | 0,028 |
| seno del ángulo top–bottom | < 0,3 | 0 hasta orden 15 |
| pares más ligeros | más de m_S = 7 a 8·10¹⁰ GeV | 2,5 a 9,7·10¹³ GeV |
| fallo en 1/α₁ y 1/α₃, mejor rincón | < 2 | −1,69 a −1,63 y 1,23 a 1,60 |
| ε, de los vevs | < 0,7 | 0,50 |
| g_st · vev / estado cargado más ligero | < 1 | 0,96 |
| F y D | 5·10⁻³ y 10⁻⁶ | 3,8·10⁻³ y 2·10⁻¹⁴ |

**Qué ha cambiado respecto a la ronda anterior:**

1. **Sobraba una condición sobre el toro.** Hay conjuntos de 17 vevs que resuelven F = 0 con una sola condición, v₁·z = 0. Los de 18 pedían dos. Quedan libres tres módulos complejos en vez de dos, y con ellos caben el charm, el bottom y el tau.
2. **El bottom era la prueba más dura.** Con los vevs bajo el límite de control, D = 0 y F = 0 obligan a y_b/y_t ≥ r · |I_b|/|I_t|, con r cerca de 0,4 en los toros viejos. Con |I_b| normal, el bottom sale más de cuatro veces por encima del límite.
3. **La corrección de Kähler ya está calculada.** Baja y_t entre un 25 % y un 50 %, según el punto.

**Lo que no dice este resultado.**

* No es una predicción. He elegido z para acertar top, charm, bottom y tau. Nada en el modelo fija z todavía: quedan tres módulos complejos planos.
* Las fuerzas pasan solo en 3 de los 27 repartos de masas sobrantes que probé en el punto 3, y en 9 de 27 en el punto 2.
* El control es justo: el vev mayor vale el 95 % de su límite. Bajándolo al 82 %, y_t queda en 0,31 ± 0,04.
* **δ es pequeño en parte porque hay partes que se cancelan** (+1,9 y −1,4, §4). La regla lo da por controlado, pero el orden |v|⁴ podría ser mayor que el error de la tabla.
* No es un vacío supersimétrico completo: F = D = 0 llega hasta orden 16, como dice `s5c-top` §6.

## 2. Bottom y tau (paso 2)

**El H_d ligero es el campo 204.** Los otros candidatos (40, 42 y 44) se emparejan con masa a orden 2 o 3; el 204, solo a orden 5 o 6. *Symbolic.*

Entradas de orden 2 con él, en los tres conjuntos grandes:

| fermiones | vevs |
|---|---|
| bottom: Q132, Q198 o Q128 con dᶜ171 | 10·27, 3·27 u 11·27 |
| tau: L119 con e201, e193 o e200 | 10·27, 3·27 u 11·27 |

* **No salen antes que el top**, que también es de orden 2. No repite el fallo del hermano (1, 0).
* **¿Mismo Q que el top?** En los conjuntos de 18 vevs, el bottom toca el Q del top y el del charm. En los de 17 toca solo Q132, que es el del top. La siguiente entrada de dᶜ171 con otro Q es de orden 16.
* **El resto de la matriz down empieza en orden 4.** No está calculado: puede dar masa al strange y a los ángulos, y sumarse a la del bottom. *Heuristic: del 5 al 15 % de y_t con coeficientes de tamaño normal.*

**La cota.** Las ecuaciones F de dos términos fijan cocientes de vevs: s₂₇s₄₀ ∝ s₂₉s₃₈, s₇/s₉ ∝ s₂₇/s₂₉ y s₂₁/s₂₅ ∝ s₂₇/s₂₉. Con ellas y D = 0, el mínimo de r = s₁₀s₂₇/(s s′) es un programa lineal para cada s₂₇/s₂₉:

| toro viejo | r mínimo, programa lineal | r mínimo, F = D = 0 completo |
|---|---:|---:|
| 13, clase 5 | 0,416 | 0,423 |
| 13, clase 20 | 0,416 | 0,409 |
| 12, clase 5 | 0,366 | 0,420 |
| 12, clase 20 | 0,364 | 0,392 |

El programa lineal usa una malla en s₂₇/s₂₉; de ahí la diferencia de 0,007 en la segunda fila. Si los tres cocientes de acoplos se mueven entre 0,1 y 10, r baja como mucho hasta 0,14. *Numerical.* **Por eso hace falta |I_b| ≲ 0,2 |I_t| y |I_τ| ≲ 0,35 |I_t|:** son dos ajustes del toro, no exactos.

## 3. Los 336 conjuntos que faltaban (paso 3)

* Los 384 encienden los campos 27 y 40 y tienen un top de orden 2. **El filtro de reglas de selección no quita ninguno.** *Symbolic.*
* Cada uno está contenido en uno de los grandes. Lo que los distingue es cuántas condiciones quedan sobre el toro. Las he contado con los números de W:

| lado | conjuntos sin más condiciones | clases |
|---|---:|---|
| v₁·z = 0 | 32 | 5 con el campo 10 y sin el 3; 20 con el 10 y sin el 11 |
| v₂·z = 0 | 32 | la imagen de espejo |
| z genérico | 0 (faltan 3 o 4) | |

**Corrección a `six-couplings` §3.** Allí dice que los otros 336 piden también la segunda condición «y más». No es así para estos 64. *Numerical: tolerancia 0,02 en los cocientes. Confirmado al resolver F = D = 0 en los 12 toros viejos, con la peor F por debajo de 1,5·10⁻³.*

Los 32 de v₁ caben en dos conjuntos de 17 vevs, uno por clase. Son los que uso.

## 4. La corrección de Kähler (paso 1)

**Qué se calcula.** La métrica del campo f cambia en ζ|s|² por cada vev s. ζ sale de la amplitud de cuatro puntos f f̄ s s̄, quitando antes el intercambio de fotones, gravitón y campos sin masa. Con κ² = g_st²α′/4:

ζ = κ² (1 + C/π),  y = y₀ [1 + ½κ²Σ|v|² − ½Σζ|v|²]

La segunda suma recorre Q, uᶜ, H_u y los dos vevs del top. C es la parte finita de una integral sobre la esfera, y depende de z.

**Controles:**

| control | esperado | sale |
|---|---:|---:|
| dos campos sin torcer, mismo plano | C/π = 0 | −1·10⁻⁹ |
| dos campos sin torcer, planos distintos | −1 | −1,00000001 |
| un módulo y un campo torcido (peso modular) | −1/2 | −0,50011 |
| los tres canales coinciden donde se tocan | igual | 2·10⁻⁴ |
| f y s intercambiados | mismo integrando | igual |
| polo del acoplo cúbico en z = 0 | 1/2 | 0,496–0,526 |
| más estados y malla más fina, punto 3 | igual | 5·10⁻⁴ |

*Numerical. Los tres primeros comparan con métricas conocidas. El último solo mide la precisión.*

**Qué sale en el punto 3**, sumando sobre los 17 vevs:

| campo | parte positiva | parte negativa | Σζ\|v\|² |
|---|---:|---:|---:|
| Q132 | +0,36 | −0,17 | 0,19 |
| uᶜ155 | +0,47 | −0,13 | 0,34 |
| H_u | +0,10 | −0,01 | 0,09 |
| s = campo 20 | +0,63 | −0,53 | 0,10 |
| s′ = campo 40 | +0,37 | −0,41 | −0,05 |

* Los números grandes vienen de un estado cargado ligero. Para uᶜ155 con el vev 22, ζ/κ² ≈ 32; ese vev vale 0,07.
* En el toro con charm nulo de `s5c-top` (clase 20, desde el 13), y_t baja de 0,51 a unos 0,36. Si el top fuera la otra entrada, δ ≈ 1,7: sin control.
* **Un charm nulo sigue nulo** con la métrica corregida, porque la métrica no cambia el rango. *Symbolic.*

## 5. La búsqueda conjunta (paso 4)

1. Desde toros al azar en v₁·z = 0, bajo una suma de excesos sobre los límites. Acaba bien 1 de unos 15 arranques.
2. Desde ese toro, sigo con las fuerzas incluidas (punto 1) y pidiendo un top mayor (punto 2).
3. Desde el punto 2, subo y_t con |δ| < 0,5 (punto 3).

| | punto 1 | punto 2 | punto 3 |
|---|---:|---:|---:|
| clase s | 20 | 20 | 20 |
| \|z\| | 1,18 | 1,37 | 1,38 |
| estado cargado más ligero | 0,52 | 0,44 | 0,36 |
| \|I_t\| | 117 | 139 | 160 |
| vev mayor | 0,302 | 0,307 | 0,256 |
| \|s s′\| | 0,068 | 0,067 | 0,052 |
| y_t con métrica 1 | 0,52 | 0,57 | 0,52 |
| δ | 0,99 | 0,90 | 0,50 |
| y_t corregido | 0,26 ± 0,26 | 0,31 ± 0,23 | 0,39 ± 0,06 |
| charm / top | 0,051 | 0,085 | 0,051 |
| bottom / top | 0,089 | 0,059 | 0,034 |
| tau / top | 0,120 | 0,052 | 0,028 |
| fallo en 1/α₁, mejor rincón | −1,80 a −1,69 | −1,28 a −1,23 | −1,69 a −1,63 |
| fallo en 1/α₃, mejor rincón | 0,99 a 1,32 | 0,77 a 1,11 | 1,23 a 1,60 |
| fallo en 1/α₁, masas iguales a m_S | −2,83 a −2,72 | −2,30 a −2,25 | −2,71 a −2,65 |
| par más ligero, 10¹³ GeV | 11,4 a 21,8 | 16,3 a 40,8 | 2,5 a 9,7 |
| m_S, 10¹⁰ GeV | 5 a 6 | 5 a 6 | 7 a 8 |
| ε | 0,59 | 0,60 | 0,50 |

El **punto 1** es indeciso según las reglas: y_t central por debajo de 0,3, con un error que llega más arriba. El **punto 2** pasa con el valor central, pero δ > 0,5. El **punto 3** pasa todo.

**Es una región, no un punto aislado.** Salvo v₁·z = 0, todas las pruebas son desigualdades. Las soluciones del punto 2 y del punto 3 están a poca distancia y unidas por el recorrido. No he medido su tamaño.

**Acoplos calculados y al azar.** He calculado todas las masas de pares de orden 2 y 3 (*numerical*, dos términos de 40 no salieron y van al azar). Las de orden 6 y 7, que dan masa a los pares más ligeros, siguen siendo al azar.

## 6. Comprobaciones del punto 3

* **Mallas más finas.** |I_t| pasa de 160 a 164. Los acoplos de W cambian un 3,7 % como mucho. Al resolver otra vez con ellos: y_t = 0,39 ± 0,06, peor F 3,8·10⁻³, bottom 0,036, tau 0,028. **Sigue pasando.** *Numerical.*
* **Las ecuaciones F que no imponía** (5 y 28) también se cumplen; la peor es la 28.
* **Ocho sorteos de los acoplos no calculados:** fallo en 1/α₁ de −1,72 a −1,46 y en 1/α₃ de 1,22 a 1,60. Pasan 3 de los 27 repartos de masas en siete sorteos y 6 en el otro.
* **Estado ligero.** El campo 20 se une a los campos 60, 61 y 62 mediante un estado cargado de masa 0,363, con g_st · vev/masa = 0,97. Ese cociente es la parte débil del punto.

## 7. Estado

| afirmación | estado |
|---|---|
| órdenes de bottom y tau; el bottom toca el Q del top | symbolic |
| cota de y_b/y_t | numerical |
| 64 conjuntos con una sola condición | numerical |
| ζ de orden \|v\|² | numerical, con controles exactos |
| el punto 3 pasa todas las pruebas de §10 | numerical |
| m_S = m₃/₂ con el condensado oculto | heuristic |
| que la región resista el orden siguiente en los vevs | conjecture |

**Hipótesis y límites**

* **Orden \|v\|⁴ de Kähler:** solo estimado, como δ²/2.
* **Masas sobrantes.** Hacen falta tripletes hacia m_S/3 y el par (3,2) hacia 3 m_S. Eso lo deciden las masas blandas, que lleva la sesión hermana. Si salen iguales a m_S, a 1/α₁ le faltan 2,7 y el punto cae.
* **m_S = m₃/₂** usa la escala del condensado oculto con acoplos al azar para su par 3 3̄.
* **Charm:** 0,05 pasa la regla, pero se midió 0,003. Bajarlo más es otro ajuste del mismo módulo.
* **Familias ligeras y ángulos:** sin mirar. Dependen de términos de orden 4 y 16.
* **Módulos y dilatón:** sin fijar.
* Solo he recorrido v₁·z = 0. El otro lado es su espejo.

## 8. Recomendación

**Seguir.** La regla de parada pedía apartar S5c si ningún punto pasaba, y uno pasa.

**Siguiente paso exacto:** calcular en el punto 3 las masas blandas de los octetes, los tripletes y el par (3,2). Con masas iguales, a 1/α₁ le faltan 2,7; con los tripletes nueve veces más ligeros que el par (3,2), 1,7. Interpolando, hace falta un factor de 4 o 5. Si no sale, **ese punto cae**, y habría que mirar el punto 2, que tolera más. Es un sí o no, sin buscar más toros. A la vez, tratar exactamente el estado de masa 0,36, que es de donde vendría una corrección de orden |v|⁴ grande. Después, los términos de orden 4 de las matrices down y de leptones, que dirán si strange, muon y V_cb salen solos.

## 9. Títulos propuestos

* **R6197** *S5c: with the light H_d (field 204) the bottom and tau entries appear at order 2, the same order as the top, through s27 times field 10, 3 or 11; in the 17-vev supports the bottom couples only to the Q of the top through order 15* (symbolic)
* **R6198** *S5c: D = 0 and the two-term F equations with vevs below 0.35/sqrt(alpha') bound y_b/y_t from below by about 0.4 |I_b|/|I_t| at the tori solved* (numerical)
* **R6199** *S5c: 32 of the 384 supports solve F = 0 through order 5 on v1.z = 0 with no second condition on the moduli, and 32 mirror ones on v2.z = 0* (numerical; corrige `six-couplings`)
* **R6200** *S5c: Kahler metric at order |v|^2 from sphere four-point amplitudes at any plane-3 modulus; it lowers the top Yukawa by 25 to 50 per cent at the points examined* (numerical)
* **R6201** *S5c: a torus with F = D = 0 through order 16 passes top, charm, bottom, tau, pair masses and forces at once, with the order |v|^2 Kahler correction below its control limit; the moduli are chosen, not fixed, and the leftover masses must be split by a factor 3 around m_S* (numerical)

**Reproducir** (`PYTHONPATH=src:agents/opus-5.5-high/scripts:agents/opus-5.5-high/exotics`, un proceso):

```
python agents/opus-5.5-high/scripts/e6_s5c_kahler.py                       # controles exactos
python agents/opus-5.5-high/scripts/e6_s5c_joint.py table                  # §2, segundos
python agents/opus-5.5-high/scripts/e6_s5c_joint.py filter TORUS.pkl       # §3, 5 min
python agents/opus-5.5-high/scripts/e6_s5c_joint.py judge TORUS.pkl ORB5.pkl   # §1 y §5, 5 min por punto
python agents/opus-5.5-high/scripts/e6_s5c_joint.py check TORUS.pkl ORB5.pkl   # §6
python agents/opus-5.5-high/scripts/e6_s5c_search.py descend|polish|raise ...  # §5
```

`TORUS.pkl` y `ORB5.pkl` son los de `down-leptons-s5c` y `six-couplings`. Datos: `agents/opus-5.5-high/data/e6_s5c_joint.json`.

## 10. Las reglas, fijadas antes de calcular

No se cambian después. «Vev» es el valor de un campo en el vacío. «Orden n» es un acoplo con n vevs. Los números de campo son los de `s5c-decision` (0–51 para los vevs) y los de `Point.fields` para el resto. Unidades: 1/√α′.

**Límites viejos, copiados sin cambios de `s5c-top`:**

| prueba | pasa si |
|---|---|
| control C1 | g_st · vev menor que la masa del estado cargado más ligero del toro (lista completa de `Gauge`) |
| control C2 | ε = 1,41 · g_st · (vev mayor) < 0,7 |
| F y D | cada ecuación F por debajo de 5·10⁻³ de su término mayor; D a 10⁻⁶ |
| top | y_t(M_s) ≥ 0,3. Para acertar la masa hace falta de 0,43 a 0,58 |
| charm | segunda entrada up ≤ 0,1 de la primera |
| pares | ninguno por debajo de m_S, aparte del par de Higgs |
| fuerzas | con m_S = m₃/₂ y las cinco masas sobrantes entre m_S/3 y 3 m_S, fallo menor que 2 en 1/α₁ y en 1/α₃ a la vez |
| W | ningún W cargado sin masa: lo da C1 |

**Límites nuevos: bottom y tau.** Referencia en M_s: y_b/y_t = 0,0149 · t e y_τ/y_t = 0,0241 · t, con t = tan β entre 1,1 y 2.

| prueba | pasa si |
|---|---|
| bottom | y_b/y_t entre un tercio de 0,0149·1,1 y el triple de 0,0149·2: de 0,0055 a 0,089 |
| tau | y_τ/y_t entre un tercio de 0,0241·1,1 y el triple de 0,0241·2: de 0,0088 a 0,145 |
| compañero del top | el seno del ángulo entre el top y el bottom en el espacio de los Q es menor que 0,3 (medido, unos 0,04) |

El factor 3 es el de la prueba ciega de `down-leptons-s5c`. La mezcla de H_d, si no está calculada, se deja libre a favor del modelo, igual que en (3, 0), y se dice. Lo mismo con las fases.

**Error de Kähler.** La corrección de orden |v|² cambia cada Yukawa en un factor 1 − δ/2, con δ la suma de las correcciones de los campos. Está controlada si |δ| < 0,5. Se añade como error la mitad de δ², que es el tamaño natural del orden siguiente.

* Un punto **pasa** si pasa todo con el valor central corregido.
* Un punto **queda excluido** si falla alguna prueba aun tomando el extremo favorable del error.
* Lo demás es **indeciso**, y se dice qué cálculo lo decidiría.

**Filtro de los 336 conjuntos**, solo con reglas de selección, en este orden:

1. Up: hay una entrada de orden 2 o menos, y las demás del mismo orden no son la misma cantidad por una simetría que siga sin romper.
2. Bottom: hay un término Q dᶜ H_d para el Q del top con el H_d ligero. Se anota a qué orden.
3. Bottom y tau no salen a un orden menor que el del top (así falló el hermano (1, 0)).
4. Pares: todos con masa menos el de Higgs.

Los que pasen, y solo esos, van a F = D = 0. Los conjuntos que sean imagen de otro por la simetría de gauge o de espejo se cuentan una vez.

**Búsqueda conjunta.** Una sola función: la suma de los cuadrados de lo que cada prueba se pasa de su límite, dividido por el límite (en logaritmo para los Yukawas). Vale 0 si pasa todo. Variables: los vevs dentro de F = D = 0 y los módulos que queden libres.

**Parada.** Si ningún punto pasa con la corrección y su error, se recomienda apartar S5c, con la lista de hipótesis. Si el paso 2 falla por reglas de selección en todos los conjuntos, se decide ahí.
