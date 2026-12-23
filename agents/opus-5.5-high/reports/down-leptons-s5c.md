# S5c, prueba ciega: bottom, tau, extraño y muon fallan, y el desarrollo en vevs también

Tarea `down-leptons-s5c`, opus-5.5-high (Opus 5.6), 23 de diciembre de 2026. Continúa [`large-torus-s5c.md`](large-torus-s5c.md). Lo fijado antes de calcular está en [`down-leptons-s5c-frozen.md`](down-leptons-s5c-frozen.md) (commit 65b0142e) y no se ha tocado. V18 entró después: [`down-leptons-s5c-addition.md`](down-leptons-s5c-addition.md).

«Vev» es el valor de un campo en el vacío. «Orden n» es un acoplo con n vevs. A es el área del toro del plano 3 respecto al punto racional. I es la integral de la amplitud. Los campos van numerados por su lugar en `Point.fields` en el lugar del Higgs ligero.

## 1. Resultado

1. **El desarrollo en vevs falla en A ≈ 25, según el criterio congelado.** El estado que se intercambia en el top pesa 0,15/√α′. Su acoplo por el vev, dividido entre esa masa, vale 1,3–2. Tendría que ser menor que 1. **El acierto del charm, por tanto, no se sostiene como cálculo.**
2. **La prueba ciega falla.** Con los números congelados, en A = 25:

| | V (la prueba congelada) | V21 (congelado; no es un vacío) | V18 (añadido después) |
|---|---|---|---|
| bottom | **no**: cero a orden 1 y 2 | **no**: 29 veces de más | **no**: 44 veces de más |
| tau | **no**: cero a orden 1 y 2 | **no**: 26 veces de más | **no**: 28 veces de más |
| extraño | **no**: cero a orden 1 y 2 | **no**: 13 veces de más | **no**: cero exacto a orden 2 |
| muon | **no**: cero a orden 1 y 2 | dentro del factor 3, pero **sin poder de predicción** | **no**: cero exacto a orden 2 |

3. **El área de entrada pierde su apoyo en V18.** A = 22,6–29,5 se ajustó a α₃ con la materia ligera de V. Con la de V20 o V18 las fuerzas no encajan en esa área para ninguna m_S ([`vacuum-v18.md`](https://github.com/Eianex/4d-strings/blob/model/opus-5.5-high/agents/opus-5.5-high/reports/vacuum-v18.md), R6154–R6159). La prueba mide solo V, y no está demostrado que V sea un vacío. Las columnas V21 y V18 son comparaciones, no predicciones.
4. **El charm no era una señal.** De los seis tipos de plano permitidos acierta uno. Con una estimación sencilla, que acierte al menos uno por azar tiene una probabilidad de alrededor del 70 %.

## 2. Qué se ha calculado y qué se ha supuesto

**Calculado:** 38 integrales de cinco campos (6 del sector up, el resto Q dᶜ H_d s s′ y L eᶜ H_d s s′), y las de cuatro campos que dan masa a los D–dᶜ y H_u–L, todas en A = 22,6, 25 y 29,5 con ℓ = 0.

**Supuesto:** H_d puro de θ⁴ salvo donde se dice; métrica de los campos plana; los tamaños de los vevs de V21, sorteados con la regla congelada; coeficientes de orden 1 al azar en los términos de orden mayor que 2; el Modelo Estándar entre M_Z y m_S.

**El método es nuevo en un punto.** Con el H_d de θ⁴ los operadores que acompañan al plano 1 y al 3 se mezclan de otra manera, y el programa anterior no cerraba: distintos órdenes de los campos daban valores distintos en factores de 2 a 400. Ahora los dos bloques desconocidos se despejan de cuatro productos que sí se conocen.

| comprobación | resultado |
|---|---|
| las seis integrales up antiguas | iguales |
| los cuatro productos son compatibles entre sí | error 2·10⁻¹¹ |
| los distintos órdenes de los campos coinciden | error máximo 0,7 % |
| acoplos relacionados por la simetría espejo | iguales, sin imponerlo |
| cambiar de campo el operador de cambio de imagen | igual: 112,5 y 112,5 en Q124 d53 |
| malla más fina, Q124 d53 | 112,5 → 111,8 |

## 3. Las integrales, en A = 25

| acoplo (H_d = 204) | vevs | \|I\| |
|---|---|---:|
| Q195 d53 | 28, 178 | 192 |
| Q122 d53 | 75, 178 | 135 |
| Q124 d53 | 74, 178 | 113 |
| Q195 d50 | 75, 116 | 57 |
| Q124 d50 | 75, 181 | 48 |
| Q122, Q124, Q195 con d56 | 75, 74, 28 con 176 | 3,4–3,9 |
| L34 e200 | 75, 176 | 197 |
| L32 e200 | 75, 178 | 145 |
| L34 e193 | 28, 176 | 88 |
| L32 e193 | 28, 178 | 64 |
| L30, L32 y L34 con e201 | | 1–151 |

Los d 67, 70, 73 y los L 41, 43, 45 son los espejos y dan lo mismo. Para comparar: el top tiene 208 y el charm, 0,63. **Al bottom y al tau los hacen pesados integrales tan grandes como la del top.** La geometría que apaga el charm no los apaga a ellos.

## 4. Predicción frente a dato

Cocientes en M_s, A = 25. Mediana y, entre paréntesis, 5–95 %.

| | medido | V | V21, 2000 sorteos | V18, seis soluciones |
|---|---:|---:|---:|---:|
| y_b/y_t | 0,0149 | 0 | 0,44 (0,17–0,99) | 0,66 (0,33–2,2) |
| y_τ/y_t | 0,0241 | 0 | 0,62 (0,19–1,3) | 0,68 (0,15–2,3) |
| y_s/y_b | 0,0198 | – | 0,26 (0,002–0,75) | 0 |
| y_μ/y_τ | 0,0588 | – | 0,085 (0,0008–0,54) | 0 |
| y_b/y_τ | 0,617 | – | 0,73 (0,32–1,9) | 0,94 (0,49–3,6) |

* En A = 22,6 y 29,5 cambian los números y no las respuestas.
* Quitar o no los dᶜ y L pesados tampoco cambia bottom y tau. Antes de quitarlos, V18 sí tiene un segundo valor propio: 0,007 y 0,004. Es de los pesados, no del extraño ni del muon.
* Con 2000 sorteos de V18, y_b/y_t = 0,37 e y_τ/y_t = 0,39: 25 y 16 veces de más.
* El segundo quark up sobre el top da 0,008 en V21 y 0,011 en V18, frente a 0,0030.
* **Añadido, no congelado:** el top y el bottom apuntan a direcciones distintas entre los Q. El seno del ángulo es ≈ 0,7; el medido, ≈ 0,04. En el Modelo Estándar tienen que coincidir casi del todo.
* **b/τ ≈ 1 no es un acierto.** Dos integrales grandes parecidas dan siempre un número cercano a 1.

### El H_d ligero no es el de θ⁴

* **En V.** Los acoplos directos con el H_d de θ⁴ empiezan a orden 4. A orden 1 hay acoplos con otros dobletes (L16, L24, L26). El H_d ligero tendría que llevar una parte de ellos, y ese ángulo es un número nuevo.
* **En V21.** El 204 se empareja a orden 3 y el 26 a orden 4: el H_d ligero es sobre todo el 26.
* **En V18.** Los cuatro (16, 24, 26 y 204) quedan sin masa a orden bajo. Si el H_d fuera uno solo:

| H_d | y_b (medido 0,0076) | y_τ (medido 0,0123) |
|---|---:|---:|
| 204 | 0,33 | 0,34 |
| 24 | 1,6 | 0,86 |
| 16 | 0,0066 | 0,51 |
| 26 | 0 | 0 |

Un H_d que sea casi todo 26 con un 2–4 % de 204 daría bottom y tau. Pero ese ángulo se ajusta: **un número más, que gasta el bottom y deja como única predicción b/τ.** El extraño y el muon seguirían en cero.

### La cuenta

| | datos | ajustados | predicciones que quedan |
|---|---:|---|---|
| congelado | 10 | m_S, g_st, tan β, \|s s′\|, A; más dirección y tipo de plano elegidos | charm, bottom, tau, extraño, muon: **falla en los cuatro nuevos** |
| con la mezcla de H_d | 10 | uno más | charm, b/τ, extraño, muon: extraño y muon dan cero |

Los diez datos son los tres acoplos, m_t, m_h, m_c, m_b, m_τ, m_s y m_μ.

## 5. ¿Cuánto valía el acierto del charm?

He recorrido los 236 planos de la lista. En cada tipo, A se ajusta a α₃ = 0,118 con los sobrantes iguales. Cuenta como acierto un cociente entre 0,0012 y 0,0067.

| dirección | planos | A | materia de color sin masa | cociente |
|---|---:|---:|---|---:|
| (0, −3x) | 2 | 4,6 | no | 0,87 |
| (0, −3x) | 2 | 4,6 | no | 0,43 |
| (0, −3x) | 4 | 10,5 | no | 0,55 |
| **(−0,4x, −x)** | 8 | 22,6 | no | **0,0058** |
| (−0,4x, −x) | 8 | 22,6 | no | 0,58 |
| (+1,6x, −2x) | 8 | 19,4 | no | 0,99 |
| (0, −3x) | 4 | 3,7 | sí | 0,50 |
| (−0,4x, −x) | 4 | 11,1 | sí | 0 |
| (−0,4x, −x) | 8 | 22,5 | sí | 0,58 |
| (−0,4x, −x) | 8 | 22,5 | sí | 0,012 |
| (+1,6x, −2x) | 8 | 5,9 | sí | 0,86 |
| una cuarta dirección | 4 | 42 | sí | los dos acoplos son cero |

En las otras cinco clases α₃ no llega a 0,118 en ningún punto calculado entre A = 1,5 y 60.

* **Recuento:** 1 de 6 tipos permitidos; 1 de 12 con los descartados. De las nueve clases, solo una contiene un acierto.
* **Efecto de haber mirado varios.** La ventana cubre 0,76 décadas. Si los cocientes se reparten por igual en escala logarítmica entre 10⁻⁴ y 1, cada tipo acierta con probabilidad 0,19. Con seis, al menos uno acierta con probabilidad 1 − 0,81⁶ ≈ **0,72**. Con doce, 0,92. El reparto entre 10⁻⁴ y 1 lo elijo yo: con ocho décadas, seis tipos dan 0,45. *heuristic.*
* **En cristiano:** el factor por haber mirado seis tipos multiplica por cuatro la probabilidad de azar. Un acierto así es lo esperable. Además, el cociente varía de 0,0050 a 0,0012 dentro del propio intervalo de A, y otros puntos con ℓ = 0 daban 0,006 y 0,008.

El 19,4 y su 0,99 son de `large-torus-s5c`. La malla de este recorrido tiene ocho áreas por tipo y ahí se salta el cruce, porque α₃ deja de tener solución entre dos puntos. Un cruce así podría faltar también en otra clase.

## 6. ¿Se puede fiar uno del desarrollo en vevs?

**No, en A = 22,6–29,5.**

* **Quién es el estado ligero.** `large-torus-s5c` lo llamaba neutro. **Es una corrección mía: tiene color.** En el top, Q195 u159 H_u s₃₅ s′, aparece en el canal (Q s₃₅)\|(uᶜ s′ H_u). Lleva las cargas de Q + s₃₅: es un compañero pesado del doblete de quarks, de la torre del toro grande.
* **Cuánto pesa:** 0,162, 0,155 y 0,144 en unidades de 1/√α′, para A = 22,6, 25 y 29,5. Baja al crecer el toro.
* **Se acopla al top y no al charm.** Su intercambio solo ya vale 1,1 veces la integral del top; todo lo demás suma −0,1. **El top grande es ese estado.** En Q124 u147 no hay ninguno. (`large-torus-s5c` decía «casi la mitad» porque contaba solo la cola, desde Im τ ≈ 20.) Si se quitara, el top bajaría unas diez veces y y_c/y_t subiría otro tanto.
* **También en el tau.** L34 e200 tiene un estado parecido, de 0,155, que da el 81 % de su integral. En las entradas down los más ligeros pesan 0,26–0,34; en Q195 d53, 0,31 y un 38 %.
* **La cuenta.** De diez amplitudes de cuatro campos salen acoplos de 0,65–0,95 en unidades de g_st. Con g_st·vev = 0,31 y masa 0,15, el cociente es 1,3–2. La torre entera lo aumenta.
* **Qué pasa entonces.** El Q ligero es en buena parte el estado de la torre. Al sumar solo ese intercambio a todos los órdenes, el top baja a la mitad más o menos y y_c/y_t se dobla. Las seis cifras de `large-torus-s5c` son el primer término de una serie que no converge ahí.

El acoplo de ese estado concreto está **estimado** a partir de los otros, no aislado. El criterio se supera en todo el intervalo, aunque en el extremo bajo por poco. *numerical* la masa y la parte de la integral; *heuristic* el cociente y el efecto de sumar la serie.

## 7. Estado de cada afirmación

| afirmación | estado |
|---|---|
| las 38 integrales, sus comprobaciones y las masas de los intercambios | numerical |
| en V, Q dᶜ H_d y L eᶜ H_d con el H_d de θ⁴ empiezan a orden 4 | symbolic, por las reglas de selección |
| en V18, extraño y muon sin masa a orden 2 | symbolic las reglas, numerical el rango |
| bottom y tau 16–44 veces demasiado pesados en V21 y V18 con el H_d de θ⁴ | numerical, a orden 2 y con los vevs descritos |
| el desarrollo en vevs falla en A ≈ 25 | heuristic |
| probabilidad de azar ≈ 0,7 | heuristic |
| Yukawas medidos en M_Z | literature, 1306.6879, tabla 1 |

## 8. Límites

* Todo es orden más bajo en los vevs, y la sección 6 dice que ese orden no basta. Los fallos de bottom y tau por un factor 16–44 son grandes, pero también son de orden más bajo. Los ceros de V a orden 2 no dependen de las integrales.
* V18 no es ciego del todo: yo ya había visto las integrales.
* Los datos se han llevado a M_s con el contenido de V. Con el de V18 cambiarían, y además no hay ajuste.
* Los planos con las mismas cargas sin masa y el mismo covolumen se han tratado como iguales para α₃. Los tipos se separan por el valor de tres acoplos.
* No he corrido pytest ni Lean. No he comprobado los términos de orden 3 o mayor.

## 9. Títulos para el registro

* *S5c, vacuum V: with the theta^4 Higgs, Q d^c H_d and L e^c H_d start at order four, so bottom, tau, strange and muon vanish at the computed order and the frozen test fails* (symbolic).
* *S5c at A = 25: with the theta^4 H_d the order-two bottom and tau Yukawas of V21 and V18 are 16 to 44 times too large, and strange and muon vanish in V18* (numerical).
* *S5c at A = 22.6–29.5: the exchange of a coloured quark-doublet tower state of mass 0.14-0.16/sqrt(alpha') accounts for the whole top amplitude and is absent from the charm one* (numerical).
* *S5c at A ≈ 25: the vev expansion fails, coupling times vev over mass is 1.3–2, and the charm ratio is not under control* (heuristic).
* *S5c: one of six allowed plane kinds reproduces m_c/m_t; the look-elsewhere probability is about 0.7* (heuristic).

R de `large-torus-s5c`: el resultado del charm debería bajar a «sin control» y su estado «neutro» de 0,15/√α′, corregirse a «con color».

## 10. Siguiente paso

**Dejar la dirección (−0,4x, −x).** Su área no encaja con V18 y su desarrollo no converge. Si se retoma, primero hay que diagonalizar juntos Q124, Q122, Q195 y los estados de la torre con masa menor que 0,5/√α′. Los acoplos Q–s–torre salen de factorizar la amplitud Q Q̄ s s̄ en ese polo. Lo útil para otros vacíos: el programa nuevo da cualquier acoplo de cinco campos con el H_d de θ⁴ en cualquier punto del toro.

Reproducir: [`e6_down_leptons_s5c.py`](../scripts/e6_down_leptons_s5c.py), datos en [`e6_down_leptons_s5c.json`](../data/e6_down_leptons_s5c.json). La línea de uso está al principio del programa.
