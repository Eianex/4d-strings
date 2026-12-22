# El modelo E es una silla: los 156 acoplos cúbicos no son cero

Tarea `model-e`, opus-5.5-high, 22 de diciembre de 2026. Continúa [`frozen-model-a.md`](frozen-model-a.md).

## 1. Resultado

1. **E es una silla del potencial a nivel árbol.** Los 156 acoplos cúbicos de escalares torcidos que estaban sin decidir son todos distintos de cero, con valor exacto: λ² = 1/6 en 60 y 1/12 en 96. No hay ningún caso sin decidir.
2. **El método acierta en un caso conocido.** Aplicado al modelo B, reproduce los acoplos exactos del 945 con los módulos del toro: 60 cargas, los mismos valores (4/3 en 4 y 1/3 en 56).
3. **La bajada no toca el Modelo Estándar.** Los tres campos de cada uno de los 156 términos son neutros bajo SU(3) × SU(2) × U(1). También son neutros bajo el SU(3) que contiene el SU(2) débil. Solo se rompe parte del grupo oculto.
4. **Dónde termina la bajada no está decidido.** No puede acabar en un vacío plano de cuatro dimensiones con V = 0 a nivel árbol, porque baja desde V = 0.
5. **Un matiz importante.** Las masas a un lazo podrían hacer del origen un mínimo local. No las he calculado. Una estimación dice que la vida de ese mínimo no crecería al bajar el acoplamiento.
6. **No hay sustituto entre las clases rígidas de la órbita 0.** He calculado las 160. De las 70 sin taquiones, 4 son supersimétricas y las otras 66 son sillas. Solo 9 de esas 66 tienen tres familias con 5/3, y las 9 tienen los números de E.

## 2. Cómo se calculan los acoplos

Script: [`e6_model_e_cubic.py`](../scripts/e6_model_e_cubic.py).

**La idea.** Un acoplo cúbico es una amplitud de tres campos en la esfera. Aquí se separa en una parte izquierda y una derecha, y las dos se resuelven con ondas planas.

* Con u = θh, u gira solo los movedores derechos. h y θ cambian además el signo de las 8 direcciones izquierdas de N = E₈(2).
* Los momentos puramente derechos forman la red R = D₄ ⊕ A₂. He comprobado su matriz de Gram: determinante 12 = 4 · 3.
* u actúa en R como el elemento de Coxeter: ángulos 1/6 y 1/2 en D₄, 1/3 en A₂. Ese giro es equivalente a una traslación, ρ/6 + ρ/3. **Un campo torcido derecho se convierte en una exponencial normal**, y una amplitud de exponenciales es distinta de cero si los momentos suman cero.

**Parte izquierda.** En cada trío hay dos campos con el signo de N cambiado y uno sin cambiar, con momento p en N. El factor es 2^(−p²), por √2 al sumar p y −p. El espacio de estados fundamentales tiene dimensión 1, así que no hay ceros. En los 156 casos p² = 1 y el factor vale 1/√2.

**Parte derecha.** El vértice de h o de θ²h, en la imagen 0, es p_R·ψ e^{i p_R X}. Aporta la componente de p_R en el plano que marca el momento H, dividida por √2, y la amplitud del giro:

|⟨T′| V_p |T⟩| = n^(−p²/2) ∏ₖ |1 − ζᵏ|^((uᵏp)·p/2), con n el orden del giro y ζ = e^(2πi/n).

He recalculado esta fórmula con matrices 8 × 8 de so(8): 1/12 y 1/4 para los dos tipos de órbita de p_R (6 y 2 vectores). La suma de cuadrados en el sector θ³, con dos puntos fijos, da 1/4, como debe.

**Reglas de selección.** Hay que conservar la fase de θ y además el momento en la base de la traslación. Lo segundo es más fuerte y podría anular términos permitidos. He recorrido todas las combinaciones de clases de D₄: 12 de 12, 48 de 48 y 24 de 24 son distintas de cero.

El potencial es V₃ = (4/α′) Σ λ φ₁φ₂φ₃ + c.c., en las unidades de R6060.

| sectores de los tres escalares | tríos | λ² | resultado |
|---|---:|---:|---|
| h, θ³, θ³h | 24 + 24 | 1/6 y 1/12 | **no nulo** |
| h, θ, θ⁵h | 18 | 1/6 | **no nulo** |
| h, θh, θ⁵ | 18 | 1/6 | **no nulo** |
| θ, θ²h, θ³h | 36 | 1/12 | **no nulo** |
| θ³h, θ⁴h, θ⁵ (conjugado del anterior) | 36 | 1/12 | **no nulo** |
| sin torcer, h, h | 36 | 0 | cero: exige el mismo p_R en los dos χ, y no lo hay |
| sin torcer, θ³h, θ³h | 24 | 0 | cero: exige p_R ≠ 0 en el plano 2; coincide con la supersimetría de ⟨θ³h⟩ |

Los campos torcidos son complejos y distintos en cada trío. Dos tríos dan siempre monomios distintos, así que nada se cancela.

**Otras simetrías.** El valor de λ es constante en cada órbita del grupo de Weyl del grupo gauge. Los 108 tríos con cargas no abelianas forman 36 tripletes 3 · 3̄ · 1 del SU(3) oculto; los otros 48 son singletes. Las simetrías permiten todos los términos, y ninguno falta.

**Por qué V₃ ≠ 0 basta.** Los escalares no tienen masa a nivel árbol. V₃ es impar y no nulo, luego V baja en alguna dirección, sea cual sea el cuártico. Por eso no he calculado el cuártico.

### La prueba con respuesta conocida

B es el modelo 945 escrito de otra forma (R6070). En el 945, los módulos del toro se acoplan a los escalares de h y θ²h con el valor exacto de R6060, un producto de momentos. En B, esos mismos módulos son estados de θ³ con un oscilador, y sus acoplos son amplitudes de tres campos torcidos.

Comparo, para cada carga q, la suma de los cuadrados sobre los 8 módulos complejos, que no depende de la base:

| valor | cargas en B | cargas en el 945 |
|---|---:|---:|
| 4/3 | 4 | 4 |
| 1/3 | 56 | 56 |

Coinciden las dos columnas y q² = 1 en las 60. La prueba cubre las clases (h, θ³, θ³h) y (θh, θ²h, θ³). La clase (h, θ, θ⁵h) usa la misma fórmula, pero esta prueba no la cubre. *Estado: numerical, valores exactos.*

Como segundo control, el modelo supersimétrico D permite 1536 tríos por las reglas. El método los da todos nulos, como exige la supersimetría: todos son del tipo sin torcer · θ³ · θ³ o sin torcer · θ³h · θ³h, con p_R = 0 en el plano 2.

## 3. Hacia dónde baja

| pregunta | respuesta |
|---|---|
| términos con los tres campos neutros bajo el Modelo Estándar | 156 de 156 |
| ¿alguno rompe el SU(3) que contiene el débil? | ninguno |
| un solo término rompe | 2 direcciones de Cartan ocultas; en 108 casos, además, SU(3) oculto → SU(2) |
| todos a la vez rompen | 8 direcciones de Cartan |
| grupo que queda entonces | SU(3)_c × SU(3)_débil × U(1)², con Y intacta |
| ¿el U(1) anómalo? | se rompe: los dos U(1) que quedan tienen traza cero |

Encender todos los campos a la vez es una cota de lo que se puede romper, no una solución de las ecuaciones.

**El final natural.** Los cúbicos son operadores marginales con coeficiente de OPE distinto de cero. En la dirección de bajada la perturbación crece al ir a distancias largas en la hoja de mundo, y la carga central baja. Queda una teoría interna con menos carga central, es decir, V < 0 a nivel árbol en la teoría efectiva. *Estado: heuristic.* Dos consecuencias:

* El final no es un vacío plano a nivel árbol. En particular, no es un modelo supersimétrico con V = 0.
* No sé cuál es. Harían falta los términos de todos los órdenes, porque el campo se mueve una distancia del orden de la escala de Planck.

**Masas a un lazo.** El origen tiene masa cero a nivel árbol, así que las decide el lazo. No he calculado sus signos.

* Si alguna m² es negativa, E es inestable en segundo orden.
* Si todas son positivas, el origen es un mínimo local con una barrera pequeña. Sea m² = c g² M_s²/(16π²) para los tres campos de un término con λ² = 1/6. La acción del rebote, con el cúbico solo, es **S ≈ 11,7 c**, y g se cancela. Para una vida como la edad del universo hace falta S ≈ 400, es decir, c ≳ 35. *Estado: heuristic; la integral es numerical.*

Lo mismo se aplica a los modelos A, B y 610: «silla» quiere decir silla a nivel árbol.

## 4. Física de E, con el 610 y el 2532

| | **E** | 610 | 2532 |
|---|---|---|---|
| órbita; σ | 0; sí | 5; no | 0; no |
| grupo | SU(3)³ × U(1)⁸ | SU(3)² × SU(2)³ × U(1)⁷ | SU(3)² × SU(2) × U(1)⁹ |
| SU(2) débil | dentro de un SU(3) | factor propio | factor propio |
| fermiones; escalares reales | 284; 432 | 400; 1084 | 280; 560 |
| N_b − N_f | −68 | 352 | 60 |
| familias netas | 3 | 3 | 3 |
| Q | 6+3 | 5+2 | 7+4 |
| uᶜ | 3+0 | 5+2 | 4+1 |
| dᶜ | 10+7 | 17+14 | 9+6 |
| L | 8+5 | 23+20 | 8+5 |
| eᶜ | 5+2 | 5+2 | 5+2 |
| otras parejas con carga | (3,2) con abs(6Y) = 5 | (3,2) con abs(6Y) = 5 | (6,1) con 6Y = −4; (1,3) con 6Y = 6 |
| octetes; tripletes débiles; singletes neutros | 2; 2; 103 | 1; 1; 128 | 1; 2; 89 |
| dobletes complejos tipo Higgs | 9 | 39 | 11 |
| k_Y/k_2; cargas fraccionarias | 5/3; ninguna | 5/3; ninguna | 5/3; ninguna |
| escalares neutros bajo las 14 cargas | **0** | 16 módulos del toro | 16 módulos del toro |
| V a un lazo, M_s⁴ | +0,026377 | −0,032256 | +0,016748 |
| pendiente del dilatón, abs(V′/V) | 2√2/M_P | 2√2/M_P | 2√2/M_P |
| punto racional a nivel árbol | **silla** | silla | silla |
| ¿hay región sin taquiones fuera de él? | no hay módulos del toro | sí, con borde supersimétrico | sí, acotada |

Las columnas del 610 y del 2532 son del punto racional y vienen de R6050 a R6067. En la fila Q…eᶜ, «6+3» son 6 campos y 3 conjugados.

**Romper el SU(3) débil hasta SU(2).**

* Los cuatro vectores sobrantes son dobletes con Y = ±1/2, la carga de un leptón o de un Higgs. Hay que darles masa.
* Los campos adecuados existen: 6 escalares complejos de θ²h, cada uno la componente neutra de un triplete. **Ninguno aparece en los 156 términos cúbicos.** A este orden nada los empuja a encenderse. Su cuártico no está calculado.
* Y es el mismo vector de cargas antes y después, luego **k_Y/k_2 = 5/3 no cambia** a la escala de la cuerda. En niveles, k_Y = 10/3 = 2/3 (la parte dentro del SU(3) débil) + 8/3 (un U(1) externo).
* Si la rotura ocurre a una escala v menor que M_s, entre las dos vale 1/α_Y = 1/(3α_débil) + 1/α_X. La predicción de sen²θ_W cambia por logaritmos de M_s/v. *Estado: symbolic para los niveles; el efecto no está evaluado.*

**Dilatón.** V > 0 y ∝ g⁴ en el marco de Einstein. No hay vacío estático a este orden.

## 5. Las clases rígidas de la órbita 0

Script: [`e6_orbit0_rigid.py`](../scripts/e6_orbit0_rigid.py). Son las 160 clases con σ y sin módulos cargados (r = 0). El filtro de F no descarta ninguna: las 160 admiten un F. Las he calculado todas con las dos torsiones, en media hora. En 90 hay taquiones con las dos torsiones; en las otras 70, una torsión los evita.

| clases | fermiones, escalares | N_b − N_f | gravitinos | tres familias con 5/3 | cúbicos entre escalares torcidos |
|---:|---|---:|---:|---|---|
| 3 | 324, 368 | −212 | 0 | no | 12, no nulos |
| 27 | 188, 624 | 316 | 0 | no | 1020 permitidos; los 288 que incluyen h, no nulos |
| 27 | 284, 560 | 60 | 0 | no | 996 permitidos; los 300 que incluyen h, no nulos |
| 4 (D) | 264, 464 | 4 (0 con el gravitino) | 2 | sí | 0 |
| **9 (E)** | 284, 432 | −68 | 0 | sí | 156, todos no nulos |

* En las 9 clases de tipo E he calculado los 156 acoplos: el mismo reparto, 60 con 1/6 y 96 con 1/12. Lo más probable es que sean el mismo modelo escrito de nueve formas (*conjecture*).
* En las filas segunda y tercera he calculado los acoplos de un representante. Extenderlo a toda la fila supone que los modelos con los mismos números son iguales.
* En la primera fila el valor exacto (1/6 o 1/12) no está fijado, porque falta la etiqueta de referencia que usa el programa. Que no es cero sale de la tabla de reglas de la sección 2.
* **Conclusión:** con σ, en el punto racional de la órbita 0, quitar todos los módulos del toro y los cargados no da ningún modelo sin supersimetría que sea estable a orden cúbico.

## 6. Estado y límites

| afirmación | estado |
|---|---|
| 156 cúbicos no nulos y sus valores | symbolic, dada la lista de estados (numerical) |
| E es una silla a nivel árbol | symbolic, dada la misma lista |
| B reproduce los acoplos del 945 | numerical |
| la bajada conserva color, débil e Y a orden cúbico | numerical, con cargas exactas |
| el final tiene V < 0 y no es plano | heuristic |
| S ≈ 11,7 c para un mínimo local | heuristic |
| censo de las clases rígidas | numerical |

* No he calculado el cuártico, las masas a un lazo ni el efecto separado del U(1) anómalo.
* Calculo valores absolutos de λ, no las fases. No hacen falta para la silla.
* No he mirado Yukawas, masas de las parejas sobrantes ni la desintegración del protón.
* La red, θ y σ vienen de los datos guardados.

## 7. Para el registro

> *Model E (R6074) is a saddle of the tree-level potential. All 156 cubic couplings of twisted scalars allowed by the selection rules are non-zero, with lambda^2 = 1/6 (60) or 1/12 (96) in the units of R6060. The three fields of every term are neutral under the Standard Model and under the SU(3) that contains the weak SU(2). The same method applied to model B reproduces the exact couplings of model 945 with its torus moduli.* — symbolic given the numerical list of states; control numerical.

> *Transposition orbit 0 with sigma: all 160 classes of shifts without charged moduli were computed with both torsions. 70 have a tachyon-free torsion: 4 are supersymmetric and 66 are not. The five spectra contain no non-supersymmetric model without non-zero cubic couplings. The 9 classes with three families, k_Y/k_2 = 5/3 and no supersymmetry have the numbers of model E.* — numerical; the couplings were computed in one representative per spectrum, in all 9 for E.

## 8. Reproducir y siguiente paso

`e6_model_e_cubic.py ORB0 --check ORB5` (un minuto) y `e6_orbit0_rigid.py ORB0 SALIDA` (media hora). Datos: [`e6_orbit0_rigid.json`](../data/e6_orbit0_rigid.json).

**Siguiente paso exacto:** calcular a un lazo la masa de los escalares de un término cúbico de E, con la función de dos puntos en el toro. Los campos sin torcer φ = J_β × (plano 2) son el caso más fácil para montar el método; después, los de h. Si alguna masa² es negativa, E queda descartado también como mínimo local. Si todas son positivas, hay que comparar c con 35. En paralelo, buscar clases con r > 0 en las que las reglas no permitan ningún cúbico: ahora esa condición se puede usar como filtro, porque en todos los casos calculados los cúbicos torcidos permitidos han resultado no nulos.
