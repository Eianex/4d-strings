# ¿Salen las tres fuerzas en la clase Z6-I sin supersimetría?

Tarea `z6i-forces`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Continúa `z6i-yukawa-orders.md`.

## 1. Resultado

1. **Ninguno de los 45 espectros predice las fuerzas.** Algunos las permiten eligiendo masas, y otros ni eso. *Numerical.*
2. **Tres son imposibles con cualquier masa, escalares incluidos:** filas 50, 164 y 166. Otros tres (24, 119 y 172) solo encajan con escalares ligeros además del Higgs. Los otros 39 admiten un ajuste.
3. **Esos 39 ajustes no predicen nada.** Hay dos datos y al menos dos masas libres.
4. **Con un solo número libre fallan los 45, y por mucho.** Si cada masa sigue el orden de la tabla de Yukawas, M = εⁿ M_s, el fallo queda entre 11 y 13,4 unidades de 1/α. Sin materia sobrante es 13,3: seguir la tabla apenas ayuda, porque lo mejor es casi siempre ε cerca de 1.
5. **Los umbrales de la cuerda son pequeños y casi siempre empeoran algo.** En 18 espectros mueven las diferencias entre fuerzas 0,4 o menos. Hacen falta 12 o 13. No cambian ningún veredicto.
6. **SU(4)₂ (fila 13) ajusta, pero mal.** Pide los 13 pares d a 4·10¹⁰ GeV y los 14 pares L a 5·10¹⁷, un factor 10⁷ entre dos tipos que la tabla pone a órdenes parecidos.
7. **El orden para la prueba de estabilidad cambia.** Caen 166 y 172. Suben 25, 41, 184 y 65 (sección 6).

## 2. Por qué cuesta tanto: la hipercarga pesa demasiado

Con solo el Modelo Estándar hasta M_s = 4,5·10¹⁷ GeV:

| | 1/α₁ | 1/α₂ | 1/α₃ |
|---|---:|---:|---:|
| medido, llevado a M_s (un lazo) | 35,4 | 47,8 | 48,7 |

La cuerda pide que sean iguales. La materia sobrante tiene que bajar 1/α₂ en 12,4 y 1/α₃ en 13,3 **más que** 1/α₁. Cada tipo aporta esto, por unidad de ln(M_s/M)/2π:

| tipo | Q | u | d | L | e | triplete débil | octeto | sexteto de color | (3,2) de Y = 5/6 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| a favor de la débil, b₂ − b₁ | +1,9 | −1,1 | −0,3 | +0,3 | −0,8 | +1,3 | 0 | −0,5 | −1,3 |
| a favor del color, b₃ − b₁ | +1,2 | −0,4 | +0,4 | −0,4 | −0,8 | 0 | +2 | +2,8 | −2 |

- **d y L juntos no hacen nada**: se cancelan. Y son la mayoría de los pares.
- **e y (3,2) empujan en contra** y están en casi todos los modelos.
- Sumando todos los fermiones sobrantes, **el color gana menos que la hipercarga en 44 de los 45**, y la débil en 34. La excepción es la fila 65, donde ganan las dos.

Esta es la razón general: con todos los sobrantes a escalas parecidas, las tres fuerzas no se acercan. Hay que dejar ligeros justo los tripletes, octetos, sextetos, Q o d, y mantener e, L y (3,2) cerca de M_s. *Numerical; no tengo un argumento que obligue a ese signo.*

**Repartir masas dentro de un tipo no ayuda.** A un lazo solo cuenta la media geométrica de las masas de los campos con las mismas cargas. El reparto que hace falta es **entre tipos**. *Symbolic.*

## 3. Los 45, uno a uno

| resultado (umbrales no incluidos) | filas |
|---|---|
| imposible aun con escalares ligeros | 50, 164, 166 |
| imposible sin escalares ligeros | 119, 172; y 24, que falla por 0,15 y queda dentro de la tolerancia |
| pide un triplete débil por debajo de 10 TeV | 14, 16, 60, 93, 116, 151, 154, 157, 181, 182, 185, 190, 197 |
| ajusta con 9 multipletes ligeros o más, sin bajar de 10 TeV | 13, 58, 143, 108, 114, 115, 177 |
| ajusta con 4 a 6 | 92, 103, 146, 161, 169, 184, 188, 194 |
| ajusta con 2 o 3 | 10, 25, 39, 41, 46, 47, 62, 65, 75, 104, 170 |

«Ligero» es por debajo de M_s/10. Las cuentas mínimas ponen esos campos tan abajo como haga falta, hasta 1 TeV.

En los tres imposibles la fuerza débil vive en un SU(3)₂, igual que el color. Falta materia que toque solo a la débil: uno o ningún triplete. Con todo libre, bosones pesados incluidos, y con los umbrales, a cada fuerza le faltan 2,9, 0,8 y 0,8 unidades. Eso es 5,9, 1,5 y 1,6 en las diferencias, más que la tolerancia de 1.

**Cuánto se aparta de la tabla cada ajuste.** Dejo a cada tipo un coeficiente k y busco el k más moderado que ajusta, eligiendo el mejor ε:

| fila | grupo sin U(1) | factor k necesario | masas ligeras (dos lazos, con umbral, GeV) |
|---:|---|---:|---|
| 65 | SU(3)₂² × SU(2)₂ × SU(2)₁² | 120 | Q, octeto, sexteto y tripletes a 2·10¹² |
| 25 | SU(4)₂ × SU(2)₂² × SU(3)₁ | 180 | tripletes y sexteto a 2·10¹², d a 1·10¹³ |
| 184 | SU(3)₂ × SU(2)₂³ | 240 | tripletes y octeto a 1·10⁹, d a 3·10¹¹ |
| 41, 62, 75 | SU(4)₂ × SU(2)₂² × SU(3)₁ | 770 | tripletes y sexteto a 2·10¹², d a 1·10¹³ |
| 161 | SU(3)₂² × SU(2)₂ | 1 300 | tripletes a 6·10¹¹, d y octeto a 4·10¹⁰ |
| 104 | SU(3)₂ × SU(2)₂ × SU(3)₁ | 1 800 | Q, tripletes y octeto a 4·10¹¹, d a 5·10¹³ |
| 13 | SU(4)₂ × SU(2)₂ × SU(3)₁ | 15 000 | tripletes a 3·10¹¹, d a 4·10¹⁰ |
| 169 | SU(3)₂ × SU(2)₂³ × SU(2)₁ | 26 000 | tripletes a 4·10⁹, d y octeto a 4·10⁷ |

e, L, u y (3,2) quedan en todos a 3·10¹⁷ GeV o más. Coeficientes de 100 o más no son naturales.

**Una salvedad importante.** Los órdenes son cotas inferiores. Si algunos términos permitidos fueran cero, tripletes, octetos y d podrían ser más ligeros de lo que dice la tabla. Admitiendo eso y con ε = 0,1, unos veinte modelos siguen siendo compatibles sin coeficientes grandes. En cambio 14, 16, 60, 93, 116, 151, 154, 157, 177, 181, 182, 185, 190 y 197 exigirían además que e, L o (3,2) pesaran de 14 a 200 veces más de lo que permite la tabla. Este último cálculo no estaba en las reglas; lo añadí al ver el punto 4.

## 4. ¿Alguna fuerza se hace fuerte?

- **Con todos los pares a 1 TeV, sí, en los 45.** Ocurre entre 10⁵ y 2·10¹⁶ GeV, siempre por debajo de M_s. El mejor es el 169.
- **En los ajustes, no.** 1/α en M_s queda entre 26 y 33 en los ajustes que dejan lo más pesada posible la materia ligera, con g_st de 0,88 a 0,99.
- Los pares no pueden ser todos ligeros. A masa común, el suelo va de 3·10⁵ GeV (169) a 9·10¹³ GeV (10), a un lazo y exigiendo 1/α ≥ 2 en M_s.
- **Grupos ocultos.** Con todo el contenido sin masa, los SU(3) de nivel 1 son asintóticamente libres, con b de −3 a −6,5. También muchos SU(2) de nivel 1. Los ocultos de nivel 2 no lo son. Es información: no he calculado dónde condensan.

## 5. Umbrales exactos

δ_i es lo que suma la torre de la cuerda a 1/α_i en M_s. Δ_i = V_i + U: V es propio de cada fuerza y U es común.

| fila | Δ₁ | Δ₂ | Δ₃ | U | δ₁ − δ₂ | δ₁ − δ₃ |
|---:|---:|---:|---:|---:|---:|---:|
| 13 (SU(4)₂) | −9,019 | −12,229 | −14,043 | −27,428 | +0,255 | +0,400 |
| 25 | −9,316 | −11,527 | −12,751 | −27,251 | +0,176 | +0,273 |
| 41 | −11,322 | −11,727 | −12,951 | −27,499 | +0,032 | +0,130 |
| 65 | −8,926 | −11,554 | −10,176 | −25,978 | +0,209 | +0,100 |
| 184 | −8,138 | −10,097 | −10,937 | −25,688 | +0,156 | +0,223 |
| 161 | −8,932 | −8,685 | −10,115 | −25,278 | −0,020 | +0,094 |
| 104 | −10,835 | −12,502 | −13,342 | −27,352 | +0,133 | +0,199 |
| 169 | −6,093 | −7,285 | −7,581 | −23,562 | +0,095 | +0,118 |

Los otros diez (24, 50, 103, 114, 119, 164, 166, 170, 172 y 177) están en los datos. En los 18, δ₁ − δ₂ va de −0,12 a +0,26 y δ₁ − δ₃ de 0,01 a 0,40.

- **El signo casi nunca ayuda.** Un valor positivo aumenta lo que falta. Las masas ligeras bajan un poco: en la fila 13, los d pasan de 5,5 a 3,6·10¹⁰ GeV.
- **Los seis fallos siguen fallando con el umbral.** En 166 falta 1,91 por fuerza, frente a 1,81 sin él.
- La parte común es δ ≈ −0,5 a −1,1. Solo redefine g_st.
- **Son números puros**: no hay toro que mover. Aquí no existe el ajuste de área que salvaba α₃ en S5c.

**Sin supersimetría hay tres cuidados:**

1. **Taquiones.** Ninguno en los 18. Los niveles negativos se cancelan al sumar los sectores, con resto por debajo de 10⁻¹¹. El estado masivo más ligero está en nivel 1/6 y su cola se integra exacta.
2. **Infrarrojo.** Resto b_a con **todos** los campos sin masa a nivel árbol, escalares incluidos. Sus masas posteriores cuentan como umbral de campo, no de cuerda. Si un escalar sale taquiónico a un lazo, el vacío cambia y estos números dejan de valer.
3. **Energía del vacío.** No es cero y empuja al dilatón. Espero que su efecto sea igual para las tres fuerzas y no toque las diferencias. *Heuristic.* U tampoco incluye los términos gravitatorios universales.

### Comprobaciones

| control escrito antes | exigido | obtenido |
|---|---|---|
| b_a del término constante frente al espectro sin masa | 10⁻⁶ | 10⁻¹¹ en la fila 13; ver nota |
| τ → −1/τ y τ → τ + 1 | 10⁻⁸ | 5·10⁻¹⁰ y 4·10⁻¹³ |
| dos mallas y dos cortes (1 y 1,25) | 10⁻⁴ | ≤ 9,8·10⁻⁵ |
| integrador: ∫1 = π/3 y ∫J = −8π | – | 10⁻¹² y 2·10⁻⁷ o menos |
| padre supersimétrico (fila 103): energía cero | 0 | 5·10⁻¹⁴ |

*Nota sobre la primera fila.* Con las cargas racionales exactas, los b_a de la lista de estados coinciden en 10⁻¹¹ (lo he hecho en la fila 13). En las otras 17 comparé con la lista tal cual, que redondea las cargas a 7 cifras: la diferencia es de 3·10⁻⁵ como mucho. Un control más: las multiplicidades de cada nivel salen enteras y bosones menos fermiones da −160 en la fila 13, igual que el recuento de `z6i-class` más los 4 estados de gravedad y dilatón.

La función de partición es código nuevo, hecho con la definición del modelo y no con las listas de estados.

## 6. Orden propuesto para la prueba de estabilidad

Junta tres cosas: que las fuerzas ajusten con pocos campos ligeros, que el factor k sea moderado y la tabla de Yukawas. *Es un juicio, no un cálculo.*

| puesto | fila | fuerzas | Yukawas (up · down · leptón) | pares | uude |
|---:|---:|---|---|---:|---:|
| 1 | **25** | 3 campos ligeros, k 180 | 0/2/2 · 2/2/3 · 1/2/2 | 39 | 2 |
| 2 | **41** (62 y 75 dan lo mismo) | 3, k 770 | 0/2/2 · 2/2/3 · 1/2/3 | 35 | 2 |
| 3 | **184** | 4, k 240 | 1/2/3 · 3/3/3 · 2/2/3 | 26 | 1 |
| 4 | **161** | 4, k 1 300 | 1/2/3 · 3/3/3 · 2/2/3 | 22 | 2 |
| 5 | **65** | 2, k 120 | 1/2/3 · 2/2/3 · 2/3/3 | 25 | **0** |
| 6 | **103** | 5, k 8·10⁴ | 1/2/3 · 2/2/2 · 2/2/3 | 24 | **> 2** |
| 7 | **169** | 5, k 3·10⁴ | 1/3/3 · 2/2/3 · 3/3/3 | **14** | 2 |

- 25 y 41 llevan el color en SU(4)₂, como el tipo II. Si `z6i-su4` encuentra taquiones con carga por culpa de ese grupo, conviene empezar por 184 y 161.
- 65 es el mejor en fuerzas y el peor en protón.
- **Fuera:** 166 (imposible) y 172 (necesita escalares ligeros). **Bajan mucho:** 177 y 114, con k por encima de 10⁷.

**Corrección a `z6i-yukawa-orders`.** En nueve filas (10, 25, 39, 41, 46, 47, 62, 65 y 75) uno de los pares contados como d es en realidad un par de **sextetos de color**. Aquel recuento miraba un solo peso. El total de pares no cambia, pero sí su efecto: un sexteto baja 1/α₃ cinco veces más que un d. Por eso esas filas ajustan con pocos campos.

## 7. Límites

- Las masas son elegidas. No he comprobado que ningún vacío dé las de la sección 3.
- Los ajustes usan dos lazos para fermiones y fuerzas, con todos los escalares menos un Higgs en M_s. La prueba de un número y la tabla de imposibles usan un lazo más un desplazamiento típico de dos lazos.
- Los bosones de fuerza pesados (SU(4)₂ y SU(3)₂ débil) están en M_s. En 14, 16 y 60, bajar los de la débil reduce los campos ligeros de 9 a 4. En 50, 164 y 166 no basta.
- Los órdenes por encima de 3 se toman como 4.
- Solo 45 espectros, de una búsqueda del 5,5 % de la clase. **No se puede decir que la clase entera falle**; sí que ninguno de estos predice las fuerzas.
- No he ejecutado pytest.

## 8. Propuestas de registro

- **R6266** *(numerical)* The 45 Z6-I spectra of R6262 that pass the Yukawa table: with levels (2, 2, 10/3) at M_s = 5.27e17 g_st GeV and no superpartners, three (rows 50, 164, 166) cannot reproduce alpha_3 and sin^2 theta_W for any masses of the leftovers above 1 TeV, three more (24, 119, 172) need light scalars, and 39 allow a fit with at least two free masses
- **R6267** *(numerical)* In 44 of them the extra fermions add more to b_1 than to b_3, and in 34 more to b_1 than to b_2; masses eps^order M_s with one eps leave a mismatch of 11 to 13.4 in 1/alpha in all 45
- **R6268** *(symbolic)* At one loop only the geometric mean of the masses of leftovers with equal charges enters the three couplings: splitting them never helps
- **R6269** *(numerical)* One-loop string thresholds of 18 of these spectra from a modular invariant partition function: Delta = (-9.019, -12.229, -14.043) for SU(4)_2; delta(1/alpha_1 - 1/alpha_2) between -0.12 and +0.26 and delta(1/alpha_1 - 1/alpha_3) between 0.01 and 0.40, against the 12 to 13 needed. There are no torus moduli to change them
- **R6270** *(numerical)* With all vectorlike pairs at 1 TeV a Standard Model force becomes strong below M_s in the 45 spectra
- **R6271** *(numerical)* Nine of the 45 spectra (rows 10, 25, 39, 41, 46, 47, 62, 65, 75) contain a vectorlike pair of colour sextets at level 2, counted before as a d pair

R6272 a R6279 quedan libres.

## 9. Reglas, escritas y subidas antes de calcular

**Entrada.** M_Z: 1/α = 127,93, sen²θ_W = 0,23122, α₃ = 0,118. Niveles (2, 2, 10/3). M_s = 5,27·10¹⁷ GeV × g_st con g_st² = 2 g² (R6128, `top-s5c`). Sin superpartículas. Hasta 1 TeV, solo el Modelo Estándar con un Higgs.

**Tipos.** Fermiones: pares Q, u, d, L, e, (3,2) de Y = 5/6; tripletes débiles T, octetes O, y todo otro multiplete cargado que salga. Escalares por tipo. Bosones de fuerza pesados con carga del Modelo Estándar. Cada masa está entre 1 TeV y M_s.

**Mismatch.** D₂ = 1/α₁ − 1/α₂ y D₃ = 1/α₁ − 1/α₃ en M_s. Un ajuste exige las dos a cero.

| prueba | falla si |
|---|---|
| A. Imposibilidad dura | con una masa libre por **cada copia**, escalares incluidos, no hay solución a un lazo ni con ±1 de tolerancia en D₂ y D₃ (diez veces el umbral de S5c) |
| B. Sin escalares ligeros | lo mismo, con todos los escalares en M_s salvo un Higgs. Es el caso natural sin supersimetría |
| C. Una masa por tipo | lo mismo que B, con todas las copias de un tipo a la misma masa. Si B pasa y C no, el modelo exige repartir masas dentro de pares con cargas iguales |
| D. Un número | cada masa vale εⁿ M_s, con n el orden de la tabla de masas y un solo ε. Un número libre y dos datos. Pasa si algún ε da \|D₂\| y \|D₃\| ≤ 2. Es heurística: los órdenes son cotas inferiores y los coeficientes se toman 1 |
| E. Fuerza | 1/α_a < 2 en algún punto por debajo de M_s. Se mira en las soluciones y, aparte, con todos los pares a 1 TeV |

**Cuenta honesta.** Datos: dos (D₂ y D₃), porque g_st absorbe el tercero. Un ajuste con dos masas libres o más no es una predicción. Lo que cuenta: imposibilidades, número mínimo de multipletes por debajo de M_s/10, y la prueba D.

**Umbrales.** Δ_a = ∫ d²τ/τ₂ (B_a − b_a), con Q² → Q² − k/4πτ₂. Se separa lo que es proporcional a k (universal: lo absorbe g_st) de lo que no. Controles que deben cumplirse antes de usar un número:

1. b_a del término constante de B_a igual al del espectro sin masa, error ≤ 10⁻⁶.
2. B_a invariante bajo τ → τ+1 y τ → −1/τ, error relativo ≤ 10⁻⁸.
3. dos mallas y dos cortes, diferencias ≤ 10⁻⁴.
4. el integrador da −8π para J y π/3 para 1.
5. el padre con supersimetría da energía de vacío cero.

Taquiones: si queda alguno con nivel igualado en cualquier sector, la integral diverge y no se da número. Los no físicos (q⁻¹ y similares) se anulan al integrar en τ₁ por encima de τ₂ = 1.

**Efecto.** δ_a = (Δ_a/k_a)/2π. El umbral *cambia la conclusión* si mueve D₂ o D₃ más de 1; si no, solo corrige las masas.

## 10. Reproducir y siguiente paso

    export PYTHONPATH=src:agents/opus-5.5-high/scripts
    F=agents/opus-5.5-high/scripts/e6_z6i_forces.py; T=agents/opus-5.5-high/scripts/e6_z6i_thresholds.py
    python $F content C.json; python $F tables C.json; python $F more C.json M.json      # 5 minutos
    python $T controls 103; python $T C.json T.json 13 25 65 184                         # 5 minutos por fila
    python $F final C.json M.json T.json OUT.json

Datos: [`e6_z6i_forces.json`](../data/e6_z6i_forces.json). Scripts: [`e6_z6i_forces.py`](../scripts/e6_z6i_forces.py) y [`e6_z6i_thresholds.py`](../scripts/e6_z6i_thresholds.py). Los factores k salen de `coefficients` y `one_sided`; el JSON lo escribió código auxiliar con esas funciones. La fórmula de los umbrales es la de hep-th/9205070, abierta en `thresholds-s5c`; aquí no la he vuelto a abrir.

**Siguiente paso exacto:** en la fila 25, calcular las masas a un lazo de los escalares con color o carga. Si no hay taquión, mirar si los 7 tripletes débiles y el par de sextetos pueden quedar cerca de 2·10¹² GeV mientras e y L pesan M_s. Esa es la condición que decide si las fuerzas salen.
