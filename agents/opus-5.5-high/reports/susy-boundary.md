# El borde supersimétrico del modelo 610

## Resultado

1. **He identificado el modelo supersimétrico de partida.** Es un orbifold Z6‑II de otra red de Narain, Γ′, con una supersimetría, sin taquiones y con **seis** familias netas del Modelo Estándar. El 610 es ese modelo con la supersimetría rota por el tamaño de una dirección del plano 3 y un desplazamiento de las cargas. Las tres familias salen de la cuenta de R6045: ½ (6 − 0) = 3. *numerical, con aritmética exacta en las redes; coincide estado a estado en dos puntos*
2. **R6045 está refutado (R6085; corregido el 22 de diciembre).** Antes decíamos que no se contradecía. Falla su primera hipótesis: Γ′ no es ninguna de las siete órbitas de transposición. *numerical exacto*
3. **El límite tiene cinco dimensiones, no cuatro.** Es una teoría 5D con 8 supercargas sobre un segmento. Cada extremo conserva 4 supercargas, pero distintas. Las familias viven en los extremos. *symbolic para la estructura*
4. **V = −1,567 · 10⁻³ n m₃/₂⁴** más términos exponencialmente pequeños, con n = N_b − N_f. Coincide con la integral a un lazo en tres puntos. Si n > 0, V < 0 y empuja el gravitino hacia masas mayores. Si n < 0, V > 0 y lo empuja hacia cero.
5. **Hay puntos con n = 0, tres familias y el grupo del Modelo Estándar.** En el mejor, con el espectro exacto, N_b = N_f, no hay taquiones, y V baja de −3 · 10⁻⁶ a −3 · 10⁻⁸ M_s⁴ cuando m₃/₂ pasa de 0,32 a 0,22 M_s.
6. **Ninguno es estable.** En los 16 tipos de cara con n = 0 que he encontrado, todos los puntos tienen al menos una dirección en la que V baja. *numerical, enumeración completa con los supuestos de la sección 4*

Los puntos 4 a 6 valen a **un lazo**.

## 1. El modelo de partida

**La red.** Γ es la red de Narain de la órbita 5 y δ el desplazamiento del 610. Γ₀ son los p de Γ con p·δ entero. El vector nulo n del informe `region-610` cumple n − δ ∈ Γ₀. Entonces

Γ′ = Γ₀ ∪ (Γ₀ + n)

es entera, par y de determinante 1, y θ actúa sobre ella. Los gravitinos del 610 están en Γ₀ + n; en Γ′ hay uno con momento cero.

**El desplazamiento.** El 610 es el modelo de Γ′ dividido por

g′ = (−1)^F · e(p·(c + s)).

* c es un desplazamiento de las cargas, con c² = 1. Es de orden 2: 2c está en I′\*, c no.
* s es un desplazamiento del toro, con n·s = −½ y s² = 1. Es medio paso en la dirección de n.

Aquí I′ es la parte de Γ′ que θ deja fija. θ invierte s, así que hay dos clases de reflexiones: θ, con desplazamiento h, y θg′, con h + c.

**Los dos modelos supersimétricos**, calculados con el motor exacto en el punto «todo el grupo»:

| | con h | con h + c |
|---|---:|---:|
| supersimetrías, taquiones | 1, 0 | 1, 0 |
| vectores | 38 | 32 |
| fermiones de Weyl | 378 | 338 |
| familias netas Q, uᶜ, dᶜ, L, eᶜ | **6** | **0** |
| violación modular / de Green y Schwarz | 10⁻¹⁴ / 3 · 10⁻¹⁴ | 10⁻¹⁴ / 3 · 10⁻¹⁴ |

La hipercarga es la misma, con k_Y/k_2 = 5/3.

**Comprobación estado a estado**, en los puntos «todo el grupo» y «solo el Modelo Estándar»:

* En θ y θ³, los fermiones del sector con h y los escalares del sector sin h son **exactamente la mitad** de los estados del modelo con h, carga por carga y con la helicidad invertida. Los otros son la mitad de los del modelo con h + c.
* En los sectores sin torcer y θ², los bosones del sector sin h y los fermiones del sector con h están contenidos en los dos modelos.

La mitad se entiende: el toro de partida tiene el doble de puntos fijos, y g′ los intercambia por parejas.

## 2. Qué hipótesis de R6045 falla

R6045 razona así: índice nuevo = ½ [índice(h) − índice(h + c)]; los desplazamientos admisibles de las siete órbitas difieren en elementos de orden 3; luego c es trivial y el índice es cero.

| paso | ¿se cumple en el 610? |
|---|---|
| el modelo de partida es una de las siete órbitas | **no** |
| fórmula del índice | sí: ½ (6 − 0) = 3 |
| c trivial porque no hay diferencias de orden 2 | **no**: aquí c tiene orden 2 |

**Por qué Γ′ no es una de las siete.** El determinante de la red fija por θ, en la descripción en que todas las cargas son momentos, es 3072 en las siete órbitas y **768** en Γ′. Para θ³ es 1024 frente a 256. Esas redes no dependen de los módulos. *exacto*

**Una limitación de R6045 que hay que anotar.** Su lista de c usa la red de cargas de rango 6 de la descripción original. Las siete órbitas tienen 14 cargas de Cartan, y los c que solo existen en rango 14 no se han probado. No he encontrado un contraejemplo. El único que he mirado, δ sobre la órbita 5, da h y h + δ con el mismo espectro de 3 familias, luego índice cero. *Corregido el 22 de diciembre: R6045 está refutado (R6085). La cuenta con c de rango 14 está hecha en la sección 4 del informe [`r6045-audit`](r6045-audit.md).*

**Intentos de romper el resultado.** Γ′ podía no ser par, θ podía no actuar, los dos desplazamientos podían dar multiplicidades no enteras, o los estados podían no coincidir. Nada de eso ocurre.

## 3. El borde

**La relación F_{c+c\*} = −F_c es cierta y tiene demostración.** Solo dependen de los módulos los sectores con potencias pares de θ. Ahí el espaciotiempo y el plano 3 no giran. La identidad de Jacobi da entonces la misma función derecha para bosones (V) y para los fermiones de las dos quiralidades (S y C). La suma es

V · Θ(Γ₀) − C · Θ(Γ₀ + n) − S · Θ(Γ₀ + a) + O · Θ(Γ₀ + a + n),

donde a es un vector de Γ con a·δ semientero y O la clase que puede dar taquiones. Con c·c\* entero solo entran los dos primeros términos, y V = C. Sumar n cambia uno por otro con signo menos. Con c·c\* semientero no hay relación, porque O ≠ S: por eso los taquiones están todos ahí. *symbolic*

También explica la constante cero de Z. Un par de sectores con una potencia impar de θ que conmuta conserva una supersimetría, la de θ o la de θg′. *symbolic*

**La geometría.** Al hacer y_n → 0 crece una sola dirección, la de n. Sean N′ la red de Γ′ en la que θ = −1, U el plano hiperbólico y K la red par de signatura (7,1) y determinante −3. Entonces

N′ = U ⊕ K(2), con K = U ⊕ E₆.

La U es el círculo que crece. K(2) contiene los otros módulos: 7 de la teoría 5D y 8 líneas de Wilson. Con el radio son los 16.

**La teoría límite.** En 5D el volumen conserva 8 supercargas. El segmento tiene un extremo por cada clase de reflexión. En uno se conserva la mitad de θ y en el otro la de θg′. Juntas no dejan ninguna en 4D. No es una teoría 4D con supersimetría restaurada: cuando el gravitino pierde la masa, llega con toda su torre.

**Torres.** Con α′ m² = 2 k² y_n², los estados neutros tienen k par para bosones y k impar para fermiones. El primer gravitino está en m₃/₂ y el primer gravitón masivo en 2 m₃/₂. Una carga con c·p semientero intercambia los dos papeles. Una línea de Wilson desplaza k.

**Quiralidad.** Las tres familias netas están en el extremo de θ. El otro extremo y el volumen dan índice cero. En 5D no hay quiralidad: queda localizada en 4D en ese extremo. Los fermiones y escalares de cada extremo no se separan a nivel árbol, y no contribuyen a V a un lazo.

## 4. La energía cerca del borde

**La fórmula.** Con α′ M_s² = 1 y V = −I/(2(2π)⁴) M_s⁴,

I = 19,54 n_ef y_n⁴, es decir V = −(93 ζ(5)/64π⁶) n_ef m₃/₂⁴.

La constante coincide con la de la energía de Casimir de un círculo con fermiones antiperiódicos. El número efectivo es

n_ef = 44 + Σ_q m(q) C(α·q).

* 44 es el balance de los estados sin carga bajo N.
* q recorre los vectores de K\* con q² = 2 o 4/3 que no tienen masa en 5D.
* m(q) es el balance de cada uno; vale 0, ±2, ±4, ±6, ±8 o ±12 y solo depende de q módulo 2K.
* α es la línea de Wilson. C(0) = 1, C(1) = −1, C(½) = 0.

Cuando todas las α·q son enteras, n_ef = N_b − N_f = n.

**Contra la integral numérica:**

| punto | n_ef | y_n² | I | fórmula |
|---|---:|---:|---:|---:|
| A | −34,17 | 1/20 | −1,7640 | −1,6694 |
| A | −34,17 | 1/80 | −0,10436 | −0,10434 |
| B | 137,55 | 1/20 | 6,7830 | 6,7197 |
| B | 137,55 | 1/80 | 0,41998 | 0,41998 |
| D | 51,09 | 1/80 | 0,1265 | 0,1560 |
| D | 51,09 | 1/320 | 0,00953 | 0,00975 |
| D | 51,09 | 1/1280 | 0,000609 | 0,000609 |

D tarda más porque tiene estados cargados de 5D ligeros. La fórmula pide que m₃/₂ sea menor que ellos.

## 5. Puntos con n = 0

**En la literatura.** Se llaman *super no-scale*. V = ξ(n_F − n_B) m⁴ + O(e^(−cM_s/m)) es la ecuación (1.2) de Kounnas y Partouche, [arXiv:1607.01767](https://arxiv.org/abs/1607.01767). Su versión N = 1 está en [arXiv:1511.02709](https://arxiv.org/abs/1511.02709). La misma idea aplicada a modelos parecidos al Modelo Estándar, con tadpole del dilatón suprimido, es la de Abel, Dienes y Mavroudi, [arXiv:1502.03087](https://arxiv.org/abs/1502.03087).

**La búsqueda, por estructura.** K tiene un grupo de reflexiones conocido, con diagrama de ramas (3,3,4). Los puntos de más simetría están en las caras de su cámara. Módulo 2K hay 45 696 cámaras, y 8 225 280 cuando se marca dónde caen las raíces de color y débil. He recorrido todas las caras con SU(3)_c × SU(2)_w sin romper y α·q entero.

* De 182 tipos de cara, **16 tienen puntos con n = 0**. El menor rango es 5.
* En una cara de rango 5 quedan libres, a orden dominante, 6 de los 16 módulos.

**El mejor punto** (cara 0124567, un vértice). El motor de ocho sectores, que es un cálculo independiente, da en y_n² = 1/20:

| | |
|---|---:|
| N_b − N_f | **0** |
| taquiones, y candidatos antes de proyectar | 0, 0 |
| fermiones de Weyl, escalares reales, vectores | 386, 712, 28 |
| Q, uᶜ, eᶜ (cada uno) | 5 + 2 |
| dᶜ | 17 + 14 |
| L | 13 + 10 |
| (3,2)₋₅ | 3 + 3 |
| dobletes de Higgs complejos | 31 |

Son tres familias netas. La energía allí:

| m₃/₂ / M_s | I | V / M_s⁴ | V si n fuese 1 |
|---:|---:|---:|---:|
| 0,316 | 1,0 · 10⁻² | −3,3 · 10⁻⁶ | −1,6 · 10⁻⁵ |
| 0,224 | 1,0 · 10⁻⁴ | −3,3 · 10⁻⁸ | −3,9 · 10⁻⁶ |
| 0,158 | < 10⁻⁵ | \|V\| < 3 · 10⁻⁹ | −9,8 · 10⁻⁷ |

En la última fila I ya es del tamaño del error numérico.

**En los otros 15 tipos la cancelación tarda más.** He dividido I por 19,54 y_n⁴ en un punto de cada tipo. El cociente debe ir a cero.

| cara | 1/20 | 1/80 | 1/320 |
|---|---:|---:|---:|
| 0124567 | 0,21 | 0,00 | 0,10 (ruido) |
| 14567 | −0,91 | 0,40 | 0,05 |
| 0123467 | 28,0 | 1,48 | 0,02 |
| 1234567 | −41,1 | −5,5 | −0,02 |
| 023456 | 50,7 | 36,9 | 20,0 |

El último baja a 3,6 en y_n² = 1/1280. Con m₃/₂ ≈ 0,3 M_s casi ninguno tiene V pequeña: hay estados cargados de 5D más ligeros que el gravitino, y n = 0 solo cuenta los de masa cero. El error absoluto de I es de unos 10⁻⁵, así que en 1/1280 el cociente tiene un error de 1 o 2.

He calculado también el espectro exacto en la cara 14567, de rango 5: N_b − N_f = 0, tres familias netas, 336 fermiones de Weyl, 34 vectores y ningún taquión. Allí el grupo gauge es mayor.

**La estabilidad.** Cada estado cargado sin masa contribuye a las masas² de los módulos en proporción a m(q) C(α·q) q⊗q. La suma H de esas contribuciones debe ser no negativa. En todos los puntos con n = 0 tiene un valor propio negativo; el menos malo es −12, y en el mejor punto de arriba el más bajo es −40. En casi todos basta la traza, que sale negativa. Es el mismo efecto que describen Kounnas y Partouche: las líneas de Wilson de los grupos sin libertad asintótica se condensan.

Con V > 0 sí hay puntos en los que H no es negativa: 540, con n = −16 o −12. Allí V empuja m₃/₂ hacia cero y no se detiene a este orden.

**Radio y dilatón.** Si n ≠ 0, V no tiene punto estacionario en m₃/₂ a este orden. Si n = 0, m₃/₂ y el dilatón quedan casi planos: su pendiente es la V exponencialmente pequeña. **No quedan fijados.** Con n = 0 el problema del dilatón se reduce mucho, no se resuelve.

## Estado y límites

| afirmación | estado |
|---|---|
| Γ′ par, unimodular, con θ; c de orden 2; no es ninguna de las siete órbitas | *symbolic* (enteros exactos) |
| los dos modelos supersimétricos y la coincidencia con el 610 | *numerical* (sin masa, dos puntos) |
| F_{c+c\*} = −F_c | *symbolic* |
| teoría 5D sobre un segmento | *symbolic* en la red, *heuristic* en la lectura geométrica |
| fórmula de V | *numerical*; la constante, *symbolic* |
| n = 0 con tres familias y sin taquiones | *numerical* (motor exacto) |
| ninguno es estable | *numerical*, enumeración completa con los supuestos siguientes |

* **Solo un lazo.** A dos lazos no hay motivo para que V siga siendo pequeña.
* La enumeración fija SU(3)_c × SU(2)_w en su sitio de R6050 y toma α·q entero. No cubre puntos estacionarios con α·q fraccionario.
* No se han incluido valores esperados de escalares cargados.
* **Radio grande.** 1511.02709 señala que con familias quirales en puntos fijos los umbrales de los acoplos pueden crecer con el radio. No los he calculado para el 610. Con m₃/₂ entre 0,16 y 0,32 M_s el radio es moderado.
* No he buscado Γ′ en catálogos de otros autores. Solo afirmo que no es una de las siete órbitas.

## Títulos propuestos para el registro

* *The supersymmetric parent of model 610: the Z6-II orbifold of the even unimodular lattice Gamma' = Gamma_0 + Z n, with one supersymmetry, no tachyon and six net Standard Model families; 610 is its quotient by (-1)^F times an order-2 gauge shift c times half a period, and the index is (6 - 0)/2 = 3. Gamma' is none of the seven transposition orbits (determinant of the theta-fixed lattice 768, not 3072), which is the hypothesis of R6045 that fails.*
* *One-loop vacuum energy of 610 near the 5D boundary: V = -(93 zeta(5)/(64 pi^6)) n m_{3/2}^4, n = 44 + sum m(q) C(alpha.q) over K\* with K = U + E6.*
* *Super no-scale points of model 610: N_b = N_f with three net families, the Standard Model group and no tachyon; with integral Wilson lines all of them are saddles at one loop.*

R6059 puede pasar de interpretación a resultado, y conviene añadir a R6045 que sus c son de rango 6.

## Reproducir

`e6_susy_boundary.py --cache DIR`, con el mismo DIR que `e6_region_610.py`. `--parent gauge` y `--parent sm` (2 min cada uno) calculan los modelos de partida y la comparación. `--faces` (12 min) hace la enumeración. `--spectrum 0124567` (3 min) da el espectro del mejor punto. Datos: `data/e6_susy_boundary.json`. `--orbits` (7 min) da los determinantes de las siete órbitas y la prueba de h + δ sobre la órbita 5.

## Siguiente paso

1. *(Hecho el 22 de diciembre, [`r6045-audit`](r6045-audit.md), sección 4.)* Probar en las siete órbitas los c de orden 2 de rango 14.
2. Buscar puntos estacionarios con α·q fraccionario, resolviendo Σ m(q) C′(α·q) q = 0 junto con n_ef = 0. Es la única salida que queda a este orden para un punto estable con V ≈ 0.
3. Calcular los umbrales de los acoplos del 610 en función del radio.
