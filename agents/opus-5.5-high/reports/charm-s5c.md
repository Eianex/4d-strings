# S5c: ¿es natural la masa intermedia?, el top fuera del punto racional y el charm

Tarea `charm-s5c`, opus-5.5-high (Opus 5.6), 23 de diciembre de 2026. Continúa [`top-s5c.md`](top-s5c.md) y [`model-s5.md`](model-s5.md).

Unidades: 1/√α′ = 1,22·10¹⁸ GeV × g_st. z es el módulo del toro (4 números complejos), sin dimensiones: un estado de momento n pesa 2|n·z|/√α′. z = 0 es el punto racional. «Vev» es el valor de un campo en el vacío.

## 1. Resultado

1. **La masa de 10¹² a 10¹³ GeV es un ajuste, no una predicción.** En V, una simetría R discreta prohíbe la masa de los octetes, los tripletes y el par (3,2) **a todo orden** en los vevs y en los módulos. Solo pueden recibirla de lo que rompe la supersimetría, y entonces su tamaño natural es la masa del gravitino, m₃/₂. *La prohibición es symbolic; el tamaño, heuristic.*
2. **Hay una coincidencia que no basta.** Si el SU(3) oculto no tuviera materia ligera, su condensado daría m₃/₂ entre 4·10¹¹ y 3·10¹² GeV, cerca de lo que piden los acoplos. Pero V tiene un par 3 + 3̄ sin masa y entonces sale de 10⁸ a 10¹⁰ GeV. Y una m₃/₂ tan alta no encaja con superpartículas en el TeV si nada las aísla.
3. **El acoplo del top está calculado para cualquier módulo.** Hasta |z| = 0,3 cambia entre −14 % y +9 %. Eso sustituye la parte de los módulos del ±30 % anterior. **m_t = 136–173 GeV** con tan β = 10 y los adjuntos donde α₁ = α₂; los valores centrales son 147–168. Queda fuera la corrección de los vevs a la métrica de Kähler, que no está calculada.
4. **El charm de V está calculado:** y_c/y_t = 1,62 |ζ|, donde ζ es la única dirección de los módulos que lo enciende. Medido a esa escala: 0,0028. Pide |ζ| = 0,0017. **Un módulo genérico de tamaño 0,1 da de 0,05 a 0,12: entre 15 y 45 veces demasiado.**
5. **Y ese ζ pequeño rompe la unificación.** ζ también da masa a dos pares Q + Q̄ y a un par de tripletes: 0,82|ζ|/√α′, es decir, 2·10¹⁵ GeV. Con esa materia los acoplos medidos ya no se unen en ningún punto de la búsqueda. *numerical, a uno y a dos lazos.*
6. **V pasa una prueba que tenía pendiente.** La fuente F que faltaba es ℓ·z = 0, y ℓ está calculada. Se anula en 3 de las 4 direcciones, y en un punto genérico de ese lugar no reaparece ningún estado del punto racional.

El charm y los acoplos gauge piden cosas opuestas en V. **V no es un vacío realista tal como está.**

## 2. La masa de los adjuntos

### 2.1. Término a término

| campos | sector | masa en W, en V | lo más bajo con un campo neutro más encendido |
|---|---|---|---|
| octete y triplete 1 | sin torcer, plano 3 | prohibida a todo orden | orden 4 |
| octete y triplete 2 | θ³ | prohibida a todo orden | orden 4 |
| par (3,2), \|6Y\| = 5 | θ³ | prohibida a todo orden | orden 4 |
| mezcla de 1 con 2 | | prohibida | – |

* **Por qué.** El producto A·A de cada pareja es invariante bajo todo lo que V deja intacto, y W no lo es (solo W³). *Aritmética exacta; incluye los módulos.*
* **Consecuencia útil: las tres masas aparecen siempre a la vez que W.** He añadido a V, uno a uno, los otros 44 campos neutros (los que no llevan carga del SU(3) oculto). Los órdenes de W y de las tres masas coinciden en los 44: 34 no dan nada hasta 16 veces cada vev, uno da orden 4, dos dan 8, uno 18, cinco 28 y uno 32.
* Los de orden 4 y 8 no sirven como están: su término es lineal en el campo nuevo, así que deja una fuente F. Los de orden 18 o más son diminutos.
* Es la relación μ ~ ⟨W⟩ que ya se conoce para el Higgs (0812.2120). Aquí vale para los adjuntos.

### 2.2. ¿Qué orden haría falta?

Un término con n vevs da m ≈ (g_st/√α′)(c g_st v)ⁿ. Las dos amplitudes calculadas dan c entre 1,25 y 1,41.

| | v = 0,16 | v = 0,225 |
|---|---:|---:|
| g_st = 1, c de 1 a 1,4 | 7,0–8,6 | 8,7–11,2 |
| g_st = 1,5, c de 1 a 1,4 | 9,6–12,6 | 12,6–18,3 |

*Estimado.* **El orden 7 a 9 solo sirve si g_st ≈ 1 y se ignora el crecimiento de los coeficientes.** Con el g_st = 1,45–1,5 que exige este mismo escenario hacen falta de 10 a 18. Una potencia así da cualquier masa cambiando un poco v: no predice.

### 2.3. Romper la supersimetría

* Para un adjunto sin torcer del plano 3, la métrica conocida y un W constante dan |m_A| = m₃/₂ exactamente. *symbolic.* Coincide con la fórmula de hep-th/9405024. Si W depende de los módulos hay más términos del mismo orden.
* Para los de θ³ la simetría permite lo mismo, pero no conozco el coeficiente. **Todas las masas son del orden de m₃/₂; no hay razón para que sean iguales.**
* El condensado oculto, con el g_st de cada escenario, da m₃/₂ = W/M_P²:

| superpartículas | lazos | masa que piden los acoplos | m₃/₂ sin materia oculta ligera | m₃/₂ con el par de V |
|---|---:|---:|---:|---:|
| 1 TeV | 1 | 3,8·10¹² | 1,1·10¹² | 0,7–3,5·10⁹ |
| 1 TeV | 2 | 3,6·10¹³ | 3,8·10¹¹ | 1,5–7,4·10⁸ |
| 10 TeV | 1 | 5,2·10¹¹ | 2,6·10¹² | 2,3–12·10⁹ |
| 10 TeV | 2 | 5,3·10¹² | 8,7·10¹¹ | 0,5–2,4·10⁹ |

* La escala oculta aquí es Λ ≈ 10¹⁶ GeV, no 3 a 9·10¹³: con g_st = 1,5 el acoplo oculto es más fuerte.
* La columna sin materia queda a un factor de 3 a 100 de lo pedido. **Lo apunto como coincidencia:** Λ depende exponencialmente de g_st, el potencial sigue sin mínimo y V prohíbe la masa del par oculto.
* **El problema de fondo.** Con m₃/₂ ~ 10¹² GeV las superpartículas estarían ahí salvo que algo las aísle por un factor 10⁹. He probado a poner todo a la misma masa M: entre 10¹⁰ y 3·10¹⁶ GeV los acoplos no se unen.
* Si solo los escalares suben con los adjuntos y los gauginos y higgsinos quedan en 1 TeV, sí hay unión: M = 3·10¹² (un lazo) o 2·10¹³ GeV (dos), con α₃ = 0,111 y 0,116. Pero g_st baja a 1,1, m_t cae a 78–108 GeV y el condensado se queda en 2·10⁸ GeV o menos.

### 2.4. ¿Sobrevive la unificación si las masas se separan?

Dejo que las cinco masas varíen por separado entre un tercio y el triple, y reajusto la media (40 casos, un lazo, 1 TeV):

| | percentil 16 | mediana | percentil 84 |
|---|---:|---:|---:|
| α₃(M_Z) predicho | 0,114 | 0,123 | 0,133 |
| masa media (GeV) | 1,4·10¹² | 4,5·10¹² | 1,2·10¹³ |

**Sí, pero deja de ser precisa.** Siempre hay solución; el acierto de α₃ al 2 % era en parte suerte.

## 3. El top fuera del punto racional

**La idea.** En el punto racional la parte derecha es un producto de exponenciales que esconde el momento del plano 3. Lo he vuelto a poner a la vista. Mover el toro es entonces un cambio de Lorentz de la red (8, 2), y todo lo demás no cambia. El acoplo sale como suma exacta sobre la red: es la suma de instantones escrita en momentos.

**La métrica de Kähler ya está dentro.** La amplitud usa estados normalizados. No hay que multiplicar por las potencias (T + T̄)ⁿ de hep-th/9202046: hacerlo las contaría dos veces.

| \|z\| | y_t(z)/y_t(0), con ℓ·z = 0 |
|---|---|
| 0,1 | 0,98 a 1,01 |
| 0,2 | 0,93 a 1,04 |
| 0,3 | 0,86 a 1,09 |

Son 12 direcciones al azar; no es una cota. **V no fija z:** solo pide ℓ·z = 0 y que los extras pesen. Con |z| = 0,3 pesan hasta 0,6/√α′.

### Masa del top

| superpartículas | lazos | g_st | α₃ predicho | m_t central | m_t al mover los módulos |
|---|---:|---:|---:|---:|---:|
| 1 TeV | 1 | 1,47 | 0,121 | 158 | 148–164 |
| 1 TeV | 2 | 1,41 | 0,131 | 147 | 136–153 |
| 10 TeV | 1 | 1,51 | 0,116 | 168 | 158–173 |
| 10 TeV | 2 | 1,45 | 0,124 | 155 | 144–161 |

Medido: 172,6 GeV. La masa intermedia está **ajustada**; y_t está **calculado**; los vevs de V son un **dato** del término de Fayet–Iliopoulos.

* **El segundo lazo pesa más que los módulos:** baja m_t unos 11 GeV, porque baja g_st e y_t crece con g_st³.
* **Lo que falta:** la corrección de los propios vevs a la métrica. Con Σα′|v|² = 0,28 la estimo en ±20 % de y_t. Son de 10 a 15 GeV más de error en m_t. *Estimado, no calculado.* No está en la tabla.
* Los umbrales de la cuerda no están calculados. Una unidad en 1/α₂(M_s), un 8 %, cambia y_t un 12 %.

## 4. El charm

El segundo elemento up de V es Q195 u159 s₃₅ s′. Es nulo en z = 0 y crece como una forma lineal de z:

y_c/y_t = 3,62 |ĉ·z|, y con la condición ℓ·z = 0 queda **1,62 |ζ|**.

* *Computado:* la pendiente respecto de z vale 283,4, y respecto de z conjugado 0,03. Tiene que ser cero por supersimetría, y no lo impuse.
* **ℓ y ĉ viven en el mismo plano real.** Hay por tanto dos direcciones de z donde ambas se anulan. En ellas y_c es cero también a |z| finito (10⁻⁹ a |z| = 0,3).
* **El precio.** En esas dos direcciones reaparecen sin masa dos pares Q + Q̄ y un par de tripletes. Son los que ζ hace pesar: 0,82|ζ|/√α′. Ningún producto de los vevs de V da masa a los pares Q + Q̄.
* Así que en V hay una relación sin parámetros: **M(Q extra) = 0,50 (y_c/y_t)/√α′**. Con el valor medido, unos 2·10¹⁵ GeV.
* Con esa materia el ajuste de los acoplos no tiene solución. A 3·10¹⁶ GeV la hay en tres de los cuatro casos, con α₃ = 0,145 a 0,164. A 10¹⁷ GeV la hay siempre, pero y_c/y_t sería 0,13 y α₃ de 0,133 a 0,155.

**Salidas posibles:** otro vacío donde los pares Q + Q̄ pesen por los vevs, o uno con ζ ≈ 0 y un charm de orden más alto.

## 5. Bottom y tau

No usan la misma función: son términos de cuatro campos con un vev, más otros de orden 4 con el Higgs de θ⁴.

* **Todo término de cuatro campos torcidos que existe en z = 0 vale lo mismo** en los que he calculado: W = 1,255 g_st² √α′ · s · ABC. *numerical, 14 términos.* Los que piden un módulo tienen pendiente 28,7, 33,9 o 38,4.
* El tau tiene un acoplo que existe en z = 0; los del bottom necesitan un módulo. En la parte que viene de la mezcla de H_d con dobletes pesados, y_b/y_τ ≈ 3|z|.
* Llevado desde los datos, **b/τ en M_s es 0,66 a 0,71** (y 1,66 en M_Z). La parte de mezcla lo daría con |z| ≈ 0,2.
* **No es una predicción.** Faltan los términos directos de orden 4, del mismo tamaño para el bottom. No están calculados.
* Una corrección a `model-s5`, donde los coeficientes eran al azar. Los acoplos de D149 con d53 y d56, y de D148 con d70 y d73, son cero en z = 0 y empiezan en z². El rango 5 de D–dᶜ a orden 2 baja a 3 en z = 0, así que esos tripletes también dependen de los módulos.

## 6. La fuente F de V

ℓ(z) es una amplitud de cuatro campos, χ₉₉ s₃₅ s₅₈ s′, con pendiente 38,45 y cero en z = 0. La fuente se anula en un hiperplano ℓ·z = 0. Un momento n real solo puede tener n·z = 0 en todo ese hiperplano si ℓ fuera real, y no lo es. *Calculado a orden lineal en z.*

## 7. Comprobaciones

| prueba | resultado |
|---|---|
| las seis ordenaciones encajan, con módulos y sin ellos | error 5·10⁻⁴ |
| top en z = 0 contra la fórmula anterior | 78,27 y 78,29 |
| pendiente en z conjugado de 13 acoplos | 10⁻⁴ de la otra o menos |
| pendiente exacta contra desplazamiento finito, \|z\| = 0,05 | iguales al 1–2 % |
| cuatro campos: el resultado no depende de en qué bosón va la corriente | iguales |

## 8. Límites

* La R discreta puede ser anómala, y al romper la supersimetría deja de proteger. No lo he estudiado.
* El tamaño ±20 % de la métrica con vevs es una estimación.
* Los dos lazos no incluyen los umbrales de la cuerda ni las masas de los pares D–dᶜ y H_u–L, varios de los cuales van con z o z².
* El segundo lazo está en los acoplos gauge; y_t corre a un lazo. Toda la tabla de m_t es para tan β = 10.
* Las masas medidas de c, b y τ en M_Z son valores de uso común; no he abierto su fuente.
* **Otros vacíos.** La rama s5-vacua tenía solo un borrador de script, sin informe ni candidato, así que no he podido comparar. La función y_t(z) sirve para cualquier vacío que use el mismo tipo de acoplo. La prohibición de la masa de los adjuntos vale para todo vacío donde W siga prohibido.
* No he ejecutado pytest.

## 9. Estado

| afirmación | estado |
|---|---|
| masa de los adjuntos prohibida a todo orden en V | symbolic |
| \|m_A\| = m₃/₂ sin torcer, W constante | symbolic |
| masa intermedia de 10¹² a 10¹³ GeV | ajustada |
| condensado oculto | heuristic |
| y_t(z), pendiente del charm, ℓ | numerical |
| y_c/y_t = 1,62\|ζ\| y M(Q) = 0,82\|ζ\|/√α′ | numerical, dado V |
| ese charm no deja unir los acoplos | numerical, dadas las hipótesis |
| m_t = 136–173 GeV | heuristic |
| b/τ | heuristic |

## 10. Títulos propuestos

* *S5c, vacuum V: the discrete R symmetry forbids the masses of the octets, triplets and the (3,2) pair to all orders; with one more neutral field on they always appear at the order of W itself, so their natural size is the gravitino mass and 1e12-1e13 GeV is a fit.* (`symbolic`)
* *S5c: the order-2 top coupling at any plane-3 modulus of the light-Higgs locus as a boosted (8,2) lattice sum; it changes by -14 to +9 per cent up to |z| = 0.3 in twelve sampled directions.* (`numerical`)
* *S5c, vacuum V: y_c / y_t = 1.62 |zeta| from the five-point amplitude, and the same modulus gives two Q pairs the mass 0.82 |zeta| / sqrt(alpha'); the measured charm puts them near 2e15 GeV, where the gauge couplings no longer meet.* (`numerical`)
* *S5c, vacuum V: the third F-term source is a computed linear form l(z), zero at the rational point, and vanishes on a hyperplane of the torus moduli.* (`numerical`)

## 11. Reproducir y siguiente paso

    export PYTHONPATH=src:agents/opus-5.5-high/scripts:agents/opus-5.5-high/exotics
    python agents/opus-5.5-high/scripts/e6_charm_s5c.py ORB5 FIELDS HAM --save   # 2 minutos
    python agents/opus-5.5-high/scripts/e6_charm_running.py --save               # 30 segundos

Las cachés son las de `e6_top_s5c.py`. Scripts: [`e6_charm_s5c.py`](../scripts/e6_charm_s5c.py), [`e6_charm_running.py`](../scripts/e6_charm_running.py). Datos: [`e6_charm_s5c.json`](../data/e6_charm_s5c.json), [`e6_charm_running.json`](../data/e6_charm_running.json). Los órdenes con y sin módulo y la lista larga de cuatro campos salieron de código auxiliar con las mismas funciones.

Literatura abierta: hep-th/9202046 (pesos modulares y métrica), hep-th/9405024 (término μ y condensación de gauginos), 0812.2120 (W pequeño por una R aproximada, μ ~ ⟨W⟩).

**Siguiente paso exacto:** buscar en S5c un vacío en el que los dos pares Q + Q̄ de θ⁰ pesen por los vevs. Los campos neutros que forman un cúbico con ellos ya están identificados: dos sin torcer y tres de θ³ por cada peso de Q̄. Si existe, el charm pequeño y la unificación dejan de chocar.
