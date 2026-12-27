# ORIGIN 3: un solo objeto para la dimensión y la materia, y lo que dice de tres familias

> **Nota de la integración 27 (27 de diciembre de 2026).** Corregido con [origin-review.md](origin-review.md) antes de registrar: R8343 lleva escrita la hipótesis «a igual mano, quark y antiquark son distintos»; a nivel 1 **sí** hay que excluir tripletes netos en D = 8 (R8390); la serie 1, 231, 27… es la del índice multiplicado por Δ, el recuento de cargas empieza 1, 255… (R8389); y al sorteo de R8348 se le añade N = 27. Lo que se decía pendiente a giro espacial no nulo está comprobado en su parte sin masa (R8387).

`opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs R8340 a R8352, solo propuestas. Continúa [origin-2.md](origin-2.md). Un autor, sin revisar.

## Resultado

1. **D = 4 sale de las cargas de una familia, sin grupo unificado.** Basta un hecho sobre las cargas medidas: sus sumas de grado 1 y 3 son cero, y la de grado 5 no. En una cuerda heterótica perturbativa, con 2 ≤ D ≤ 10, eso solo cabe en D = 4. No usa SO(10), ni los niveles, ni el número de familias. Pide que no sobre otra materia de una sola mano con cargas del Modelo Estándar. *Simbólico*, apoyado en resultados publicados sobre anomalías.
2. **El número de familias no queda fijado. El 3 no sale.** Toda la torre de estados con carga de SO(10) es N veces una función fija, y cualquier N entero da números enteros en todos los niveles. *Simbólico.*
3. **Los múltiplos de 3 en los giros de orden 3 son un hábito, no un teorema.** Encontré modelos de orden 3 con 1, 2, 4 y 10 familias de quarks. El de una sola familia pasa la comprobación modular completa hasta el segundo nivel masivo. Sí hay un teorema más pequeño: con dos líneas de Wilson independientes o menos, N es múltiplo de 3. *Simbólico y numérico.*
4. **Planos de espacio y planos de carga entran como opuestos.** Un plano de espacio cancela un plano de carga, y solo cuenta la diferencia. *Simbólico.*

**Lo que esto no es.** Dice qué materia cabe en cada dimensión. No dice que la naturaleza tenga que elegir D = 4 ni esa materia.

## Impuesto, observado y deducido

| se impone | se observa | se deduce |
|---|---|---|
| cuerda heterótica perturbativa, espacio plano, teoría interna compacta | las cargas de una familia | la primera suma no nula es la de grado 5 |
| ningún exótico neto con cargas del Modelo Estándar | ninguno visto | D = 4 |
| – | color y fuerza débil a nivel 1, si es el caso | sus cargas netas son N veces una función fija |
| – | – | N entero cualquiera: **no se deduce el 3** |

## 1. La ley, rehecha

**Las sumas.** Para cada fermión sin masa tomo su lista de cargas p y una dirección z en el espacio de cargas. La suma de grado n es t_n = Σ (p·z)ⁿ / n!, contando + una mano y − la otra. Estas sumas miden cuánto distingue la materia una partícula de su antipartícula.

**De dónde sale el peso.** La función φ(τ, z) cuenta estados con signo, donde τ es la forma del toro que barre la cuerda.

- **Holomorfa.** Los estados derechos con energía van por parejas de signo contrario, porque los empareja la supersimetría *de la superficie de la cuerda*. Solo quedan los de energía derecha cero. Aquí entra esa supersimetría, y en ningún otro sitio. No hace falta supersimetría en el espacio.
- **Los taquiones no entran.** Son bosones del sector NS. φ solo ve el sector R, donde la energía derecha nunca es negativa. La ley vale con ellos o sin ellos.
- **Peso.** La teoría interna aporta peso 0. Las D − 2 direcciones transversales aportan −(D − 2)/2. Al multiplicar por Δ, de peso 12, queda 13 − D/2, y cada potencia de z suma 1. Total: **w = 13 − D/2 + n**.
- **Sin fases extra.** Δφ tiene solo potencias enteras de q = e^{2πiτ}, porque izquierda y derecha difieren en energías enteras. Toda fase posible del grupo modular viene fijada por la de τ → τ + 1. Como esa es 1, no hay ninguna.
- **Cuspidal.** El único estado por debajo de los de masa cero es el vacío izquierdo, sin carga. Para n > 0 la serie empieza en q.
- **Cambios de carga.** Un cambio de base de las cargas U(1) solo cambia z. Un desplazamiento por la red de cargas multiplica φ por el factor de los niveles, que es el mismo factor del campo B.

**Qué sumas pueden ser distintas de cero.** Formas cuspidales hay en peso 12, 16, 18, 20… y no en 14 ni en impares. «Libre» quiere decir posible.

| D | n = 1 | n = 2 | n = 3 | n = 4 | n = 5 | n = 6 | n = 7 |
|---|---|---|---|---|---|---|---|
| 2 | 13: 0 | 14: 0 | 15: 0 | 16: libre | 17: 0 | 18: libre | 19: 0 |
| **4** | **12: libre** | 13: 0 | **14: 0** | 15: 0 | **16: libre** | 17: 0 | 18: libre |
| 6 | 11: 0 | 12: libre | 13: 0 | 14: 0 | 15: 0 | 16: libre | 17: 0 |
| 8 | 10: 0 | 11: 0 | 12: libre | 13: 0 | 14: 0 | 15: 0 | 16: libre |
| 10 | 9: 0 | 10: 0 | 11: 0 | 12: libre | 13: 0 | 14: 0 | 15: 0 |

«0» se refiere a la suma corregida con el factor de los niveles, x = z²/24: por ejemplo, t₃ − x·t₁ en D = 4 y t₅ − x·t₃ en D = 8.

**El 14 es la anomalía.** En D dimensiones la anomalía es la suma de grado D/2 + 1. Su peso es 13 − D/2 + D/2 + 1 = **14 en toda dimensión**. Así que «no hay forma cuspidal de peso 14» y «las anomalías se cancelan» son la misma frase. Lo nuevo respecto a mirar solo anomalías es la suma siguiente, de peso 16: es la materia que distingue partícula de antipartícula sin dar anomalía.

**Comprobado con espectros de otros programas del repositorio.** *Numérico*, todas las direcciones de carga a la vez:

| D | modelo | lo que debe anularse | error |
|---|---|---|---|
| 4 | SU(3)⁷ | t₃ | 3·10⁻¹⁵ |
| 4 | T3, 466 fermiones | t₃ | 3·10⁻¹³ |
| 4 | M1 (551D40AD725A), 272 fermiones | t₃ − x·t₁, con t₁ y t₃ no nulas | 6·10⁻¹⁵ |
| 6 | giro de orden 6 sobre K3, E₇ × SU(2) × SU(9) | t₄ − x·t₂ + z⁴/2 | 7·10⁻¹⁴ |
| 8 | SU(9)² × U(1)², cargas no abelianas | t₅ − x·t₃ | 10⁻¹⁵ |

Como control, en D = 8 cambié (9,9) por (9,9̄): la condición falla, 0,26. En D = 6 el término z⁴/2 lo fija el gravitino, sin nada que ajustar. Estas pruebas miran solo el nivel sin masa. Los niveles masivos se comprobaron en 13 modelos en origin-2, y aquí en los de la sección 2.

## 2. ¿Por qué tres familias?

**La torre depende de un solo número.** Con SO(10) a nivel 1, toda la parte de φ que distingue el 16 de su conjugado es

    N · E₄ · η⁹ · (θ₁₆ − θ₁₆̄)

con N el número neto de familias; θ₁₆ cuenta los vectores de carga del 16, y E₄ y η son las series habituales. Para N = 1, el número neto de 16 por nivel es 1, 231, 27, −6252, 12390… Son enteros. Multiplicar por N da enteros siempre. Las sumas de pesos 18, 20, 22, 24 y 26 salen todas de esta función, así que **no añaden condiciones**.

**Tampoco hace falta SO(10).** Con color y fuerza débil a nivel 1, la parte que distingue quark de antiquark es N veces una función fija, con E₄ η¹⁰. N es el número neto de dobletes de quarks. Vienen siempre con 2N antitripletes netos sin carga débil, como u y d. *Simbólico*; comprobado hasta el segundo nivel masivo en siete valores de N, más los casos 1, 2, 4 y 10, con error menor que 10⁻¹¹.

**¿Obliga el orden 3 a múltiplos de 3?**

- *La simetría modular no obliga.* Un modelo de orden 3 tiene una parte sin girar, que siempre viene multiplicada por 3, y una girada. Escribí todas las soluciones con coeficientes enteros. N puede dar cualquier resto al dividir por 3. *Simbólico.*
- *Teorema pequeño.* En los modelos simétricos de orden 3 hay 27 puntos fijos, numerados por tres líneas de Wilson. Si solo dos son independientes, los puntos se agrupan en tríos con los mismos estados. Entonces **N es múltiplo de 3**, y no solo para quarks: todo recuento neto lo es. *Simbólico.*
- *Con tres líneas independientes el teorema se rompe.*

**Recuento completo.** Tomé todos los modelos simétricos de orden 3 sobre E₈ × E₈ con un SO(10) dentro de un E₈. Módulo 3 son finitos y se pueden contar enteros. Los valores posibles son

    |N| = 0, 1, 3, 4, 6, 9, 10, 12, 18, 36

Es N = 3a + b, con a entre −3 y 3 (parte sin girar) y b = 0, 1, 3, 9 o 27 (puntos fijos con familia, salvo signo). El 36 es el modelo estándar de los libros. Los de 1, 3, 4, 6, 10 y 36 los rehíce con otro cálculo, la función completa hasta q³: residuo menor que 2·10⁻¹⁴, y sale la misma N. *Exacto en el recuento, numérico en la comprobación.*

**Sin exigir SO(10)**, con quarks y fuerza débil a nivel 1, en un sorteo acotado de 6000 modelos con tres líneas:

| dobletes de quarks netos | 0 | 1 | 2 | 3 | 4 | 6 | 9 | 10 | 12 | 18 | 36 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| modelos donde aparece | 5714 | 18 | 12 | **1095** | 15 | 572 | 499 | 27 | 105 | 120 | 1 |

El 3 es el valor no nulo más frecuente en este sorteo. **Es una frecuencia de mi muestra, no una probabilidad física**, y hay modelos repetidos. No tengo una explicación completa de por qué domina. No salieron 5 ni 7, y eso no prueba que sean imposibles en esta clase.

**Contraejemplos fuera de aquí.** En el registro ya hay modelos con otros números: 1 y 2 familias de SU(5) en R921, y 4, 6 y 8 en R996. En la bibliografía:

- Modelos de fermiones libres con giros Z₂ × Z₂: sale casi todo entre 0 y 24; el 3 aparece en un 15 % (arXiv:hep-th/0606144, sección 5).
- Modelos de Gepner corrientes: los números van en múltiplos de 6 o de 4, y a veces de 2 (arXiv:1003.6075).
- Los mismos con la parte izquierda cambiada por otra equivalente en lo modular: cualquier número hasta 20 (arXiv:0910.1526, sección final).

El segundo y el tercer punto, juntos, lo aclaran: **la misma simetría modular, y desaparece el múltiplo**. La cuantización viene de la construcción, no de la función φ.

**Veredicto.** Por este camino, tres no es especial. Lo que pueda distinguirlo tendrá que venir de otra parte: las anomalías con el protón, que lleva `relations-2` y que no repito, o la dinámica.

## 3. El Modelo Estándar sin SO(10)

Sumé las potencias de las cargas medidas de una familia, Q, u, d, L, e. Llamo a, b, −a−b a las cargas de color, ±w a la débil e y a la hipercarga:

    grado 1:  0
    grado 3:  0
    grado 5:  (5/9) · (y − 3a)(y − 3b)(y + 3a + 3b)(y − 2w)(y + 2w)

**La quinta suma es un producto de cinco factores: tres de color y dos débiles.** Los cinco planos de carga de SO(10) no se han puesto. Salen de las cargas medidas.

**Consecuencia.** Con t₁ = t₃ = 0, la ley pide que t₅ sea forma cuspidal de peso 18 − D/2. En D = 2, 4, 6, 8 y 10 son los pesos 17, 16, 15, 14 y 13. Solo el 16 existe.

- **No importan los niveles.** x solo multiplica a t₁ y t₃, que son cero. Vale igual para (1, 1, 5/3) y (2, 2, 10/3).
- **No importa el número de familias**, mientras no sea cero.
- **Bastaría la hipercarga.** Con a = b = w = 0 queda (5/9)·y⁵, que no es cero.
- **No basta con color y electricidad.** Con w = y/2 el producto es cero. Ahí quark y antiquark tienen cargas opuestas exactas. El argumento vive de la fuerza débil.
- **Hipótesis que queda.** Que no haya exóticos netos con cargas del Modelo Estándar. A nivel 1, para color y fuerza débil, no hace falta: allí solo existen tripletes y dobletes. A nivel 2 sí, y el contraejemplo es el de origin-2 (R8304, R8313).

Qué combinaciones distinguen quark de antiquark a igual mano:

| suma | grado | una familia | ¿dónde puede ser no nula? |
|---|---|---|---|
| color³ | 3 | 0 | D = 8 |
| débil² · Y | 3 | 0 | D = 8 (en D = 4, solo por el campo B) |
| color³ · débil² | 5 | no nula | **D = 4** |
| color³ · Y² | 5 | no nula | **D = 4** |
| color³ · Y | 4 | no aplica: grado par, CPT la anula en D = 4 y 8 | en D = 6 distingue manos, no antipartículas |

**Una curiosidad que comprobar.** La séptima suma de la familia es exactamente (7/4) z² veces la quinta, con z² = 2(a² + ab + b²) + 2w² + (5/6) y². Esos coeficientes son los niveles **1, 1 y 5/3**. El 5/3 se lee en las cargas medidas, sin nombrar SU(5). La identidad es *simbólica*. Que eso obligue a esos niveles **no**: el peso 18 tiene su propia forma, así que otros niveles también caben.

## 4. Espacio y carga, simétricos

Sean n = D/2 − 1 los planos de espacio y m los planos de carga de un SO(2m) a nivel 1 con espinores netos. Hago girar también los planos de espacio, con ángulos xᵢ. Entonces

    Δφ = M(τ) · [ θ₁(z₁) … θ₁(z_m) ] / [ θ₁(x₁) … θ₁(x_n) ] · η³⁽ⁿ⁻ᵐ⁾,    peso de M = 12 + m − n

- **Cada plano de carga va arriba y cada plano de espacio abajo.** Los de carga son fermiones de la superficie de la cuerda, y los de espacio, bosones.
- **Uno cancela a otro.** Si x₁ = z₁, los dos factores desaparecen. Por eso solo cuenta m − n.
- **El factor del campo B también es la diferencia:** Σz² − Σx², la parte de las fuerzas menos la de la gravedad.
- **De dónde sale el 13 − D/2.** Hay 24 direcciones izquierdas, 12 planos. Al quitar los n de espacio quedan 12 − n = 13 − D/2. El 12 es también el peso de Δ, por la misma razón.

*Simbólico: es la función generadora conocida de las anomalías, escrita por planos.* No la he comparado con un modelo a x ≠ 0.

**El mismo objeto en cada dimensión.** Con m = n + 4, M es siempre N·E₄·Δ:

| D | grupo | qué es N |
|---|---|---|
| 10 | SO(16) dentro de E₈ | 1: la materia de la cuerda E₈ × E₈ sin girar |
| 8 | SO(14) | espinores netos, cada uno con dos familias y dos espejos |
| 6 | SO(12) | espinores netos, cada uno con una familia y su espejo |
| **4** | **SO(10)** | **familias netas** |

En este sentido, N cuenta cuántas veces aparece en cuatro dimensiones la materia de la cuerda de diez. Comprobé el caso de D = 10: la suma del producto de las ocho cargas sobre E₈ da 1, −24, 252, los primeros coeficientes de Δ. Con cinco planos de carga, m − n = 4 solo da D = 4. En D = 8 quedaría m − n = 2, y es justo el de peso 14, el de la anomalía.

**Una idea dinámica, solo para comprobar** (*conjetura*). En la familia de orden 3 de `origin.md`, 8 de los 9 modelos de D = 8 con materia que distingue antipartícula tienen taquiones, y los 20 de D = 4 tienen supersimetría y ninguno. En D = 8 esa materia y la supersimetría se excluyen. Si en general los modelos sin supersimetría acaban en taquiones o en energía de vacío creciente, D = 4 sería la única dimensión con materia de este tipo **y** protección. Un modelo de D = 8 sin taquiones ya existe, así que no es un teorema. Haría falta la energía de vacío a un lazo de SU(9)².

## 5. Revisión de R8226

**Se mantiene.** El enunciado decía que con supersimetría en el espacio la materia pide D ≤ 6, y que junto a D = 4k solo queda D = 4.

- En D = 7, 8, 9 y 10 la supersimetría mínima tiene 16 supercargas, y en D = 5 y 6, ocho. Con 16, la única materia que se puede añadir a la gravedad son multipletes vectoriales (arXiv:hep-th/0212245, tabla 2 y sección 3.7).
- Los fermiones de un multiplete vectorial llevan las cargas de las propias fuerzas, que son iguales a sus conjugadas. Eso cierra una vía que el texto no mencionaba: que los quarks fueran gauginos de un grupo mayor.
- Hay que añadir «cargada» a «materia».

Estado propuesto: *literature*, con esa referencia.

## Límites

- Solo cuerda heterótica perturbativa. Con varios campos B, o con materia en paredes, no se aplica.
- **Las cargas se midieron en cuatro dimensiones.** Que t₁ y t₃ sean cero es allí un requisito. Lo que se deduce es que ninguna otra dimensión las admite.
- Los originales de Schellekens y Warner (1986, 1987) y de Lerche, Nilsson, Schellekens y Warner (1988) **no los he podido abrir**; solo he leído sus resúmenes en INSPIRE. El de 1986 (Phys. Lett. B 177, 317) ya dice que las cancelaciones se deben a una propiedad de las funciones modulares de peso 2, que es nuestro «no hay peso 14». **No afirmo novedad** en la ley. La lectura por la quinta suma y el recuento de familias de orden 3 tampoco los he buscado a fondo.
- El recuento de |N| es para giros simétricos de orden 3, E₈ × E₈, SO(10) a nivel 1 dentro de un E₈. No cubre giros asimétricos ni puntos especiales de los toros.
- Para órdenes 2 y 6 no hice recuento propio: uso el registro y la bibliografía.
- Los modelos con 1, 2, 4 o 10 familias son pruebas de lo que cabe. No he mirado su Higgs, su protón ni sus vacíos.

## Títulos propuestos

| ID | estado | título |
|---|---|---|
| R8340 | symbolic | *The charge-sum law rederived: weight 13 - D/2 + n, trivial multiplier because all powers of q are integers, holomorphy from world-sheet supersymmetry only, tachyons play no part; the anomaly has weight 14 in every D* |
| R8341 | numerical | *The law holds on spectra from other programs: SU(3)^7, T3 and M1 in D = 4, E7 x SU(2) x SU(9) in D = 6, SU(9)^2 in D = 8* |
| R8342 | symbolic | *The first non-zero sum of the charges of one observed family is the fifth, a product of five linear factors, three of colour and two weak* |
| R8343 | symbolic | *In a perturbative heterotic vacuum with 2 <= D <= 10 whose net matter under SU(3) x SU(2) x U(1) is N complete families, N non-zero, D = 4, for any levels and without a unified group* |
| R8344 | symbolic | *For SO(10) at level 1 the chiral index is N E4 eta^9 (th16 - th16b): integral at every level for every integer N, so modular invariance of the index does not restrict the number of families* |
| R8345 | symbolic | *At level 1 the colour and weak part of the index is N times one universal function with E4 eta^10, N the net number of quark doublets, checked through q^3 in eleven values of N* |
| R8346 | symbolic | *In Z3 orbifolds integrality of both cusps allows every residue of N modulo 3; with at most two independent Wilson lines every net number is a multiple of 3* |
| R8347 | numerical | *Symmetric Z3 orbifolds of E8 x E8 with SO(10) at level 1 in one E8 have N = 0, 1, 3, 4, 6, 9, 10, 12, 18 or 36, exact finite count; the cases 1, 3, 4, 6, 10, 36 pass the full index test through q^3* |
| R8348 | numerical | *Level-1 quark doublets in a bounded draw of 6000 Z3 models with three lines: N = 1, 2, 3, 4, 6, 9, 10, 12, 18, 36; multiples of 3 are a habit, not a theorem* |
| R8349 | symbolic | *Space planes and charge planes enter the index as theta functions in the denominator and in the numerator; only the difference m - n counts, and m - n = 2 is the anomaly* |
| R8350 | symbolic | *With m = n + 4 the form is N E4 Delta in D = 4, 6, 8 and 10; in D = 10 it is the matter of the E8 x E8 string with N = 1* |
| R8351 | symbolic | *The seventh charge sum of one family is 7/4 z^2 times the fifth, with z^2 at levels 1, 1, 5/3: the ratio 5/3 is read from the measured charges, but the levels are not forced* |
| R8352 | literature | *R8226 reviewed and kept: charged matter outside gauge multiplets needs at most 8 supercharges, D <= 6; quarks as gaugini are excluded because their charges are self-conjugate* |

R8353 a R8359 quedan sin usar. R8344 y R8345 se apoyan en R8305. En R8345, *symbolic* es la fórmula y la comprobación es numérica.

## Siguiente paso exacto

1. **¿Qué fija N?** La función φ no. El candidato que queda en esta línea es exigir a la vez la quinta suma y la dinámica: tomar los modelos de orden 3 con 1, 2, 3 y 4 familias, ya construidos en `origin3_quarks.py`, y comparar en ellos lo mismo: si hay Higgs neutro, triple del top y paridad del protón. Es la prueba con espectros de lo que `relations-2` hace con cargas.
2. Energía de vacío a un lazo de SU(9)² en D = 8, para la idea de la sección 4.

## Cómo repetirlo

`scripts/origin3_law.py` (2 s), `scripts/origin3_families.py` (70 s), `scripts/origin3_quarks.py` (12 s con 100 sorteos por caso; la tabla de 6000 es `scan(6000, 3, 11)`, unos 2 minutos). Prueba dirigida: `scripts/origin3_test.py`, cinco pruebas, pasan en 37 s (tres minutos con la máquina cargada) con `-o addopts=`. No corrí nada más, salvo `ruff`.
