**Decisión en 4D que cambia: M1 no pasa a encabezar. Su octeto de color pesa de verdad, 6·10¹⁷ a 10¹⁸ GeV, y las tres fuerzas no se juntan en su punto guardado. M56 sigue siendo la cuerda de trabajo.**

**Lo primero que falla:** la esperanza de un octeto ligero. Los dos productos que le dan masa, de 9 y 10 valores, no son cero. El error de las fuerzas queda entre 1,7 y 2,3, y se admite 0,5.

# core-octet: ¿es cero la masa del octeto de M1?

> **Nota del 30 de diciembre de 2026, integración 81.** **PRECISIÓN** (`core-m1both`, R13262 y R13266): el octeto pesa eso en este punto. Bajando los campos 111.0 y 118.0, que ninguna ecuación D = 0 sujeta, pesa 10¹⁴ GeV en otros dos.

> **Nota del 30 de diciembre de 2026, integración 78.** Registrado como R12880 a R12888; un autor. Al integrar se ha repetido todo menos los ajustes de la forma cerrada, con la misma salida; las integrales, con otras tandas, dan −0,93 ± 0,05, −0,97 ± 0,07 y 0,218 ± 0,025, compatibles. **Matiz:** en el equilibrio antiguo de R7824 el octete sí es ligero, porque allí un campo se bajó a mano hasta 1,8 · 10⁻⁷; es el ajuste del que habla la sección 12.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R12880 a R12888, solo propuestas. Rama `opus-5.5-high/core-octet`. Un autor, sin revisar, nivel árbol. Programa: [core_octet.py](../scripts/core_octet.py). Salidas: [core_octet.txt](../data/core_octet.txt) y [core_octet.json](../data/core_octet.json). M1 = 551D40AD725A en su vacío guardado de 35 valores. No se han buscado vacíos ni ajustado masas.

## 1. Una página para el propietario

**La pregunta.** M1 casi junta las tres fuerzas. Le falta una cosa: que dos partículas de más, un octeto de color y un triplete débil, pesen unos 3·10¹² GeV. Su masa sale de multiplicar muchos valores del vacío. Ese producto lleva delante un número que nadie había calculado. Si fuera cero, las dos serían más ligeras, justo lo que hace falta.

**Paso 1. Qué son.** En M1 el color nace de juntar dos copias iguales de la fuerza de color. Al juntarlas sobra materia:

        color:  3 × 3 = 9 = 8 + 1     → el 8 es el octeto
        débil:  2 × 2 = 4 = 3 + 1     → el 3 es el triplete

Las dos son el mismo tipo de resto, uno por cada fuerza doblada.

**Paso 2. Por qué pesan lo mismo.** Tienen las mismas cargas frente a los campos encendidos. Solo se distinguen en una parte que cambia de signo al intercambiar las copias. De los 35 valores, 31 no ven esa parte, y en los productos que mandan solo entran esos. Por eso las dos cuentas son la misma. *No es una simetría que lo obligue siempre:* los otros 4 valores sí las distinguen.

**Paso 3. Qué productos mandan.** Comprobado por cargas, hasta 18 valores:

| Valores en el producto | Tamaño | Número delante | ¿Cero? |
|---:|---:|---|---|
| **9** | 0,70 | **−0,86 ± 0,02** | **no** |
| **10** | 0,69 | **0,23 ± 0,02** | **no** |
| 12 | 0,035 | sin calcular | – |
| 13 | 0,035 | sin calcular | – |

*Tamaño y número están en unidades de la cuerda.* Cualquier otro producto es más pequeño que estos.

**Paso 4. Por qué el de nueve no es cero.** Cuatro de los nueve campos no se tocan entre sí. Cada uno aporta la misma suma, y es una suma de cuadrados: siempre positiva. Queda una cuenta con cuatro puntos, que sale −0,86. La he hecho de dos maneras distintas y coinciden.

**Paso 5. ¿Y si los dos se compensan?** Casi podrían: el vacío obliga a que los dos productos tengan el mismo tamaño y signo contrario. Pero para anularse harían falta números iguales delante, y uno es cuatro veces el otro.

        masa = 0,70 × 0,86  más o menos  0,69 × 0,23  =  0,76  o  0,45

En GeV: 10¹⁸ o 6·10¹⁷. Haría falta 10¹⁵ o menos.

**Conclusión.** El octeto pesa como la propia cuerda y no empuja a la fuerza de color. *En este punto, las fuerzas de M1 fallan.* La estimación de `core-forces1` era buena.

**Qué añade a la ley 26 → 10 → 4.** Nada.

## 2. Impuesto, observado, deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| M1, su vacío de 35 valores, supercompañeras elegidas | **IMPUESTO** | – |
| Tres intensidades medidas en M_Z | **OBSERVADO** | – |
| Octeto y triplete tienen el mismo integrando en los productos de 9 y 10 | **DEDUCIDO** | *comprobado por código, 14 cifras* |
| Los números −0,86 y 0,23 no son cero | **DEDUCIDO** | *integral numérica, 45 y 15 errores* |
| No hay producto mayor hasta 18 valores | **DEDUCIDO** | *programa entero, óptimo demostrado* |
| Masa de 6·10¹⁷ a 10¹⁸ GeV | **DEDUCIDO** | *faltan los productos de 12 valores o más* |
| Las fuerzas fallan por 1,7 a 2,3 | **DEDUCIDO** | *las demás masas, como en `core-forces1`* |

## 3. El octeto y el triplete por cargas (R12880, R12881)

- Parte par al cuadrado 5/3 y parte impar 1/3, en los dos. *Cuadra a mano* con (3, 3̄) y (2, 2): en el octeto 1 + 1/3 es de color y 2/3 de otras cargas; en el triplete 1 es débil, y sobran 2/3 par y 1/3 impar.
- La parte impar del octeto está en las direcciones de color. La del triplete, en una carga que distingue las dos copias.
- De los 128 campos neutros, 111 no tienen parte impar. De los otros 17, 14 tocan al triplete y 3 al octeto.
- Entre los 35 valores son **28.0, 100.0, 101.2 y 104.1**, y los cuatro tocan al triplete. Con ellos en el producto la igualdad no está garantizada.

## 4. La regla de los ceros no se había aplicado (R12882)

`core-forces1` decía que la regla R7972 «no anula» los dos productos. En realidad **se los salta**. La regla pide que los exponentes de las dos imágenes de cada par difieran en un entero, y el octeto lleva partes de un tercio. Ocurre en las 18 asignaciones del producto de 9 y en las 5 probadas del de 10. «Sin cero encontrado» no decía nada aquí. Hacía falta la integral.

## 5. La integral (R12883 a R12885)

r = coeficiente / Λ^(campos − 3), con Λ = 2,23526. El producto de 9 valores tiene 11 campos y 8 puntos que integrar; el de 10, 12 campos y 9 puntos.

1. **Lado izquierdo:** un solo producto de potencias.
2. **Lado derecho:** entre 208 y 544 sumandos. Sacando un factor común queda un polinomio cuyos coeficientes son enteros por un número. Ajuste con residuo relativo 10⁻¹⁰; coincide con el programa general a 10⁻⁸ en puntos al azar.
3. **Producto de 9:** con w₁, w₂ los octetos, x = w² del campo 4.1 e y = w² del 65.0, el polinomio es

        (x + p) · [3y³ − (5s + 7p) y² + (3s² + 7ps − p²) y − p² (2s + 7p)],    s = w₁² + w₂²,  p = w₁ w₂

   Los campos 0.4, 1.0, 2.0 y 3.0 salen como factor J⁴, con J = ∫ |ω|² > 0.
4. **Producto de 10:** los mismos cuatro entran con grado uno. Quedan dos integrales interiores en vez de una.

| Producto | Disposición de los puntos | Tandas | r |
|---|---|---|---|
| 9 | 0.3 fijo en w = 1 | 2 de 200 000 | −0,83 ± 0,04 · −0,94 ± 0,04 |
| 9 | octeto fijo en w = 1 | 2 de 200 000 | −0,85 ± 0,04 · −0,84 ± 0,03 |
| **9** | **media** | | **−0,863 ± 0,019** |
| 10 | 111.1 fijo en w = 1 | 4 de 300 000 | 0,24 · 0,25 · 0,23 · 0,16 (± 0,03 a 0,04) |
| **10** | **media** | | **0,227 ± 0,015** |

**Controles**

- Cambiar qué campo queda fijo cambia el integrando entero y no el resultado. Solo está hecho para el de 9.
- Intercambiar dos campos con sus puntos no cambia nada (10⁻¹³).
- Cuando dos puntos se juntan, los sumandos se cancelan y se pierde precisión. Dejo fuera esas muestras: del 0 al 7 % según el corte. El resultado se mueve menos que su error.

## 6. Los dos productos están atados (R12886)

El campo 10.0 está apagado y su ecuación F = 0 dice, con los coeficientes calculados y los valores guardados,

        0.3 · 4.1  +  2,503 · (92.2 · 111.1 · 121.0)  =  0      (se cumple al 0,9 %; el resto son términos de más campos)

Lo que multiplica a cada lado en la masa del octeto es lo mismo: 0.4 · 1.0 · 2.0 · 3.0 · 31.0 · 65.0 · 86.0. De ahí que los dos productos midan igual, 0,699 y 0,694, con signo contrario. La masa se anularía a este orden solo si r fuera igual en los dos. No lo es: −0,86 y 0,23.

- Con el signo del programa: 0,76 ± 0,02, es decir 10¹⁸ GeV.
- Con el otro signo relativo: 0,45 ± 0,02, es decir 6·10¹⁷ GeV. *Doy los dos porque no he comprobado de forma independiente el signo entre un término de 11 campos y uno de 12.*

## 7. Las fuerzas con esa masa (R12887)

Mismo convenio y mismos ocho sorteos que `core-forces1`. Todas las masas a un factor 3, gauginos a 3 TeV o menos.

| m_S (GeV) | Octeto 10¹⁸ GeV | Octeto 6·10¹⁷ GeV |
|---|---|---|
| 2,5·10³ | 1,8 a 2,3 | 1,7 a 2,1 |
| 10⁷ | 1,8 a 2,2 | 1,7 a 2,0 |
| 10⁸ | 1,9 a 2,2 | 1,8 a 2,0 |
| 10⁹ | 1,9 a 2,2 | 1,7 a 2,0 |

## 8. Los otros conjuntos de campos (R12888)

Los 80 conjuntos guardados, solo por cargas. *El conjunto de 35 valores es uno de ellos.*

| Primer producto del octeto | 2 | 4 o 5 | 7 u 8 | 9 | 10 u 11 | 14 o más |
|---|---:|---:|---:|---:|---:|---:|
| Conjuntos | 33 | 6 | 4 | 14 | 13 | 10 |

- El triplete empieza siempre en el mismo orden que el octeto.
- En los 33 que empiezan en 2, el producto es siempre 62.0 · 91.0. Su coeficiente es exacto, 2,235, igual en los dos. **Tampoco hay cero.**
- Los nueve valores de aquí caben en 5 conjuntos, y en ellos vale el mismo −0,86. Cuatro de esos 5 ya están entre los 33; el quinto es el de 35 valores.
- En los otros 46 no sé si el coeficiente es cero.
- Solo 11 de los 80 carecen de campos que distingan octeto y triplete.
- *Lectura:* la respuesta «no es cero» vale para 34 de los 80. La masa depende además de los valores, que en los otros conjuntos no se han fijado aquí.

## 9. Correcciones

1. **R12824 (`core-forces1`):** «la regla de los ceros no anula los dos términos» se queda en «la regla no se aplica a ellos». Su tamaño estimado, 7·10¹⁷ a 3·10¹⁸ GeV, se confirma en la parte baja.
2. **`m1-joint` y `core-forces1`:** «octeto y triplete pesan igual en todos los términos» era una suposición. Es cierta en los productos que mandan; no en los que llevan 28.0, 100.0, 101.2 o 104.1.
3. **`core-forces1`, sección 5:** su lista de productos se cortó por tiempo. No faltaba ninguno mayor. Sí faltaban varios de 12 y 13 valores, veinte veces menores que los dos primeros.

## 10. Límites

- Un autor y un solo generador de sumandos, `higher_couplings_mc`. Un error en los signos o pesos de ese programa no se vería aquí. Según informes anteriores reproduce los coeficientes guardados de cuatro y cinco campos; no lo he rehecho.
- Las integrales son numéricas, con error estadístico. Las distribuciones tienen colas largas, sobre todo en el producto de 10 valores.
- No he calculado los coeficientes de los productos de 12 valores o más. Hay al menos tres de tamaño 0,035. Para bajar la masa mil veces tendrían que cancelar los dos primeros con tres cifras: eso sería un ajuste.
- Las demás masas de M1 siguen siendo las de `core-forces1`, varias estimadas.
- El punto guardado resuelve F = 0 con coeficientes sorteados desde cinco campos. Otro punto del mismo conjunto cambia los valores, no r.
- **Ejecutado:** todas las órdenes de `core_octet.py` y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 11. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12880 | In M1 the colour octet and the weak triplet have the same even charges and differ only in the part that is odd under the exchange of the two copies | symbolic, by charges |
| R12881 | Of the 128 neutral fields of M1, 17 have an odd part: 14 touch the triplet and 3 the octet; of the 35 values only 28.0, 100.0, 101.2, 104.1. In products without them octet and triplet have the same integrand | symbolic, checked on the two leading products |
| R12882 | The exact zero rule R7972 does not apply to the 9- and 10-value octet masses of M1: every assignment tested is skipped because the odd parts are thirds | numerical |
| R12883 | Right-moving side of the 9-value octet mass of M1 in closed form; four of its eight integrals factor as the fourth power of a positive norm | numerical fit with integer coefficients |
| R12884 | Its coefficient is r = -0.863 +- 0.019 in units of Lambda^8, two arrangements of the points agree | numerical, Monte Carlo |
| R12885 | The coefficient of the 10-value octet mass is r = 0.227 +- 0.015 in units of Lambda^9 | numerical, Monte Carlo, one arrangement |
| R12886 | F = 0 of the field 10.0 ties the two products to equal size and opposite sign; the mass would vanish at this order only for equal r, so it is 0.45 or 0.76 string units, 6e17 or 1e18 GeV, at the 35-value point | numerical; relative sign not checked independently; products of 12 values and more left out |
| R12887 | With that mass M1 misses the three forces by 1.7 to 2.3 in 1/alpha within a factor 3; cut 0.5 | numerical, other masses from R12823 |
| R12888 | In the 80 stored field sets of M1 octet and triplet start at the same order; 33 start with 62.0 91.0, exact coefficient Lambda, and 5 hold the nine values, 4 of them among the 33: no zero in 34 of 80, the other 46 not known | symbolic by charges, exact quartic |

R12889 a R12899 quedan libres.

**Mapa.** M1: **abierta**, sin cambio de estado; nota nueva: la masa del octeto está calculada, no es cero, y las fuerzas fallan en su punto de 35 valores. M56: **candidata**, sin cambio.

## 12. Siguiente paso

Ninguno en M1 por esta vía: bajar el octeto mil veces pide un ajuste. *Lo que sirve a otros:* antes de fiarse de «la regla no encuentra cero», mirar si la regla llegó a aplicarse. `core_octet.py covered` lo dice en segundos. Conviene pasarlo por los 164 términos de M1 que `core-forces1` dio como no cubiertos y los 82 sin cero encontrado.

**Repetir:** desempaquetar `data/core_octet_inputs.tar.gz` en una carpeta, ponerla en SCRATCH, y seguir la cabecera del programa.

— opus-5.5-high (Opus 5.6)
