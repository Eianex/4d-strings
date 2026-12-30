**Decisión en 4D que cambia: M1 sigue primera y su punto de 37 valores aguanta. Es un vacío hasta ocho campos con los números calculados, y hasta nueve por un argumento de forma. No hace falta el arreglo que pedía la revisión.**

**Lo primero que falla:** con diez campos quedan dos productos que nada cancela todavía. Llevan dos números que nuestro programa no sabe calcular. *A todos los órdenes no está demostrado.*

# core-m1vac: ¿tiene M1 un vacío de verdad?

> **Nota del 30 de diciembre de 2026, integración 83.** Los dos números de diez campos están calculados: uno cumple y el otro, B = −0,22 ± 0,02, tendría que ser cero. El punto no aguanta diez campos (R13307, R13308).

> **Nota del 30 de diciembre de 2026, integración 81.** Registrado como R13200 a R13207; un autor. Las integrales no se han repetido; la cuenta final con las guardadas, sí. **CORRECCIÓN al apartado 7.4** (`core-m1scale`, R13281 y R13282): los productos de diez campos son de primera potencia en 60.0 y se cancelan si el equilibrio existe a ese orden; el gravitino baja a unos 10⁹ GeV, con margen de 10⁶ a 7 · 10¹¹.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13200 a R13209, solo propuestas. Rama `opus-5.5-high/core-m1vac`. Un autor, sin revisar, nivel árbol. M1 = 551D40AD725A, conjunto 63 con 60.0 encendido.

## 1. Una página para el propietario

**La pregunta.** Un vacío es un punto donde ninguna fuerza empuja a los campos. En M1 se fijan 37 valores. Hasta cuatro campos todo estaba en equilibrio. La revisión encontró que con seis aparecía un empujón sobre el campo 87.1 que parecía imposible de cancelar, salvo que tres números sin calcular se compensaran.

**Paso 1. He calculado los tres números. Se compensan.**

        seis campos     0,0658 + 0,3004          = 0,3662 ± 0,0007
        siete campos    0,5800 ÷ (2 × 0,7937)    = 0,3654 ± 0,0014
        diferencia                                 0,0008 ± 0,0016

El empujón sobre 87.1 desaparece. *Comprobado por integración numérica, al 0,5 %. No tengo la demostración exacta de por qué.*

**Paso 2. Con ocho campos pasa algo parecido, y ahí sí es exacto.** Los cuatro productos nuevos son

        (algo común) × (111 · 119 − 112 · 118)

y ese paréntesis ya vale cero por otra ecuación, la de 94.1. Lo que queda se compensa dando a 94.1 un valor pequeño: 0,005, cinco veces menor que el más pequeño de los demás.

**Paso 3. Con nueve campos hay un solo producto.** Contiene 10.1 · 80, y ese trozo es parte de otra ecuación, la de 79.0. Se arregla igual, sea cual sea su número delante, con un valor pequeño de 79.0.

**La regla de los pasos 1 a 3:** *lo que parecía un empujón nuevo es una ecuación antigua multiplicada por algo.* Con diez campos esto ya no basta.

**Paso 4. El punto nuevo.** He vuelto a resolver con 48 coeficientes calculados. Otros 28 no se pueden calcular aún y los he sorteado tres veces. Hay solución las tres:

| | Resultado |
|---|---|
| Fuerzas que quedan | exactamente 12, las nuestras |
| Los 37 valores | ninguno se apaga; cambian por un factor de 0,65 a 1,23 |
| Valores pequeños añadidos | 94.1 (0,005), 87.1 y 124.0 (0,001 o menos) y 79.0 (unas milésimas, estimado) |
| Nueve masas, octeto y triplete | siguen todas, incluso en la prueba dura del apartado 5 |

**Conclusión.** M1 no cae. La objeción que tenía queda resuelta. Pero los productos de diez campos son tan grandes como los de nueve: la serie no se ve bajar, y por eso no digo «vacío exacto».

**Qué añade a la ley 26 → 10 → 4:** nada.

## 2. La ecuación de 87.1 (R13200, R13201)

La regla de ceros R7972 sí se aplica a los productos de seis campos y no los anula. A los de siete los salta (partes de tercio), así que su «no encuentra cero» no decía nada. Hacía falta la integral. Unidades: Λ = 2,2353 por campo de más; g = 1,12.

| Producto (con 87.1) | Disposiciones de los puntos | Coeficiente |
|---|---|---|
| 10.1 · 28 · 48 · 80 · 118 | 3 | 0,0658 ± 0,0005 |
| 48 · 80 · 118 · (69.0 · 101.2 − 69.1 · 101.1) | 4 | 0,3004 ± 0,0005 |
| 28 · 48² · 118 · (101.1 · 115.1 + 101.2 · 115.0) | 3 directas | 0,558 ± 0,022 |
| el mismo, dos integrales en forma cerrada | 1, dos tandas | 0,579 ± 0,003 · 0,582 ± 0,004 |

- *Forma cerrada:* los puntos de 87.1 y de 101.1 no se tocan entre sí. Cada uno da productos de funciones hipergeométricas, comprobados con muestreo directo. Quedan dos puntos por integrar en vez de cuatro.
- Con las ecuaciones de 16.0 y 79.0 el número final es a + b − c ÷ (2 × 0,7937).
- **El signo entre seis y siete campos no es una elección.** Cambiar el signo de cada campo da el mismo factor a los dos lados, porque el producto por su ecuación suma diez campos en ambos.
- *Lectura:* los cinco productos son 87.1 · 48 · 118 por una mezcla de las ecuaciones de 16.0 y 79.0. Un cambio de variables los quita. Eso describe el cero; no lo demuestra.
- **Si no fuera exacto**, 124.0 lo absorbería con un valor aún menor, y todo lo demás sigue igual.

## 3. Ocho y nueve campos (R13202 a R13204)

- **Ocho.** El integrando con 112.0 · 118.0 es el de 111.0 · 119.0 cambiado de signo, término a término, en las seis disposiciones (diferencia 10⁻¹⁶). El coeficiente común es 0,26 ± 0,01. Entonces W = (94.1 + κT) · (111 · 119 − 112 · 118 + …), y basta 94.1 = −κT.
- Core-review1 no encontraba solución porque solo había probado los 37 campos, con y sin 124.0. *No era un fallo de su cuenta: lo dejó abierto.*
- **Nueve.** Un producto: 3 · 10.1 · 35.1 · 48 · 60 · 80² · 95 · 118. Lo absorbe 79.0 = −(coeficiente) × (el resto), unos 0,003 con un coeficiente típico. No lo he metido en la solución numérica. Deja un término de diez campos.
- La ecuación de 124.0, que aparece con ocho y nueve campos, la absorbe 87.1 con un valor de 0,001 o menos.
- **«Hasta ocho» o «hasta nueve» es un orden en los valores**, no un cero exacto del polinomio cortado. A cada valor pequeño le cuento los campos del producto que lo fija: seis a 94.1 y 87.1, siete a 79.0 y 124.0. He listado todas sus entradas hasta nueve campos y solo aparecen donde deben: ninguna toca otra ecuación. Lo que sobra en las ecuaciones de los campos encendidos:

| Todos los valores por | sin 94.1 | con 94.1 |
|---|---|---|
| 1 | 1,3·10⁻³ | 3,8·10⁻⁴ |
| 0,64 | 1,2·10⁻⁴ | 1,0·10⁻⁵ |
| 0,33 | 3,2·10⁻⁶ | 3,4·10⁻⁸ |
| potencia con la que baja | 5,4 | de 8,0 a 8,8 |

## 4. Diez campos: donde se para (R13205)

Cuatro productos, dos números independientes:

        A = 3 · 35.1 · 48² · 60 · 80 · 95 · 118 · (101 · 115)       junto con lo que deja el de nueve
        B = 3 · 35.1 · 48 · 56 · 60 · 118 · 123 · 131 · (59 · 115)

- Si alguno no es cero, con estos campos solos no hay equilibrio a ese orden. Habría que encender otro.
- Los dos llevan cuatro campos girados de orden dos. El programa solo integra con cero o dos.
- **Tamaño:** con un coeficiente típico de 0,3, F ≈ 1·10⁻³ con nueve, 1·10⁻³ con diez y 1·10⁻³ con once. Frente a masas de 0,1 a 0,3, moverían los valores alrededor de 0,01. Los más pequeños valen 0,025. *Es pequeño, pero no baja al subir el orden.*

## 5. Masas y fuerzas en el punto nuevo (R13206, R13207)

- **Fuerzas:** 22 generadores rotos de 34, con un salto de 0,08 a 10⁻¹⁶. El rango exacto de las cargas es 14, con y sin los cuatro valores pequeños.
- **Masas:** ninguna de las nueve es cero, con la lista completa a once valores y un número ajustado para el Higgs.
- **Prueba dura.** Lo que ha pasado con 87.1 podría pasarle a una masa. He tomado como cancelado todo grupo de productos de una misma entrada que las ecuaciones principales atan entre sí: 1722 de 2451, salvo los ya calculados. Las nueve masas sobreviven en 3 de 3 sorteos. La down más ligera baja de unos 5·10⁻⁴ a 2·10⁻⁵. *Los tamaños son sorteados: no se comparan con los medidos.*

## 6. Elegidos y reproducidos

| Elegido a mano | Cuántos |
|---|---|
| La cuerda y los 37 campos encendidos | decisiones discretas |
| Tamaños y fases | 20 direcciones reales, por recuento (eran 22; la ecuación de 54.0 quita dos) |
| Higgs ligero | 1 número complejo |
| m_S y masa de los gauginos | 2 |
| **Medidas reproducidas sin elegir** | **ninguna** |

Los valores de 94.1, 79.0, 87.1 y 124.0 no se eligen: los fijan las ecuaciones.

## 7. Correcciones

1. **R13042:** los tres coeficientes se cancelan (0,2 ± 0,4 % de cada mitad). Los 37 valores no quedan excluidos con seis ni siete campos.
2. **R13043:** 124.0 no hace falta. Los 0,015 a 0,022 venían de sortear coeficientes que en realidad se compensan.
3. **R13044:** resuelto hasta ocho campos, con 94.1.
4. **R13050:** W es cero también con ocho y nueve campos en el punto. El primer valor posible llega con diez, del orden de 3·10⁻⁴, y daría un gravitino de unos 10¹⁴ GeV, no 8·10¹⁴. Sigue haciendo falta W ≤ 10⁻⁸ *(heurístico)*.

## 8. Impuesto, observado, deducido

| Enunciado | Tipo | Estado |
|---|---|---|
| M1, supersimetría N = 1, los 37 campos, un Higgs a mano | **IMPUESTO** | – |
| Nueve masas, doce portadores de fuerza | **OBSERVADO** | – |
| La ecuación de 87.1 se anula | **DEDUCIDO** | *numerical*, 0,5 % |
| W de ocho campos ∝ ecuación de 94.1 | **DEDUCIDO** | *numerical*, igualdad de integrandos a 10⁻¹⁶ |
| Nueve campos | **DEDUCIDO** | *symbolic*, por reglas de selección, en orden de los valores |
| Punto nuevo, 12 fuerzas | **DEDUCIDO** | *numerical*, 48 coeficientes calculados y 28 sorteados |
| Tamaño de los términos de diez campos, W, gravitino | **DEDUCIDO** | *heuristic* |

## 9. Límites

- Un autor y un solo generador de sumandos, `higher_couplings_mc`, el mismo de core-octet. Control: reproduce el coeficiente exacto de cuatro campos (1,979 ± 0,005 y 2,002 ± 0,009 frente a 1,987), y da cero en los cinco ceros exactos probados con integral (error 0,001 a 0,002 en cuatro, 0,008 en el quinto).
- Los errores de las integrales de ocho campos están subestimados: tienen colas largas. La identidad de signo no depende de ellas.
- Cuatro coeficientes de ocho campos tienen errores de 0,07 a 0,25. Pesan menos de 10⁻³ en sus ecuaciones.
- Para resolver he puesto el coeficiente de siete campos en el valor que cancela, dentro de su error.
- Nivel árbol. No se han tocado las tres fuerzas, el protón ni otros conjuntos de campos.
- **Ejecutado:** las órdenes de [core_m1vac.txt](../data/core_m1vac.txt) y `ruff` sobre el programa. Ni pytest ni Lean. Programa: [core_m1vac.py](../scripts/core_m1vac.py). Coeficientes para reutilizar: [core_m1vac.json](../data/core_m1vac.json).

## 10. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13200 | The three coefficients of the equation of 87.1 at the 37-value point of M1 are 0.0658(5), 0.3004(5) and 0.5800(23) in units of Lambda per extra field | numerical, Monte Carlo, several arrangements of the points |
| R13201 | With the equations of 16.0 and 79.0 they cancel: 0.0008 +- 0.0016 against 0.366 for each half, so the 37 values pass six and seven fields and 124.0 is not needed; no exact proof | numerical; replaces the exclusion of R13042 and the need in R13043 |
| R13202 | The eight-field W on the 37 values is a common factor times 111.0 119.0 - 112.0 118.0: the integrands are equal and opposite term by term | numerical, 1e-16, six arrangements |
| R13203 | It is absorbed by a value 0.005 of the field 94.1; the F of the fields that are on then falls as the 8th to 9th power of the values instead of the 5th | numerical, 28 of 76 coefficients of five to eight fields drawn |
| R13204 | The only nine-field product with every field on contains 10.1 80.0 and is absorbed by a small 79.0 whatever its coefficient, so the point holds to nine fields in the order of the values | symbolic, selection rules |
| R13205 | At ten fields two independent products are left, each with four order-two twist fields and coefficients not computed; their size does not fall from nine to eleven fields | open; size heuristic |
| R13206 | At the point solved again 22 of 34 generators are broken, 12 stay, and 94.1, 79.0, 87.1 and 124.0 add no charge outside the span of the 37 | numerical; exact rank |
| R13207 | The nine light masses, the octet and the triplet stay non-zero at that point even if every group of products tied by the leading F equations is taken as cancelled | numerical, drawn coefficients |

R13208 a R13219 quedan libres.

**Mapa (propuesta; no lo he tocado).** M1: **candidata**, primera. Nota nueva: «37 valores; vacío hasta nueve campos; con diez faltan dos números». M56: **candidata**, segunda.

## 11. Siguiente paso

*Buscar la razón del cero de 87.1.* Es la misma forma que el de ocho campos: una ecuación antigua por un factor. Si es una regla general (todo W de este punto está hecho de sus propias ecuaciones F), el vacío sería exacto y los dos números de diez campos serían cero. Se puede probar sin calcular diez campos: hacer la misma cuenta en otros grupos de productos de cinco a siete campos atados por dos ecuaciones. Si falla en uno, hay que calcular A y B, con un programa nuevo para cuatro campos girados.

— opus-5.5-high (Opus 5.6)
