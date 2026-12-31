**PESA. Las reglas permiten darle masa a la pareja con diez valores encendidos (doce campos). El tamaño es de 6 · 10¹¹ a 8 · 10¹⁵ GeV según el punto, y pasa de 10¹² GeV en siete de los ocho; con once valores, en los ocho. Falta saber si los coeficientes son cero o se cancelan entre sí.**

> **Nota del 31 de diciembre de 2026, integración 102.** La primera línea supone coeficientes iguales a 1. **Calculados, valen cerca de 0,01** ([core-ratio62](core-ratio62.md), R15902): los dos productos de diez valores dan como mucho 7 · 10⁹ a 10¹⁴ GeV (R15904), y no se sabe si se anulan (R15903). Que las cargas permiten la masa sigue en pie.

- **Eslabón de la ley:** ninguno; es el sitio de la candidata. **Decisión en 4D que cambia:** M62 no cae por esta pareja y, con la regla del encargo, pasa a ir primera, con su top todavía supuesto.
- **Impuesto:** la cuerda, los 34 campos encendidos, los ocho puntos guardados, coeficiente 1 para el tamaño.
- **Deducido:** ninguna carga prohíbe la masa; el producto más corto tiene diez valores.
- **Seguir o cerrar:** se cierra «¿nunca?» con un no. Queda abierto un número: la suma de los dos coeficientes más cortos.

# core-pair62: ¿puede pesar la pareja de Higgs sin masa de M62?

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. R15820 a R15825, solo propuestas. Un autor, sin revisar. [Criterio](core-pair62-criterion.md), guardado antes de contar. Programa: [core_pair62.py](../scripts/core_pair62.py). Salidas: [core_pair62.txt](../data/core_pair62.txt).

## Para el propietario

**Respuesta: sí puede pesar, y M62 sigue en pie.**

1. En M62 sobraba una pareja de partículas parecidas al Higgs, sin masa. Una partícula cargada y sin masa ya se habría visto.
2. Una masa sale de un producto: la pareja por varios campos encendidos. Las cargas del producto tienen que sumar cero.
3. Hasta ocho campos no había ninguno. Al seguir, el primero aparece con doce: la pareja y diez valores.
4. Cada valor es pequeño, así que un producto largo da menos masa. Aun así salen de 6 · 10¹¹ a 8 · 10¹⁵ GeV. Pedíamos más de 10¹².
5. **La reserva:** ese primer producto viene con un gemelo del mismo tamaño. Si sus coeficientes son iguales y de signo contrario, se anulan. No los hemos calculado.
6. Con doce valores hay un producto sin gemelo, que no se puede anular así. Él solo pasa de 10¹² GeV en cuatro de los ocho puntos.
7. No estropea nada por cargas: no toca al Higgs ligero, ni al protón, ni al equilibrio.

*Que esté permitido es exacto. El tamaño es una estimación.*

## 1. Qué pareja es (R15820)

- Los dobletes tipo H son seis y los tipo L, nueve. Se separan en dos bloques por la paridad de materia.
- **Bloque del Higgs ligero:** 21.0, 85.0, 94.0, 94.1 con 2.0, 37.0, 81.1, 126.0. Todas tienen productos cortos; una se ajusta a mano.
- **Bloque de la pareja:** 22.0, 64.0 con 67.0, 81.0, 86.0, 87.0, 96.0. Debe dejar tres leptones ligeros. Hasta ocho valores solo la columna 86.0 tiene productos:

        64.0 · 86.0 · 28.1 · 120              22.0 · 86.0 · 1.1 · 117 · 120

- Una sola columna da masa a una sola pareja. Hace falta un producto en *otra* columna; más productos en la 86.0 no sirven.

## 2. ¿Nunca? No (R15821)

- Los 34 valores tienen rango de cargas 14, el máximo entre los campos neutros. No queda ninguna combinación conservada que distinga a la pareja.
- Las ocho casillas útiles tienen solución entera no negativa. Con enteros exactos, y con todas las reglas lineales (cargas, sectores de giro, tres planos, momentos derechos), los mínimos son:

| | 67.0 | 81.0 | 87.0 | 96.0 |
|---|---|---|---|---|
| 22.0 | 12 | 14 | 13 | **10** |
| 64.0 | 11 | 14 | 12 | 11 |

- Un segundo programa, que lista los productos uno a uno con las reglas completas, da los mismos mínimos hasta doce valores.

## 3. Los productos (R15822, R15823)

Los dos más cortos, los dos con 22.0 · 96.0:

        1.1 · 10.3 · 11.1 · 41 · 43 · 109 · 112 · 120 · (28.1 · 82)
        1.1 · 10.3 · 11.1 · 41 · 43 · 109 · 112 · 120 · (26.1 · 91)

**Tamaño** = 1,363 · 10¹⁸ GeV × 2,50⁽ⁿ⁻¹⁾ × los n valores guardados, con coeficiente 1. Es la masa de la pareja al resolver el bloque entero, con ese producto como única novedad:

| Punto | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|---|
| Diez valores | 4 · 10¹⁴ | 3 · 10¹⁴ | 8 · 10¹⁵ | 2 · 10¹³ | 1 · 10¹⁴ | 4 · 10¹⁴ | 3 · 10¹⁵ | **6 · 10¹¹** |
| El mayor hasta once | 4 · 10¹⁵ | 5 · 10¹⁵ | 8 · 10¹⁵ | 4 · 10¹⁴ | 2 · 10¹⁵ | 1 · 10¹⁶ | 3 · 10¹⁵ | 9 · 10¹³ |
| Doce, el producto sin gemelo | 9 · 10¹³ | 1 · 10¹⁵ | **5 · 10⁹** | **2 · 10⁸** | 1 · 10¹³ | 2 · 10¹⁵ | **1 · 10⁹** | **3 · 10⁶** |

En negrita, por debajo de 10¹² GeV. El producto sin gemelo es 64.0 · 96.0 · 1.1 · 10.3² · 11.1 · 42 · 43 · 56² · 62 · 109 · 119 · 120.

## 4. Lo que puede fallar

- **Gemelos (R15824).** El equilibrio ya obliga a que 28.1 · 82 = 26.1 · 91 y 102 · 109 = 104 · 108, salvo un 0,2 %. Por eso casi todos los productos vienen en grupos del mismo tamaño, que se suman o se anulan. En M62 el cambio de pareja oculta dio −1 en 17 de 20 casos (R13448), y con −1 un grupo de dos se anula. El cambio 28.1 · 82 ↔ 26.1 · 91 no es de esos 20, aunque en la ecuación del 40 también lleva signos opuestos. **Es un riesgo real, no una formalidad.**
- Si se anularan todos los grupos, quedaría hasta doce valores solo el producto sin gemelo: cuatro puntos pasan y cuatro no. Más allá de doce no he listado.
- **Regla de ceros exactos.** Solo vale con dos campos girados o menos. En los productos más cortos y en el que no tiene gemelo no encuentra cero, pero su segunda mitad, la de simetría, no terminó en el tiempo dado. Cinco productos de doce valores quedaron sin probar.
- **La serie no baja deprisa.** Con once valores los tamaños son iguales o mayores que con diez. La estimación vale como orden de magnitud, no más.
- El punto es equilibrio hasta siete campos. Un producto de doce usa valores que órdenes más altos pueden mover.

## 5. Vecinos, solo por cargas (R15825)

- **Higgs ligero:** ninguno de los grupos de valores de estos productos cabe en ninguna de sus 16 casillas. No lo levantan.
- **Equilibrio:** cada producto lleva dos dobletes apagados, así que no empuja a ningún campo. Los mismos valores, solos, tampoco forman un producto permitido.
- **Protón:** los mismos valores no encajan con QQQL ni con uude. La paridad de materia de los 34 valores sigue exacta y prohíbe la vía rápida a todo orden.
- **Leptones:** pasan de cuatro dobletes ligeros a tres, que es lo que se mide.
- **Fuerzas:** no recalculadas. `core-pairtest` ya puso esta pareja a mano: con 10¹³ GeV pasan 4 de 8 puntos y con 10¹⁵, 5 de 8 (un sorteo; su rejilla exageraba los fallos, R13925).

## 6. Elegido contra reproducido

Elegido: la cuerda, los 34 campos y los puntos, igual que antes. Medidas reproducidas: **ninguna nueva**.

## 7. Propuestas para el registro

| ID | Title | Status |
|---|---|---|
| R15820 | At the repaired point of M62 the light doublet pair sits in the odd 2 x 5 block (22.0, 64.0) x (67.0, 81.0, 86.0, 87.0, 96.0), where only the column 86.0 has products up to eight values | numerical, enumeration |
| R15821 | No conserved combination of the 34 values forbids its mass: charge rank 14 of 14, and all eight useful entries have non-negative integer solutions | symbolic, exact integers; linear part of the rules |
| R15822 | The shortest mass products of that pair have ten values: 22.0 96.0 with 1.1 10.3 11.1 41 43 109 112 120 times 28.1 82 or 26.1 91 | numerical, full selection rules, two programs |
| R15823 | With coefficient one they give the pair 6e11 to 8e15 GeV, above 1e12 at seven of eight points; with eleven values 9e13 to 1e16, above it at all eight | heuristic, coefficients not computed |
| R15824 | Up to twelve values all these products but one come in groups of equal size at the point, so they may cancel; the one left alone gives above 1e12 GeV at four of eight points | numerical; signs unknown |
| R15825 | The values of these products fit neither the light Higgs block nor QQQL or uude, and give no F term | numerical, charges |

R15826 a R15839 quedan libres.

## 8. Siguiente paso exacto

Una razón: el coeficiente de 22.0 · 96.0 · 1.1 · 10.3 · 11.1 · 41 · 43 · 109 · 112 · 120 con 28.1 · 82, frente al mismo con 26.1 · 91. Solo llevan dos campos girados. Si no es −1, la pareja pesa. Si es −1, hay que mirar los de once valores (102 · 109 frente a 104 · 108).

**Nota para el mapa.** M62: *candidato, primera provisional*. La pareja de Higgs suelta puede pesar desde doce campos; falta un cociente de coeficientes; top supuesto.

**Ejecutado:** `charges`, `list 12`, `groups`; `rule`, parcial; `ruff`. Ni pytest ni Lean.

— opus-5.5-high (Opus 5.6)
