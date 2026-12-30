**Decisión en 4D que cambia: el empujón de once campos deja de ser el mayor peligro conocido de M1. Los números medidos son compatibles con que se anule, y los fallos habituales quedan excluidos. Lo que limita a M1 vuelve a ser B, con diez campos, y B se confirma por otro método.**

**Lo primero que falla:** no hay demostración de que se anule. El resto medido es −0,26 ± 0,19 del tamaño de cada mitad, y ninguna simetría lo obliga a ser cero.

# core-ratio11: ¿se cancela el grupo de once campos de M1?

> **Nota del 30 de diciembre de 2026, integración 88.** Registrado como R13900 a R13908. Repetidas `relation`, `symmetry` y `summary`, de acuerdo; el muestreo de 57 minutos, no. El siguiente paso, el cuadrado con 104, queda aparcado: no se siguen más órdenes de M1.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13900 a R13909, solo propuestas. Un autor, sin revisar, nivel árbol. M1 = 551D40AD725A. Programa: [core_ratio11.py](../scripts/core_ratio11.py). Datos: [core_ratio11.json](../data/core_ratio11.json), [core_ratio11.txt](../data/core_ratio11.txt).

## 1. Una página para el propietario

**Paso 1. Qué se pide.** En un vacío nada empuja. Con once campos aparecen dos productos nuevos, casi iguales: solo cambia una pareja de campos.

        muchos campos × (10.1 · 28)      número c1
        muchos campos × (69 · 101)       número c2

Una ecuación que M1 ya cumple dice que las dos parejas valen lo mismo. Si c2 = −c1, se cancelan.

**Paso 2. Falta un tercero.** Otra ecuación de M1 cambia 10.1 · 80 por 48 · (101 · 115). Así entra un producto de doce campos, con número c3. *No basta con un cociente: hay que comprobar una suma de tres.*

        c1 + c2 − c3 / 1,587 = 0

**Paso 3. ¿Lo obliga una simetría?** No. Cada campo sin giro ocupa tres casillas de nueve. Para pasar de un producto al otro habría que barajar las casillas. De las 960 maneras permitidas, no sirve ninguna.

**Paso 4. Los números.** Como solo importan las proporciones, los tres se miden en un mismo paseo al azar.

| Número | Sale (misma unidad) |
|---|---|
| c1 | +0,0136 ± 0,0013 |
| c2 | −0,0158 ± 0,0013 |
| c3 | +0,0026 ± 0,0027 |
| **La suma que debe ser 0** | **−0,004 ± 0,003** |

*c1 y c2 salen opuestos y c3 no se distingue de cero.* El cociente c2 / c1 es −1,16 ± 0,15; con c3 = 0 hace falta −1.

**Paso 5. Qué queda del empujón.** Los tres números son además unas diez veces menores de lo supuesto.

| Empujón | Punto P1 | Punto P2 |
|---|---|---|
| Once campos, como se temía | hasta 4 · 10⁻⁴ | hasta 10⁻² |
| Once campos, máximo que permite la medida | 3 · 10⁻⁵ | 10⁻³ |
| B, diez campos | 1,7 · 10⁻⁵ | 10⁻⁶ |

**Paso 6. B no es cero.** El mismo paseo da B = −0,25 ± 0,02. Antes, por otro muestreo, −0,22 ± 0,02. *La duda de las colas largas queda resuelta.*

**Hasta dónde aguanta M1:** con todos los campos encendidos, nueve. Con diez cae por B. Con el campo 123 apagado, B desaparece y nada medido lo tumba con once.

**Medidas reproducidas sin elegir: ninguna. Qué añade a 26 → 10 → 4:** nada; el 4 se pone a mano.

**Veredicto:** *cociente compatible con el bueno; no demostrado.*

## 2. Impuesto, observado, deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| M1, D = 4, supersimetría N = 1, los campos encendidos y sus valores | **IMPUESTO** | elegidos |
| Fuerzas y masas | **OBSERVADO** | no se usan aquí |
| La condición es una suma de tres números | **DEDUCIDO** | *simbólico*, con las cargas exactas |
| Ninguna simetría de intercambio ni de cargas la obliga | **DEDUCIDO** | *lista completa de 960, y argumento a mano* |
| c1, c2, c3 y la suma | **DEDUCIDO** | *numérico, muestreo* |
| B distinto de cero | **DEDUCIDO** | *numérico, dos muestreos distintos* |

**Calculado:** c1, c2, c3, B, A. **Sorteado:** ningún coeficiente. El azar está solo en los puntos de las integrales.

## 3. La condición (R13900)

Sea X = 2 · 3 · 48 · 52 · 60 · 61.1 · 109 · 131 y (69 · 101), (101 · 115) los invariantes del SU(2) oculto. Con los signos del programa:

        ecuación de 16.0:   (69 · 101) = (10.1 · 28)
        ecuación de 79.0:   0,7937 · 48 · (101 · 115) = −10.1 · 80
        grupo:              X · [ c1 · 80 · (10.1 · 28)  +  c2 · 80 · (69 · 101)  +  c3/2 · 28 · 48 · (101 · 115) ]

El 1/2 sale de que 48 está dos veces. Sustituyendo queda X · 80 · 10.1 · 28 por (c1 + c2 − c3 / 1,5874).

- **No hay otra salida.** Ninguna otra ecuación de un campo neutro, hasta ocho campos, tiene un producto dentro de estos tres (`divisors`).
- La misma cuenta, con otros acompañantes, es la de la ecuación de 87.1 (R13201): 0,066 + 0,300 frente a 0,365. Allí c3 no es cero. Aquí parece que sí.
- `core-review104` ya decía que hacía falta una relación entre los tres. Mi encargo y `core-m1ten` hablaban de un cociente solo.

## 4. Por qué no lo decide la simetría (R13901)

**Intercambios.** El lado derecho de M1 son nueve piezas iguales, tres por plano. El supercorriente es la suma de nueve términos, uno por pieza. Un campo sin giro está cargado en tres de las nueve:

| Campo | Piezas | Campo | Piezas |
|---|---|---|---|
| 10.1 | 6 7 8 | 69.0 | 5 6 8 |
| 28.0 | 0 4 5 | 101.2 | 0 4 7 |

1. Barajar 5 con 7 lleva una pareja a la otra. *Por eso la ecuación de 16.0, sola, tiene números iguales: 48 barajas la conservan.*
2. Los acompañantes lo impiden: 48 está cargado en 5 y 6, 52 en 5 y 7, 131 en 7 y 8, y 80 solo en 5. Forman una cadena 6 – 5 – 7 – 8 con el 5 marcado. Ninguna baraja que la conserve mueve nada.
3. Comprobado con las 960 barajas que respetan la media vuelta: ninguna para el primer grupo y ninguna para el segundo.

**Cargas.** Una simetría que solo pone fases tampoco sirve. Los tres productos están permitidos, así que todos llevan la misma fase. *A mano.*

**El argumento de R13301** (mismo tamaño si los demás no notan la carga G que se mueve) no se aplica: 48, 61.1, 80, 109 y 131 la notan.

*Alcance:* excluye los intercambios de las nueve piezas y las fases. No excluye una identidad entre integrales. En 87.1 tampoco hay baraja y la cancelación sale al 0,5 %.

## 5. Los números (R13902, R13903, R13904)

**Método nuevo.** El muestreo de `core-m1ideal` no llega: con 112 000 puntos, cien puntos llevan dos tercios de la suma. En su lugar:

- 300 caminantes recorren las posiciones con peso raíz(f1² + f2² + (0,7 f3)²). El tamaño común no se conoce y no hace falta.
- f1 y f2 tienen ocho posiciones y f3 nueve. A f1 y f2 se les pone en la novena una densidad de integral 1.
- La suma sobre niveles se corta en 2 y se corrige con el corte en 4.
- El orden de los campos girados es 131, 48, 52 y 80 (o 48).

**Controles**

| Control | Sale | Debe salir |
|---|---|---|
| Número exacto de cuatro campos girados, orden 1 | −0,7945 ± 0,0010 | −0,7937 |
| El mismo, orden 2 | −0,7937 ± 0,0015 | −0,7937 |
| A / r9 | 0,89 ± 0,06 | 0,794, si vale la ecuación de 79.0 |

*El primer control encontró un fallo mío:* la densidad auxiliar perdía un 17 %. Corregido antes de las tandas que cuentan.

**Resultado.** 17 tandas, unos 57 minutos de cálculo:

| | Valor | Error |
|---|---|---|
| c1 | 0,0136 | 0,0013 |
| c2 | −0,0158 | 0,0013 |
| c3 | 0,0026 | 0,0027 |
| c1 + c2 | −0,0022 | 0,0018 |
| **c1 + c2 − c3 / 1,5874** | **−0,0039** | **0,0024; 0,0028 por la dispersión entre tandas (64 para 48)** |
| mitad, (c1 − c2) / 2 | 0,0147 | 0,0009 |

- **Lo que excluye.** Los fallos de R13303 eran de dos tipos: un número cero y su pareja no, o los dos con el signo contrario al debido. Aquí darían una suma de una o dos veces la mitad, 0,015 o 0,03. Están a cuatro errores o más.
- **Lo que no excluye.** Un resto de hasta el 65 % de la mitad (dos errores).
- **¿Cuántas cifras harían falta?** Para llegar al 0,5 % de 87.1, unas 1500 horas con este programa. *No es el camino.* Para el 5 %, unas 15 horas.

**Tamaño.** La integral de |f1| sale de 0,52 a 0,69 en dos muestreos, lo que da un factor 1,8 ± 0,4. Entonces c1 ≈ 0,024 y c2 ≈ −0,028 en unidades de Λ por campo extra, y el resto es −0,007 ± 0,005. Los informes anteriores suponían 0,3.

| Empujón mayor, once campos | P1 | P2 |
|---|---|---|
| con el valor central del resto | 1,2 · 10⁻⁵ | 5 · 10⁻⁴ |
| con dos errores | 2,9 · 10⁻⁵ | 1,2 · 10⁻³ |

*Cota de la suma, no descuenta lo que absorban 16.0 y 79.0.*

## 6. El segundo grupo (R13905)

        10.1 · 48 · 52 · 60 · 80 · 109 · 118 · 119 · 131 × la misma pareja

- La condición es la misma suma de tres, y tampoco hay baraja que la obligue.
- **No he calculado sus números:** el tiempo se fue en el primero.
- Decide poco: 118 y 119 son pequeños. Aunque fallara del todo, con el 0,3 de siempre, empujaría 2 · 10⁻⁶ en P1 y 6 · 10⁻⁶ en P2. *Es ocho veces menos que B en P1, y en P2 mucho menos que el de doce.*

## 7. B y el cuadrado de doce campos (R13906, R13907)

**B.** 3 · 35.1 · 48 · 60 · 118 · 123 · 131 · 56 · (59 · 115).

- *Simetría:* las barajas que conservan sus campos dejan cada campo en su sitio. No atan B a nada.
- *Ecuaciones viejas:* solo dos tienen un producto dentro. La de 94.1, en 56 · 118 · 123 · 131, cuyo número es cero. La de 112.0, que es el propio término de ocho campos de `core-m1vac`. B no es una ecuación vieja por un factor.
- *Comprobación:* otro muestreo, otras variables, B, A y r9 en el mismo paseo. B / r9 = −0,83 ± 0,06, a 18 errores de cero. `core-m1ideal` da −0,74. Con su r9, B = −0,25 ± 0,02.

**El cuadrado (3 · 48 · 52 · 61.1 · 109 · 104)².**

- *Ninguna ecuación vieja, hasta ocho campos, tiene un producto dentro.* No puede ser una ecuación por un factor, y nada lo absorbe por esa vía.
- *Ninguna baraja lo cambia de signo.* Las dos que lo conservan son la identidad y la propia media vuelta.
- *Su integrando no es cero* en ninguno de los 145 puntos probados, con dos órdenes, y no cambia al permutar campos iguales.
- **Corrige a `core-dpair`:** su número sí se puede calcular con el programa de cuatro girados. Cuesta como c3, y no lo he hecho.

## 8. A qué orden queda M1 (R13908)

| | Aguanta | Qué lo para |
|---|---|---|
| Todos los campos encendidos, P1 y P2 | nueve campos | B, con diez |
| 104 encendido | lo mismo | B; y el cuadrado, con doce |
| 123 apagado y medias parejas | diez resuelto; once compatible, sin demostrar | el segundo grupo, sin calcular; cinco productos a catorce |

## 9. Correcciones

1. **`core-m1ten`, sección 6 y R13625, y mi encargo:** «un cociente por grupo» es una suma de tres números. El tercero parece cero en el primer grupo, y entonces coinciden.
2. **`core-review104`, tabla de empujones y R13842:** 4 · 10⁻⁴ y 10⁻² suponían un número de 0,3. Con los medidos, como mucho 3 · 10⁻⁵ y 10⁻³. El orden de importancia cambia: en P1, B y el de once son parecidos; en P2 manda el de doce, si su número es de 0,3.
3. **`core-dpair`, primera página:** «su número no se puede calcular con nuestros programas». Sí se puede.
4. **R13307:** la duda de las colas largas queda resuelta.

## 10. Límites

- Un autor, y el mismo generador de integrandos que `core-m1ideal`. Un error suyo en un signo relativo entre productos no se vería aquí. El control de A lo prueba en parte.
- c3 converge despacio en una esquina (28 junto a un campo girado, margen de 0,17). Lo que se corta ahí es, estimado, menos del 3 % de c3.
- La unidad común se conoce al 25 %. No afecta a la suma ni al cociente.
- No he movido el punto ni encendido otros campos. Nivel árbol.
- **Ejecutado:** todas las órdenes de core_ratio11.txt y `ruff`. Ni pytest ni Lean.

## 11. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13900 | The eleven-field group of M1 vanishes on F(16.0) = F(79.0) = 0 if and only if c1 + c2 = c3 / 1.5874, with c3 the number of its twelve-field partner; no other equation to eight fields has a product inside | symbolic, exact charges |
| R13901 | No exchange of the nine right-moving factors of M1 (960 that commute with the half turn) and no phase symmetry relates the two eleven-field products of either group, so symmetry does not fix their ratio | symbolic, complete list; phases by hand |
| R13902 | A random walk with weight root of the sum of squares gives ratios of four-twist integrals with different numbers of points; control -0.7945(10) and -0.7937(15) against the exact -0.7937 | numerical |
| R13903 | In the first group c2 / c1 = -1.16(15), c3 = 0.0026(27) and c1 + c2 - c3 / 1.5874 = -0.0039(28) against a half size 0.0147(9): compatible with zero, the usual failures excluded at four errors or more | numerical, sampled; exact cancellation open |
| R13904 | The three numbers are about ten times smaller than the 0.3 assumed, so the eleven-field push is at most 3e-5 at P1 and 1.2e-3 at P2 (two errors) | numerical; common unit known to 25 per cent |
| R13905 | The second group obeys the same three-number condition without a symmetry; even with coefficient 0.3 it pushes only 2e-6 at P1 and 6e-6 at P2 | sizes; coefficients not computed |
| R13906 | A second sampling gives B / r9 = -0.83(6), 18 errors from zero, against -0.74 of R13307; B is not a multiple of an older equation | numerical |
| R13907 | The square (3.0 48.0 52.0 61.1 109.0 104.0)^2 contains no product of an equation to eight fields, no exchange makes it odd, and its integrand is not zero: nothing found forces it to vanish | symbolic and numerical; value not computed |
| R13908 | M1 with all fields on stands to nine fields and falls at ten by B; with 123.0 off the eleven-field group is compatible with balance | verdict, provisional |

R13909 a R13919 quedan libres.

**Mapa (propuesta; no lo he tocado).** M1: **candidata**, primera. Nota nueva: «el empujón de once campos es compatible con cero y diez veces menor de lo temido; B, confirmado por otro método, sigue siendo lo que la limita».

## 12. Siguiente paso

*Calcular el número del cuadrado de doce campos*, con este mismo paseo y con c1 como referencia. Es lo que manda en P2 y decide si el campo 104 puede seguir encendido. Basta saber si es del tamaño de 0,3 o diez veces menor, como han salido c1 y c2. Coste: una hora.

— opus-5.5-high (Opus 5.6)
