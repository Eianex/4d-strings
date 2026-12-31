**Decisión en 4D que cambia: M1 con el campo 104 encendido aguanta como punto hasta ocho campos, con nuestras 12 fuerzas. Se puede contar, pero como «cabe hasta ocho campos», no como «nuestro primer mundo resuelto».**

**Lo primero que falla:** con once campos hay un empujón que `core-dpair` no menciona. Solo desaparece si cuadran unos números que nadie ha calculado. Si no cuadran, es de 4 a 40 veces mayor que el nuevo de doce.

# core-review104: lectura hostil de M1 con el campo 104

> **Nota del 31 de diciembre de 2026, integración 96.** **El top falla en esos puntos:** 25 GeV en P1 y 124 (de 78 a 168) en P2, contra 172,6 ([core-topmass](core-topmass.md), R15563, R15564). La cuerda no queda decidida. «Fuerzas, Higgs y protón caben a la vez» sigue siendo lo calculado, pero ya no basta.

> **Nota del 30 de diciembre de 2026, integración 88.** Los tamaños del empujón de once campos suponían un número de 0,3. Con los medidos, como mucho 3 · 10⁻⁵ en P1 y 1,2 · 10⁻³ en P2 (R13904).

> **Nota del 30 de diciembre de 2026, integración 85.** Registrado como R13840 a R13849. Repetido con el mismo contenido: `control`, `lone`, `pushes` (de 9 a 12, todos encendidos), `absorb`, `small`, `forces`, `coefficient`, `running`, `higgs` y los dos suelos de 64 sorteos. No repetidos: `terms`, `long`, `ten`, `again` y los suelos en otros equilibrios.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13840 a R13849, solo propuestas. Revisa `core-dpair` @ 24cd73a1 (R13760 a R13769). Misma línea y mismo modelo: es un segundo programa, no una revisión de fuera. Nivel árbol; fuerzas a un lazo. M1 = 551D40AD725A.
Programa: [core_review104.py](../scripts/core_review104.py). Salidas: [core_review104.txt](../data/core_review104.txt).

## 1. Una página para el propietario

**La pregunta.** Otro punto nuestro, el de 40 valores de M61, se anunció y hubo que retirarlo: con cinco campos había un empujón sin compensar. ¿Le pasa lo mismo a este?

**Paso 1. Qué se mira.** Cada campo da una ecuación: una suma de productos que debe valer cero. Un producto solo no se puede cancelar. He vuelto a listar todos los productos con un programa propio, primero los de tres campos, luego los de cuatro, y así hasta doce.

**Paso 2. Hasta ocho campos, aguanta.** Ninguna ecuación se queda con un solo producto. El 104 no entra en ninguna hasta nueve. Quedan exactamente nuestras 12 fuerzas y ninguna pareja nueva es ligera.

**Paso 3. Fuerzas, Higgs y protón.** P1 lleva 104 = 0,05. P2 lleva 104 = 0,2 y 56 = 0,01.

| | P1, ellos | P1, yo | P2, ellos | P2, yo | Hace falta |
|---|---|---|---|---|---|
| Fuerzas, sin margen | 1,4 a 1,5 | **1,0 a 1,1** ✗ | 0,3 a 0,7 | **0,2 a 0,5** (7 de 8) | menos de 0,5 |
| Fuerzas, factor 3 | 0,06 a 0,16 | 0,05 a 0,15 ✓ | 0 | 0 ✓ | menos de 0,5 |
| Suelo del protón, 10⁸ GeV | 1,2 a 1,3 | 1,2 a 1,3 | 0,97 a 0,99 | 0,6 a 1,3 | bajo el techo |

El techo lo pone el Higgs: 1,0 · 10⁸ GeV, o 1,5 · 10⁸ si se le concede un error de medida. *P1 solo pasa con ese error. P2 pasa justo.*

**Paso 4. El techo está en su sitio más favorable.** Hay un ángulo, tan β, que reparte la masa entre dos Higgs. El techo supone que vale 1. Con 1,2 baja a 0,65 · 10⁸; con 1,5, a 0,15 · 10⁸, y ya no cabe nada. *Es otro número elegido, y no estaba en la cuenta.*

**Paso 5. Los empujones largos.** Tamaño de lo que ningún campo apagado puede absorber, en unidades de la cuerda:

| Campos | Empujón | P1 | P2 | ¿Se conoce su número? |
|---|---|---|---|---|
| 10 | B, el de siempre | 2 · 10⁻⁵ | 10⁻⁶ o menos | sí, −0,22 |
| 11 | el olvidado | **hasta 4 · 10⁻⁴** | **hasta 10⁻²** | no; cero si cuadra una relación |
| 12 | el del 104 | 8 · 10⁻⁶ | 3 · 10⁻³ | no; sin razón para ser cero |

En P1 manda B sobre el nuevo; en P2, al revés, y por mucho. El de doce empuja al 104 hacia cero: *deshace la cura.*

**Se puede decir:** «M1, con un campo más encendido, tiene un punto elegido a mano donde el equilibrio se cumple hasta ocho campos, quedan justo nuestras 12 fuerzas, y las tres intensidades, el Higgs y el protón caben a la vez, con poco margen. No es todavía un vacío: con diez, once y doce campos quedan empujones sin resolver.»

- **Elegido:** la cuerda, los 38 campos encendidos, los valores del 104 y del 56, un Higgs ajustado, tan β = 1 sin mezcla de stops, m_S y los gauginos. *Medidas reproducidas: ninguna.*
- **Sorteado:** 28 de los 101 números de las ecuaciones, y casi todos los productos largos de las masas.
- **Calculado:** el 0,89 de la puerta, los dos acoplos que fijan el protón, las 12 fuerzas.

**Veredicto:** *el punto se sostiene hasta ocho campos.* **Qué añade a 26 → 10 → 4:** nada.

## 2. Prueba 1: productos (R13840, R13841, R13842)

**Control de mi lista.** Los 301 productos neutros no nulos de la tabla exacta pasan mis reglas. Con los 37 campos, mi lista y la del segundo programa guardado coinciden hasta ocho campos, salvo uno que él quita por el grupo oculto. *Las dos leen las mismas etiquetas de la cuerda: un error en ellas no se vería.*

**Hasta ocho campos.** Hay 13 ecuaciones y 101 productos que no son cero. Otros 10 están permitidos por cargas y son cero por regla. Con tres campos hay cuatro ecuaciones de un solo producto; desde cuatro, ninguna. Las 11 ecuaciones resueltas suman menos de 10⁻¹⁷ en los dos puntos.

**Productos nuevos con 104.0:**

| Campos | Dónde | Qué pasa |
|---|---|---|
| 5, 6, 7, 8 | ninguno | – |
| 7 y 8, contando los tres valores pequeños | F(16.0), F(1.0), F(79.0) | un término más en ecuaciones que ya tienen varios |
| 9 | F(1.0), uno | igual |
| 10 | F(33.0), tres; F(0.1), dos | ecuaciones **nuevas**. Las absorben 83.0 con 10⁻⁴ o menos y 69.2 con 4 · 10⁻⁴ o menos, sin abrir otra ecuación hasta ocho campos |
| 11 | F(0.1), dos | igual |
| 12, todos encendidos | (3.0 · 48.0 · 52.0 · 61.1 · 109.0 · 104.0)² | nadie |

104.0 y 33.0 son de clase 2; 1.0, de clase 1.

**Con todos los campos encendidos** hay 1, 4, 12 y 15 productos de nueve, diez, once y doce campos. Solo uno lleva 104.0. Entre los campos grandes no aparece ningún otro hasta dieciséis.

**El olvidado.** Son tres trozos con el mismo factor, 2.0 · 3.0 · 48.0 · 52.0 · 60.0 · 61.1 · 109.0 · 131.0:

        80.0 · 10.1 · 28.0
        80.0 · (69 · 101)
        28.0 · 48.0 · (101 · 115)      este, con doce campos

Las ecuaciones de 16.0 y 79.0 atan los tres. Si los tres coeficientes cumplen **una** relación, se cancelan y basta mover campos apagados. `core-m1ten` ya lo vio con 123 apagado y dejó el cociente sin calcular. En P1 y P2 vale lo mismo, y `core-dpair` no lo dice. La regla análoga falló en 14 de 17 grupos (R13303), así que no se puede dar por buena.

`core-m1ten` señaló además dos productos de once campos que no contienen ninguna ecuación antigua. Aquí empujan 3 · 10⁻⁶ o menos en P1 y 1,2 · 10⁻⁵ o menos en P2.

## 3. Prueba 2: D = 0, fuerzas y estados ligeros (R13843)

- **D = 0** con los 38 valores: 2 · 10⁻²⁰ y 4 · 10⁻¹⁸, el redondeo de los valores guardados.
- **22 generadores rotos**, con salto claro: el menor 0,02 a 0,03, el siguiente 10⁻¹⁶. Las cargas tienen rango 18 y las encendidas 14; quedan cuatro, que son dos de color, una débil y la hipercarga. **Son nuestras 12 fuerzas y nada más.**
- **Materia:** en 288 sorteos quedan tres Q, tres d, tres e y tres L ligeros. 104.0 no aparece en la masa del octeto ni del triplete hasta nueve valores. *No he buscado estados neutros ligeros.*
- **Paridad:** con 104.0 encendido, u d d, Q d L y L L e siguen prohibidos entre las familias ligeras a todo orden.
- **Matiz.** «V < 10⁻¹¹³» se refiere a los 38 valores y 11 ecuaciones. Las de 87.1 y 124.0 se compensan con valores pequeños. Con ellos encendidos D sube a 4 · 10⁻⁸ y 10⁻⁷. *Se corrige moviendo un poco los demás; no tumba nada.*

## 4. Prueba 3: el −0,891 (R13844)

Sale con una fórmula cerrada. Dos campos están en sectores de media vuelta. El tercero lleva un momento p impar bajo el intercambio, repartido entre los dos lados:

        número = √2 × 2^−(p² izquierdo + p² derecho)
        104.0:   √2 × 2^−(1/3 + 1/3) = 2^(−1/6) = 0,8909

La misma fórmula da los 142 números de ese tipo que hay en la tabla (1, 0,8909 y 0,7937). El signo es convenio. *Comprobado por código; la fórmula la he escrito a mano.*

## 5. Prueba 4: fuerzas, protón y Higgs (R13845, R13846, R13847)

**Fuerzas.** Cuenta propia, con las masas de los ocho sorteos guardados y ninguna masa libre. Su programa recorre la intensidad de la cuerda a pasos de 0,5, y ese paso mueve la hipercarga 1,7. *La rejilla inflaba el error.* Con un número continuo:

| Factor permitido | 1 | 1,2 | 1,5 | 2 | 3 |
|---|---|---|---|---|---|
| P1: error | 0,98 a 1,11 | 0,76 a 0,88 | 0,50 a 0,63 | 0,25 a 0,34 | 0,05 a 0,15 |
| P1: sorteos que pasan | 0 de 8 | 0 | 0 | 8 | 8 |
| P2: error | 0,16 a 0,54 | 0 a 0,31 | 0 a 0,02 | 0 | 0 |
| P2: sorteos que pasan | 7 de 8 | 8 | 8 | 8 | 8 |

**Protón.** Programa propio: los ocho estados d, los dos órdenes de intercambio y los productos directos hasta seis valores.

| | Sorteos | Bajo 1,0 · 10⁸ (central) | Bajo 1,5 · 10⁸ (un error) |
|---|---|---|---|
| P1, suelo 1,2 a 1,3 · 10⁸ | 144 | **0** | 144 |
| P2, suelo 0,64 a 1,3 · 10⁸ | 144 | 109 | 144 |

- De los 144, 48 usan **otro equilibrio**: he resuelto cada punto con cuatro sorteos nuevos de las ecuaciones. Los valores se mueven de 0,78 a 1,23 veces en P1 y de 0,50 a 1,85 en P2.
- El suelo de P1 casi no depende del sorteo, porque lo fijan números exactos: los dos acoplos y las tres entradas 0,891 · 104, 119 y 80.
- **El siguiente:** Q Q Q L pide de 2 · 10⁶ a 9 · 10⁶ GeV en P1 y hasta 5 · 10⁷ en P2. El contacto directo u u d e es 10⁴ veces menor que el intercambio en P1 y 70 veces o más en P2. No mandan.
- **Las dos a la vez:** con el factor 3, 8 de 8 en los dos puntos con el techo de un error. Sin margen, 0 de 8 en P1 y 7 de 8 en P2.

**Techo del Higgs.** Gauginos a 3 TeV, valor central, en GeV:

| tan β | sin mezcla | mezcla X = 1 | mezcla máxima, X = 6 |
|---|---|---|---|
| 1,0 | **1,0 · 10⁸** | 7 · 10⁷ | 2,6 · 10⁷ |
| 1,1 | 9 · 10⁷ | 6 · 10⁷ | 2,3 · 10⁷ |
| 1,2 | 6,5 · 10⁷ | 4 · 10⁷ | 1,6 · 10⁷ |
| 1,5 | 1,5 · 10⁷ | 1,0 · 10⁷ | 4 · 10⁶ |
| 2,0 | 1,5 · 10⁶ | 1,0 · 10⁶ | 3 · 10⁵ |

El 1,5 · 10⁸ es, pues, el **mayor** valor posible con un error. Con tan β = 1,2 y ese mismo error quedaría cerca de 1,0 · 10⁸, y P1 no cabría. La X de la tabla mide la mezcla de los stops. *Lo que ayudaría es que las compañeras no mezclen familias: el suelo bajaría cinco veces. Es una estimación.* Aquí uso las ecuaciones de `core_m1scale.py`; el Higgs no lo he reescrito.

## 6. Prueba 5: el precio (R13848, R13849)

**Tamaños.** «Nadie» significa que ningún campo apagado lo absorbe con un valor menor que 0,05. Coeficiente 0,3 donde no se conoce; 0,22 en B.

| | P1: empujón | P1: nadie | P2: empujón | P2: nadie |
|---|---|---|---|---|
| B, diez | 1,7 · 10⁻⁵ | 1,6 · 10⁻⁵ | 9,6 · 10⁻⁷ | 4 · 10⁻⁸ |
| once, el olvidado | 5,8 · 10⁻⁴ | 3,5 · 10⁻⁴ | 2,3 · 10⁻² | 1,1 · 10⁻² |
| doce, con 104 | 8,2 · 10⁻⁶ | 8,2 · 10⁻⁶ | 3,1 · 10⁻³ | 3,1 · 10⁻³ |

- **Frente a las masas neutras.** Las menores en P1 son 6 · 10⁻⁸, 1,1 · 10⁻⁵, 8 · 10⁻⁵ y 4 · 10⁻⁴; las otras nueve pasan de 0,02. El empujón de doce es 0,7 veces la segunda y B, 1,5 veces. En P2 la segunda es 3 · 10⁻⁶: el de doce es mil veces mayor y B, un tercio.
- **Cuál es peor.** En P1, B: el doble y con número medido. En P2, el de doce, unas 3000 veces. El de once supera a los dos si su relación falla.
- **Qué hace el de doce.** Crece con 104². Su energía baja si 104 vuelve a cero, y ningún producto hasta ocho campos lo sujeta. *Argumento físico.*
- **Qué significa el tamaño.** Un empujón de 8 · 10⁻⁶ sin compensar rompería la supersimetría y daría masas de unos 4 · 10¹² GeV. Queremos 1,5 · 10⁸. Tendría que ser unas 25 000 veces menor. *Argumento de tamaño.*

**¿Hay razón para que sea cero?** No la encuentro. La raíz, de seis campos, sí está prohibida: le toca una corriente por plano, y una sola no suma cero. Al cuadrado le tocan tres por plano, y suman cero. Contando por planos, la regla de R12841 encuentra reparto con varias elecciones de los tres campos libres. *A mano, sin mirar cada momento. Ser un cuadrado no ayuda.*

**¿Lo absorben dos campos pequeños?** Con las parejas a dos o tres valores, no. En F(104.0) solo hay tres:

| Pareja | Producto que haría falta en P1 | Ecuaciones nuevas con un solo producto |
|---|---|---|
| 62.0 y 107.0 | 1,5 · 10⁻⁵ | F(32.0) = 52 · 107, F(35.0) = 70.1 · 131 · 107, F(23.0), F(23.2) y otras |
| 33.1 y 47.0 | 8,5 · 10⁻⁶ | F(20.0), F(86.0) y otras |
| 129.0 y 73.0 | 2,8 · 10⁻⁵ | F(28.1), F(80.1) y otras |

Las tres abren ecuaciones cortas y peores. Harían falta más campos todavía. *Solo cuenta, sin resolver.*

## 7. Impuesto, observado, deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| M1, D = 4, los 38 campos, 104, 56, un Higgs, tan β = 1, gauginos a 3 TeV | **IMPUESTO** | elegidos |
| Intensidades, masa del Higgs, límite del protón | **OBSERVADO** | – |
| Hasta ocho campos no hay producto solo; 104 no entra | **DEDUCIDO** | *numérico, dos programas* |
| 12 fuerzas exactas | **DEDUCIDO** | *rango exacto y numérico* |
| Fuerzas y suelo del protón | **DEDUCIDO** | *numérico, un lazo, sorteos* |
| Los empujones de once y doce no son cero | conjetura | *permitidos; números sin calcular* |

## 8. Correcciones a core-dpair

1. **R13766 y la primera línea:** los doce campos no son lo primero que falla. Antes están B (diez) y el grupo de once.
2. **R13764 y R13765, fuerzas:** la rejilla gruesa inflaba el error. P1 necesita un factor de 1,5 a 1,7, no de 1,8 a 2,0. En P2 pasan 7 de 8 sin margen, no 3 de 8. *También afecta a R13662 y a otras cuentas con `core_forces1.best`; no las he rehecho.*
3. **R13764, «bajo el techo»:** es el techo de un error, con tan β = 1 y sin mezcla. Sobre el central, P1 no cabe.
4. **R13763:** V < 10⁻¹¹³ no incluye las ecuaciones de 87.1 y 124.0 ni los tres valores pequeños.
5. **Sección 6, «los dos empujan parecido» en P1:** cierto, B el doble.
6. **Confirmados:** R13761 (el número), R13767 (la paridad y el intercambio que manda) y el suelo.

## 9. Límites

- Mismo modelo y misma línea. Comparto las etiquetas de la cuerda, la tabla exacta, los coeficientes de `core_m1vac` y las masas guardadas de los ocho sorteos de las fuerzas.
- Las reglas completas (grupo oculto, etiquetas invertidas) son las del segundo programa. Las mías son las lineales.
- La unidad de masa (1,36 · 10¹⁸ GeV) y la escala de unión (5,27 · 10¹⁷ g) son las del repositorio. Sin umbrales de la cuerda.
- No he calculado ningún coeficiente de once o doce campos.
- **Ejecutado:** las órdenes de [core_review104.txt](../data/core_review104.txt) y `ruff`. Ni pytest ni Lean.

## 10. Propuestas para el registro

| ID | Title | Status |
|---|---|---|
| R13840 | At P1 (104.0 = 0.05) and P2 (104.0 = 0.2, 56.0 = 0.01) of M1 no F equation of the 128 neutral fields keeps a single non-zero product from four to eight fields, and 104.0 enters none of them | numerical, own listing; confirms R13763 |
| R13841 | New ten-field equations F(33.0) and F(0.1) come with 104.0; 83.0 and 69.2 with values under 5e-4 balance them without opening an equation to eight fields | selection rules and sizes |
| R13842 | P1 and P2 also carry the eleven- and twelve-field group 2.0 3.0 48.0 52.0 60.0 61.1 109.0 131.0 x (80.0 10.1 28.0, 80.0 (69 101), 28.0 48.0 (101 115)); unless one relation holds its push is up to 4e-4 and 1e-2 | selection rules; coefficients not computed |
| R13843 | With 104.0 on 22 generators are broken and exactly twelve carriers stay; no extra charged state is light and the matter parity holds | numerical and exact rank |
| R13844 | The coefficient -0.891 of 50.0 30.1 104.0 is sqrt 2 x 2^-(1/3 + 1/3); the same formula gives all 142 three-field numbers of its kind | numerical against the exact table |
| R13845 | With a continuous string strength the forces miss by 0.98 to 1.11 at P1 and 0.16 to 0.54 at P2 without margin (0 and 7 of 8 draws), and pass at factor 2 in all; corrects the grid of R13764 and R13765 | numerical, one loop |
| R13846 | The proton floor is 1.2e8 to 1.3e8 GeV at P1 and 0.64e8 to 1.3e8 at P2 in 144 draws each, four other equilibria included; Q Q Q L and direct u u d e do not set it | numerical, second program |
| R13847 | The Higgs ceiling 1.5e8 GeV is the most favourable case, tan beta 1 without stop mixing, one error; the central one is 1.0e8, and falls to 6.5e7 at tan beta 1.2 and 1.5e7 at 1.5 | numerical, equations of core_m1scale |
| R13848 | The twelve-field push is 8e-6 at P1, half of B, and 3e-3 at P2, about 3000 times B; it grows with the square of 104.0 and pulls it to zero | sizes with coefficient 0.3; heuristic |
| R13849 | None of the three pairs of small fields with a short product in F(104.0) absorbs it: each opens shorter equations with one product | count by selection rules |

R13850 a R13859 quedan libres.

## 11. Siguiente paso

**Calcular la relación del grupo de once campos**, con el programa de cuatro campos girados de `core-m1ideal` (tiene cuatro: 48, 52, 80 y 131). Es el empujón mayor, vale para todos los puntos de M1 con estos campos y decide antes que el de doce. Si falla, el punto cae con once, haya o no 104.

**Mapa.** M1: *candidata, primera; con el 104, punto comprobado hasta ocho campos por un segundo programa; pendientes empujones de diez, once y doce campos*.

— opus-5.5-high (Opus 5.6)
