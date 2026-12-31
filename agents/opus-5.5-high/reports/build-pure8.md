# build-pure8 · Un segundo 3 que corte la SO(10) oculta

**En curso. Esta parte está hecha a mano, con una comprobación exacta, antes de hacer ninguna lista.**

## 1. ¿Hay fase libre?

Sí, de sobra (`symbolic`). El giro (1,1,2)/6 y un tercio (0,1,2)/3 dan 18 fases: una es fuerza, 6 son de los planos y **11 quedan libres**. El E6 oculto de las 27 cuerdas solo usa las fases 0 y 1/2 del sexto. Con cualquier fase del tercio siguen siendo libres las cinco que aparecen: (0, 1), (0, 2), (3, 0), (3, 1), (3, 2). *Todo corte de orden tres de la SO(10) la deja sin materia sin girar.*

Lo que puede dejar un corte de orden tres de SO(10): SO(8) (C = 6), SU(5) (C = 5), SU(4) (C = 4) y otras menores.

## 2. ¿Existe ese segundo giro?

**No en estas cuerdas** (`numerical`, exacto: los 51 840 elementos). El giro derecho es una simetría de la red E6. He recorrido todas las que conmutan con el sexto: 72. De orden tres y con una supersimetría solo hay dos, y son *el cuadrado del propio giro y su inverso*. No son una operación nueva.

*Por qué, a mano.* El sexto al cubo por el nuevo tercio, o su producto, sería siempre un giro (1, 5, 0)/6: dos planos a un sexto y uno quieto. Una red entera que admita eso con un plano quieto no cabe en E6: de rango cuatro solo tiene A4, D4, A3 × A1, A2 × A2 y A2 × A1 × A1, y ninguna tiene ese giro.

## 3. Qué 3 queda

Solo una **línea**: una traslación de orden tres sin giro. Sus fases propias tampoco son de ningún plano, así que también corta sin dejar materia sin girar. Añadir una línea equivale a cambiar de red izquierda: N(E6⁴) pasa a otra red de Niemeier. *La fuerza pura de tamaño 6 o 5 aparece entonces como un bloque D4, A5 o A4 que el giro no toca.*

## 4. Qué escala saldría

Mínimo de `build-pure`, P = 1, factor 5 (`heuristic`):

| k_Y | C = 5 | C = 6 | C = 8 (hoy) |
|---|---:|---:|---:|
| 5/3 | 3·10⁵ | 10⁷ | 2·10⁹ |
| 2,04 | 2·10⁷ | 5·10⁸ | 5·10¹⁰ |
| 2,17 | 5·10⁷ | 10⁹ | 10¹¹ |
| 3,17 | 3·10¹⁰ | 3·10¹¹ | 10¹³ |

**Pasaría** lo que tenga k_Y hasta 2,2 con C = 6 o C = 5. Con 3,17 no basta ni SU(5).
