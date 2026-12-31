# build-m65coef: los acoplos de tres campos de M65, dados por la cuerda

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. *Trabajo en curso. La sección A se ha escrito y subido antes de calcular ningún acoplo.*

## A. Qué se usa y qué cuenta como pasar, escrito antes

**Qué acoplos usa M65** (numérico, orden `uses`; con los programas de build-m65two). La cuerda permite 1224 productos de tres campos. En ninguno se repite un campo.

| | Conjunto 18 (65 vacíos guardados) | Conjunto 3 (8 vacíos) |
|---|---:|---:|
| campos encendidos | 70 | 66 |
| productos neutros que entran en F = 0 | 32 | 32 |
| … tres sin girar (UUU) | 12 | 12 |
| … tres girados por t (ttt) | 18 | 18 |
| … uno sin girar y dos girados por la segunda operación | 1 | 1 |
| … uno girado por t y dos por la segunda operación | 1 | 1 |
| masas con un valor | 352 | 356 |
| top | UUU | UUU |

Aquí «girado» quiere decir girado a la derecha. A la izquierda M65 solo tiene desplazamientos.

**¿Hay tamaños libres en el interior?** No. M65 gira solo el lado derecho, en el punto E6. El tamaño y la forma de los planos quedan fijos. *No hay ningún T que guardar con nombre.* Solo queda la constante general g.

**¿Vale el método de M30?** A mano, sí, con una condición. M30 cambia un giro por un desplazamiento. M65 tiene dos giros, t = (1, 1, 1)/3 y w = (0, 1, 2)/3, y hay que cambiarlos *a la vez*.

1. E6 contiene tres redes A2, una por plano. Girar un plano un tercio es permutar las tres cargas de su SU(3).
2. Los giros de planos distintos conmutan dentro de SU(3) × SU(3) × SU(3). Cada uno se diagonaliza en su SU(3).
3. Los tres son diagonales a la vez, y por tanto también t y w.

Entonces todo campo, girado o no, es una onda pura con un momento a cada lado. Las copias son momentos distintos. El módulo de cada acoplo permitido debe ser g y solo queda el signo.

**Pasa** si se cumplen las tres:

1. el producto de momentos de cualquier pareja de campos es entero (condición para que las ondas convivan);
2. los signos cumplen todas las identidades de gauge, cero fallos;
3. el mismo programa da los signos ya conocidos de M30, salvo renombrar campos.

**Falla** si falla una. Entonces paro y digo qué acoplo falta.

**Para la fase de los quarks:** una ecuación F con tres o más productos no basta. Los signos o fases que queden tienen que resistir los cambios de nombre, y la fase tiene que llegar a los quarks.
