**Qué se ha construido:** la tabla exacta de los acoplos de tres campos de M65: 1224 productos, todos con el mismo tamaño, g, y con su signo. Está en un archivo que build-m65three puede cargar.
**Qué predicción cambia:** a tres campos M65 deja de depender de un sorteo. *Pero sus vacíos guardados no.* En los 57 mirados, F = 0 sale de compensar los productos de tres campos con los de seis, y los de seis siguen sorteados. La fase de los quarks no nace a tres campos.
**Qué es nuevo y qué es comprobación:** nuevo, que los dos giros de M65 se cambian a la vez por desplazamientos y que todos los acoplos girados valen g, sin fase. Comprobación: el top con √2 veces nuestra fuerza (R17216) y los signos de M30. **Elegido:** nada nuevo. **Calculado:** acoplos y signos.

# build-m65coef: los acoplos de tres campos de M65, dados por la cuerda

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17784 a R17789, solo propuestas. Un autor, sin lector, nivel árbol. Programa: [build_m65coef.py](../scripts/build_m65coef.py). Salida: [build_m65coef.txt](../data/build_m65coef.txt). Tabla: [build_m65coef.json](../data/build_m65coef.json). Usa los programas de build-m65two (rama `opus-5.5-high/build-planefam`), sin tocarlos.

## 0. Una página para el propietario

**Paso 1. Qué faltaba.** En una cuerda, la fuerza con que se juntan tres partículas no se elige. La da la cuerda. Hasta ahora en M65 esos números se sorteaban entre 0,7 y 1,4.

**Paso 2. El truco.** Un campo girado es difícil de tratar. Pero girar un plano un tercio de vuelta equivale, vista desde otras coordenadas, a un desplazamiento. M65 tiene dos giros, y los dos se pueden cambiar a la vez. Después, cada partícula es una onda simple.

**Paso 3. El resultado.**

- Tres ondas simples cuyos momentos no suman cero: el acoplo es *cero*.
- Tres ondas simples cuyos momentos suman cero: el acoplo es *g*, la fuerza de una copia en la cuerda.
- Solo queda un signo, más o menos.

Vale igual para partículas sin girar y giradas. En M65 hay 1224 productos permitidos, que son solo 38 distintos si se cuentan juntos los que une una simetría.

**Paso 4. ¿Puede entrar aquí la fase de los quarks?** Este era el sitio limpio: una fase que nadie escoge. *No entra.* Todos los acoplos son +g o −g. Además, los signos que aparecen en las ecuaciones del vacío se quitan cambiando nombres.

**Paso 5. ¿Y las ecuaciones con tres productos?** Sí hay: 4 en un conjunto de campos y 11 en el otro. Pero los tres productos son las tres componentes de una sola flecha: y₁z₁ + y₂z₂ + y₃z₃ = 0. Eso dice «dos flechas perpendiculares». Los ángulos quedan libres. *Ninguna fase queda fijada.*

**Paso 6. Lo que no esperaba.** Miré 57 vacíos guardados de M65. En todos, la parte de tres campos sola *no* es cero. Se anula con la parte de seis campos. Poner bien los acoplos de tres campos no basta para fijar el vacío. Hay que calcular también los de seis.

**Qué decide esto.** El camino de la fase se cierra a tres campos. Sigue abierto donde compiten tres y seis campos, que es donde viven los vacíos de M65. El siguiente número útil es el tamaño de los acoplos de seis campos.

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

## B. El cálculo

**Resultado de las tres pruebas**

| Prueba | Resultado |
|---|---|
| 1. producto de momentos de todas las parejas de los 486 campos | entero, con error 10⁻¹⁵; la red es par |
| 2. identidades de gauge | 8964, *cero fallos* |
| 3. signos de M30 con este programa | 640 productos, iguales a los conocidos salvo nombres; 2556 identidades, cero fallos |
| control: un signo cambiado a mano | 12 identidades fallan |
| lista de productos por momentos frente a la regla de las copias | la misma, 1224 |

*Todo numérico, órdenes `signs` y `m30`.* La prueba 3 usa otra base de la red y otra elección de signos que m30_values. La función que busca la base sí es la misma.

**El momento de cada campo** (simbólico). En el plano i, el giro permuta las tres cargas de una SU(3). Al diagonalizarlo:

- un campo girado un tercio en ese plano lleva la esquina f = 1, 2 o 3 de un triángulo, dividida por √3. Su cuadrado es 2/9;
- girado dos tercios, lleva la opuesta;
- el momento del giro es 1/3 o 2/3, y 1 en un solo plano para los campos sin girar.

Con esto los 486 campos tienen 486 momentos distintos. Las copias ya no necesitan regla aparte: tres copias iguales no suman cero.

**El tamaño** (simbólico, argumento de m30-couplings, apartado 3). La amplitud de tres ondas normalizadas es una constante común por un signo. Los campos sin girar la fijan: W = g Σ ± A B C, con cada producto contado una vez y campos con normalización canónica.

**Los signos en los nombres del programa común** (numérico, orden `write`). El archivo usa los signos de `build_sixthree.Group`, que son los que usa `Sys`. Los 792 caminos cerrados de prueba dan cero fallos. Los 1224 productos forman 38 invariantes del grupo entero, uno por trío de multipletes, y los 38 tienen tamaño exacto 1 en unidades de g.

- En F del conjunto 18 entran 8 invariantes; en la del 3, 4. Sus signos, y cualquier fase general, se quitan renombrando multipletes: el rango es 8 y 4.
- En la cuerda entera el rango es 33 para 38 invariantes. Quedan *cinco combinaciones que no se quitan con cambios de nombre por multiplete*. Valen +1 o −1. No llevan fase.

**¿Es real todo, también con más campos?** (argumento físico.) En las coordenadas nuevas el giro es diagonal y la dirección del plano es una matriz de unos y ceros. La conjugación compleja la respeta y cambia cada momento por su opuesto. Sería una simetría CP exacta a cualquier número de campos, y haría reales también los acoplos de seis. No lo he comprobado calculando uno.

**Las ecuaciones F a tres campos** (numérico, orden `fterms`; las soluciones, simbólicas)

| Productos por ecuación | Conjunto 18 | Conjunto 3 |
|---|---:|---:|
| 1 | 10 | 4 |
| 2 | 37 | 25 |
| 3 | 4 | 8 |
| 6 | 0 | 3 |
| *invariantes distintos por ecuación* | 1 o 2 | 1 o 2 |

Grupo a grupo, salvo nombres y signos:

1. **Conjunto 18, sin girar.** W = a y·y′ + b x·x′ + s′ v·x + s v·y′, con x, y′ tripletes y x′, y, v antitripletes de una SU(3). Si a y b no son cero, x = y′ = 0, y = −(s/a) v, x′ = −(s′/b) v. Si lo son, quedan flechas paralelas o perpendiculares.
2. **Conjunto 18, girados por t.** Tres determinantes de 3 × 3, A · (B × C). F = 0 pide A, B y C paralelas.
3. **Conjunto 3, sin girar.** W = Qᵀ A Q′, con Q y Q′ de cuatro componentes y A antisimétrica. F = 0 pide A Q = A Q′ = 0 y Q paralela a Q′.
4. **Conjunto 3, girados por t.** W = a B·C + b A·C + c A·B, con seis componentes. Las ecuaciones de A, B y C son lineales en las flechas.
5. **En los dos, con la segunda operación.** W = u p q + t q r.

En los cinco casos las soluciones se escriben con números complejos libres y coeficientes reales. Las fases se mueven sin salir de F = 0. *Ninguna queda fijada, ni en tercios ni en otro valor.* D = 0 solo elige el tamaño y el representante dentro de cada familia.

**Los vacíos guardados** (numérico, orden `stored`; conjunto 18, entradas originales, sin las ocho movidas o derivadas de otras)

| Sorteo | Vacíos | Parte de tres campos de F, sorteada: mediana y mayor | Parte de seis | Parte de tres campos con los acoplos exactos |
|---|---:|---:|---:|---:|
| 0 | 14 | 0,08 y 0,56 | igual | 0,09 y 0,59 |
| 1 | 20 | 0,05 y 0,18 | igual | 0,05 y 0,22 |
| 2 | 23 | 0,04 y 0,69 | igual | 0,05 y 0,61 |

En ninguno se anula la parte de tres campos por su cuenta (umbral 10⁻⁶). Con seis campos hay ecuaciones con muchos invariantes distintos, y ahí sí puede haber una fase fijada. No lo he mirado.

**El top** (literatura del repositorio y numérico). Es Q, u y Higgs sin girar de la copia 2, con acoplo exacto g. Con dos copias fundidas, nuestra fuerza es g/√2, así que el acoplo es √2 veces nuestra fuerza en la cuerda. *Es una cota superior:* hay que multiplicar por la parte de cada campo que queda ligera. Ya estaba en R17216; ahora queda comprobado que en M65 no hay sorteo ahí.

## C. Entrega para build-m65three

- Archivo: `agents/opus-5.5-high/data/build_m65coef.json`, 33 kB.
- `terms`: listas [a, b, c, signo]. W₃ = g Σ signo · Φₐ Φ_b Φ_c, cada producto una vez. Los índices son los de `build_m65two.m65()`, y los signos, los de `v.g`.
- `strengths`: [multipletes, [fuerza]] con la normalización de `Group.tensors`. Sustituye al sorteo de `Sys.c`: la clave es la misma tupla ordenada de multipletes, y la fuerza es ±1 en unidades de g.
- Lo que no está en la lista es cero a tres campos.
- *Cuidado:* `build_m65two.ready` guarda su resultado. Si se piden dos conjuntos seguidos, `v.even` se queda con el último. Conviene un proceso por conjunto.

**Qué cambia en build-m65two:**

- «Coeficientes sorteados entre 0,7 y 1,4»: ya no hace falta para tres campos. *Sigue haciendo falta para seis y nueve.*
- Los valores guardados no resuelven F = 0 con los acoplos exactos. Hay que volver a resolver, partiendo de ellos.
- La unidad importa: con los de tres campos en unidades de g, los de seis deben ir en la misma unidad. Hoy los dos sorteos usan el mismo rango, sin razón física.
- No he rehecho ningún vacío ni las distancias entre fuerzas.

## D. Límites

- Nivel árbol y solo tres campos.
- Los tamaños de seis campos no están calculados, ni siquiera su orden.
- La forma de W por grupos sale de leer la lista de productos. Las soluciones están hechas a mano, sin segundo cálculo.
- El argumento de CP con más de tres campos no está comprobado.
- Programa de un solo autor. No se ha pasado ningún test, ni Lean, ni CI. Sí `ruff` sobre el programa.

## E. Fichas propuestas (en inglés, para el registro)

| ID | Título | Estado |
|---|---|---|
| R17784 | Both right-moving turns of M65, (1,1,1)/3 and (0,1,2)/3, become shifts at once: its 486 fields are plane waves with 486 different momenta in one even integral lattice | symbolic, numerical |
| R17785 | Every allowed three-field coupling of M65, still or turned, equals g up to a sign; the 1224 products form 38 invariants of strength one and satisfy 8964 gauge identities | symbolic size, numerical signs |
| R17786 | The three-field couplings of M65 carry no CP phase: all are real in one basis, and in the F equations of sets 18 and 3 every sign can be renamed away | numerical |
| R17787 | In sets 18 and 3 some F equations have three or six products, but at most two different invariants; their solutions leave every phase free | numerical count, symbolic solutions |
| R17788 | In the 57 original stored vacua of set 18 of M65, F = 0 holds only by balancing three-field against six-field products, so exact three-field couplings alone do not remove the draw | numerical |
| R17789 | In the shifted frame complex conjugation is a CP symmetry that would make all higher couplings of M65 real | heuristic |

R17820 a R17829 quedan libres.

## F. Siguiente paso exacto

*Un acoplo de seis campos de M65.* En las coordenadas nuevas es una integral de ondas simples sobre tres puntos, con intercambio de partículas que hay que restar. Primero, el más corto de los que compensan en el vacío 18 0 11, y solo su tamaño frente a g. Si sale mucho menor o mucho mayor que 1, los vacíos guardados de M65 cambian de sitio. Conviene saberlo antes de seguir midiendo la separación de fuerzas en ellos.

**Mapa**

| Modelo o idea | Estado | Razón |
|---|---|---|
| M65 | sin cambios: en estudio | acoplos de tres campos exactos; vacíos pendientes de los de seis |
| Fase de los quarks a tres campos | *cerrada en los conjuntos 18 y 3 de M65* | acoplos reales y fases libres |
| Fase por competencia entre tres y seis campos | abierta | es lo que ocurre en los vacíos guardados; faltan tamaños |

**31 de diciembre de 2026, más tarde.** El paso de la sección F está hecho en [build-sixcoef](build-sixcoef.md), para todos los productos de seis campos neutros del conjunto 18.
