**Qué se ha construido:** la cuerda (8,5,4) sin supercompañeras con todas sus cargas exactas, y el potencial a nivel árbol de sus escalares, también de los que nacen en el sector de la división. **El punto de build-one4 muere: su fallo no era 1,28 sino 5,1. No hay D21.**
**Qué predicción cambia:** esta cuerda puede quedarse con nuestras tres familias y nada más, con D = 0. Pero entonces las fuerzas fallan por 6,7. En todo lo que he mirado, lo que arregla las fuerzas choca con D = 0 o con una paridad exacta.
**Qué es nuevo y qué es comprobación:** nuevo, la *mano oculta* de los escalares sin mano y la paridad que protege las medias cargas. Comprobación: la norma 1 y el vector medio 0 de los vértices, y el término D conocido de los escalares corrientes.

# build-copy23: la segunda cuerda sin supercompañeras, con sus masas de verdad

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18300 a R18309, solo propuestas. Un autor, sin lector.

## Para el propietario

**Paso 1. La pregunta.** En el pase anterior quedó una cuerda cerca de la meta: un solo quark pesado por Higgs y un fallo de 1,28 en las fuerzas. Faltaba darle a cada pareja sobrante su masa real.

**Paso 2. Un error mío.** Dije que un escalar, el 28, daba masa a tres de cada cuatro parejas de medias cargas. Solo miré una carga exacta. Hay otra, una paridad: cada campo nace con la división (1) o sin ella (0), y eso se conserva.

- El 28 nace con la división.
- Por eso solo une una media carga de tipo 0 con otra de tipo 1.
- Casi todas son de tipo 1.

*Pesa una pareja de cuatro, no tres.* Las que quedan empujan la hipercarga y el fallo sube a **5,1**. Ese punto está muerto.

**Paso 3. Otra puerta.** La cuerda tiene escalares neutros de tipo 1 que no había usado. Encendidos, rompen la paridad. Con ellos aparecieron puntos con fallo entre 0,96 y 1,4. Antes de creerlos había que saber si se pueden encender sin pagar energía.

**Paso 4. La mano oculta.** En una cuerda con supercompañeras, cada escalar tiene una mano, y la energía es un cuadrado:

    V = ½ · (suma de mano × carga × |campo|²)²

Los escalares de tipo 1 no tienen mano. He calculado el choque de cuatro escalares de la cuerda, exacto, y sale *la misma fórmula*. Tienen una mano escondida, +1 o −1. En la copia 13 coinciden las 481 064 parejas comprobadas. *La cuerda no tiene supercompañeras, y aun así estos escalares obedecen su regla de energía.*

**Paso 5. Lo que eso decide.** Con las manos correctas, el 28 no puede estar encendido a la vez que sobrevive la carga que protege las parejas. De 16 693 cargas posibles no sirve ninguna. *Los puntos de 0,96 costaban energía: no valen.*

**Paso 6. Lo que sí existe.** Encendiendo los 37 campos neutros y el 28 todo encaja con D = 0. Pesan todas las parejas, todas las medias cargas y toda la materia de SO(8). Quedan tres familias, nuestras fuerzas y dos fuerzas ocultas puras.

*Es el contenido más limpio que he visto en esta cuerda, y es justo el que no une las fuerzas*: 1/α = 35,4, 47,9 y 48,8. El fallo es (48,8 − 35,4) ÷ 2 = 6,7.

**Paso 7. El último intento.** Una regla de signos o de tercios puede proteger dos parejas Q. Hay 1023 y 1093, y el mejor fallo es 2,8. Por encima de 2, muere.

**Qué falta para que sea nuestro mundo.** Una fuerza de la derecha que se rompa a energía intermedia. D20 la tiene y aquí no cabe (paso a mano, sección 5). *Dejo esta familia de cuerdas.*

## 1. La paridad (`symbolic`, comprobada en el retículo de cargas)

- Sea c = 0, 1 el sector de la división. Los 12 campos encendidos de build-one4 tienen c = 0; el 28, c = 1.
- S = v J lleva el 28 a −J con g = i · 1, que tiene determinante i⁸ = 1. Queda exacta una carga módulo 4: 2c + n, con n el número de índices de SU(8).
- Para dos ochos, 2(c + c') + 2 = 0 módulo 4. *Hace falta c + c' impar.*

Comprobado a cualquier orden: una masa existe si la suma de cargas es combinación entera de las de los campos encendidos (`parity`).

| Parejas | Que protegía u sola | Con todas las cargas |
|---|---:|---:|
| Q | 2 | 2 |
| d | 3 | 3 |
| L | 1 | 2 |
| medias cargas | 1 de 4 | **3 de 4** |
| ochos ligeros de SO(8) | 4 | 6 |

1/α = 19,3, 25,8 y 29,5: fallo 5,09. Con la constante del condensado de 0,001 a 100, de 3,7 a 6,0. Si todas las medias cargas pesaran, 1,96.

*No hizo falta la regla de los conjugados.* El punto muere a cualquier orden, antes de mirar el nivel árbol. Mirada, build-one4 no usaba conjugados en las parejas: solo contaba cargas.

## 2. Las cargas u, otra vez (`numerical`, orden `redo`)

Cargas exactas u que dejan el 28 encendido, con los escalares neutros de c = 1 incluidos.

| Copia | Condición de D para los de c = 1 | Mejor fallo |
|---|---|---:|
| 23 | sin condición (demasiado generoso) | 1,96 |
| 13 | sin condición | 1,03 |
| 1 | sin condición | 4,47 |
| 23 | mano libre de los dos signos | 5,09 |
| **13 y 14** | **mano oculta, la correcta** | **ningún punto** |

Con masas a nivel árbol, el de 1,03 daba 0,96 a 1,38 si las parejas que piden más de cuatro campos pesan con seis. Es el que cae por D = 0.

## 3. La mano oculta (`numerical` con fórmula exacta; `build_copy23_flat.py`)

*Cómo.* El giro de D4 + A2 es un desplazamiento de la red derecha. Un escalar es e^(ip·X) a la izquierda, y a la derecha e^(iR·Y) o la suma Σ c_P e^(iP·Y). La amplitud de cuatro escalares i, i*, j, j* es entonces una suma de integrales

    ∫ d²z |z|^(2s) |1−z|^(2t) z⁻² (1−z)^(−p_i·p_j) z̄⁻² (1−z̄)^(−R_i·P)

con valor exacto en funciones Γ. El término de contacto se lee en t = u = −s/2, s → 0, donde el intercambio de bosones se anula.

*Controles.* Norma 1 y vector medio 0 en los 768 escalares. Entre escalares corrientes sale −(p_i·p_j)/2, el término D. El primer intento daba norma 1,5: contaba dos veces el plano de medio giro, y está corregido.

*Resultado.* En todos los pares que lo permiten, el contacto es −h_i h_j (p_i·p_j)/2, con h = ±1.

| Copia | Escalares sin mano | Con mano oculta única |
|---|---:|---:|
| 13 | 452 | 452; coinciden 481 064 parejas de 481 064 |
| 14 | 580 | 580; igual |
| 23 | 480 | 32 |
| 1 | 468 | 0 |

En las copias 23 y 1 el signo depende de con quién chocan. El potencial sigue siendo ±(p_i·p_j)/2 en cada par, pero *no es un cuadrado*. No he buscado sus mínimos.

Los pares con R_i·R_j entero no dicen el signo, porque hay otro canal sin masa. No entran en la cuenta.

## 4. La copia 13 entera (`numerical`, órdenes `rules` y `tree`)

| Regla | Conjuntos distintos | Parejas Q que deja | Menor fallo |
|---|---:|---|---:|
| ninguna: 37 campos y el 28 | 1 | 0 | 6,7 |
| orden dos | 16 | 0, 1 o 2 | 2,77, con masa libre |
| orden tres | 74 | 0, 1 o 2 | 2,85 |

- Sin regla no queda ni una pareja, media carga u ocho de SO(8) sin masa. A nivel árbol: Q con tres campos y con un lazo; d con uno o tres; L con uno, salvo una, con un lazo. Con x de 0,3 a 0,6, el fallo baja de 6,7 a 5,4–5,9.
- En orden tres, con la masa libre en vez de la del condensado, se llega a 0,92 con pares de 10³ GeV. Harían falta 10² a 10³ veces menos masa de la que da el condensado, y no hay quien la dé. Con las masas a nivel árbol de las demás parejas sube a 3,2–3,6.

## 5. Una fuerza de la derecha: no cabe (`symbolic`)

Sea x la raíz que une color y fuerza débil, e y la raíz oculta del candado. Hacen falta V·(x+y), W·(x+y) y d·(x+y) enteros.

1. En las madres (5,1) y (5,2), V y W conservan SO(10). Entonces V·x y W·x son enteros.
2. Luego V·y y W·y también, y d·y es semientero.
3. Así que y era una raíz de la fuerza oculta antes de dividir. Esa fuerza es SU(8) o SU(9).
4. Las raíces de SU(9) contenidas en el espacio de SU(8) son las de SU(8), que la división conserva. *No hay y.*

Por eso salían cero candados en las doce listas. Con SU(4) × SU(2) × SU(2), la media carga queda suelta. En las madres (9,1), V ya ha roto la fuerza de la derecha. **En las 108 cuerdas con esta división no hay a la vez candado y fuerza de la derecha.**

Queda sin examinar SO(10) entera en su forma volteada: 72, 72 y 76 divisiones con tres familias netas.

## 6. Qué valdría un fallo menor que 0,5 aquí

Sin M_R hay un número menos que ajustar, pero se eligen muchos contenidos. En la tabla hecha sin cuerdas (`window` de build-one4), de 864 contenidos 10 bajan de 0,5 y 36 bajan de 1. *Uno de cada 86 y uno de cada 24 por azar.* En la copia 13 probé más de 2800 conjuntos: un 0,5 suelto no habría sido una prueba.

## 7. Límites

- Un lazo en las fuerzas, sin umbrales. El condensado de SO(8) con constante uno.
- D = 0 no es todo el potencial: no he mirado los términos F. Solo pueden quitar puntos.
- Para cada regla uso el conjunto mayor de campos con D = 0. Un conjunto menor deja más parejas ligeras.
- En las copias 1 y 23 falta el potencial completo, por la mano que no es única. Su cota sin condición de D es 4,47 y 1,96.
- No he calculado las masas de un lazo ni la energía del vacío: el encargo las pedía solo por debajo de 1.

## 8. Títulos propuestos

- R18300 (`symbolic`): con el 28 encendido queda exacta una carga módulo 4 que solo deja pesar parejas de ochos de sectores distintos; retira R18267 y R18268.
- R18301 (`numerical`): el punto de build-one4 falla por 5,1 con todas las cargas exactas.
- R18302 (`numerical`): en las copias 13 y 14 todo escalar sin mano tiene una mano oculta; el contacto de cuatro escalares es −h_i h_j (p_i·p_j)/2.
- R18303 (`numerical`): con esas manos, ninguna carga u de las copias 13 y 14 convive con el 28 encendido y D = 0.
- R18304 (`numerical`): la copia 13 tiene un punto D = 0 donde pesa todo menos tres familias; las fuerzas fallan por 6,7.
- R18305 (`symbolic`): en las 108 cuerdas con W(−1)^F no conviven candado y fuerza de la derecha.

R18306 a R18309 quedan libres.

**Líneas para el mapa.** (8,5,4) con W(−1)^F · apartada · fallo 5,1 con las cargas completas; sin fuerza de la derecha. Mano oculta · herramienta · dice qué escalares sin mano se pueden encender.

## 9. Siguiente paso exacto

*Corregido el 1 de enero de 2027.* Aquí ponía que el 28 de D20 también nace sin mano. **Es falso.** Lo escribí sin comprobarlo. build-nu20 (R18238) ha mirado esa cuerda: su 28 es un escalar sin girar por la división, con mano visible +1. La condición D = 0 de build-end8 no cambia por esto.

La mano oculta sirve solo para cuerdas con escalares encendidos del sector de la división, como (8,5,4). El siguiente paso es build-sister: una cuerda elegida por lo que le falta a D20.

## Cómo repetirlo

Como build-one4, con NOLOCK, OUT4 y M=9,1,0,3. Primero `build_copy23_flat.py hand 13`, que escribe las manos; después `build_copy23.py redo 13 100 h` y `rules 13 1`, `2`, `3`. Salidas en `agents/opus-5.5-high/data/build_copy23.txt`.
