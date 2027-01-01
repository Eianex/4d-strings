# build-eleven: el mundo que 11:0 elige por sí sola

1. **Qué se ha construido.** El vacío que arranca 11:0 sin elegir campos; una cuenta de tres números que dice qué cae primero en cualquier cuerda sin supercompañeras; y las masas exactas de otra cuerda, **9:20**.
2. **Qué cambia.** *11:0 se cierra como vacío propio:* lo primero que enciende lleva color. **El taller pasa a 9:20.** Allí todos los escalares con color son positivos, y de tres Higgs solo uno es negativo, justo uno que da masa a un quark up a primer orden.
3. **Nuevo:** lo de 9:20, el trío con color de 11:0 y su veto, y la cuenta C + P − F. **Comprobación:** que con los cinco neutros de 11:0 queda el grupo del Modelo Estándar. **Corrige** build-choose, que solo miró campos neutros.

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18451 a R18459, solo propuestas. Un autor, sin lector. Datos: `data/build_eleven.txt`. Código: `scripts/build_eleven.py`.

## Para el propietario, por pasos

**Paso 1. De dónde veníamos.** En 11:0 cinco campos neutros bajan solos. Rompen la fuerza de la derecha y dejan SU(3) × SU(2) × U(1). Parecía nuestro mundo. Quedaba un defecto: un grupo de seis campos con color, el (6,1,1), también bajaba.

**Paso 2. ¿Se puede curar con los cinco?** Un campo se hace pesado si se junta con otro. Las cargas dicen cuándo es posible:

- Tres de los seis tienen pareja, pero hacen falta seis campos encendidos multiplicados.
- Los otros tres *no la tienen nunca*, con los cinco.

**Paso 3. La pregunta que faltaba.** ¿Y si dejo caer también a los campos con color? La energía baja más deprisa:

| lo que se enciende | masa² media |
|---|---:|
| cinco neutros | −0,028 |
| tres con color | **−0,040** |

Los tres son como un antiquark up y dos antiquarks down, de tres colores distintos. Juntos no tienen ninguna carga, ni de color. *Por eso la cuerda no paga nada por encenderlos.*

**Paso 4. Por qué no tiene cura barata.** Una fuerza puede subir la masa de un campo, pero baja la de otro. Si las cargas de los tres suman cero, la suma de sus masas² no cambia. Aquí esa suma es −0,12. *Siempre habrá uno negativo.* Solo lo arreglaría un choque que les dé masa, y el producto de los tres no está permitido, ni solo ni repetido hasta cuatro veces.

**Paso 5. Sigo la energía.** Con todo suelto, el color se rompe ya con φ² = 0,05 M_s², el tamaño más pequeño que he probado. La fuerza débil queda entera. La caída clásica, en φ² = 0,43, ni llega a contar.

**Paso 6. La regla que sale.** Para cada campo cuento tres cosas:

1. C: las fuerzas que lo mueven.
2. P: los productos de tres donde entra.
3. F: las parejas de fermiones que une.

Con supercompañeras, F = C + P siempre, y nada se mueve. Sin ellas:

    masa² media de un grupo sin carga  =  (C + P − F) ÷ 24π², en media, por g²

*El grupo que más fermiones une de sobra es el que cae primero.* En 11:0 los tres con color unen 17, 17 y 14, contra 13, 13 y 10.

**Paso 7. La cuerda que sí cumple.** El coordinador me pidió mirar dos más, 11:9 y 9:20. 11:9 también enciende color. **9:20 no:**

| en 9:20, masa² exacta | | |
|---|---|---:|
| escalares con color | 7 grupos de 7 positivos | +0,011 a +0,077 |
| Higgs | 1 de 3 negativo | −0,005 |
| los que romperían la fuerza de la derecha | positivos | +0,022 y +0,037 |
| lo primero que cae | seis neutros | −0,029 de media |

Y no le sobran familias de escalares, que era un defecto de 9:0, 10:0 y 11:0. *De las que hemos mirado, es la primera con el color a salvo en el punto vacío y un solo Higgs que quiere encenderse.*

**Paso 8. Lo que falta en 9:20.**

1. La fuerza de la derecha no se rompe sola.
2. Un grupo de escalares con media carga, atados a una fuerza oculta, baja: −0,023.
3. Al bajar mucho la energía, con φ² = 0,43, el Higgs también se enciende. Rompería la fuerza débil a la escala de la cuerda.
4. El freno de los seis neutros existe, pero llega tarde.

**Paso 9. Qué decisión permite.** Trabajar en 9:20. 11:0 queda solo como punto elegido.

Mapa:

- 11:0 · **cerrada como vacío propio** · enciende uᶜ·dᶜ·D′ᶜ y rompe el color; solo sirve como punto elegido
- 9:20 · **abierta, taller nuevo** · color positivo, un Higgs negativo; falta romper la derecha
- 11:9 · apartada · enciende color y fuerza oculta
- cuenta C + P − F · **herramienta** · condición para build-quiet

## 1. El (6,1,1)

Una masa pide un producto de dos campos con color y potencias de los cinco, con carga total cero y las cargas de la derecha permitidas. Los cinco cumplen una sola relación: los cinco juntos suman cero. Basta con resolver un sistema de enteros. `symbolic` las cargas; `numerical` la cuenta

| tres campos del (6,1,1) con masa² −0,032 | pareja | orden del producto |
|---|---|---:|
| una mitad | un triplete del (4̄,1,2) de −0,044 | 8 |
| la otra mitad | ninguna | a ningún orden |

- **El tamaño del de orden 8.** Su masa² va como φ¹². Con cinco valores iguales y suma 0,43 sale 10⁻⁷ o menos. *No compensa 0,03.*
- **Con el desplazamiento D.** La mitad sin pareja queda en −0,022 o −0,027. Los choques de árbol con los cinco dan cero. *Sigue negativa.*
- **A árbol es exacto.** Los estados corrientes chocan como en la cuerda madre, con supercompañeras (build-quiet, A1). Sin pareja, la masa de árbol es cero a cualquier orden.
- **Con otros neutros las cargas sí lo permiten:** siete grupos (6,1,1) pueden ser pareja, cuatro de ellos con masa² +0,062. *No he buscado los productos.* Por esto 11:0 no se cierra por el (6,1,1), sino por lo que sigue.

## 2. El trío

| campo | qué es | masa² exacta |
|---|---|---:|
| 83 | (4̄,1,2) | −0,0441 |
| 90 | (4̄,1,2) | −0,0441 |
| 93 | (6,1,1) | −0,0320 |

1. Cargas que suman cero, todas, también las no abelianas: la energía de árbol es 0. `numerical`
2. Masa² media: −0,0401. La de los cinco neutros: −0,0278. `numerical`
3. **Veto:** la suma de las tres masas² es −0,120 g² M_s². Un término D suma p·D a cada una, y los p suman cero. *Ninguno la cambia.* `symbolic`
4. El producto de los tres está prohibido por las cargas de la derecha, y también sus potencias hasta la cuarta (órdenes 3, 6, 9 y 12). Ningún freno propio hasta ahí. `numerical`
5. Uno de los dos (4̄,1,2) es *el mismo grupo* que rompe la fuerza de la derecha. Encender ese neutro no separa el problema: si su masa efectiva llega a cero, los otros dos suman −0,12.
6. Qué queda con el trío: SU(2) débil entera; de los 15 generadores de SU(4) solo 3 quedan solos. **SU(3) de color, rota.** `numerical`

*Única salida:* otros neutros encendidos que den masa clásica a alguno de los tres. Eso ya es un punto elegido.

## 3. La energía hacia abajo

Energía de los 318 escalares corrientes: D de todas las fuerzas, F de orden tres, masas de un lazo. Tope en la suma de φ². Dos sorteos de fases en 0,15 y 0,43, con el mismo resultado; uno en 0,05. Las masas de un lazo son las del punto vacío. `numerical`

| suma de φ² | cinco | neutros | neutros y color | todos |
|---:|---:|---:|---:|---:|
| 0,05 | −0,0027 | −0,0032 | −0,0033, sin color | −0,0033, sin color |
| 0,15 | −0,0061 | −0,0067 | −0,0081, sin color | −0,0082, sin color |
| 0,43 | −0,0139 | −0,0142 | −0,0197, sin color | −0,0203, sin color |

V ÷ g² en M_s⁴.

- **Con solo neutros, los cinco tampoco ganan.** Ganan singletes, y *la fuerza de la derecha y SU(4) quedan enteras*. Hasta 0,43 los (4,1,2) no se encienden.
- La SU(2) débil queda entera en todos los casos. Los cuatro Higgs negativos no llegan a encenderse.
- Los escalares de la división siguen en +0,12 a +0,13.
- **Freno de los cinco.** El primer producto que los para es de orden 10. Con coeficiente 0,1, 1 y 10 pararían en φ² = 5,3, 3,0 y 1,7. *Más allá de donde vale la fórmula: no hay freno útil.* `heuristic`
- **El color no depende de esos coeficientes.** A φ² = 0,05 un producto de orden cuatro con coeficiente uno cambia la energía menos de un 2 %. `heuristic`

## 4. Qué quedaría con los cinco, si se eligen

Ya no es lo que elige la cuerda. Lo dejo por si sirve como punto elegido.

| | con los cinco | nuestro mundo |
|---|---|---|
| fuerzas | SU(3) × SU(2) × hipercarga | lo mismo |
| de más | SU(8), una SU(2) oculta y seis U(1) más; una puede irse con el axión | ninguna a la vista |
| familias netas | tres (Q: 5 − 2; u: 5 − 2; d: 12 − 9; L: 11 − 8; e: 5 − 2) | tres |
| pares con masa a primer orden | solo los dos Q | todos los de más |
| pares que por cargas no la reciben nunca | la mayoría de los d y los L | |
| regla discreta aparte de las U(1) | **ninguna** | hace falta una |
| top a primer orden | 11 choques, cada uno con otro Higgs y un solo quark | uno |
| bottom y tau | el d y el L de las familias del top no cambian de sitio a primer orden | distintos del top |

`numerical`

- **No hay resto de orden dos ni tres.** Los cinco rompen cuatro cargas continuas y no dejan nada discreto. No es la regla de build-tristep.
- **Top, bottom y tau:** los cinco no dan masa a ningún d ni a ningún L a primer orden. *Las tres masas salen iguales a M_s*, el mismo defecto que ve build-step4.
- **Choque de las fuerzas.** La derecha se rompería cerca de M_s, no a 10¹³ GeV. Con solo el Modelo Estándar debajo, 1 ÷ α en 3 · 10¹⁷ GeV sale 35,6, 47,6 y 48,3: **falla por 12.** Los pares d y L de más, si fuesen ligeros, lo mueven; no lo he contado. `heuristic`, un lazo, con los valores medidos de memoria

## 5. La regla de signos, leída al revés

Para un campo corriente i, con C_i = 2 + raíces que lo mueven, P_i = productos de tres donde entra y F_i = parejas de fermiones que une él o su conjugado:

    48π² · m²_i ÷ g²  =  2 · (C_i + P_i − F_i)  +  p_i · Σp ÷ 2  +  parte de la división

En un grupo de campos con cargas que suman cero, el término p_i · Σp se va. `symbolic`. Comprobado en las 21 cuerdas contra la suma directa. `numerical`

**Condiciones para build-quiet** (sin parte de la división):

1. **Color y carga a salvo:** en todo grupo de campos sin carga total que incluya uno con color o carga eléctrica, suma de F ≤ suma de (C + P). *Si no se cumple, ningún término D lo cura.* La excepción es que el producto del grupo esté en W a orden tres.
2. **Lo que debe caer primero:** el grupo con más exceso, F − C − P, debe ser de neutros y contener al que rompe la fuerza de la derecha.
3. **Un Higgs:** solo uno con F > C + P. Los 18 negativos de 9:0, 10:0 y 11:0 tienen de media C = 4,2, P = 3,1 y F = 9,3.

Para hacerse una idea, medias en los grupos con color de esas tres cuerdas:

| | C | P | F | parte anómala | masa² × 48π² |
|---|---:|---:|---:|---:|---:|
| 21 negativos | 6,1 | 5,7 | 12,1 | −3,2 | −6,3 |
| 31 positivos | 6,1 | 3,1 | 7,8 | +7,5 | +16,2 |

*Los campos con color deben unir pocos fermiones, hasta unas 9 parejas.* La fuerza apenas distingue.

**Las 21 cuerdas: qué cae primero.** Exacto en 9:0, 10:0, 11:0 y S2; en las demás, la regla.

| primero cae | cuerdas |
|---|---|
| solo neutros | 10:0, 7:6 y 19:5 |
| un Higgs o dobletes | 9:0, 8:0, 1:9 y 19:6 |
| color | 11:0, S0, S8, S9 y S10 |
| carga eléctrica, sin color | S1 a S7, S11 y S12 |

- 10:0, 7:6 y 19:5 no se reabren. 10:0 y 7:6 caen con parejas de la división. 19:5 cae con parejas ocultas y sus fuerzas fallan.
- **El mismo par en seis volteadas.** En S2, S4, S5, S7, S11 y S12 cae un par con carga eléctrica y las mismas cuentas: C = 2 y 2, P = 11 y 7, F = 29 y 25. *Es el mismo defecto de la madre en seis cuerdas.*
- S0, S8 y S10: la dirección junta campos unidos por una fuerza, y su energía de árbol puede no ser cero. Su puesto en la tabla es provisional.

## 6. Las dos cuerdas pedidas: 11:9 y 9:20

Las dos tienen SU(4) × SU(4) oculta en vez de SU(8). En 9:20 las fuerzas son SU(4) × SU(2) × SU(2), con SU(4) × SU(4) × SU(2) ocultas. Todos los fermiones con media carga sienten una SU(4) oculta: 64, y ninguno suelto.

| prueba | 11:0 | 11:9 | **9:20** |
|---|---|---|---|
| parejas que caen | 0 | 0 | 64, *todas con escalares sin nuestras cargas* |
| direcciones planas que caen, con nuestras cargas | 2 grupos | 2 grupos | **0** |
| las mismas, ocultas o neutras | 0 | 2 | 20 |
| escalares de la división con nuestras cargas | 64 | 32 | **ninguno** |
| lo primero que cae | color | color y SU(4) oculta | **solo neutros** |

`numerical`. En 11:0 y 9:20 con masas exactas; en 11:9 con la regla.

**9:20 no pasa la prueba plana, pero cae sin tocarnos.** Lo que cae es neutro o de una SU(4) oculta. *19:5 también enciende primero neutros, pero sus escalares de la división sí llevan color.* Por eso la he seguido a ella.

**Masas exactas de 9:20** (`numerical`, 83 grupos):

| | masa² |
|---|---|
| (6,1,1), tres | +0,028, +0,077, +0,077 |
| (4,2,1) y (4̄,2,1) | +0,011 y +0,055 |
| (4,1,2) y (4̄,1,2), los que rompen | +0,022 y +0,037 |
| (1,2,2), tres Higgs | +0,013, +0,013 y **−0,0054** |
| (1,1,2;4), media carga | **−0,023** y +0,023 |
| neutros de la división | 6 de 16 negativos, hasta −0,066 |
| energía del vacío | +0,0169 M_s⁴ |

- **La regla había acertado.** La conté antes de la integral: color 7 de 7 y qué cae primero. Signos totales: 66 de 83, contra 59 diciendo siempre «sube». *Falló justo en el Higgs*, al que daba +0,001.
- **El Higgs negativo da un top.** Hay tres choques de primer orden Q · u · Higgs, cada uno con un solo quark. Uno es con el Higgs negativo. `numerical`
- **Escalares:** un (4,2,1) por cada (4̄,2,1), y un (4,1,2) por cada (4̄,1,2). Ninguna familia de sobra. `numerical`
- **Fermiones:** Q 4 y 1 espejo, u 3, e 3, d 7 y 4, L 8 y 5. Tres familias netas (build-onelaw).

**La energía hacia abajo**, ahora con los 44 escalares de la división sueltos:

| suma de φ² | V ÷ g² | de ello en la división | color | débil | menor masa² con color |
|---:|---:|---:|---|---|---:|
| 0,02 | −0,0016 | 0,006 | entero | entera | +0,008 |
| 0,05 | −0,0034 | 0,016 | entero | entera | +0,005 |
| 0,15 | −0,0083 | 0,051 | entero | entera | −0,004 |
| 0,43 | −0,0360 | 0,174 | entero | **rota** | −0,11 |

`numerical`. En todas, la derecha sigue entera hasta que la rompe el Higgs.

- *El tope influye.* Un campo con masa² negativa pequeña se queda apagado porque otros bajan más deprisa. Con un freno de verdad se encendería. **El color está a salvo de forma clara solo hasta φ² = 0,05.**
- **El peligro para el color está aquí.** Los escalares neutros de la división chocan con campos de color con K hasta −1,24. Si se encienden mucho, arrastran al color. `numerical`
- **El freno propio existe.** El producto de los seis neutros está permitido, a orden seis. Con coeficiente 0,1, 1 y 10 pararía en φ² de unos 11, 3,5 y 1,1. *Más allá de 0,43 en los tres casos.* `heuristic`

## 7. Límites

- Masas de un lazo del punto vacío; no las he recalculado con campos encendidos.
- F solo de orden tres en la bajada.
- El trío es la dirección más empinada *desde el punto vacío*. No demuestra que no haya otro mínimo lejos.
- En S0 y S5 la búsqueda se cortó en 400 ramas.
- No he seguido los Higgs más allá de φ² = 0,43.
- En 9:20 he dejado fuera las mezclas entre dos escalares distintos de la división. Solo pueden bajar más la energía.
- En 9:20 no he calculado las fuerzas ni qué pares de más reciben masa.

## 8. Registro propuesto

- **R18451** (`numerical`): The steepest D = F = 0 direction of 11:0 is a coloured triple of mean mass squared -0.040 that breaks SU(3).
- **R18452** (`symbolic`): A set of fields with total charge zero and negative sum of masses squared has a negative member for every D term.
- **R18453** (`symbolic`): One-loop sum rule: on a neutral set the mean of 48 pi^2 m^2 / g^2 is 2 (C + P - F) plus the division part.
- **R18454** (`numerical`): With the five neutral fields half of the light (6,1,1) of 11:0 has no partner at any order.
- **R18455** (`numerical`): The five leave no discrete rule of order two or three and no mass for d or L at first order.
- **R18456** (`numerical`): In 18 of 21 strings the first direction to fall carries electric, weak or colour charge.
- **R18457** (`numerical`): In 9:20 all seven coloured scalar multiplets have positive one-loop mass and one of three Higgs is negative.
- **R18458** (`numerical`): In 9:20 no scalar of the division carries our charges, and the scalars have no net families.
- **R18459** (`numerical`): In 9:20 the negative Higgs gives mass to one up-type quark at first order.

## 9. Siguiente paso exacto

Seguir 9:20, en este orden:

1. *Cómo se rompe la fuerza de la derecha.* Sus dos campos pesan +0,022 y +0,037. Buscar el neutro cuyo choque K con ellos sea más negativo: los escalares de la división llegan a −1,24 con campos de color. Ver si baja el (4,1,2) antes que el (4,2,1).
2. *Las fuerzas:* qué pares d y L quedan ligeros con los seis neutros encendidos.
3. Pasar la condición 1 del apartado 5 a build-quiet, como filtro de segundos por cuerda.
