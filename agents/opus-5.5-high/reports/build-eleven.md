# build-eleven: el mundo que 11:0 elige por sí sola

1. **Qué se ha construido.** El vacío que arranca la propia cuerda 11:0, sin elegir campos, y una cuenta de tres números que dice en cualquier cuerda sin supercompañeras qué se enciende primero.
2. **Qué cambia.** **11:0 se cierra como vacío propio.** Su dirección más empinada no es la de los cinco neutros: es un trío con color, uᶜ·dᶜ·D′ᶜ, que ningún término D puede curar. *El color se rompe antes que nada.* La cuenta pasa a ser condición de diseño para build-quiet.
3. **Nuevo:** el trío, el veto sobre su suma de masas, la cuenta C + P − F y la tabla de las 21 cuerdas. **Comprobación:** que con los cinco neutros queda el grupo del Modelo Estándar. **Corrige** build-choose, que solo miró campos neutros.

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18451 a R18456, solo propuestas. Un autor, sin lector. Datos: `data/build_eleven.txt`. Código: `scripts/build_eleven.py`.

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

**Paso 7. Qué decisión permite.** Ninguna de las 21 cuerdas que tenemos sirve como vacío propio de nuestro mundo. En 18 cae primero algo con carga eléctrica, débil o de color. Las otras tres, 10:0, 7:6 y 19:5, empiezan bien y ya estaban cerradas por otra cosa. La cuerda siguiente se puede pedir con una cuenta de enteros, antes de integrar nada.

Mapa:

- 11:0 · **cerrada como vacío propio** · enciende uᶜ·dᶜ·D′ᶜ y rompe el color; solo sirve como punto elegido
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

## 6. Límites

- Masas de un lazo del punto vacío; no las he recalculado con campos encendidos.
- F solo de orden tres en la bajada.
- El trío es la dirección más empinada *desde el punto vacío*. No demuestra que no haya otro mínimo lejos.
- En S0 y S5 la búsqueda se cortó en 400 ramas.
- No he seguido los Higgs más allá de φ² = 0,43.

## 7. Registro propuesto

- **R18451** (`numerical`): The steepest D = F = 0 direction of 11:0 is a coloured triple of mean mass squared -0.040 that breaks SU(3).
- **R18452** (`symbolic`): A set of fields with total charge zero and negative sum of masses squared has a negative member for every D term.
- **R18453** (`symbolic`): One-loop sum rule: on a neutral set the mean of 48 pi^2 m^2 / g^2 is 2 (C + P - F) plus the division part.
- **R18454** (`numerical`): With the five neutral fields half of the light (6,1,1) of 11:0 has no partner at any order.
- **R18455** (`numerical`): The five leave no discrete rule of order two or three and no mass for d or L at first order.
- **R18456** (`numerical`): In 18 of 21 strings the first direction to fall carries electric, weak or colour charge.

## 8. Siguiente paso exacto

Pasar la condición 1 a build-quiet como filtro: en cada cuerda sin escalares de la división, buscar con un programa lineal el grupo neutro con más exceso F − C − P. Son segundos por cuerda. Seguir solo con las que tengan ese máximo en campos neutros con un rompedor de la derecha dentro.
