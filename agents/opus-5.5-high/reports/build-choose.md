# build-choose: una cuerda cuyo vacío propio guarde el color y la fuerza débil

> **Corrección del 1 de enero de 2027 (build-eleven).** La dirección de 11:0 que rompe sola la fuerza de la derecha es la más empinada *entre los campos neutros*. Contando también los que llevan color hay otra más empinada, −0,040 contra −0,028, y rompe el color. El apartado E, punto 4, tampoco vio el veto, porque dejaba fuera a los (4,1,2): *sí lo hay*. En S2 pasa lo ya dicho, con carga eléctrica.

1. **Qué se ha construido.** Dos pruebas rápidas para cuerdas sin supercompañeras. Una cuenta choques y da el signo de la masa de un lazo de cada escalar (88 % de aciertos). La otra mira si la energía clásica cae con los escalares de la división. Con ellas he ordenado las 21 cuerdas que ya teníamos.
2. **Qué cambia.** El taller pasa de 9:0 a **11:0**. Es la única que no cae por parejas y no rompe la carga eléctrica. Además, *su dirección más empinada rompe sola la fuerza de la derecha* y deja SU(3) × SU(2) × U(1). Pero no es aún nuestro mundo: dos grupos de tripletes de color y los Higgs siguen negativos.
3. **Nuevo:** la regla de contar, la prueba de direcciones planas, que S1 y S2 rompen la carga eléctrica, y la rotura propia de 11:0. **Comprobación:** las masas de 9:0 y 10:0, la energía de 11:0, y la regla de parejas de build-own.

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18342 a R18349 y R18450, solo propuestas. Un autor, sin lector. Datos: `data/build_choose.txt`. Código: `scripts/build_choose.py` y `scripts/build_loop20.py`.

## Para el propietario, por pasos

**Paso 1. La pregunta.** Una cuerda sin supercompañeras empuja a sus propios campos. Unos suben y otros bajan. Si baja un campo con color, el color se rompe y no hay protones. Quería saberlo *antes* de elegir nada.

**Paso 2. Contar en vez de integrar.** La masa de un campo sale de tres cuentas:

    48π² · masa² ÷ g²  =  choques con escalares  +  fuerzas que lo mueven  −  fermiones que une

- Los bosones empujan hacia arriba.
- Los fermiones empujan hacia abajo.
- No hay ningún número ajustado.

Acierta el signo en 310 de 353 grupos de campos. Decir siempre «sube» acierta 217. Con los campos de color acierta 68 de 74.

**Paso 3. Una caída más rápida.** La división crea escalares nuevos. Algunos chocan con los neutros con signo negativo, porque entre los dos se cruza un estado de la cuerda muy ligero. Entonces la energía clásica baja sin freno, a cuarto orden.

- Con una pareja sola: **pasan 3 de 21 cuerdas**, que son 11:0, S1 y S2.
- Con varios neutros a la vez: **no pasa ninguna de las 21**. Pero cada una cae a una distancia. 9:0 cae con φ² = 0,14. 11:0 aguanta hasta 0,43, la que más.

**Paso 4. Las tres que quedan.**

- *S1 y S2* son SU(5) volteadas. Sus escalares de carga eléctrica uno bajan mucho: −0,24 y −0,18. Romperían el electromagnetismo.
- *11:0* no tiene ese problema.

**Paso 5. Lo que hace 11:0 sola.** Dejo que siga su dirección más empinada, sin elegir campos. Se encienden cinco. Dos son justo los que rompen la fuerza de la derecha. De nuestras fuerzas quedan ocho raíces: seis del color y dos de la débil. *Es el grupo del Modelo Estándar, y lo elige la cuerda.* Los escalares de la división se quedan arriba, con +0,12.

**Paso 6. Lo que falla.**

- Un grupo de seis campos con color baja, −0,03, y los cinco encendidos no lo frenan.
- También bajan los compañeros de color de uno de los dos que rompen.
- Bajan los cuatro grupos de Higgs, y solo queremos uno.
- La energía del vacío es negativa, −0,025 M_s⁴.

**Paso 7. Qué decisión permite.** Trabajar en 11:0 en vez de en 9:0. También es la de mejores fuerzas de build-onesix. 19:5 y 19:6 no vuelven: ya habían caído por las fuerzas, y aquí caen también con parejas ocultas.

Mapa:

- 11:0 · **abierta, taller nuevo** · rompe sola la fuerza de la derecha; color negativo por curar
- 9:0, 10:0 y 8:0 · apartadas · caen con parejas de la división
- S1 y S2 · cerradas · rompen la carga eléctrica
- S0 · apartada · cuatro parejas que caen, y carga eléctrica negativa según la regla
- S3 a S12 · apartadas · parejas que caen
- 1:9, 7:6, 19:5 y 19:6 · apartadas · parejas que caen; las dos últimas ya estaban fuera por las fuerzas

## B. La regla de contar, aparte

    48π² · m²_i ÷ g² = S_i + (3 ÷ 2) · C_i − F_i

- **S_i:** suma sobre los escalares complejos del choque c_ij = p_i·p_j ÷ 2, más 1/2 si una fuerza los une, más 1 si comparten un producto de tres. Con escalares de la división, c_ij es la amplitud de cuatro escalares a momento cero.
- **C_i:** 2 más el número de raíces que mueven a i.
- **F_i:** 2 por cada pareja de fermiones que une i o su conjugado.

*Hipótesis:* todos los acoplamientos valen g; dominan los estados sin masa; no hay taquión. Con supercompañeras se reduce a la parte anómala (A2).

**El examen de A5.** Exacto quiere decir la integral de un lazo de build-loop20.

| cuerda | signos bien | siempre «sube» | coseno, todos | con color, bien | con color, siempre «sube» |
|---|---:|---:|---:|---:|---:|
| 9:0 | 91 de 99 | 60 | 0,957 | 17 de 19 | 13 |
| 10:0 | 73 de 85 | 51 | 0,948 | 13 de 15 | 10 |
| 11:0 | 71 de 79 | 50 | 0,947 | 17 de 18 | 8 |
| S2 | 75 de 90 | 56 | 0,961 | 21 de 22 | 19 |
| suma | 310 de 353 | 217 | | 68 de 74 | 50 |

`numerical`

- **Veredicto: pasa en signos y roza en el coseno.** El examen era sobre 9:0 y 10:0: signos 92 % y 86 %, más de 10 puntos sobre «siempre sube». El coseno pedido era 0,95: 9:0 lo pasa y 10:0 se queda en 0,948. *No lo doy por pasado entero.*
- 11:0 y S2 se calcularon después: son predicciones. En S2 los signos bajan al 83 %.
- La parte anómala sola acierta 70 de 99 y 52 de 85.
- **Error típico:** 0,013 a 0,018. Por debajo de eso la regla no decide. Las masas exactas son algo mayores que las de la regla (pendiente 1,07 a 1,26).
- **Un arreglo hecho durante el cálculo.** La amplitud entre dos escalares de la división que una fuerza une depende de cómo van los momentos a cero. Uso el valor de los términos D. Afecta a cuatro grupos de 9:0; los 95 corrientes no cambian.

## C. La caída clásica

**¿Es correcto el criterio de build-own?** Sí, a cuarto orden.

- *Dos maneras.* En la amplitud, uno de los dos campos va en la figura cero. He puesto ahí el neutro, y luego el de la división. Son sumas distintas. Salen iguales en todos los casos distintos que he visto en 9:0, unos cuarenta: la peor pareja, −1,2383 y −1,2383. `numerical`
- *El intercambio pesado está dentro.* La amplitud a momento cero los suma todos. En la peor pareja, el estado a 1/6 del primer nivel (masa² = 4 ÷ 6) pone −1,38 de los −1,24; el resto pone +0,14. Confirma la causa que build-own daba como heurística. `symbolic` la fórmula
- *Lo que no dice.* Es el cuarto orden. Con φ² del tamaño de la masa de ese estado, la fórmula deja de valer. «Sin límite» quiere decir «hasta donde vale la fórmula».

**El umbral depende del grupo.** La autoenergía del escalar de la división es q · v². La pareja cae si K < −√(2q). Para un (2;8), q = 1/4 y sale −0,71. Para un singlete con un 8, q = 1/2 y sale −1. Para un (5;8), q = 1/10 y sale −0,45. `symbolic`

**La prueba exigente.** En una dirección de neutros con D = F = 0 no hay muro. Basta con que la suma de K · u sea negativa: V = −k·s·v + q·v² baja siempre. No hay umbral. *Ninguna de las 21 la pasa.* Uso F = 0 solo con productos de tres. `numerical`

La distancia es s = masa de un lazo ÷ k. Es el valor de la suma de φ² donde el primer escalar de la división se enciende.

**Patrón.** En 11:0, S1 y S2 todos los escalares de la división salen del sector de orden dos (tres giros). En las otras 18 hay alguno del sector de un giro. *Es una señal para la cuerda siguiente, sin demostrar.* `numerical`, 21 de 21

## D. La tabla

Signos por la regla, sin masas exactas salvo en 9:0 y 10:0. «Negativos» cuenta grupos de campos. «Parejas» son las que caen: con nuestras cargas + ocultas.

| cuerda | parejas que caen | φ² de la primera caída | color negativo | débil sin color | carga eléctrica sola | los que rompen |
|---|---:|---:|---:|---:|---:|---:|
| **11:0** | **0 + 0** | **0,43** | 7 de 14 | 3 de 4 | – | **2 de 4** |
| S1 | 0 + 0 | 0,30 | 2 de 16 | – | 5 de 5 | 0 de 6 |
| S2 | 0 + 0 | 0,29 | 3 de 18 | – | 7 de 7 | 0 de 4 |
| S0 | 4 + 0 | 0,17 | 3 de 18 | – | 7 de 7 | 1 de 4 |
| 8:0 | 4 + 0 | 0,16 | 5 de 14 | 4 de 5 | – | 0 de 7 |
| 10:0 | 4 + 0 | 0,15 | 4 de 10 | 7 de 7 | – | 1 de 5 |
| 9:0 | 6 + 0 | 0,14 | 5 de 14 | 7 de 7 | – | 1 de 5 |
| S9 | 14 + 0 | 0,14 | 5 de 17 | – | 3 de 3 | 2 de 9 |
| S3 | 42 + 0 | 0,13 | 3 de 15 | – | 2 de 4 | 0 de 7 |
| S6 | 44 + 0 | 0,11 | 4 de 23 | – | 7 de 9 | 0 de 3 |
| S4 | 12 + 0 | 0,11 | 7 de 17 | – | 6 de 6 | 0 de 5 |
| S8 | 10 + 0 | 0,09 | 5 de 19 | – | 5 de 5 | 0 de 7 |
| S11 | 10 + 0 | 0,08 | 9 de 17 | – | 5 de 6 | 1 de 5 |
| S5 | 30 + 0 | 0,08 | 8 de 21 | – | 5 de 7 | 2 de 5 |
| S10 | 10 + 0 | 0,08 | 7 de 15 | – | 4 de 4 | 0 de 7 |
| S12 | 50 + 0 | 0,08 | 5 de 18 | – | 5 de 7 | 0 de 4 |
| S7 | 8 + 0 | 0,08 | 10 de 21 | – | 6 de 7 | 1 de 5 |
| 7:6 | 8 + 16 | 0,06 | 6 de 7 | 0 de 4 | – | no tiene |
| 19:5 | 0 + 56 | 0,03 | 3 de 7 | 5 de 9 | – | ver nota |
| 19:6 | 0 + 56 | ya en cero | 2 de 7 | 7 de 7 | – | ver nota |
| 1:9 | 20 + 32 | ya en cero | 1 de 4 | 1 de 3 | – | no tiene |

`numerical` las parejas; `heuristic` los signos

- En las volteadas, los Higgs van dentro de los grupos con color y débil.
- *Nota.* En 19:5 y 19:6 los que rompen son escalares de la división, y llevan la misma carga los dos. Por eso sus fuerzas ya fallaban por 3,28 o más (build-sister). No tienen familias escalares de sobra, y es su única ventaja.
- **Cuántas pasan:** parejas, 3 de 21. Direcciones planas, 0 de 21. Carga eléctrica entera, entre las 3, una: 11:0. Todo lo pedido en A6, ninguna.

## E. Masas exactas de las tres

He calculado 11:0 y S2 enteras, y de S1 solo los cinco campos de carga eléctrica y dos neutros.

| | 11:0 | S2 | S1 |
|---|---:|---:|---:|
| energía del vacío, en M_s⁴ | −0,0247 | +0,0171 | +0,0287 |
| escalar eléctrico más negativo | – | −0,178 (dos) | −0,237 (dos) |
| color más negativo | −0,032, un (6,1,1) | −0,054, un 5 | no calculado |
| los que rompen | −0,044 y −0,034 | +0,030 a +0,080 | no calculado |
| Higgs (1,2,2) | 4 de 4 negativos, −0,006 a −0,019 | – | – |
| escalares de la división | +0,121 | +0,105 | no calculado |

`numerical`. La energía de S1 y S2 incluye la cola por encima de τ₂ = 4, con su valor constante. Control: la función es invariante modular y la cola cuenta los estados sin masa, −208 en S2.

**S2.** Dos escalares con cargas eléctricas opuestas, −0,113 cada uno, forman una dirección con D = 0. Es la más empinada de la cuerda. Según la regla pasa algo parecido en 12 de las 13 volteadas: la dirección más empinada lleva carga eléctrica. La excepción es S9, y también tiene esos campos negativos.

**11:0, paso a paso.** La dirección con D = F = 0 de media más baja, entre los 129 neutros:

| campo | qué es | masa² exacta |
|---|---|---:|
| 148 | (4,1,2), rompe la derecha | −0,044 |
| 220 | (4,1,2), rompe la derecha | −0,034 |
| 222 | singlete | −0,075 |
| 319 | neutro con SU(2) oculta | +0,001 |
| 361 | neutro con SU(2) ocultas | +0,013 |

Pesos iguales, media −0,028. `numerical`

1. Quedan 66 raíces de 78. De las nuestras, 8: SU(3) × SU(2).
2. Los escalares de la división no reciben masa negativa: k = 0.
3. El término D que la propia dirección fija no cura el color. Sin masa clásica quedan negativos el (6,1,1), −0,022 y −0,027, y restos de los (4,1,2) hasta −0,065. Parte de esos restos se los comen las fuerzas rotas; no los he separado.
4. **No hay veto:** ninguna combinación de los campos con color sin pareja ni parte neutra suma carga cero. *Un término D podría curarlos; el de este primer paso no lo hace.*

`numerical` las masas; `heuristic` que la cuerda empiece por ahí

**Elegido:** la cuerda. **Sale:** los cinco campos y el grupo que queda. **No sale aún:** el tamaño, las U(1) de más, y la cura del color.

## F. Límites

- De 11:0 solo he seguido el primer paso. Los otros neutros negativos también se encenderán.
- La dirección que salva a 11:0 no es la que cae clásicamente: esa otra existe, con φ² de 0,43 a 0,48. 11:0 tendría como mucho un hoyo.
- F = 0 está comprobado solo con productos de tres.
- «Sin pareja» quiere decir sin producto de tres con un neutro. Un producto más largo puede darla.
- Las tres familias escalares de sobra siguen en 11:0, S1 y S2.
- En once grupos de campos la búsqueda de dirección se cortó en 400 ramas. Ahí la caída puede ser algo mayor; nunca menor.

## G. Registro propuesto

- **R18342** (`numerical`): Counting massless states gives the sign of the one-loop scalar masses in 310 of 353 multiplets of four strings.
- **R18343** (`numerical`): A state at 1/6 of the first level makes the coupling K = -1.24 between a neutral field and a scalar of the division.
- **R18344** (`symbolic`): Pair threshold K < -sqrt(2q) for a multiplet with self-energy q v^2.
- **R18345** (`numerical`): 3 of 21 strings (11:0, S1, S2) have no falling pair.
- **R18346** (`numerical`): All 21 strings have a flat direction of neutral fields along which a scalar of the division falls at fourth order.
- **R18347** (`numerical`): In S1 and S2 scalars of electric charge one have one-loop mass squared down to -0.24 and -0.18.
- **R18348** (`numerical`): The steepest flat direction of 11:0 breaks the right-handed force and leaves SU(3) x SU(2) x U(1).
- **R18349** (`numerical`): On that direction a (6,1,1) of 11:0 stays negative.
- **R18450** (`numerical`): Vacuum energies of S2 and S1: +0.0171 and +0.0287 M_s^4.

## H. Siguiente paso exacto

Seguir 11:0 hacia abajo como build-own hizo con 9:0. Primero, buscar el producto más corto que dé pareja al (6,1,1) con los cinco encendidos. Si existe a orden cuatro, su masa clásica gana a −0,03 con φ pequeño. Después, encender los neutros que sigan negativos y volver a mirar el color. *Si el (6,1,1) no tiene pareja a ningún orden, 11:0 se cierra.*

## A. A mano, antes del cálculo

Unidades: M_s = 1 y masas al cuadrado divididas por g².

### A1. De dónde sale la masa de un lazo

Un escalar i siente a cada partícula de la cuerda que da vueltas en un lazo. Cada estado sin masa fluctúa lo mismo:

    (1 ÷ 16π³) × (área del dominio de un lazo, π ÷ 3)  =  1 ÷ 48π²  =  0,0021

*Es el número que halló build-hold para el empujón anómalo.* Los bosones empujan hacia arriba y los fermiones hacia abajo. Propongo que la regla sea contar, sin ningún parámetro:

    48π² · m²_i = S_i + V_i − F_i

1. **S_i, los escalares.** Suma de c_ij sobre todos los escalares complejos j. c_ij es el choque de cuatro escalares: p_i · p_j ÷ 2, más 1/2 si una fuerza los une, más 1 si hay un producto de tres con los dos. Para los escalares de la división, el choque de build-phi4.
2. **V_i, las fuerzas.** (3 ÷ 2) · C_i, con C_i = 2 + número de raíces que mueven a i. Hay tres polarizaciones.
3. **F_i, los fermiones.** 2 por cada pareja de fermiones que el campo i une, compañeras de las fuerzas incluidas.

La parte p_i · Σp_j ÷ 2 de S_i es justo el empujón anómalo, con la suma sobre los *escalares*. Lo demás es nuevo.

### A2. Control con supercompañeras

Sea N el número de productos de tres que contienen a i.

    S = p·Σp ÷ 2 + C ÷ 2 + 2N
    V = 3C ÷ 2
    F = 2N + 2C
    total = p·Σp ÷ 2

*Queda solo la parte anómala, como debe ser.* `symbolic`

### A3. Qué dice del signo

- **El empujón de las fuerzas es siempre positivo:** S y V dan 2C. Cuanta más fuerza lleva un campo, más positivo. Un (4,2,1) tiene C = 2 + 6 + ... raíces.
- **Lo que lo hace negativo son los fermiones.** Sin supercompañeras, F_i cuenta *otros* fermiones, no los compañeros de los escalares. Un campo se vuelve negativo si une más parejas de fermiones que las que compensan sus fuerzas y sus productos.
- **El Higgs del top tiende a ser negativo,** porque une muchas parejas. *Sería bueno:* es lo que rompe la fuerza débil.
- Un campo con color es negativo si une muchas parejas (quark, leptón) o si su carga anómala va al revés.

### A4. Qué no puede ver

Los estados pesados y los que solo dan vueltas a medias. En la cuerda, la integral de un lazo no acaba en los estados sin masa. Por eso espero un resto. *No sé su tamaño.* Hipótesis de la regla: todos los acoplamientos valen g, los estados sin masa dominan, y no hay taquión.

### A5. Examen, fijado ahora

Sobre los 764 + 764 escalares de 9:0 y 10:0, contados por multipletes:

- **Pasa** si acierta el signo en más del 85 % de los multipletes *y* mejora en 10 puntos a decir siempre «positivo»; y si el coseno con las masas exactas pasa de 0,95, que ya daba la parte anómala sola.
- **Falla** si no mejora a la parte anómala sola.
- Cuento aparte los escalares con color, que son los que deciden.

### A6. Las exigencias, como cargas

1. Pueden ser negativos: los neutros, los que rompen la fuerza de la derecha y un Higgs.
2. Un campo con color o con fuerza débil que sea negativo necesita pareja, o sea un producto que lo junte con otro. **Si las cargas de un grupo de campos suman cero, ningún término D cambia la suma de sus masas.** Si esa suma es negativa y ninguno tiene pareja, alguno cae. *Es un veto sin elegir campos.*
3. Los escalares de la división, sin fuerza débil; o con k positivo en las direcciones que se encienden solas.

### A7. Orden de cálculo

La regla en los 8 contenidos de build-sister y las 13 volteadas: 21 cuerdas. La integral exacta, solo en dos o tres.

