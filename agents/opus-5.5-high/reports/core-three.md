**Decisión en 4D que cambia: el giro básico de la línea es (0, 1, 1, 2)/6 de una pieza. El 3 solo no basta: deja D = 6. El 2 solo tampoco. El color y la fuerza débil, juntos dentro de un E8, bajan a D = 4 sin usar la diferencia entre materia y antimateria.**

*Corrección del 29-12-2026, integración 61 (`core-anyleft`, R11083):* quien baja a D = 4 es el elemento exp(2πiY), puesto en los dos E8. Con otro elemento el color y la fuerza débil caben separados en D = 6.

# core-three: ¿por qué un giro de tercios?

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11020 a R11031, solo propuestas. Rama `opus-5.5-high/core-three`. Un autor, sin revisar, a nivel árbol. Programa: [core_three.py](../scripts/core_three.py), unos doce segundos; salida en [core_three.txt](../data/core_three.txt). El puente del orden seis en espinores, R2451 y R2454 son de Astra y se citan como suyos.

## 1. En una página

**Resultado.** Los tres pasos se pueden escribir con una sola cuenta, y en ella (1 + 2) y (1 + 3) significan lo mismo: maneras de cerrar la cuerda sobre sí misma. Aparte, hay una deducción nueva de D = 4 que parte de las fuerzas. Ninguna de las dos explica todavía por qué el elemento de esas fuerzas es el giro de la cuerda: eso se impone.

**La cuenta.** Una cuerda que da una vuelta en el tiempo dibuja un toro, un tubo cerrado. Tiene dos sentidos, espacio y tiempo. En cada uno los campos pueden volver iguales o cambiados por la operación. Cada combinación es una *manera de cerrar*.

1. **Sin operación** hay 1 manera. Quedan 24 ÷ 1 = 24 direcciones. D = 26.
2. **Se añade una operación de orden 2,** el signo de los compañeros. Hay 1 manera con cambio solo en el tiempo y 2 con cambio en el espacio: 1 + 2. Quedan 24 ÷ (1 + 2) = 8. D = 10.
3. **Se añade una de orden 3,** el giro de un tercio. Hay 1 manera con cambio solo en el tiempo y 3 con cambio en el espacio: 1 + 3. Quedan 24 ÷ [(1 + 2) × (1 + 3)] = 2. D = 4.

La condición es la misma en los tres pasos: **la única energía negativa es la de la cuerda sin girar, y sumada vale 1. Todo sector girado empieza justo en cero.** La regla general, sin esa condición, es

    direcciones quietas = 24 × (energía negativa total) ÷ (número de maneras)

**La deducción desde las fuerzas, por pasos.**

1. Separar el color y la fuerza débil dentro de un E8 pide como mínimo el elemento exp(2πiY), de orden 2 × 3 (`core-split`).
2. Si una parte de ese elemento actúa solo a la izquierda, se deshace: vuelve el E8 × E8 entero. El 2 y el 3 tienen que actuar también a la derecha.
3. Si el 2 actúa a la derecha solo como signo, aparece un taquión, una masa² negativa.
4. Entonces el giro derecho tiene orden múltiplo de seis. Con 8 direcciones quietas no hay giro. Con 6 no existe la red de momentos. Con 4, o no existe la red o hay taquión.
5. Quedan 2 como mucho: **D = 4**, si ha de haber espacio.

**Con un solo primo, D = 6 sí cabe.** He calculado las dos cuerdas. Solo con el 3: 432 campos de materia y 188 de fuerza. Solo con el 2: 544 y 300. En ambas la resta es 244, justo lo que exige la gravedad en seis dimensiones. Por eso el 4 necesita **los dos primos a la vez**.

*Corrección del 29-12-2026, integración 61 (`core-anyleft`, R11083):* solo si el elemento es exp(2πiY). Con orden 3 y otra izquierda las dos fuerzas se separan, en D = 6 y en D = 4.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha | IMPUESTO | – |
| La operación es exp(2πiY) en los dos E8, sin nada más a la izquierda, y las fuerzas son las que deja | **IMPUESTO, lo más débil** | – |
| Sin taquiones | IMPUESTO | – |
| Al menos un plano de espacio | observado | – |
| D = 4 | **DEDUCIDO** de lo anterior | *simbólico, y numérico para los taquiones* |
| Supersimetría; materia distinta de la antimateria; elegir los dos primos | **ya no se imponen en esta cadena** | – |
| La parte de orden 3 gira los tres planos | IMPUESTO; la otra opción es (0, 1, 2, 3)/6 | – |
| Entonces el giro es (0, 1, 1, 2)/6 y conserva supersimetría | DEDUCIDO | *simbólico y numérico* |
| Cuenta de maneras: 8 con el 2; 2 con el 2 y los tercios | DEDUCIDO de «nada girado por debajo de cero» | *simbólico* |

**Lo primero que falla.** La cadena propuesta en el encargo, «orden 3 a la izquierda, tercios a la derecha, una quieta por cada tres», se rompe en el segundo eslabón. El 3 del color admite también el giro (0, 0, 1, 1)/3, con D = 6. Y en la cuenta de maneras, el giro (0, 1, 1, 2)/4 da el mismo 2 sin ningún 3.

## 2. Los pasos 2 y 3 con las mismas palabras

**De dónde sale la regla.** Se multiplican las contribuciones de todas las maneras de cerrar. El producto no cambia al redibujar el toro, salvo un factor que depende de las direcciones quietas n. Un producto así, sin ceros, tiene fijada su primera potencia: n × (maneras) ÷ 24. Esa potencia es la energía negativa total. *Simbólico, y comprobado sumando energía a energía.*

| Cuerda | Maneras | Energía negativa | Quietas |
|---|---|---|---|
| 24 bosones | 1 | 1 | 24 |
| Con compañeros | 3 | 1 | 8 |
| Compañeros y (0, 1, 1, 1)/3 | 3 × 4 = 12 | 1 | **2** |
| Compañeros y (0, 0, 1, 1)/3 | 12 | 1 + 1 | 4 |
| Compañeros y (0, 1, 1, 2)/6 | 3 × 12 = 36 | 1 + 2 | 2 |
| **Compañeros y (0, 1, 1, 2)/4** | 18 − 6 = 12 | 1 | **2** |
| Compañeros y (0, 0, 1, 1)/2 | 9 − 3 = 6 | 1 | 4 |
| Bosones en ciclos 1, 2, 3 y 6 | 12 | 4 | 8 |

- Las maneras restadas valen cero: un compañero de un plano de media vuelta queda sin cambio en los dos sentidos.
- La última fila explica una duda vieja. Los ciclos de Astra dejan 8 movimientos y no 2 porque su energía negativa total es 4, no 1.
- **La analogía del paso 2 es real, con un matiz.** En el paso 2 la operación es un signo y no gira direcciones. En el 3 sí gira. Lo común es la cuenta de maneras.
- La regla es una identidad. No elige D. Elige la condición «energía negativa total 1».

**La misma cuenta solo con bosones.** Tomo 24 bosones y una operación cuyos sectores girados empiezan todos en cero.

1. Orden 2: 1 quieta por cada 2 de media vuelta. 8 + 16 = 24.
2. Orden 2 × 3: dentro de cada grupo de 8, 1 quieta por cada 3 giradas. 2 + 6 = 8.
3. Juntas: 2 quietas, 4 de media vuelta, 6 de un tercio, 12 de un sexto. **Es la única solución.** Son 2 × (1 + 2) × (1 + 3).

Existe: tres bloques E8 con el mismo giro (0, 1, 1, 1)/3 en cada uno y un signo menos en dos de ellos. El paso 2 deja quieto un bloque de los tres. El paso 3 deja quieto un plano de los cuatro. *Simbólico y comprobado con matrices.*

**Límite.** Esta versión no trae fermiones; reproduce el 8 y el 2, no el espín. Y el 2 no es exclusivo de 2 × 3: los órdenes 8 y 9 también dan 2. Si cada primo entra una vez, los órdenes posibles son 1, 2, 3, 5 y 2 × 3, y solo el último da 2.

## 3. Qué significa «vacío cero»

1. **Físicamente.** El estado más bajo de un sector girado ya tiene masa cero. Da un escalar sin gastar vibración, como el Higgs del top en M30.
2. **Dicho de otra forma.** Para giros con supersimetría el vacío es −1/2 más la mitad de la suma de ángulos. Vale cero cuando **los planos se reparten una vuelta entera**. Entre tres planos iguales toca 1/3 a cada uno. Entre dos, 1/2 (D = 6).
3. **Requisito más débil que lo da:** *ningún sector girado empieza por debajo de cero.* Con tercios fuerza un plano quieto como mucho. De los nueve giros de `core-left` lo cumplen dos: (0, 1, 1, 1)/3 y (0, 1, 1, 2)/4. También lo cumplen dos medias vueltas (Z2 × Z2).
4. **No es obligatorio.** Un vacío negativo que la proyección elimina no hace daño. M30 y M43 lo tienen en la potencia 1.
5. **Si solo se pide un escalar sin masa en un sector girado, D no queda fijado.** Con tercios vale D = 8, 6 o 4: paga 1/3, 1/6 o nada (R10928).

## 4. ¿Es el 3 del giro el de fuerzas, materia y antimateria?

**Sí en su origen, no en general como operación.**

- El 3 de las clases es el número de planos internos. Una operación que trata igual los tres planos y sus mezclas, y conserva supersimetría, solo puede ser el mismo giro z en los tres con z³ = 1. Son 0, 1/3 o 2/3 de vuelta. Su fase sobre un estado sin vibraciones es la carga común entre 3: **exactamente la clase**.
- Entonces, **dado D = 4 y tres planos tratados por igual, el tercio se deduce.** Va de D = 4 al 3, no al revés.

| Cuerda o giro | ¿Tres clases? | ¿La fase del giro es la clase? |
|---|---|---|
| (1, 1, 1)/3, el de M20 | sí | **sí** |
| (1, 1, 2)/6 | sí | no: la materia tiene dos fases |
| (1, 1, 2)/4 | sí | no: en un plano materia y antimateria tienen la misma fase |
| (1, 2, 3)/8 y (1, 3, 4)/8 | sí | no |
| Z2 × Z2 | sí | no: nunca las separa |
| M1, dos giros | sí; sus 272 campos guardados son todos de materia | no |
| **R9591, tres medias vueltas** | **no: dos clases** | – |

**Corrección al encargo.** R9591 no tiene las tres clases. No conserva supersimetría. La media vuelta da la misma fase a la clase de fuerzas que a la de materia, y las junta: 3 + 1 = 4. Le falta algo que la naturaleza tiene: sus quarks no pueden recibir masa (R9591).

**¿Qué les falta a Z4, Z8 y Z2 × Z2?** Nada que haya encontrado. Tienen materia de una mano, y hay ejemplos publicados con tres generaciones en Z8 y Z2 × Z2 (citados en `core-left`). Al revés: tratar igual los tres planos trae problemas. En M20 obliga a charm = top (R9540). El reparto dos y uno de (0, 1, 1, 2)/6 lo evita.

*Simbólico para los giros; M1, leído de sus campos guardados; M20 no lo he recalculado.*

## 5. Del color a D = 4, hipótesis por hipótesis

**H1.** Supercuerda a la derecha. **H2.** Un elemento actúa a la izquierda como exp(2πiY) en los dos E8 y nada más. **H3.** Las fuerzas son justo las que él deja: ninguna potencia actúa solo a la izquierda. **H4.** Sin taquiones a nivel árbol.

| Giro derecho | Qué pasa |
|---|---|
| Orden sin factor 3, o sin el 2 en nada | una potencia queda sola a la izquierda y devuelve 480 cargas (R10886) |
| Orden 3, y el 2 solo como signo | taquión de energía −1/2, doblete de las dos fuerzas SU(2). Calculado en D = 8, 6 y 4 |
| D = 8, un plano a 1/6 | la red de momentos no existe: det(1 − g) = 1 en rango 2 |
| D = 6, (1/6, 1/6) y (1/12, 5/12) | no existe: det = 1 en rango 4 (el primero, R10789) |
| D = 6, (1/3, 1/6), (1/4, 1/6), (1/4, 1/3) | no existe, por el rango y el pegado |
| D = 6, (1/2, 1/6) y (1/2, 1/3) | la red existe; **hay taquiones** con los dos signos de los espinores |
| **D = 4, (1/6, 1/6, 1/3)** | **existe, sin taquiones** |

- **Por qué hacen falta los dos primos.** Un plano girado 1/6 aporta un factor 1. Dos planos dan 1: los dos lados no podrían compartir nada, y una red así no existe con ese tamaño. Con el 3 solo el número es 9 y con el 2 solo es 16. Ahí sí caben redes.
- **Si las otras cuatro direcciones izquierdas giran,** sin desplazamiento añadido, el caso con supersimetría (1/6, 1/6) sigue sin salir: las energías de los dos lados no casan, o la red no existe. En D = 8 tampoco.
- **La hipótesis más débil es H2.** M20 y M21 tienen tres familias y otro elemento a la izquierda. Con H2 distinta existen también cuerdas de D = 6 con giros de orden seis (R180). El color observado no obliga a H2.
- El paso «espacio» es necesario: con cero planos quietos D sería 2.

### El 2 que se une al 3

Responde a la pregunta de Astra. Ella parte de que la parte de orden 3 gira los tres planos y supone orden seis **exacto en vectores y en espinores**. De ahí saca (1, 1, 2). **El segundo requisito sobra si la izquierda no gira:** lo hace la red.

| Giro en sextos | Orden en espinores | det(1 − g) | ¿Red? |
|---|---|---|---|
| (1, 1, 1) | 12 | 1 | no |
| **(1, 1, 2)** | **6** | **3** | **sí, E6** |
| (1, 2, 2) | 12 | 9 | no |
| (2, 2, 2) | 3 | 27 | sí, pero el 2 no actúa en vectores |

La última fila es la de «el 2 solo como signo»: con exp(2πiY) da taquión, y sin signo devuelve cargas (228 en lugar de 148). Queda (1, 1, 2), con dos signos posibles de los espinores. El que rompe la supersimetría tiene 36 + 36 taquiones; el otro, ninguno. **Con ese elemento, la supersimetría del giro sale de pedir que no haya taquiones.** Con otros elementos no: M27 no la tiene.

## 6. La ley en cinco pasos

| Paso | Impuesto | Deducido | Contraejemplo |
|---|---|---|---|
| 1. 24 vibraciones, 1 manera de cerrar | cuerda cerrada | D = 26 | – |
| 2. El electrón pide un signo de orden 2: 1 + 2 maneras | espín 1/2 desde compañeros | 24 ÷ 3 = 8, D = 10 | – |
| 3. El quark no cabe en ese lado | – | la izquierda sigue con 24 | – |
| 4. Color y fuerza débil separados: exp(2πiY), el 2 y el 3 actúan en los dos lados | H2, H3, sin taquiones | D = 4 | con un solo primo, D = 6; con otra izquierda, M20 y R180. *Corregido el 29-12-2026 (R11083): el paso 4 se apoya en que la fuerza débil distingue quark y antiquark a igual mano, con cualquier izquierda* |
| 5. La parte de orden 3 gira los tres planos: 1 + 3 maneras | que ningún sector de esa parte empiece bajo cero | 24 ÷ (3 × 4) = 2, y el giro (0, 1, 1, 2)/6 con sus cuatro energías | (0, 1, 2, 3)/6 cumple el paso 4 y no el 5 |

**¿Qué 2 es cuál?** El del paso 2 da los compañeros. El del paso 4 es el de la fuerza débil, y es otro. En el giro completo están los dos y el 3.

**Respuesta a la decisión.** La cuenta 1 + 3 se lee en la parte de tercios. Pero lo que obliga a D = 4 es el 2 × 3 junto. Por eso el giro básico es (0, 1, 1, 2)/6 de una pieza, y los tercios son su cuadrado.

## 7. Correcciones y límites

- **Matiza a core-top.** «Vacío cero» no es exclusivo de los tercios: con (0, 1, 1, 2)/4 la energía total y el número de maneras son los mismos. Su lectura «una dirección girada devuelve un tercio» sí es propia del 3.
- **Mejora a core-split y core-complete.** La exclusión de D = 6 ya no impone los dos primos ni la supersimetría; los sustituye por exp(2πiY) y ausencia de taquiones.
- La cadena es para un elemento que actúa a la izquierda como desplazamiento. Otras operaciones añadidas no ayudan a D = 6 mientras ese elemento exista tal cual, pero una que elimine los taquiones no está mirada.
- En la fila del signo solo he calculado una red derecha en cada dimensión. Que el taquión salga siempre es un argumento a mano: es neutro bajo SU(6) y SU(3), y no lleva momento derecho.
- No he enumerado los giros de D = 4 sin supersimetría.
- Las cuerdas de D = 6 son controles, no candidatas.
- La cuenta de maneras fija las direcciones quietas a la derecha. Que sean grandes no se deduce (R10863).
- La energía total 1 es una condición. No conozco una ley que la exija.
- Ejecutado: `core_three.py` con sus ocho opciones y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11020 | Still directions = 24 x (negative vacuum energy summed over the ways to close the torus) / (number of ways that do not vanish); one operation of prime order p = 2 or 3 multiplies the ways by 1 + p | symbolic, checked energy by energy on eleven cases |
| R11021 | If only the unturned sector is below zero, with total 1, the three steps read 24/1, 24/(1 + 2), 24/[(1 + 2)(1 + 3)]; the turn (0,1,1,2)/4 gives the same 2 without the prime 3 | symbolic |
| R11022 | 24 bosons and an operation of order 2 x 3 with integer rational turn whose turned sectors all start at zero: 2, 4, 6, 12 directions turned by order 1, 2, 3, 6, uniquely; realised on three E8 by thirds in each and a sign on two; orders 8 and 9 also leave two still | symbolic |
| R11023 | Among the nine supersymmetric lattice turns only (1,1,1)/3 and (1,1,2)/4 have no turned sector below zero | symbolic |
| R11024 | The turn of thirds in three planes is the only non-trivial supersymmetric turn, up to inverse, that commutes with every mixing of the planes; on states without oscillators its phase is the class forces / matter / antimatter | symbolic |
| R11025 | The string of R9591 (half turn of three planes) has two classes, not three: forces and matter share the phase | symbolic |
| R11026 | With exp(2 pi i Y) in both E8 and nothing else on the left, no power acting on the left only and no tachyon, D = 10, 8 and 6 are excluded and D = 4 is allowed, without supersymmetry or C violation as inputs | symbolic, with numerical tachyon counts |
| R11027 | One prime alone allows D = 6: exp(4 pi i Y) with (0,0,1,1)/3 has H = 432, V = 188; exp(6 pi i Y) with (0,0,1,1)/2 has H = 544, V = 300; both satisfy H - V = 244 | numerical |
| R11028 | With exp(2 pi i Y) in both E8 the D = 6 turns (1/2,1/6) and (1/2,1/3), the only ones of order six that have a lattice, have tachyons for both spinor signs | numerical |
| R11029 | Without left turn and with thirds as its square, a right turn of vector order six must be (1,1,2)/6: (1,1,1) and (1,2,2) have no lattice, so order six on spinors (Astra) is not an extra hypothesis there | symbolic |
| R11030 | With exp(2 pi i Y) in both E8, thirds on the right and the 2 only as the sign of the spinors leave a tachyon of energy -1/2 in the doublets of the two SU(2) | numerical in D = 4, 6, 8 |
| R11031 | With exp(2 pi i Y) in both E8 and the turn (1,1,2)/6, the spinor sign that breaks supersymmetry gives 72 tachyons and the other none | numerical |

R11032 a R11039 quedan libres.

**Siguiente paso.** Atacar H2. Pregunta concreta: tomar el elemento más general que deja color y fuerza débil separados, con tres familias, y ver si alguno admite D = 6 sin taquiones. Si M20 y sus parientes, llevados a D = 6 con el mismo lado izquierdo, tienen siempre un fallo, la cadena dejaría de depender de exp(2πiY). Basta empezar por el elemento izquierdo de M20.

## Nota al integrar (29 de diciembre, integración 61)

- **`core-one` (R11053, R11054):** «solo la cuerda sin girar está bajo cero, total 1» es una frase sobre la manera de escribir la cuerda. La misma cuerda da total 3, 2 o 12. El cociente, 2, no cambia porque la cuenta es una identidad.
- La condición da un techo, no una igualdad (R11040). Pedida a los dos lados, (0, 1, 1, 2)/4 desaparece (R11041).
- La pregunta final de este informe tiene respuesta: el elemento izquierdo de M20 sí admite D = 6 sin taquiones (R11080).

## Nota al integrar (29 de diciembre, integración 65)

**Corrección (`core-right`, R11522).** El total derecho 1 + 2 = 3 con 36 maneras cuenta compañeros libres con sus signos por separado. Con los estados que la supercuerda conserva, el total de un giro con supersimetría es 0. El cociente no cambia.
