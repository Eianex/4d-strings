> **Nota del 31 de diciembre de 2026, integración 104.** Registrado como R16992 a R17005. R16996 entra como heurístico: que el espacio siga plano en cada lazo va por teoremas aplicados a mano. La lectura de F3 queda abierta. *Es un ejemplo, nunca una candidata.*

**LA LEY PUEDE QUITAR «A ORDEN MÁS BAJO» DE UNA FRASE, LA DEL ESPACIO PLANO, SI ACEPTA QUE EL COLOR SEA PARTE DE UN SU(5) ANTES DE ROMPERSE LA DÉBIL.** Una cuerda con supersimetría, exacta por programa, cumple F1, F2 y F3 y tiene espacio plano a todo orden de la serie. *El espectro, las masas y las reglas van por programa. Que lo plano aguante los lazos va por teoremas publicados, aplicados a mano a esta cuerda.* **Si la lista exige un color SU(3) también antes, esta cuerda no sirve y la ley se queda como estaba.** *Es un ejemplo de que la lista se puede cumplir. No es candidata a nuestro mundo.*

- **Eslabón de la ley:** que su lista no esté vacía. **Decisión en 4D que cambia:** si la frase «la lista no está vacía» lleva o no las palabras «a orden más bajo».
- **Impuesto:** la lista de core-final @ 12efabba, palabra por palabra; supersimetría sin romper; una cuerda y seis valores, elegidos por mí.
- **Deducido:** qué frase se lee a qué orden; las siete comprobaciones de esa cuerda; qué lectura de F3 la admite.
- **Seguir o cerrar:** *cerrado por mi lado.* Queda una decisión de lectura, para el coordinador y Astra, y un lector de fuera.

**Un fallo que hay que contar.** Escribí qué era fallar y lo subí antes de ejecutar (593bf5ec). En la primera pasada completa, las seis pruebas de la cuerda y la de las reglas salieron bien, pero **falló el control**. La causa era mía: la tabla II del artículo da la lista sin girar *con la mano ya cambiada*, lo dice en su pie, y yo la comparé sin cambiarla. Corregido eso, coinciden las cuatro tablas. Las tres giradas, solas, ya fijan los nombres de una única manera, y con ellos la cuarta encaja. *Quien aplique la regla «cualquier fallo cierra» a la letra debe saberlo.*

# core-exists5: ¿hay un mundo que cumpla la lista más allá del orden más bajo?

## Media página para el propietario

**Paso 1. El problema.** Nuestro ejemplo, M50-26, no tiene supersimetría. En la primera corrección su vacío tiene energía, y el espacio deja de estar quieto.

**Paso 2. Por qué ayuda la supersimetría.** Con ella, cada partícula trae una compañera que cancela su energía. Hay un teorema de 1986: *si el espacio está quieto en la primera cuenta, las correcciones no lo mueven.* Hay una sola excepción, un empujón de una carga especial, que aparece en la primera corrección.

**Paso 3. ¿Se puede romper la fuerza débil sin romper la supersimetría?** Sí. Basta encender dos Higgs con el mismo valor. *No hay contradicción en las palabras.*

**Paso 4. Lo que tenemos guardado.** Varias cuerdas nuestras están quietas a todo orden. Pero lo que las mantiene quietas es una simetría, y esa misma simetría prohíbe masas a algunos quarks. *Las que dan masa a todos los quarks se mueven unos órdenes después.* Es siempre el mismo tira y afloja.

**Paso 5. La salida.** Hay valores que se encienden sin tocar ninguna ecuación, porque solo cambian cómo se enrollan las fuerzas en el espacio de dentro. Con dos grupos de tres valores así, en una cuerda sencilla de giros de un tercio, pesan todos los quarks. *Comprobado por programa.*

**Paso 6. Su precio.** En esa cuerda, antes de romperse la débil, el color forma parte de una fuerza mayor, un SU(5). Después queda SU(3), como en nuestro mundo. *Si la lista lo permite depende de cómo se lea una palabra (sección 5). No es nuestro mundo.*

---

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. Núcleo 319. IDs R16992 a R16998, propuestas. R16999 a R17005 en la segunda pasada. Un autor, mismo modelo que la ley, sin lector. Programa: [core_exists5.py](../scripts/core_exists5.py), seis segundos, cuentas exactas; salida: [core_exists5.txt](../data/core_exists5.txt). No reclamo novedad.*

**Notación.** W = superpotencial, la función de la que salen las masas y los acoplos; F = 0 y D = 0, las dos condiciones de equilibrio. FI = el empujón de un lazo sobre una carga U(1) cuya suma no es cero. «A todo orden» = a cada orden de la serie en la fuerza, *no* fuera de la serie.

## 1. Qué frase se lee a qué orden (R16992)

| Frase | Orden al que se lee | Con supersimetría sin romper |
|---|---|---|
| 1, 2, (T), 4, 5, (R), 7, (P), 8, 9, 11, (W₀), (S′), 12, (J), (O), familia finita | más bajo | igual que en M50-26 |
| **3**, espacio plano | más bajo | *se puede pedir a todo orden* |
| 13 y (U) | un lazo | un lazo; las cuentas cierran, a veces pagando el campo de dos índices |
| (A0), primera mitad | más bajo | igual |
| (A0), segunda mitad | un lazo | sin comprobar; D = 4 no la usa |
| F1, F2, F3, las cargas | más bajo, sobre lo que no tiene masa | igual |

**Ninguna frase de la lista se lee hoy a todo orden.** Lo único que se gana con la supersimetría es la fila 3.

**La fila 3, orden a orden.**

1. *Primera cuenta.* Hace falta F = 0 y D = 0, exactos en los valores encendidos.
2. *Un lazo.* La energía se cancela. W no cambia: [Dine y Seiberg](https://doi.org/10.1103/PhysRevLett.57.2625). Queda el término FI ([Dine, Seiberg y Witten](https://doi.org/10.1016/0550-3213(87)90395-6)). Si la suma de cada U(1) es cero, no hay empujón.
3. *Dos lazos.* Si el empujón no se compensa, el dilatón tira ([Dine, Ichinose y Seiberg](https://doi.org/10.1016/0550-3213(87)90072-1)).
4. *Si se compensa* moviendo un poco los valores, con F = 0, la supersimetría vuelve. [Sen, 1508.02481](https://arxiv.org/abs/1508.02481) lo trata con la teoría de campos de cuerdas. Supersimetría sin romper hasta un orden implica que nada tira en el siguiente. *Lo comprueba en una clase de ejemplos.*

**En una línea:** *F = 0 exacta en la primera cuenta, y D = 0 contando el término FI.* Eso es todo.

**Lo que no dice.** Nada fuera de la serie: un grupo oculto fuerte puede mover el vacío. La serie quizá no converge. Y la fuerza queda libre.

## 2. F1 a F3 en un punto supersimétrico (R16993)

1. **F1 y F2.** Se leen antes de romper la débil, sobre lo que no pesa. El compañero de un quark tiene giro 0, y el del gluon no siente la débil. *F2 no los excluye, si color y débil son fuerzas separadas.*
2. **F3, «después de romper la débil».** Un mundo con supersimetría exacta *sí* puede romperla. Con |H_u| = |H_d|, D = 0. F = 0 pide que W no tenga H_u·H_d, solo o con un campo neutro, o que esos términos se cancelen. Los quarks toman masa de Q·uᶜ·H_u y Q·dᶜ·H_d sin mover F, porque ellos están apagados.
3. **¿Otra contradicción en las palabras?** *No.* F2 se lee a energía alta y F3 a energía baja, igual que en core-exists4. El octeto compañero del gluon no estorba con el F3 nuevo.

*Es más que emparejar lo sobrante:* F3 pide masa a **todos** los tripletes, también a los quarks ligeros. Un vacío con la débil intacta no basta.

## 3. Las guardadas y las publicadas (R16994, R16995)

| Cuerda | ¿Plana a todo orden? | ¿Pesan todos los tripletes? | Falla |
|---|---|---|---|
| M1 | no: cae a diez campos (R13307). E0 a E3 sí (R7903) | en el primero, permitido; en E0 a E3 quedan dos parejas sin masa hasta 8 valores | las dos cosas no van juntas |
| M56 | el juego 10 sí, con coeficientes genéricos (R11965) | no: el top queda sin masa | F3 |
| M60 | no se sabe: hasta ocho campos | permitido en parte | fila 3 |
| M61 | no: el de 40 cae a cinco (R13362); el de 38, hasta seis | – | fila 3 |
| M62 | no: cae a siete (R13442) | permitido | fila 3 |
| SU(3)⁷ | **sí**, sin elegir ningún coeficiente (R7963) | no: top, seis parejas d, una Q y una u | F3 |
| T1 | **sí**, igual (R8052) | no: un solo up | F3 |
| T3, punto X | **sí**, con cúbicos calculados (R8073) | no: ningún down | F3 |
| Testigo E₆, R6019 | sí, *con coeficientes genéricos* | quarks de familia, permitido con varios Higgs; **los tripletes de más, no lo dice la nota** | la más cercana; Higgs encendidos sin comprobar |
| Hermano (1, 0) de S5c, R6179 | sí, *genérico* | no: un up y dos down | F3 |
| Publicada: Cleaver, Faraggi y Nanopoulos | **sí**, tres direcciones «flat to all finite order» | no: en ellas faltan masas de quarks ligeros | F3 |

- *De R13500:* 0 de 1636 casos de M1 son no degenerados hasta siete campos. *Es una regla suficiente, no necesaria:* E0 a E3 son planas por simetría.
- *La publicada:* [hep-ph/9811427](https://arxiv.org/abs/hep-ph/9811427) dice que su dirección es plana a todo orden de W. [hep-ph/9910230](https://arxiv.org/abs/hep-ph/9910230) da las matrices de masa: ceros válidos «to all finite orders», y masas de la primera familia que faltan. *Leídos los pasajes, no todo.*
- *No he recorrido la literatura.* Digo «no conozco», no «no existe».

**Qué falta, exacto.** Un punto con tres cosas a la vez: (a) F = 0 por una simetría o por rango; (b) D = 0 con el término FI; (c) un término de masa *distinto de cero* para cada triplete, también con los Higgs encendidos. Las guardadas tienen (a) y (b), o tienen (c).

## 4. La cuerda (R16996, R16997, R16999 a R17003)

*Los pasos son el argumento a mano de la primera pasada. La tabla del final dice qué ha comprobado el programa.*

**La cuerda.** E₈ × E₈ sobre un toro de tres planos, con giro (1, 1, −2)/3 y una línea de Wilson de orden 3 en el plano 1. Es una clase de libro. En el primer E₈ uso los nueve ejes de su SU(9); en el segundo, los ocho habituales.

- V = (0⁵, 1, 1, −1, −1)/3 y V′ = (1, 1, 1, 1, 2, 0, 0, 0)/3.
- A = (8, −1⁸)/9 y A′ = (0, 0, 0, 0, 0, 2, 0, 0)/3.

**Niveles.** 3(V² + V′² − 6/9) = 3(12/9 − 6/9) = 2; 3(A² + A′²) = 3 · 12/9 = 4; V·A = V′·A′ = 0. *Pares los dos primeros, como hace falta.*

**Paso 1. Fuerzas y materia sin girar.** Queda SU(5) × SU(2) × SU(2)′ y dos U(1), más lo oculto. En cada plano hay un (5; 2), un (5̄; 2′) y un (2, 2′). *El color va en el SU(5); la débil es el primer SU(2).*

**Paso 2. Sin color en los sectores girados.** Los puntos fijos son de dos tipos. Cuento raíces que quedan en cada uno: 92 dimensiones en el tipo V, que es SO(14) × U(1); 86 en V ± A, que es E₆ × SU(3).

| Punto | Primer E₈ | Segundo E₈ | Estados sin masa |
|---|---|---|---|
| V | SO(14) × U(1), coste 4/9 | SU(9), coste 8/9 | 4/9 + 8/9 = 4/3: singlete de SO(14) |
| V ± A | E₆ × SU(3), coste 2/3 | E₆ × SU(3), coste 2/3 | 2/3 + 2/3 = 4/3: (1, 3) |

El tope es 4/3, y ya está gastado. El SU(5) no cabe en ese SU(3), luego está en el E₆. **Ningún estado girado sin masa lleva color.** *Este paso es el que hace falta:* un triplete girado no podría tomar masa de los valores del paso 4.

**Paso 3. F2.** La débil siente (3, 2), tres veces, y ningún (3̄, 2). *Se cumple.* Los tripletes están equilibrados: 6 y 6.

**Paso 4. Encender.** Seis valores, todos del plano 1, en dos grupos de tres. Con e₁…e₉ los ejes, y color en 1, 2 y 3:

> a: e₆ − e₄, e₈ − e₆, e₄ − e₈  b: e₇ − e₅, e₉ − e₇, e₅ − e₉

Cada grupo suma cero. Los grupos son perpendiculares, y ninguna diferencia de dos cargas es una raíz. *Son líneas de Wilson continuas, como las de M50-26.* Con tamaños distintos, v ≠ w:

- la débil se rompe;
- las raíces que siguen sin masa son las perpendiculares a a y b: solo las seis del SU(3) de color. **Todos los tripletes pesan**, y el color es SU(3) exacto.

**Paso 5. F = 0 a todo orden.** Girar solo el plano 2 es una simetría de la cuerda, y girar solo el 3, otra. W cambia de fase con las dos. Los valores del plano 1 no cambian con ninguna.

1. Luego W = 0 sobre ellos.
2. Un campo X solo recibe empujón si cambia como W bajo *las dos*. Los campos sin girar cambian bajo una, o bajo las dos con fases opuestas (los que inclinan un plano sobre otro). Uno girado no puede aparecer solo.
3. **No hay ninguno. F = 0 exacta, con cualquier coeficiente y para cualquier valor.** *Es el caso B de core-generic.*

**Paso 6. El término FI.** En los puntos V ± A no hay ninguna U(1) local, así que no aportan. En el punto V hay una sola, en la dirección de V. Esa dirección está dentro del plano de a y del de b. Las tres cargas de cada grupo cubren su plano entero con pesos positivos. *Luego basta mover un poco los seis tamaños para que D = 0,* sea cual sea el signo. F no se entera, por el paso 5.

**Con la sección 1, el espacio queda plano a todo orden de la serie.**

**Lo que dice el programa.** Solo esta cuerda y estos seis valores.

| Prueba | Resultado |
|---|---|
| **Control:** [hep-th/0301177](https://arxiv.org/abs/hep-th/0301177), misma clase, una línea de Wilson | fuerzas E₈ × SU(3)⁴ y las cuatro tablas, con copias y manos *(tras corregir mi comparación)* |
| **1.** Niveles | 3(X² − 2/3) = 2, 6 y 6 en los tres tipos de punto; 3A² = 4; 3V·A = 0. *Pares los cuatro primeros* |
| **2.** Sumas de tres cargas, en los 16 ejes a la vez | cierran con un solo campo de dos índices, razón 1/12; la mano contraria no cierra |
| **2.** Suma de cargas de cada U(1) | 108 · V; cero en el segundo E₈ |
| **3.** Estados girados sin masa con color | **ninguno**, con los valores apagados ni encendidos; y hay los mismos, 9 por punto fijo |
| **4.** F2, con todos los fermiones sin masa, compañeros de las fuerzas incluidos | **3 dobletes de quarks, ningún espejo**; ningún otro color siente la débil |
| **5.** Masa de los tripletes | 6 y 6, más 2 y 2 compañeros de las fuerzas; determinantes v₂w₂, v₁w₁ y v₃w₃. *Todos pesan si ningún valor es cero* |
| **5.** Fuerzas que quedan en el primer E₈ | SU(3) y dos U(1); la débil, rota |
| **6.** D = 0 | se resuelve con los seis tamaños positivos para los dos signos del término FI; fuera de los ejes, cero |
| **7.** Productos permitidos en W | **ninguno**, con cualquier número de los seis, solos o con otro campo sin masa de cualquiera de los 16 tipos |

**Los seis campos que están encendidos.** Todos del plano 1, sin girar, con R = (1, 0, 0).

| Campo | Carga (nueve ejes) | V·p | A·p |
|---|---|---:|---:|
| v₁ | e₆ − e₄ | 1/3 | 0 |
| v₂ | e₈ − e₆ | −2/3 | 0 |
| v₃ | e₄ − e₈ | 1/3 | 0 |
| w₁ | e₇ − e₅ | 1/3 | 0 |
| w₂ | e₉ − e₇ | −2/3 | 0 |
| w₃ | e₅ − e₉ | 1/3 | 0 |

*La regla:* un producto entra en W solo si R suma 1, módulo 3, en los planos 2 y 3, y los giros suman cero. Los seis suman 0 en esos planos, sean cuantos sean. Haría falta un campo sin girar con 1 en los dos, y no lo hay. *He probado la regla con cuatro productos conocidos. No he usado la del plano 1: así pasan más productos, y tampoco entra ninguno.*

**Lo que el programa no comprueba.** (a) Los teoremas de la sección 1. (b) Que girar un solo plano sea simetría: es así porque he elegido el toro como producto de tres planos, y la línea de Wilson va solo en el primero. (c) Los campos pesados no se listan: al quitarlos, lo que queda respeta la misma simetría. (d) El tamaño del toro es genérico.

**El precio, y es general (R16997).** Sea p la carga, raíz de E₈ × E₈, de un triplete que pesa por un grupo a de tres. Los tres pesos p, p + a₁, … tienen fases de V que difieren en un tercio. *Uno de los tres no tiene fase:* es una fuerza con color. **En una cuerda supersimétrica de giros de un tercio, si el grupo de tres da masa a un quark sin girar, el color de antes es mayor que SU(3).** M50-26 lo evita: sin supersimetría, ese tercer estado puede ser solo un fermión y no traer fuerza. *Creo que son sus quarks sueltos; no lo he comprobado.*

**¿Lo permite la lista?** *A la letra, creo que sí.* F3 se lee después de romper la débil, y ahí el color es SU(3). Las cargas piden que SU(3) × SU(2) actúe sobre todo, y actúa. Pero core-exists4 apartó M50 porque «el color va en un SU(6)». **Hay que decidir si ese SU(5) de antes vale.** *Yo lo diría siempre al lado del ejemplo.*

## 5. ¿Admite la lista un color dentro de SU(5)? (R17004)

Palabra por palabra, con la frase de 12efabba. *(En a84e41ce los hechos no han cambiado.)*

| Palabras | ¿Se cumple? |
|---|---|
| F1, «quarks turn ±1/2» | sí, sin depender de la lectura |
| F2, «the weak force feels some quark» | sí: tres (3, 2). El (5, 2) se parte en (3, 2) y dos dobletes sin color |
| F2, «no antiquark flying and turning the same way, nor anything else with colour» | sí: ningún espejo. Las fuerzas de más del SU(5) llevan color, pero la débil no las siente |
| **F3, «colour is SU(3), unbroken»** | **depende**, abajo |
| F3, «gluons feel each other» | sí |
| F3, «weak is SU(2)» | sí: un SU(2) suelto, a los dos lados |
| F3, «after weak breaking, all matter… has its own mass» | sí |
| Las cargas, «unitary representations of SU(3) × SU(2) on the whole spectrum» | sí: SU(3) está dentro de SU(5) con la misma normalización, y actúa sobre todo |

**Lectura 1.** *Color es la parte SU(3) que queda sin romper.* La frase habla de después de romper la débil. Ahí las fuerzas con color sin masa son exactamente los ocho gluones. **Se cumple.**

**Lectura 2.** *La fuerza de color es SU(3) y nada más, también antes.* A alta energía aquí hay 24 fuerzas, no 8. Las 16 de más ganan masa a la vez que la W. **No se cumple.** Con esta lectura se apartó M50, «el color va en un SU(6)».

**Las palabras de hoy no eligen.** La frase dice «unbroken», que apunta a la 1; core-exists2 y core-exists3 usaron la 2. *Si se toma la 1, hay que volver a mirar aquella razón contra M50.* **Yo no elijo:** cambiaría la lista para que entre mi ejemplo.

**¿Le importa a la prueba?** *No he encontrado que sí.* El paso 1 de 4.3 solo cuenta tripletes, y 4.1 usa F2 y las cargas. Las dos se cumplen.

## 6. La tabla que se pedía (R16998)

«Mejor guardada» = SU(3)⁷, la que es plana sin elegir ningún número. 

| Frase | M50-26 | Mejor guardada | La de la sección 4 | Orden al que vale |
|---|---|---|---|---|
| 1, 4, 5, (R), 7, (P), 8, 9 | sí | *no mirado frase a frase* | como M50-26, por la misma construcción | más bajo |
| 2, (T), 11, (W₀), (S′), 12, (J), (O), familia finita | sí, parte a mano | *no mirado* | como M50-26 | más bajo |
| **3** | más bajo; a un lazo se espera que falle | **a todo orden** | **a todo orden** | *el que se indica* |
| 13, (U) | sí | sí: sin anomalías | **sí, por programa**: razón 1/12 | un lazo |
| (A0), segunda mitad | no comprobada | no comprobada | no comprobada | un lazo |
| Las cargas | sí | *no mirado* | sí | más bajo |
| F1 | sí | sí | sí | más bajo |
| F2 | sí | *no mirado* | sí, por programa | más bajo |
| **F3** | **sí** | **no:** quarks sin masa a todo orden | **sí con la lectura 1; no con la 2** | masas a orden más bajo |

## 7. Las frases para la ley

**Con la lectura 1:**

> *«La lista no está vacía. A orden más bajo la cumple M50-26, sin supersimetría. Con supersimetría la cumple otra cuerda, y en ella el espacio plano aguanta a todo orden de la serie: el espectro, por programa; los lazos, por teoremas publicados. Allí el color, antes de romperse la débil, es parte de un SU(5). Son ejemplos, no nuestro mundo. Las demás frases se leen a orden más bajo, y fuera de la serie no se sabe.»*

**Con la lectura 2:**

> *«La lista no está vacía, a orden más bajo, que es como se lee. Más allá no conocemos ninguna cuerda comprobada que tenga a la vez espacio plano, color SU(3) desde el principio y masa para todos los tripletes. Tampoco hay prueba de que no exista.»*

**No debe decir:** «no puede haberla»; ni «demostrado a todo orden», sin nombrar los teoremas; ni «candidata».

## 8. Límites

1. Un autor y un programa, sin lector. *El control es de la misma clase, pero no prueba los valores encendidos ni las reglas de W.*
2. De las fuentes: el resumen de las tres de Nuclear Physics y Physical Review; de 1508.02481, hep-ph/9811427 y hep-ph/9910230, el resumen y los pasajes que uso.
3. El teorema de Dine y Seiberg supone que la supersimetría no tiene anomalía. El de Sen está comprobado en SO(32) sobre espacios de Calabi-Yau; *que valga con seis valores encendidos es lo esperado, y él mismo lo llama fácil de generalizar.*
4. Las guardadas se han leído en sus informes y en el registro. No he repetido ninguna cuenta.
5. **Fuera de la serie**, los grupos ocultos fuertes pueden mover el vacío, y nada fija la fuerza ni los tamaños.
6. Las frases 2, (T), 11, 12, (J), (O) y la familia finita se toman de M50-26 por ser la misma construcción. *No se han rehecho aquí, ni la frase nueva de (J) en a84e41ce.*
7. Ejecutado: `core_exists5.py` y `ruff` sobre él. Ni pytest ni Lean.
8. No he mirado el tamaño de los valores que pide el término FI, ni las cargas eléctricas, ni lo oculto.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R16992 | No sentence of core-final 12efabba is read at all orders; with unbroken supersymmetry row 3 holds at every order of the series if F = 0 is exact at lowest order and D = 0 can be met with the one-loop Fayet-Iliopoulos term | literature, with the reading of the list by hand |
| R16993 | An exactly supersymmetric world can break the weak force along equal Higgs values, so F2 and F3 as worded in 12efabba do not exclude unbroken supersymmetry | symbolic, by hand |
| R16994 | Among the stored supersymmetric strings examined none is known to have both flat space at every order and a non-zero mass for every colour triplet; the all-orders points of SU(3)^7, T1 and T3 leave quarks massless | conclusion from R7963, R8052, R8073, R7903, R11965, R13307, R13362, R13442, R6019, R6179 |
| R16995 | The published free fermionic model with three directions flat to all finite orders leaves light quark masses missing in them | literature (hep-ph/9811427, hep-ph/9910230) |
| R16996 | An E8 x E8 string with a third turn and one Wilson line, SU(5) x SU(2) x SU(2) in the first E8: six values of plane 1 break the weak force, give every triplet a mass and keep F = 0 at every order, with D = 0 solvable for a Fayet-Iliopoulos term of either sign; flat space at every loop order by published theorems | spectrum, masses, D and selection rules symbolic (core_exists5.py); loops literature, applied by hand; unread |
| R16997 | In a supersymmetric E8 x E8 string with third turns, three values of zero total charge that give mass to an untwisted colour triplet imply a colour group larger than SU(3) when they are off | symbolic, by hand |
| R16998 | The law should keep "at lowest order" until R16996 is checked | superseded by R17005 |
| R16999 | Control: the program reproduces the forces and the four spectrum tables of hep-th/0301177 (third turn, one Wilson line), copies and hands included, after reading its Table II with the hand reversed as its caption says; the first comparison, without that, failed | symbolic, exact |
| R17000 | That string passes level matching at its three kinds of fixed point, and all cubic charge sums on the 16 axes close with one two-index field, ratio 1/12, with charge sum 108 V | symbolic, exact |
| R17001 | It has three quark doublets of one hand and no mirror with the values off, and no coloured massless state in the turned sectors with the values off or on | symbolic, exact |
| R17002 | With the six values on, every triplet mass block has determinant v2 w2, v1 w1 or v3 w3, and SU(3) x U(1)^2 is all that stays of the first E8 | symbolic, exact |
| R17003 | No product of the six fields, of any length, alone or with one more massless field, passes the rotation rules of planes 2 and 3 | symbolic; the rules are standard |
| R17004 | F3 of 12efabba accepts colour inside an SU(5) before weak breaking if "colour is SU(3), unbroken" is read of what stays unbroken, and rejects it if read of the whole colour force; the rejection of M50 used the second reading | by reading |
| R17005 | With the first reading the law may say that flat space holds at every order of the series in an example; with the second it keeps "at lowest order" | conclusion |

**Dependencias:** R16996 de R16992, R13500 y R16999 a R17003; R17005 de R16996 y R17004. Libres: R17006 y R17032 a R17036.

**Mapa:** ninguna cuerda guardada cambia de estado. Ley, tronco: *vivo*.

## 10. Siguiente paso, exacto

1. **Decidir la lectura de F3**, coordinador y Astra. Es una palabra, no una cuenta.
2. *Si es la 1:* un lector que no sea yo rehace la tabla de la sección 4, y core-final cambia su recuadro con la primera frase de la sección 7.
3. *Si es la 2:* se queda la segunda frase, y la línea se cierra. Por R16997, ningún grupo de tres valores que dé masa a un quark sin girar lo arregla en una cuerda supersimétrica de tercios.

**Pregunta para Astra:** «colour is SU(3), unbroken», ¿habla de la fuerza que queda, o de toda la fuerza de color, también antes?
