- **Eslabón de la ley:** todos a la vez: 24 y 12, los topes 26 y 10, el 4 y el 1/6, con *una* lista de premisas. **Decisión en 4D que cambia:** la cadena que da D = 4 pierde una premisa («cada lado hace su cuenta por separado») y el 1/6 queda fuera de ella.
- **Impuesto:** cuatro frases sobre la cuerda (sección 1).
- **Deducido:** la cuenta por separado (P4), en todo lo que la cadena usa. *P3 no se deduce:* su mitad del giro es la premisa 3 dicha de otro modo; su mitad del empujón ya no la usa nadie.
- **Seguir o cerrar:** se cierra. Este texto sustituye a las listas de core-timelike2 y core-joints3; las pruebas siguen allí.

# core-law: la ley 26 → 10 → 4 en un solo texto

## Una página para el propietario

**La ley, en cuatro líneas.**

1. **24.** Una cuerda cerrada que lleva la gravedad solo admite dos clases de lado: uno con sitio para 24 y coste 1, u otro con sitio para 12 y coste 1/2. Una posición ocupa 1: 24 + 2 = **26**, como mucho. *Forzado, con las hipótesis de abajo.*
2. **8.** Hay partículas que giran 1/2, como el quark y el electrón. Piden el lado de 12. Allí cada posición trae pareja: 1 + 1/2 = 3/2. Caben 12 ÷ 3/2 = 8, y 8 + 2 = **10**, como mucho. *Forzado, una vez visto ese giro.*
3. **4.** La fuerza débil siente al quark zurdo y a ningún antiquark zurdo. Bajamos desde 10 y tachamos: los impares, que no tienen mano; el 10, el 6 y el 2, donde el antiquark tiene la misma mano; y el 8, donde las cargas no cuadran. Queda el **4**. *Lo pide un hecho medido.*
4. **1/6.** Es lo que paga la materia en una clase de cuerdas. *Elegido. Ningún hecho lo pide y el 4 no lo usa.*

**Las premisas, una sola lista.**

1. *La cuerda.* Es cerrada e interactúa poco, en un espacio plano, con la misma fuerza en todo lugar y momento. Lo pequeño va aparte. Las probabilidades son positivas.
2. *El contacto.* La gravedad, las fuerzas y los quarks son vibraciones suyas. Se tocan en puntos, y el camino no importa.
3. *La superficie.* Es la misma para todos los observadores, también en movimiento, y cada trozo puede girar.
4. *Las reglas.* Son locales, sencillas, con una sola energía. Valen para todas las cuerdas y sus cuentas cierran.

**¿Y tu fórmula, 2 + 24 ÷ [(1 + 2) × (1 + 3)] = 4?**

- *El 24 y el (1 + 2) quedan como deducción.* El lado de 12 es la mitad de 24, y cada dirección ocupa 1 + 1/2. Así 24 ÷ 2 ÷ (3/2) = 24 ÷ 3 = 8. **Ese 3 es tu 1 + 2.**
- *El (1 + 3) queda como descripción.* La suma es exacta y retrata algunas cuerdas con un 2 y un 3. Pero hay materia de una mano en D = 4 sin ningún 1/6.
- *Una señal de casualidad:* 24 × 1/6 = 4 acierta en 4 dimensiones. La misma cuenta en 6 da 24 × 1/4 = 6, y en 8 da 24 × 1/2 = 12.

**Lo que no dice.** No explica *por qué* vivimos en 4: ese hecho se midió aquí. Liga dos cosas: *cómo son nuestros quarks* y *cuántas dimensiones hay*.

**Qué la tumbaría.** Una cuerda que cumpla las cuatro frases y tenga otra clase de lado, o quarks como los nuestros en otra dimensión.

**Confianza.** *Demostrado a mano con hipótesis, por partes. Astra, otro modelo, ha leído algunas. Que P4 se deduce lo digo yo y no lo ha revisado nadie.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R14780 a R14788, solo propuestas. Programa: [core_law.py](../scripts/core_law.py), menos de un segundo; salida: [core_law.txt](../data/core_law.txt). *El programa lleva la cuenta de quién usa qué; no demuestra los lemas.* Sin cuerdas nuevas ni causas nuevas. No reclamo novedad.

**Textos que junta.** core-timelike2 (303b8547), core-joints3 (afba6127), core-noplanes (72a9da73), core-price (dc18d60a). También core-attack (045521f7) y core-review12 (84ccda3c), que cambian la redacción.

## 1. La lista

| | En palabras | Dicho exacto |
|---|---|---|
| **1a** | cerrada | fuerzas, quarks y gravedad son estados de la misma cuerda sin extremos |
| **1b** | interactúa poco | orden más bajo, también por dentro |
| **1c** | plano, uniforme, misma fuerza siempre | X libre, energía sin término ∂²X |
| **1d** | lo pequeño va aparte | teoría = X ⊗ resto; energías del resto separadas; un vacío |
| **1e** | probabilidades positivas | ningún estado físico de norma negativa; **y además** el resto tiene normas positivas al girar el tiempo a espacio |
| **2a** | la gravedad se toca en puntos | el gravitón a momento cero actúa como ∂Xᵘ en cada lado |
| **2b** | las fuerzas y los quarks también | todas las cuerdas son operadores locales de la teoría completa |
| **2c** | el camino no importa | sus correladores tienen un solo valor |
| **3** | la misma superficie para todos | giro propio S^{μν} local *en cada lado*, también en las componentes 0i; las proyecciones lo respetan |
| **4a** | reglas locales y sencillas | sin índices del espacio, pesos 1/2, 1, 3/2 o 2 |
| **4b** | una sola energía | una sola de peso 2 |
| **4c** | cierran *linealmente* | en sus productos salen reglas, derivadas y constantes |
| **4d** | las cuentas cierran | fantasmas habituales, Q² = 0; actúan sobre todas las cuerdas |

**Consistencia con un lazo.** Las sumas de cargas de las partículas sin masa cierran. Solo se usa en D = 8.

**Observado, todo en 4D.**

| | Hecho | Dónde trabaja |
|---|---|---|
| F1 | los quarks giran 1/2 | tope 10 y D = 8 |
| F2 | la débil siente a los quarks zurdos y a ningún antiquark zurdo | impares; 10, 6 y 2; y el 8 |
| F3 | la débil es SU(2), el color es SU(3); tantos quarks como antiquarks zurdos; color con mano, solo 3 y 3̄ | **solo el 8** |

F2 y F3 se miran sin romper la débil y sin parejas espejo.

**Qué parte de la 1 se puede aligerar.** Energías separadas, un vacío y «lo pequeño va aparte» se siguen, con hipótesis, de «poco», de que la fuerza se siente y de un interior completo (R13141, R13147, R13149, R13225). Que la fuerza no cambie con el *tiempo* se mide (R14762, propuesta). Las dejo escritas porque las pruebas las usan.

## 2. La pregunta central: ¿salen P3 y P4 del paso 1?

### 2.1 P3, «cada lado gira y se empuja punto a punto» (R14781)

| Mitad | Veredicto |
|---|---|
| Giro local, que actúa solo y sobrevive a las proyecciones | **no se deduce: es la premisa 3.** Son la misma cosa escrita en dos listas |
| Empujón: densidad local de peso 2 sobre las vibraciones físicas | **deducida** de 1 a 4 (R14606): S^{ij}∂Xʲ + ψⁱG′. *No es gratis:* la premisa 3 ya incluye las componentes 0i |

Además, **la cadena ya no usa el empujón.** Solo servía para obtener los dos lados (R14463), y eso lo da ahora R14720.

*¿Se puede sacar la premisa 3 de la 2?* En parte. En una superficie igual para todos, el gravitón blando pide todas las componentes de S (R14521, R14625). Es un argumento físico y no dice nada de las proyecciones. La dejo impuesta.

### 2.2 P4, «cada lado hace su cuenta por separado» (R14782)

**Sí se deduce, en todo lo que la cadena usa.** core-joints3 ya decía que saldría en la escritura covariante. Faltaba saber si el paso 1 obliga a esa escritura. Obliga:

1. *Espacio aparte* (1d) y *fantasmas habituales* (4d) dan teoría = fantasmas ⊗ X ⊗ resto.
2. El paso 1 da, en cada lado de 12, resto = ψ ⊗ interior, y G = ψ·J + G′ con G′ interior.
3. Con cierre lineal no hay más reglas, luego tampoco más fantasmas.
4. Por 2b, toda cuerda es un operador local de ese producto.

**No hace falta suponer un factor común.** Basta mirar el exponente de un operador alrededor de otro: el del producto es la suma de los de sus piezas, y tiene que ser entero (2c). Sea χ la pieza interior de un portador del lado de 12, de pesos 0 y 1/2. El portador es e^(−φ) χ × (índice al otro lado) × e^(ikX), y χ no depende de la otra coordenada.

| χ alrededor de | Aporta φ | Le queda a χ | Igual que ψ |
|---|---:|---|---|
| otro portador | −1 | entero | sí |
| una cuerda de espín 1/2 en ese lado | −1/2 | **medio** | sí |

e^(ikX) aporta lo mismo a los dos lados, y el índice del otro lado, un entero.

- **Lema 1.** Los productos χχ solo dan pesos enteros. Con peso 0 solo está el vacío. Luego χχ ~ δ/z: son fermiones libres del interior, y N/2 ≤ contenido interior. En D = 8, N/2 ≤ 3: **caben 6.**
- **Lema 2.** Alrededor de un quark χ cambia de signo. La función diagonal, la energía N/16 y la cota **N ≤ 2** siguen como en core-joints3, 3.2. *Sobran los operadores auxiliares e^φ y e^(2φ).*
- **Paridad.** Dar una vuelta entera solo a ψ deja igual G, X y los fantasmas, y cambia el signo de los espinores de ese lado. Es exacta. *Sobran Spin(4, C) y los bloques completos.*
- **No mezcla.** Los operadores interiores de g₁ dependen solo de una coordenada, y los de g₂ solo de la otra, también tras insertar G. Con un solo vacío el correlador se parte en dos factores. Uno contiene un único campo de peso positivo: es cero. Vale con cualquier elección de dónde se inserta G, y también en 24 + 12.

La cadena no usa P4 en ningún otro sitio. **P4 (b) para tres cuerdas cualesquiera sigue sin demostrar, y no hace falta.**

*¿Choca con el 22/21 de core-joints3?* No. Ese cociente dice que el factor común falla *después* de insertar G. Aquí los exponentes se leen antes, y tras insertar G solo uso que un factor es cero.

**El precio.** P4 no desaparece por magia: estaba repartida entre 1d, 2b, 4c y 4d. *Quien prefiera la lista vieja, con empujón local y sin reglas de superficie, tiene que volver a imponerla.*

## 3. Contradicciones y desajustes (R14783 a R14786)

### 3.1 Quién usa qué

«Queda» quiere decir *esta cadena no lo excluye*. No dice que exista una cuerda así.

| Si quito | Quedan sin excluir |
|---|---|
| 1b, 1d, 1e, 2a, 3 o cualquiera de la 4 | 4, 8, 12, 16, 20, 24… |
| 1c, plano y uniforme | todas: la mano y la antipartícula también lo usan |
| 2b, fuerzas y quarks son vibraciones | 4, 8, 12, 16, 20, 24 |
| F1, quarks de espín 1/2 | 4, 8, 12, 16, 20, 24 |
| **1a, cerrada** | **4 y 8** |
| 2c, el camino no importa | 4 y 8 |
| las sumas con un lazo, o F3 | 4 y 8 |
| F2, la mano | de 2 a 10: solo quedan los topes |

**Dos lecturas útiles.**

- *El paso 1 trabaja poco para el 4.* F2 sola ya quita los impares y 2, 6, 10, 14, 18… El paso 1 hace falta para 12, 16, 20… y dentro del 8. En D = 12 las sumas se pueden pagar (R13082): el tope 10 no es un adorno.
- *El 8 es el caso caro.* Él solo pide «cerrada», «camino», un lazo y todo F3.

**Mínima, ¿en qué sentido?** Ninguna línea se puede borrar sin reabrir un hueco *en esta prueba*. No digo que sean independientes ni que no haya otra prueba más corta.

### 3.2 Fuera por no usarse

| Se retira | Por qué |
|---|---|
| P4 | deducida, sección 2.2 |
| Densidad del empujón (P3) | deducida y sin uso |
| «Las ondas de gravedad giran 2», como hecho aparte | servía para D = 3 y 2. El 3 es impar y en el 2 la antipartícula conserva la mano: F2 basta |
| «Al menos 3 (o 4) dimensiones» | el paso 1 la pide para su prueba, pero D = 2 cae sin el paso 1 |
| Un taquión prohibido | no se pide en ningún paso |

### 3.3 Desajustes entre los textos

1. **«Tres planos que giran».** core-price los pone en la línea 3a (página y R14748). core-joints3 llega al 4 sin planos, y la cuerda A de core-noplanes tiene mano sin planos. *Contradicción de redacción:* la línea 3a debe decir «materia de una mano», y los planos son un caso.
2. **Dos hipótesis calladas.** T1 pide normas positivas al girar el tiempo, y T3 pide fantasmas habituales. Ninguna estaba en las cuatro frases de core-timelike2. Van en 1e y 4d. *Sin 4d, P4 no se deduce.*
3. **«Linealmente» trabaja más de lo dicho.** core-timelike2 la usa para que no haya más reglas. También la usan los topes, el contenido 3 en D = 8 y ahora P4. core-joints3 no la nombra. *Sin ella siguen en pie el coste, el nivel y la forma de G, no el 10 ni el 8 como prueba.*
4. **D ≥ 3 contra D = 2.** Parecía un choque y no lo es: D = 2 no usa el paso 1.
5. **Un lado o dos.** El paso 1 está escrito para un lado. Hay que pedir la 3 y la 4 *en los dos*.
6. **«El giro sobrevive a las proyecciones».** T2 y P3 dicen lo mismo, y no chocan. En la cadena ya solo lo usa el paso 1.
7. **12 + 12.** El paso 1 lo admite; en D = 8 cae porque el color no cabe. Hay que descartarlo *antes* de decir «un solo campo de dos índices». core-joints3 lo hace en ese orden: correcto.
8. **Orden más bajo.** Vale para el paso 1. La suma de cargas de D = 8 y la prueba del 1/6 usan un lazo.
9. **26 y 10 son topes.** «D = 26» y «D = 10» son iguales solo si no hay interior.
10. **R14708** decía que el contacto de fuerzas y quarks solo trabaja en el 8. *Precisión:* que el camino no importe, sí; que el quark sea una vibración de la cuerda hace falta también para el tope 10.

### 3.4 Con core-attack y core-review12

| Propuesta | Mi postura |
|---|---|
| «Misma fuerza en todo lugar y momento» | **de acuerdo**, 1c. *Matiz:* variar con el tiempo ya chocaba con la premisa 3; ahora se ve |
| «Reglas locales» | **de acuerdo**, 4a. Deja fuera las de peso 4/3 |
| «Cuentas que cierran también con lazos» | **de acuerdo en el fondo.** *Matiz:* el 24 y el 12 salen ya de Q² = 0, que T3 pide a primer orden. Los lazos hacen falta en el 8 y en la línea 4 |
| «Ninguna regla de peso mayor que 2» puede sobrar | **en desacuerdo por ahora.** La cuenta del coste, 1 − n/2, y toda la lista de T3 la usan. La cuerda W₃ vuelve a 24, pero es un ejemplo, y rompe 1c con un campo de carga de fondo. *Sobra solo si alguien lo demuestra* |
| «Cerrada» solo trabaja en D = 8 | **de acuerdo;** la tabla de 3.1 lo repite |
| Lo que sostiene el giro local es «se puede girar un trozo» | **de acuerdo** con solo vibraciones físicas. Aquí la superficie es la misma para todos, y las dos frases son una: van juntas en la premisa 3 |

## 4. La ley, línea a línea

| | Enunciado | Quién lo pide | Prueba |
|---|---|---|---|
| **1** | cada lado es (24, coste 1) o (12, coste 1/2); D ≤ 26 | la consistencia, con 1 a 4 | R14720 a R14726 |
| **2** | con espín 1/2 hay un lado de 12; D ≤ 10 | la consistencia, **más un hecho:** F1 | core-joints3, S2 y S3 |
| **3a** | D = 4 | **un hecho:** F2; en el 8, también F3 | core-joints3, 4 y 5, con la sección 2.2 de aquí |
| **3b** | la materia paga 1/6 | **nadie: se elige** una carga común con valores enteros | R14684 con la prueba de R14741 |

**Estado de 3b.** *Demostrado con hipótesis,* y solo esto: carga común entera en los bosones ⇒ la materia de una mano paga 1/8 + 1/24 = 1/6. Hipótesis: D = 4, un vacío, invariancia a un lazo y corrientes conservadas. *Conjetura:* que esa carga equivalga a que el operador de medio espín vuelva igual o con un signo, y que la cuerda sea entonces supersimétrica salvo un signo (R14742, R14743). Hay un repaso en marcha; no lo uso. *Contraejemplo a «la materia paga 1/6»:* la cuerda B.

**Una comprobación entre textos.** Un fermión sin masa gasta 1/2 en el lado de 12, sea cual sea D: (D − 2)/16 de espín más contenido interior ÷ 24.

| D | Espín | Interior | Suma |
|---:|---:|---:|---:|
| 10 | 1/2 | 0 | 1/2 |
| 8 | 3/8 | 3/24 | 1/2 |
| 6 | 1/4 | 6/24 | 1/2 |
| 4 | 1/8 | 9/24 | 1/2 |

El 1/8 interior de core-joints3 y el 9/24 de core-noplanes son la misma regla. *Encajan.*

## 5. La fórmula del propietario (R14787)

| Pieza | Hoy | Por qué |
|---|---|---|
| **24** | deducción con hipótesis | línea 1 |
| **÷ (1 + 2)** | deducción con hipótesis, y F1 | 2 × (1 + 1/2) = 1 + 2. El 2 es el coste, de 1 a 1/2; el 1/2, la pareja de cada posición |
| **= 8, = 24** | topes, no igualdades | puede haber interior |
| **÷ (1 + 3)** | descripción de una clase | ver abajo |
| **1/72 y 1/144** | descripción de algunas cuerdas | 1/48 = 1/72 + 1/144 es una igualdad de números (R14443) |
| **El 4 final** | sale de F2 y F3, no de dividir | línea 3a |

**Dónde sí vale (1 + 3).** Con *una* operación de orden 2 × 3 que gira todo el interior derecho, y sin clases giradas por debajo de cero a la izquierda, D − 2 ≤ 24 ÷ [(1 + 2) × (1 + 3)] = 2 (R11285, R14420). Ahí es un *tope deducido en una clase*. M1 y M56 no cumplen esas condiciones.

**Por qué el tercer paso no es como los otros.** En 1 y 2 el coste da las direcciones. En 3 el 1/6 vale cuando ya se está en D = 4. Con n planos la materia paga 1/(2n), y 24/(2n) = 10 − 2n se cumple con n = 2 *y* con n = 3 (R14444).

## 6. Qué la refutaría

| Línea | Lo que la tumba |
|---|---|
| 1 | una cuerda con las cuatro premisas y un gravitón, con un lado que no sea (24, 1) ni (12, 1/2); por ejemplo, giro propio de nivel 2 o más |
| 2 | espín 1/2 en más de 10 dimensiones, con las cuatro premisas |
| 3a | una cuerda con las cuatro premisas, F1, F2 y F3 en D = 8 |
| 3b | nada: es una elección. Como regla para *toda* la materia ya está refutada |
| premisas 1 y 2, por experimento | ver con la gravedad la escalera de una dimensión de micras (R14640). *No verla no confirma nada* |

## 7. Quién ha leído qué

*Otro modelo* = Astra. *Misma línea* = otro agente nuestro, no una revisión de fuera.

| Pieza | Lectores además del autor |
|---|---|
| Paso 1: igualdad del estado de prueba (1.5 C1) | Astra: confirmada, la versión fuerte es suya; misma línea, con otro programa (core-attack) |
| Paso 1: 1.5 C4 | Astra pidió precisarla; la versión nueva, sin leer |
| Paso 1: 1.3, 1.4, 1.5 A, B y D, 1.6 | *nadie todavía;* core-review13 las tiene asignadas |
| Dos clases de lado, por el camino antiguo (R14463) | misma línea y Astra |
| 10, 6, 2 e impares | misma línea; Astra de acuerdo |
| Lemas 1 y 2, paridad, no mezcla, *con P4 impuesta* | Astra: correctos |
| Lema de álgebra | de Astra, comprobado por la línea |
| La suma en D = 8 | misma línea, dos veces; Astra la da por buena |
| Un solo B paga en producto; referencias | sin revisión independiente |
| Cuerda B | misma línea, con otro programa; Astra, comprobación mínima |
| Carga entera ⇒ 1/6 | Astra: correcto, con otra prueba de un paso |
| **P4 deducida (2.2) y la lista única (1 y 3)** | **nadie** |

## 8. Límites

- Todo lo nuevo está a mano y es de un autor. *El punto que hay que atacar es 2.2:* que los exponentes de φ, X, ψ e interior se sumen en todos los sectores, y la no mezcla.
- El programa comprueba quién usa qué según la tabla que escribí. Si a un lema le falta una premisa en la tabla, no lo ve.
- No he vuelto a derivar R14720 ni la suma de D = 8. Tampoco he abierto fuentes nuevas.
- «Cerrada» frente a «estable» en D = 8 lo mira core-closed; no lo toco.
- *No existe todavía* una cuerda de D = 4 con vacío demostrado que dure.
- *Ejecutado:* `core_law.py` y `ruff` sobre él. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14780 | One list for 26 -> 10 -> 4: closed weak string in flat space of constant strength with a separate interior and positive norms; gravity, forces and quarks are its vibrations, local operators with single-valued correlators; one surface with local own spin on both sides; local rules of weight at most 2, one energy, linear closure, usual ghosts. With the observed quark it leaves only D = 4 | symbolic, by hand; rests on R14720 and R14707 |
| R14781 | P3 of the chain is not deduced from step 1: its local turn is premise 3 itself; its local push density follows (R14606) and the chain no longer uses it | symbolic |
| R14782 | Under the premises of step 1 with all strings as local operators, P4 is not needed: locality of ghosts x X x psi x interior fixes the phase of the inner carriers, a full turn of psi is an exact parity, and one-sided inner factors forbid mixing; rank one for every triple is not claimed | symbolic, by hand; not reviewed |
| R14783 | Who uses what: without the first-step premises D = 4, 8, 12, 16... stay open; without 'closed', 'path irrelevant', loop sums or colour balance only D = 8 returns | symbolic, bookkeeping by code |
| R14784 | Linear closure is used three times: no further rules, the contents 24 and 12 behind the ceilings and the D = 8 count, and the deduction of P4 | symbolic |
| R14785 | Not used by the chain: gravity waves of spin 2 as a separate fact, a lower bound on D, absence of tachyons, the push density, P4 | symbolic, bookkeeping by code |
| R14786 | Mismatch: 'three turned planes' is a description and not the third step; D = 4 follows from handed matter without planes | symbolic |
| R14787 | VERDICT on 2 + 24/[(1 + 2)(1 + 3)]: 24 and 1 + 2 = 2 x (1 + 1/2) are deductions with hypotheses and give ceilings; 1 + 3 is a ceiling only for one operation of order 2 x 3 with no turned left class below zero, and otherwise a description | heuristic; symbolic pieces |
| R14788 | A massless fermion spends (D - 2)/16 + (inner content)/24 = 1/2 on the side of 12 in every even D from 4 to 10, which matches the inner weights of core-joints3 and core-noplanes | symbolic, exact |

R14789 a R14799 quedan libres.

**Dependencias:** R14780 de R14720, R14726, R14782, R14706 y R13001. R14782 de R14720, R14726 y R14709. R14781 de R14606 y R14720. R14787 de R14720, R14726, R14444, R11285 y R14420.

**Enmiendas propuestas:**

- **R14707:** «P4 imposed» pasa a «P4 deduced under the premises of R14780». La lista de referencia es la de R14780.
- **R14708:** ver 3.3, punto 10.
- **R14701, R14702, R14704, R14705 y R14706:** añadir «or, without P4, R14782».
- **R14729:** añadir las normas positivas al girar el tiempo, los fantasmas habituales y las palabras de R14760.
- **R14748** (propuesta): en 3a, «three turned planes» pasa a «handed matter»; en 3b, el estado de la sección 4.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*, cadena cerrada con hipótesis y una premisa menos, pendiente de lector.

## 10. Siguiente paso

Una lectura hostil de la sección 2.2, por otro modelo. Si cae, vuelve P4 a la lista y solo cambia el 8. Lo demás de este texto no depende de ella.
