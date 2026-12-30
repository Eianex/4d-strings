- **Eslabón de la ley:** todos a la vez: 24 y 12, los topes 26 y 10, el 4 y el 1/6, con *una* lista de premisas. **Decisión en 4D que cambia:** la cadena que da D = 4 pierde una premisa («cada lado hace su cuenta por separado») y el 1/6 queda fuera de ella.
- **Impuesto:** cuatro frases sobre la cuerda (sección 1).
- **Deducido:** lo que la cadena sacaba de la cuenta por separado (P4), *en la clase de cuerdas que fija la lista técnica de la sección 1*. *P3 no se deduce:* su mitad del giro es la premisa 3 dicha de otro modo; su mitad del empujón ya no la usa nadie.
- **Seguir o cerrar:** se cierra. Este texto sustituye a las listas de core-timelike2 y core-joints3; las pruebas siguen allí.

# core-law: la ley 26 → 10 → 4 en un solo texto

> **Nota del 31 de diciembre de 2026, integración 91.** Registrado como R14780 a R14791. Programa repetido, misma salida. R14780 y R14781 entran como heurístico: la primera descansa en veredictos y la segunda en R14606, que sigue en conjetura. **DESAJUSTE con [core-review13](core-review13.md):** allí «linealmente» no hace falta para el paso 1 ni para sus topes (R14821, R14822); aquí se usa además en D = 8, en P4 y en 3′. Se queda en la lista hasta comparar. El paso 1 pide D ≥ 4, no D ≥ 3 (R14824); el 3 y el 2 caen por F2, sin usarlo.

## Una página para el propietario

**La ley, en cuatro líneas.**

1. **24.** Una cuerda cerrada que lleva la gravedad solo admite dos clases de lado: uno con sitio para 24 y coste 1, u otro con sitio para 12 y coste 1/2. Una posición ocupa 1: 24 + 2 = **26**, como mucho. *Forzado, con las hipótesis de abajo.*
2. **8.** Hay partículas que giran 1/2, como el quark y el electrón. Piden el lado de 12. Allí cada posición trae pareja: 1 + 1/2 = 3/2. Caben 12 ÷ 3/2 = 8, y 8 + 2 = **10**, como mucho. *Forzado, una vez visto ese giro.*
3. **4.** La fuerza débil siente al quark zurdo y a ningún antiquark zurdo. Bajamos desde 10 y tachamos: los impares, que no tienen mano; el 10, el 6 y el 2, donde el antiquark tiene la misma mano; y el 8, donde las cargas no cuadran. Queda el **4**. *Lo pide un hecho medido.*
4. **1/6.** Es lo que paga la materia en una clase de cuerdas. *Elegido. Ningún hecho lo pide y el 4 no lo usa.*

**Las premisas, una sola lista.**

1. *La cuerda.* Es cerrada e interactúa poco, en un espacio plano, con la misma fuerza en todo lugar y momento. Lo pequeño va aparte. Las probabilidades son positivas.
2. *El contacto.* La gravedad, las fuerzas y los quarks son vibraciones suyas. Se tocan en puntos, y el camino no importa. La gravedad tira de cada una según su velocidad.
3. *La superficie.* Es la misma para todos los observadores, también en movimiento, y cada trozo puede girar. Al descartar vibraciones no se estropea nada de eso, en ninguno de los dos lados.
4. *Las reglas.* Son locales, sencillas, con una sola energía. Valen para todas las cuerdas, sus cuentas cierran y ninguna vibración real queda sin probabilidad.

*Cada frase resume varias condiciones técnicas; la prueba usa la lista completa de la sección 1.*

**La ley en una frase.** *Si la gravedad, las fuerzas y los quarks son vibraciones de una cuerda cerrada así, un mundo donde la fuerza débil distingue a los quarks de los antiquarks de su misma mano, con tantos quarks como antiquarks zurdos y sin otra materia de color de una sola mano, solo puede tener 4 dimensiones.*

**¿Y tu fórmula, 2 + 24 ÷ [(1 + 2) × (1 + 3)] = 4?**

- *El 24 y el (1 + 2) quedan como deducción.* El lado de 12 es la mitad de 24, y cada dirección ocupa 1 + 1/2. Así 24 ÷ 2 ÷ (3/2) = 24 ÷ 3 = 8. **Ese 3 es tu 1 + 2.**
- *El (1 + 3) queda como descripción.* La suma es exacta y retrata algunas cuerdas con un 2 y un 3. Pero hay materia de una mano en D = 4 sin ningún 1/6.
- *Una señal de casualidad:* 24 × 1/6 = 4 acierta en 4 dimensiones. La misma cuenta en 6 da 24 × 1/4 = 6, y en 8 da 24 × 1/2 = 12.

**Lo que no dice.** No explica *por qué* vivimos en 4: ese hecho se midió aquí. Liga dos cosas: *cómo son nuestros quarks* y *cuántas dimensiones hay*.

**Qué la tumbaría.** Una cuerda que cumpla las cuatro frases y tenga otra clase de lado, o quarks como los nuestros en otra dimensión.

**Confianza.** *Demostrado a mano con hipótesis, por partes. Astra, otro modelo, ha leído varias. También la que quita una premisa: la ve bien y no encuentra contraejemplo. El repaso que siguió no lo ha leído nadie.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R14780 a R14791, solo propuestas. *Repaso final tras la lectura de Astra de 774b2b3d:* secciones 1, 2.1, 2.2, 3.3 y 7. Programa: [core_law.py](../scripts/core_law.py), menos de un segundo; salida: [core_law.txt](../data/core_law.txt). *El programa lleva la cuenta de quién usa qué; no demuestra los lemas.* Sin cuerdas nuevas ni causas nuevas. No reclamo novedad.

**Textos que junta.** core-timelike2 (303b8547), core-joints3 (afba6127), core-noplanes (72a9da73), core-price (2b80622f). También core-attack (045521f7) y core-review12 (84ccda3c), que cambian la redacción.

## 1. La lista

| | En palabras | Dicho exacto |
|---|---|---|
| **1a** | cerrada | fuerzas, quarks y gravedad son estados de la misma cuerda sin extremos |
| **1b** | interactúa poco | orden más bajo, también por dentro |
| **1c** | plano, uniforme, misma fuerza siempre | X libre, energía sin término ∂²X |
| **1d** | lo pequeño va aparte | los campos locales son X y un resto ajeno a X; energías del resto separadas; un vacío |
| **1e** | probabilidades positivas | ningún estado físico de norma negativa; **y además** el resto tiene normas positivas al girar el tiempo a espacio |
| **2a** | la gravedad se toca en puntos | el gravitón a momento cero actúa como Jᵘ = i∂Xᵘ en cada lado. **Si hay una regla G,** Jᵘ aparece en G₋₁/₂U con coeficiente *distinto de cero*, con U₋₁/₂\|p⟩ su estado sin masa |
| **2b** | las fuerzas y los quarks también | cada cuerda tiene un representante local con sus fantasmas: forma −1 si ese lado es NS, −1/2 si es R |
| **2c** | el camino no importa | esos representantes, *todos juntos y antes de integrar*, tienen correladores de un solo valor. No basta pedirlo a las amplitudes |
| **3** | la misma superficie para todos | giro propio S^{μν} local *en cada lado*, también en las componentes 0i |
| **3′** | descartar no estropea nada | el proyector P, antes de identificar estados y *en cada lado*, cumple [P, Sₘ] = [P, Jₘ] = [P, G_r G_s] = 0 |
| **4a** | reglas locales y sencillas | sin índices del espacio, pesos 1/2, 1, 3/2 o 2 |
| **4b** | una sola energía | una sola de peso 2 |
| **4c** | cierran *linealmente* | en sus productos salen reglas, derivadas y constantes |
| **4d** | las cuentas cierran | fantasmas habituales, Q² = 0; actúan sobre todas las cuerdas |
| **4e** | nada queda sin probabilidad | Q es hermítica para el producto usual, que no es degenerado |

**¿Se pueden deducir 2a, 3′ y 4e? (R14789)**

- **3′: la parte de J y de G sí, para las proyecciones habituales. La de S no.** Sea P el promedio de unas simetrías g de los campos locales, que respetan las traslaciones y el conjunto de reglas.
  1. *J.* g lleva Jᵘ a A·J + W, con W del resto. El momento no cambia y toma cualquier valor: A = 1. El producto JJ tampoco cambia: W tiene norma cero, y W = 0.
  2. *G.* Con una sola regla de peso 3/2, G va a a·G. GG no cambia: a² = 1. Las parejas quedan fijas, aunque G sola cambie de signo.
  3. *S no sale de aquí.* Una g puede girar unas direcciones; que respete S es la premisa 3.
  - Para un proyector que no sea un promedio así, **3′ se impone entera.** *El punto 2 usa cierre lineal; sin él, también se impone.*
- **2a, segunda mitad: no es otra cosa, pero hay que decirla.** G₋₁/₂U es el mismo gravitón en su otra forma. Si a momento cero actúa como J, el coeficiente no es cero. Sin escribirla, U podría ser del todo ajeno a ψ y el paso 1 se para.
- **4e: se impone.** Q² = 0 no la da. Sin ella, un estado cerrado de norma negativa podría ser «nulo», y el paso 1 no lo prohíbe.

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
| Giro local, que actúa solo y sobrevive a las proyecciones | **no se deduce: se impone,** en 3 y 3′. *No son equivalentes:* 3′ pide más, porque también fija J y las parejas de G |
| Empujón: densidad local de peso 2 sobre las vibraciones físicas | **deducida** de 1 a 4 (R14606): S^{ij}∂Xʲ + ψⁱG′. *No es gratis:* la premisa 3 ya incluye las componentes 0i |

Además, **la cadena ya no usa el empujón.** Solo servía para obtener los dos lados (R14463), y eso lo da ahora R14720.

*¿Se puede sacar la premisa 3 de la 2?* En parte. En una superficie igual para todos, el gravitón blando pide todas las componentes de S (R14521, R14625). Es un argumento físico y no dice nada de las proyecciones. La dejo impuesta.

### 2.2 P4, «cada lado hace su cuenta por separado» (R14782)

**P4 se retira como requisito aparte *en la clase covariante*:** la de la lista técnica completa, con representantes locales de NS y R. Allí, todo lo que la cadena sacaba de P4 se deduce. *Las cuatro frases cortas, solas, no bastan.*

**a. Lo local se parte en piezas; lo global, no.**

1. *Local.* Por 1d, 4c, 4d y el paso 1, los campos son fantasmas, X, ψ e interior, sin productos singulares entre piezas. G = ψ·J + G′, con G′ interior. Con cierre lineal no hay más reglas ni más fantasmas.
2. *Global.* La teoría **no** es un producto. Es una suma de sectores, y en cada sector las piezas van atadas: si ψ es R, también lo son los fantasmas y G′.
3. *Por qué basta lo local.* En cada sector un representante es una suma finita de productos de piezas, y los pesos se suman. Al acercar dos, cada canal lleva zᵖ w^q, y 2c pide p − q entero **canal a canal**. *No se pide que las piezas sueltas sean locales, ni que el correlador entero sea un producto.*

**b. La cuenta, antes de insertar G.** χ es la pieza interior de un portador del lado de 12, de pesos 0 y 1/2: no depende de la otra coordenada. El portador es e^(−φ) χ × (índice al otro lado) × e^(ikX). La parte de momentos es igual en los dos lados y se va al restar.

| El portador, alrededor de | Su lado: fantasma | Otro lado, de 24 | Otro lado, de 12 | Le queda a χ |
|---|---:|---|---|---|
| otro portador igual | −1 | ∂X: entero | −1 y entero: entero | entero |
| espín 1/2 en su lado, NS en el otro | −1/2 | ∂X: entero | −1 y entero: entero | **medio** |
| g′, espín 1/2 en los dos | −1/2 | – | −1/2 y ±1/2: **entero** | **medio** |

En la última fila, −1/2 es del fantasma y ±1/2 es de ψ̃ con el espinor. ψ hace lo mismo que χ en las tres.

- **Lema 1.** Los productos χχ solo dan pesos enteros. Con peso 0 solo está el vacío. Luego χχ ~ δ/z: son fermiones libres del interior, y N/2 ≤ contenido interior. En D = 8, N/2 ≤ 3: **caben 6.**
- **Lema 2.** Alrededor de un espín 1/2, χ cambia de signo. La función diagonal, la energía N/16 y la cota **N ≤ 2** siguen como en core-joints3, 3.2. *Sobran los operadores auxiliares y los cocientes de amplitudes.*
- **Paridad.** Una vuelta entera solo a ψ deja igual G, X y los fantasmas, y cambia el signo de los espinores de ese lado. Es exacta. *Sobran Spin(4, C) y los bloques completos.*

**c. No mezcla, con el atajo de Astra.** Tomo g₁ g₁ g₂. En el lado de g₂ hay *una sola* χ̃. Elijo ahí el cambio de forma, el que inserta G̃:

| Término | Pieza interior de ese lado | Función de un punto |
|---|---|---|
| (k·ψ̃) χ̃ | una χ̃, peso 1/2 | 0 |
| G̃′₋₁/₂ χ̃ | un campo de peso 1 | 0 |

Las χ de g₁ dependen solo de la otra coordenada; con un solo vacío no evitan ese cero. Luego g₁ g₁ g₂ = 0, y al revés igual. *En 24 + 12:* si la solitaria es χ, lo mismo; si es una corriente del lado de 24, tiene peso 1 y función de un punto cero, sin insertar nada. **Con un cero basta: ni cociente ni rango uno.**

La cadena no usa P4 en ningún otro sitio. **P4 (b) para tres cuerdas cualesquiera sigue sin demostrar, y no hace falta.** El 22/21 de core-joints3 no choca: habla del factor común *después* de insertar G, y aquí no lo uso.

**El precio.** Lo que decía P4 está repartido entre 1d, 2b, 2c, 4c y 4d. *Fuera de esta clase, por ejemplo con empujón local y sin reglas de superficie, P4 se sigue imponiendo.*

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
| P4, *en la clase covariante* | lo que se usaba de ella se deduce, sección 2.2 |
| Densidad del empujón (P3) | deducida y sin uso |
| «Las ondas de gravedad giran 2», como hecho aparte | servía para D = 3 y 2. El 3 es impar y en el 2 la antipartícula conserva la mano: F2 basta |
| «Al menos 3 (o 4) dimensiones» | el paso 1 la pide para su prueba, pero D = 2 cae sin el paso 1 |
| Un taquión prohibido | no se pide en ningún paso |

### 3.3 Desajustes entre los textos

1. **«Tres planos que giran».** core-price los pone en la línea 3a (página y R14748). core-joints3 llega al 4 sin planos, y la cuerda A de core-noplanes tiene mano sin planos. *Contradicción de redacción:* la línea 3a debe decir «materia de una mano», y los planos son un caso.
2. **Cinco hipótesis calladas.** Estaban en T1 a T4, pero no en las cuatro frases de core-timelike2: normas positivas al girar el tiempo (1e), solape no nulo con J (2a), el proyector con J y las parejas de G (3′), fantasmas habituales (4d) y producto no degenerado (4e). *Mi primera versión solo recogía la primera y la cuarta. Las otras tres las echó en falta Astra.*
3. **«Linealmente» trabaja más de lo dicho.** core-timelike2 la usa para que no haya más reglas. También la usan los topes, el contenido 3 en D = 8 y ahora P4. core-joints3 no la nombra. *Sin ella siguen en pie el coste, el nivel y la forma de G, no el 10 ni el 8 como prueba.*
4. **D ≥ 3 contra D = 2.** Parecía un choque y no lo es: D = 2 no usa el paso 1.
5. **Un lado o dos.** El paso 1 está escrito para un lado. Hay que pedir la 3 y la 4 *en los dos*.
6. **«El giro sobrevive a las proyecciones».** T2 y P3 *no* dicen lo mismo, y yo lo había escrito. P3 conserva S. T2 pide además que P conmute con Jₘ y con las parejas de G en cada lado, y R14724 lo usa: su operador lleva J₁ y dos G. No chocan: T2 es más fuerte. En la cadena solo lo usa el paso 1.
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

**Estado de 3b.** *Demostrado con hipótesis,* y solo esto: carga común entera en los bosones ⇒ la materia de una mano paga 1/8 + 1/24 = 1/6. Hipótesis: D = 4, un vacío, invariancia a un lazo, corrientes conservadas y un interior completo con fermiones. Que esa carga equivalga a «supersimétrica salvo un signo» pide una hipótesis más, y core-price sigue en repaso: *no lo uso.* Que baste mirar cómo vuelve el operador de medio espín es *conjetura* (R14752). *Contraejemplo a «la materia paga 1/6»:* la cuerda B.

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
| Paso 1: 1.3, 1.4, 1.5 A, B y D, 1.6 | misma línea: core-review13, aguantan (añadido el 31 de diciembre) |
| Paso 1 sin «linealmente» (core-review13, 3.2) | Astra: la cuenta de pesos aguanta, *para el paso 1* y con las hipótesis de su nota (añadido el 31 de diciembre) |
| Dos clases de lado, por el camino antiguo (R14463) | misma línea y Astra |
| 10, 6, 2 e impares | misma línea; Astra de acuerdo |
| Lemas 1 y 2, paridad, no mezcla, *con P4 impuesta* | Astra: correctos |
| Lema de álgebra | de Astra, comprobado por la línea |
| La suma en D = 8 | misma línea, dos veces; Astra la da por buena |
| Un solo B paga en producto; referencias | sin revisión independiente |
| Cuerda B | misma línea, con otro programa; Astra, comprobación mínima |
| Carga entera ⇒ 1/6 | Astra: correcto, con otra prueba de un paso |
| P4 retirada en la clase covariante (2.2, versión 774b2b3d) | **Astra: a favor, sin contraejemplo;** suyos el atajo de 2.2 c, la fila de g′ y la separación entre local y global |
| La lista (1) | Astra: faltaban tres hipótesis, ya puestas |
| Lo añadido en este repaso, sobre todo la deducción de 3′ | **nadie** |

## 8. Límites

- Todo lo nuevo está a mano y es de un autor. *Los puntos que hay que atacar:* la deducción de 3′ en la sección 1, y en 2.2 a el paso «canal a canal».
- El programa comprueba quién usa qué según la tabla que escribí. Si a un lema le falta una premisa en la tabla, no lo ve.
- No he vuelto a derivar R14720 ni la suma de D = 8. Tampoco he abierto fuentes nuevas.
- «Cerrada» frente a «estable» en D = 8 lo mira core-closed; no lo toco.
- *No existe todavía* una cuerda de D = 4 con vacío demostrado que dure.
- *Ejecutado:* `core_law.py` y `ruff` sobre él. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14780 | One list for 26 -> 10 -> 4: closed weak string in flat space of constant strength with a separate interior and positive norms; gravity, forces and quarks are its vibrations, local operators with single-valued correlators; one surface with local own spin on both sides; the technical hypotheses 2a, 3' and 4e of R14789; local rules of weight at most 2, one energy, linear closure, usual ghosts. With the observed quark it leaves only D = 4 | symbolic, by hand; rests on R14720 and R14707 |
| R14781 | P3 of the chain is not deduced from step 1: its local turn is premise 3 itself; its local push density follows (R14606) and the chain no longer uses it | symbolic |
| R14782 | In the covariant class, with every string a local representative (pictures NS -1, R -1/2, jointly and before integration), P4 is withdrawn as a separate requirement: locality channel by channel fixes the phase of the inner carriers, a full turn of psi is an exact parity, and one-sided inner factors forbid mixing; rank one for every triple is not claimed | symbolic, by hand; read by Astra, no counterexample |
| R14783 | Who uses what: without the first-step premises D = 4, 8, 12, 16... stay open; without 'closed', 'path irrelevant', loop sums or colour balance only D = 8 returns | symbolic, bookkeeping by code |
| R14784 | Linear closure is used three times: no further rules, the contents 24 and 12 behind the ceilings and the D = 8 count, and the deduction of P4 | symbolic |
| R14785 | Not used by the chain: gravity waves of spin 2 as a separate fact, a lower bound on D, absence of tachyons, the push density, P4 | symbolic, bookkeeping by code |
| R14786 | Mismatch: 'three turned planes' is a description and not the third step; D = 4 follows from handed matter without planes | symbolic |
| R14787 | VERDICT on 2 + 24/[(1 + 2)(1 + 3)]: 24 and 1 + 2 = 2 x (1 + 1/2) are deductions with hypotheses and give ceilings; 1 + 3 is a ceiling only for one operation of order 2 x 3 with no turned left class below zero, and otherwise a description | heuristic; symbolic pieces |
| R14788 | A massless fermion spends (D - 2)/16 + (inner content)/24 = 1/2 on the side of 12 in every even D from 4 to 10, which matches the inner weights of core-joints3 and core-noplanes | symbolic, exact |

| R14789 | Three hypotheses of step 1 were missing from the short list: overlap of G_{-1/2}U with J, a projector commuting with J_m and pairs of G on each side, and a hermitian Q with nondegenerate pairing; the second follows for projectors that average local symmetries respecting translations and the rules, under linear closure, the third is imposed | symbolic, by hand; gaps found by Astra |
| R14790 | Fields factorise locally into ghosts, X, psi and interior, while the theory is a sum over correlated sectors; whole exponents are needed channel by channel only | symbolic, by hand |
| R14791 | g1 g1 g2 vanishes by one choice of picture: on the only inner chi of its side both terms, chi and G'_{-1/2} chi of weight 1, have zero one-point function; no quotient and no rank one | symbolic, by hand; argument by Astra |

R14792 a R14799 quedan libres.

**Dependencias:** R14780 de R14720, R14726, R14782, R14706 y R13001. R14782 de R14720, R14726, R14709, R14790 y R14791. R14780 también de R14789. R14781 de R14606 y R14720. R14787 de R14720, R14726, R14444, R11285 y R14420.

**Enmiendas propuestas:**

- **R14707:** «P4 imposed» pasa a «P4 withdrawn in the covariant class of R14782; imposed outside it». La lista de referencia es la de R14780.
- **R14708:** ver 3.3, punto 10.
- **R14701, R14702, R14704, R14705 y R14706:** añadir «or, without P4, R14782».
- **R14729:** añadir las normas positivas al girar el tiempo, los fantasmas habituales, las tres hipótesis de R14789 y las palabras de R14760.
- **R14748** (propuesta): en 3a, «three turned planes» pasa a «handed matter»; en 3b, el estado final de core-price.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*, cadena cerrada con hipótesis y una premisa menos en la clase covariante.

## 10. Siguiente paso

Integrar este texto como referencia, con la lista técnica completa. Queda pendiente core-review13 sobre las secciones sin leer del paso 1. Si 2.2 cayera, volvería P4 y solo cambiaría el 8.
