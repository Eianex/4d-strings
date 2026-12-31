> **CORRECCIÓN, 31 de diciembre de 2026 (integración 107, de `build-n138`).** R17440 entra como **abierta**: la dirección con D = 0 de N138 usaba el término del U(1) anómalo con el signo contrario al esperado. R17438 entra con condición: sus tercios solo quedan encerrados si pesan ciertos campos ocultos de más. Y la lista de profundidad 28 ya está completa (R17497).

**Qué se ha construido:** una regla que se aplica *antes* de calcular el espectro y que hace imposible el taquión, y con ella una familia de cuerdas elegida de antemano. En sus 459 espectros no hay ningún taquión. En 51 salen tres familias limpias, y en 36 de esos las cargas sueltas quedan encerradas.
**Qué elección cambia:** un mundo sin supercompañeras *se puede construir*, ya no hay que esperar a que salga. Lo que sigue sin poderse es usarlo como cuerda de trabajo: la primera pega es que la fuerza débil de la mano derecha se queda encendida.
**Qué es nuevo y qué es comprobación:** nuevo en este repositorio, la regla de profundidad, qué giro abre la puerta y cuál la cierra, y la cuerda N138. Comprobación: que el giro de orden tres en los tres planos no da taquiones en su sector (ya se usaba en M50), y que con k_Y = 5/3 y solo lo conocido las fuerzas no se juntan.

# build-notachyon: sin supercompañeras y sin taquión, por construcción

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17321 a R17326 y R17437 a R17446, solo propuestas. Un autor, un programa, sin lector, nivel árbol. Programa: [build_notachyon.py](../scripts/build_notachyon.py). Salida: [build_notachyon.txt](../data/build_notachyon.txt). Las nueve clases de la construcción: [build_notachyon.json](../data/build_notachyon.json). Sin sorteos y sin ajustes.

## 1. Una página para el propietario

**Paso 1. Qué hace el 3.** Un taquión necesita una puerta abierta en la mitad derecha de la cuerda: una energía E menor que cero. Al quitar las supercompañeras, la puerta depende del giro:

| Giro | Energía de la puerta | ¿Abierta? |
|---|---:|---|
| Ninguno | −1/2 | sí, mucho |
| De orden 3, un plano quieto | −1/6 | sí, un poco |
| **De orden 3, los tres planos** | **+1/6** | **no, cerrada** |

Así que el 3 *cierra* la puerta cuando gira todo, y la deja entreabierta cuando un plano se queda quieto.

**Paso 2. Por qué no basta con girarlo todo.** Con un solo giro de orden tres, las tres familias salen idénticas y a primer orden pesan dos quarks up iguales. Para que pese uno solo hacen falta dos giros. Pero de las 8 combinaciones de dos giros, 6 dejan un plano quieto. *La misma operación que deja solo al top vuelve a abrir la puerta del taquión.*

**Paso 3. La regla que la cierra.** La puerta tiene dos lados. Por la izquierda, el taquión necesita un vector con longitud² = 5/3. Los vectores disponibles son los de una red desplazada. Si el desplazamiento cae en un hueco *profundo* de la red, el vector más corto es más largo que eso y el taquión no existe. La red tiene tres bloques y sus longitudes² mínimas se suman:

- mínimo del bloque 1 + mínimo del bloque 2 + mínimo del bloque 3 ≥ 2, en las tres puertas.

El máximo que permiten los tres bloques por separado es 1 + 1 + 2/3 = 8/3, así que hay sitio. No depende de fases ni de suerte.

**Paso 4. ¿Cumplían la regla los casos que ya teníamos?** Casi ninguno.

| Casos sin taquión | Cumplen la regla | Sin vector 5/3, pero con otros más cortos | Con vectores 5/3 que la fase borra |
|---|---:|---:|---:|
| Los 63 | 0 | 7 | 56 |
| Los 18 | 4 | 0 | 14 |

Los 63 *fueron suerte*. De los 18, cuatro tenían una razón y no lo sabíamos.

**Paso 5. Una construcción, elegida antes de mirar.** Primer bloque: el que contiene nuestras fuerzas con la paridad R y se rompe en SU(3) × SU(3) × SU(3). Los otros dos bloques, todos los que cumplen la regla. Son 153 cuerdas y 459 espectros.

| Pregunta, en el orden pedido | Resultado |
|---|---|
| ¿Taquiones? | **0 en los 459** |
| ¿Tres familias limpias, con nuestras fuerzas? | 51 |
| ¿Hipercarga usual? | sí en las 51, con k_Y = 5/3 |
| ¿Cargas sueltas encerradas por fuerzas ocultas? | 36 de las 51 (dos contenidos, N130 y N138) |
| ¿Quarks up pesados a primer orden? | **uno** por cada componente de Higgs |
| ¿Puede romperse la fuerza débil derecha? | **no: primera pega** |

**Paso 6. La primera pega.** Estas cuerdas tienen la fuerza débil de siempre y otra igual para la mano derecha. En la naturaleza esa segunda no se ve, así que tiene que apagarse a una energía alta. Para apagarla hace falta un escalar neutro que la sienta: el compañero del neutrino derecho. Pero la paridad R, que es lo que quita las supercompañeras, *quita justo ese escalar*. Quedan solo los Higgs, y entonces los bosones derechos pesarían como el W. Eso está excluido.

**Paso 7. La segunda pega, las fuerzas.** Con k_Y = 5/3 no se juntan, ni con solo lo conocido ni con los campos propios de N138, sea cual sea la masa común que se les ponga.

**Veredicto.** La pregunta era si un mundo sin supercompañeras se construye o se sortea. *Se construye:* el taquión deja de ser el obstáculo. El obstáculo pasa a ser la fuerza débil derecha, que es un problema más corriente y con salida posible.

**Energía del vacío (LEAD 410), una línea.** No hay programa para estas cuerdas, así que el signo no está calculado. Solo como indicio, en N138 hay más fermiones que bosones sin masa (784 frente a 640), lo que en la parte ligera empuja hacia energía positiva; una energía positiva a un lazo empuja el dilatón pero no lo sujeta.

## 2. El cálculo

### 2.1 Las puertas (`doors`, fracciones exactas) · symbolic

La división es s = (−1)^F × exp(2πi d·P), con d medio vector de la red izquierda. El único estado que puede ser taquión está en los sectores s y viene de la clase derecha escalar. Su energía derecha para giros θ₁ + θ₂ = θ₃ ≤ 1/2 es E = (θ₁ + θ₂ + θ₃)/2 − 1/2, y pide un vector izquierdo con p² = 2 + 2E.

| Giro (en vueltas) | E | Pide p² |
|---|---:|---:|
| ninguno | −1/2 | 1 |
| 3: (1/3, 1/3, −2/3) | +1/6 | cerrada |
| 3: (1/3, −1/3, 0) | −1/6 | 5/3 |
| 6: (1/6, 1/6, −1/3) | −1/6 | 5/3 |
| 6′: (1/6, 1/3, −1/2) | 0 | sin masa como mucho |
| 4: (1/4, 1/4, −1/2) | 0 | sin masa como mucho |
| 2: (1/2, −1/2, 0) | 0 | sin masa como mucho |

La misma cuerda sin el 3 tiene, por tanto, la puerta más abierta de todas (−1/2). El 3 siempre la entorna. Solo la cierra si gira los tres planos. La puerta sin giro sigue ahí en todos los casos: se cierra pidiendo que el vector más corto de la clase de d tenga longitud² ≥ 2, y eso forma parte de la regla.

### 2.2 Dos giros de orden tres abren siempre una puerta · symbolic (enumerado)

Los giros de orden tres con suma cero sobre tres planos forman un solo grupo de 9 elementos. De los 8 no triviales, 2 giran los tres planos y 6 dejan uno quieto. Con uno solo de los 2 buenos, las masas de primer orden tienen la forma antisimétrica ε_ijk y dan dos quarks up iguales (visto en U U U; para t t t es un argumento, no un cálculo de esta entrega).

### 2.3 La regla de profundidad · symbolic, comprobada numéricamente

Las puertas son w, wt y wtt. Se pide, en cada una y en unidades de 1/36, suma de mínimos ≥ 72. El taquión estaría en 60. Además d² ≥ 2, para la puerta sin giro.

| Bloque | Opciones | Profundidad | Máximo posible |
|---|---:|---|---:|
| E8 con nuestras fuerzas y la paridad R | 3 tipos | 16, 20 o 28 | 36 |
| Segundo E8 | 95 parejas × 256 d | de 0 a 36 | 36 |
| E6 | 208 parejas × 64 d | de 0 a 24 | 24 |

Dentro de la regla caben **7043 cuerdas** (antes de las tres fases), contando las dos orientaciones. Se toma *un* representante de cada tipo de primer bloque (mismo grupo, misma profundidad, misma norma) y d salvo reflexiones, así que es una lista completa dentro de esa elección, no el número total de cuerdas posibles:

| Primer bloque | Profundidad | Cuerdas | Qué se ha hecho |
|---|---:|---:|---|
| SU(3)³ | 20 | 153 | **la elegida, completa** |
| SU(6) | 16 | 22 | completa: ninguna con tres familias limpias |
| SU(6) | 28 | 3259 | las 991 primeras, parada a propósito |
| Las mismas en espejo | | 3434 | equivalentes |
| Color y débil en un solo SU(5) | 20, 16 | 175 | apartada: sin color y débil separados |

En los 3498 espectros calculados, cero taquiones; el programa se detiene si aparece uno. La peor suma cúbica de anomalías es 2 × 10⁻¹³.

En la lista de profundidad 28 hay ya 55 espectros con tres familias limpias, pero en todos el color está dentro de un SU(4) sin romper. No la he terminado porque sería un barrido abierto.

### 2.4 Los 63 y los 18 (`hand`) · numerical

- **Los 63.** En 56 hay entre 1 y 7 órbitas de vectores de norma 5/3, y la fase los borra todos. En 7 no hay ninguno de norma 5/3 (M39 cuatro, M46 uno, M47 dos), pero sí más cortos, de 2/3, 1 o 4/3. No están en un hueco profundo; simplemente nadie cae en 5/3. *Es suerte.*
- **Los 18.** Cuatro tienen profundidades (72, 72, 72) y cumplen la regla. Los otros 14 tienen puertas a 48 o 60, con 3 a 12 órbitas en cada una, borradas por la fase.

### 2.5 La construcción elegida · numerical

Hay nueve contenidos distintos con exactamente tres Q netos:

| Contenido | Espectros | Tres familias limpias | Cargas 1/3 encerradas | Escalar neutro con carga débil derecha |
|---|---:|---|---|---|
| **N138** | 27 | sí | **sí, por tres SU(3)** | no |
| **N130** | 9 | sí | **sí, por tres SU(3)** | no |
| N124 | 9 | sí | no | no |
| N116 y N120 | 3 + 3 | sí | no | no |
| N119 y N129 | 1 + 1 | no: 12 L y 12 e netos, y 81 campos quirales más con otras cargas | sí | **sí, 6** |
| N106 (dos) | 3 + 3 | no | no | no |

**N138 en detalle.** Grupo: color × débil × débil derecha, tres SU(3) ocultos, dos SU(2) ocultos y diez U(1).

- Fermiones: tres familias, más pares: 3 de d, 8 de L y H, 1 de e, y pares con carga eléctrica 1/3 y 2/3 que los SU(3) ocultos encierran.
- Escalares: 3 H y 3 L (son seis dobletes de Higgs, dentro de tres bidobletes), 3 pares de d, 144 neutros y otros de carga suelta.
- Masas de primer orden: por cada componente de Higgs, un up, un down y *dos* leptones cargados iguales.
- Vacío: con 57 escalares neutros encendidos se cancela D (parte de Cartan). Quedan color, débil, débil derecha, Y y los tres SU(3) que encierran, sin ningún otro U(1). El U(1) anómalo tiene traza 58,8.

No hay otra hipercarga con k_Y ≤ 1,7 que sea ortogonal a todas las raíces sin romper. La usual contiene la tercera componente de la débil derecha, y por eso solo es la hipercarga de verdad *después* de romper esa fuerza.

### 2.6 Las dos pegas · numerical, con argumento

**Débil derecha.** Un estado neutro con T₃ derecha = ±1/2 tiene B − L = ∓1. Eso es materia, y la paridad R deja la materia como fermión y borra su escalar. La única escapatoria es que d tenga también parte en los bloques ocultos y un sector girado lo devuelva: ocurre en N119 y N129. En las cinco clases limpias, los 12 escalares con carga débil derecha son los 12 componentes de Higgs. Como además esos Higgs son bidobletes, top y bottom salen iguales a primer orden. Es una conclusión de nivel árbol y de campos sin masa: un condensado de los grupos ocultos no se ha estudiado.

**Fuerzas.** A un lazo, con todos los campos de más de N138 (y los bosones derechos) a una masa común m:

| m | Escala de la cuerda | Falta en 1/α_Y | 1/α₃ − 1/α₂ (debe ser 0) |
|---|---|---:|---:|
| 10³ GeV | un acoplo diverge a 2 × 10¹² | | |
| 10¹⁰ | 5,1 × 10¹⁷ | 9,2 | +18,4 |
| 10¹³ | 3,6 × 10¹⁷ | 13,3 | +11,1 |
| 10¹⁶ | 2,9 × 10¹⁷ | 17,5 | +4,0 |
| 10¹⁷ | 2,8 × 10¹⁷ | 19,0 | +1,6 |

Mejorar una condición empeora la otra. Los umbrales de la cuerda no están incluidos.

## 3. Elegido frente a reproducido

| Elegido | Reproducido sin pedirlo |
|---|---|
| Cuatro dimensiones, la red E8 + E8 + E6*, dos giros de orden tres | Tres familias (51 de 459) |
| La paridad R como división | Encierro de las cargas 1/3 |
| Color y débil en el primer E8 (con la Y usual) | Un solo up por componente de Higgs |
| Profundidad ≥ 2 y el primer bloque SU(3)³ | Ningún U(1) de sobra en el vacío de N138 |

## 4. Límites

- La regla es suficiente, no necesaria: fuera de ella hay cuerdas sin taquión por la fase.
- Vale en el punto simétrico. Mover los campos cambia longitudes, y no he seguido el espectro lejos de ese punto.
- «Sin taquión» es a nivel árbol. A un lazo los escalares pueden recibir masas al cuadrado negativas.
- La cancelación de D usa la parte de Cartan; la de F no aplica sin supersimetría y el potencial de los escalares no está calculado.
- A mitad del encargo otro agente borró por error la carpeta temporal común. *No se ha perdido nada:* todo estaba en la rama y las listas se han vuelto a generar.

**Corrección (31 de diciembre de 2026, de [build-n138](build-n138.md), apartado 2.6).** La cancelación de D en N138 usaba el signo contrario al esperado en el término del U(1) anómalo: R17440 debe quedar como «open». Y los tres SU(3) ocultos de N138 solo encierran si sus campos de más se hacen pesados. La lista de profundidad 28 ya está completa, y en ella el escalar que falta aquí sí existe.

## 5. Fichas propuestas (títulos en inglés)

| ID | Título | Estado |
|---|---|---|
| R17321 | Open right-moving energies of (−1)^F × shift strings by turn: −1/2 without turn, −1/6 for order three with a plane still, +1/6 with all planes turned | symbolic |
| R17322 | Two independent order-three turns with zero sum leave a plane still in 6 of 8 elements, so a second label reopens the tachyon door | symbolic |
| R17323 | Depth rule: least norms of the three shifted blocks adding to 2 or more in every open door exclude the tachyon for any phase | symbolic |
| R17324 | 7043 strings with our colour and weak force and R-parity obey the depth rule on E8 + E8 + E6* | numerical |
| R17325 | None of the 63 tachyon-free divisions of M39, M40, M46, M47 obeys the depth rule | numerical |
| R17326 | Four of the 18 tachyon-free strings of build-nosusytop obey the depth rule | numerical |
| R17437 | The SU(3)³ family inside the rule: 153 strings, 459 spectra, no tachyon, 51 with three clean families | numerical |
| R17438 | N138: no superpartners, no tachyon by rule, three clean families, thirds confined by three hidden SU(3) | numerical |
| R17439 | N138 and N130 give one heavy up, one heavy down and two equal leptons per Higgs component at first order | numerical |
| R17440 | N138 has a D-flat direction (Cartan part) leaving no extra U(1) besides hypercharge | numerical |
| R17441 | In the five clean classes no neutral massless scalar carries right-handed weak charge | numerical |
| R17442 | R-parity as the division removes the scalar that would break the right-handed weak force | heuristic |
| R17443 | N138 forces do not meet at one loop with its extra fields at any one common mass tried | numerical |

R17444 a R17446 quedan libres.

## 6. Siguiente paso exacto

Buscar, *dentro de la regla*, una d cuya parte oculta devuelva el escalar del neutrino derecho en un sector girado, como en N119 y N129, pero con tres familias limpias. Es una condición que se escribe antes de calcular: un vector de norma permitida con T₃ derecha = ±1/2 e Y = 0 en el sector t con s. Si ninguna de las 153 la cumple con tres familias (ya visto: ninguna), la otra opción es que la primera E8 rompa la débil derecha con el propio desplazamiento, sin escalar. La lista de profundidad 28 ya no tiene débil derecha, pero cambia el problema por romper SU(4) hasta el color.

**Mapa**

| Modelo | Estado |
|---|---|
| Regla de profundidad (como herramienta) | vivo |
| N138 | en reserva: falla la débil derecha y las fuerzas |
| N130 | en reserva: igual, con cinco U(1) de sobra |
| N119, N129 | apartado: familias no limpias; sirven de ejemplo del escalar que falta |
| Lista de profundidad 28 (color en SU(4)) | abierto: 991 de 3259 |
| M47, división 586 | en reserva, sin tocar |
