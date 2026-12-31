> **Nota del 31 de diciembre de 2026, integración 104.** Registrado como R17127 a R17135. Un autor, sin lector.

**Qué he construido:** una superficie con una corriente de orden tres que toca varias direcciones del espacio, y la he llevado hasta cuatro. Con tres direcciones cierra. Con cuatro no: hace falta orden cuatro, y entonces cada coordenada sale doble, también el tiempo.

**Qué cambia:** la «tercera cuerda» en 4D no es una superficie con una sola corriente de orden tres, bajo las condiciones del apartado 4. Se sigue por el otro camino: el tres como giro que divide la supercuerda.

**Nuevo y comprobación:** no he encontrado en lo leído el tope «orden = número de direcciones» ni el caso de cuatro direcciones con orden cuatro. No puedo asegurar que no estén publicados. Son conocidos el modelo de tres direcciones y el de orden tres con coordenadas dobles.

# build-cubic: ¿hay una cuerda cuya superficie tenga una simetría de orden tres?

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17127 a R17135, solo propuestas. Rama `opus-5.5-high/build-cubic`. Un autor, sin revisar. Programa: [build_cubic.py](../scripts/build_cubic.py), menos de un segundo; salida: [build_cubic.txt](../data/build_cubic.txt).

## 1. En una página

La superficie es la lámina que dibuja la cuerda al moverse. En ella vive una coordenada por cada dirección del espacio. Una *corriente* une cada coordenada con un campo compañero.

1. **Paso 1.** No hay corriente. Solo hay coordenadas: 26.
2. **Paso 2.** La corriente es de orden dos. El compañero pesa 1/2. Al dar la vuelta a otro compañero gana un signo. Caben 10 direcciones.
3. **Paso 3.** La corriente es de orden tres. El compañero pesa 1/3. Al dar la vuelta gana un tercio de vuelta. ¿Cuántas direcciones caben?

**La respuesta es tres.** Se ve al juntar compañeros de direcciones distintas. Cada compañero pesa 1/3. Cada pareja descuenta 1/3, porque es el precio de su fase:

- Un compañero: 1/3.
- Dos: 2/3 − 1/3 = **1/3**.
- Tres: 3/3 − 3/3 = **0**.
- Cuatro: 4/3 − 6/3 = **−2/3**.

La regla general es k × (3 − k) ÷ 6. Con tres direcciones, los tres juntos pesan 0 y son el vacío: la cuenta se cierra. Con cuatro aparece un campo de peso negativo, y su primera vibración tiene probabilidad negativa. En la supercuerda no ocurre: sus compañeros no descuentan nada, y k de ellos pesan k ÷ 2.

**¿Y con otro orden?** Con orden N la regla es k × (N − k) ÷ (2N), y el tope es N direcciones. Para cuatro hace falta al menos orden **cuatro**, con una corriente de espín 11/8. La he construido. Cierra solo si cada coordenada X trae una gemela Y que gira con ella. Como X incluye el tiempo, Y trae un **segundo tiempo**.

**Qué se vería.**

- En el primer nivel hay partículas sin masa de espín 1, sin normas negativas. Con los dos lados sale un gravitón.
- Pero salen dos copias, porque hay dos coordenadas por dirección.
- En el primer nivel con masa hay 6 estados de norma negativa entre 30. *No es una teoría sana.*

**Qué falla: la idea o el ejemplo.** Falla la idea de «una sola corriente de orden tres para las cuatro direcciones». No falla la de un tres en la superficie: queda fuera lo que tenga varias corrientes o fases que no sean un número.

## 2. Lo que ya se sabía

| Hecho | Fuente |
|---|---|
| Las corrientes de espín 4/3 cierran, con contenido crítico 10 | [hep-th/9310131](https://arxiv.org/abs/hep-th/9310131) |
| Hay un modelo con tres direcciones y contenido 5, gravitón y sin normas negativas a nivel árbol | la misma, sección 4 |
| Hay otro con tres direcciones y contenido 7, y otro con contenido 8 y coordenadas X ± iY | la misma, apéndice B |
| «La existencia de una versión crítica con cuatro dimensiones sigue abierta» | la misma, resumen |
| El recuento de un lazo de este caso admite como mucho cuatro dimensiones con toda la simetría | [hep-th/9311021](https://arxiv.org/abs/hep-th/9311021), nota b |

*Qué vino después.* INSPIRE da 7 trabajos que citan el primero y 3 que citan el segundo. Por el título, ninguno construye la versión de cuatro dimensiones. Solo he mirado los títulos.

Mi tope de tres y el «como mucho cuatro» no chocan. Aquel sale de contar estados, no de una corriente construida. El mío exige la corriente. *Lectura mía.*

## 3. El intento con orden tres y cuatro direcciones

G± = ε±·∂X + s±. Los ε± son los compañeros, de peso 1/3 y con índice del espacio-tiempo. Los s± son lo que haga falta para cerrar.

1. **Una sola fase.** X es libre e independiente del interior. Por eso, si G gana una única fase, la ganan también los compañeros entre sí. *(a mano)*
2. **Todo queda fijado.** Con una fase única y sin pesos negativos, la función de cuatro compañeros es (x(1−x))^(−2/3) × [g₁₂g₃₄(1−x) + g₁₄g₂₃x]. Solo depende del número de direcciones. *(simbólico)*
3. **Primer fallo.** De ahí salen los pesos k(3 − k)/6 y una corriente escalar de norma D(3 − D)/3. Vale 0 con D = 3 y −4/3 con D = 4. *(simbólico, dos cuentas que coinciden)*
4. **De qué está hecho el compañero en 4D.** Es el espinor de seis fermiones, de peso 3/8, por un campo de peso −1/24: 3/8 − 1/24 = 1/3. Ese −1/24 es el precio de meter cuatro donde caben tres. *(simbólico)*

El signo del tiempo no interviene: el cálculo usa solo escalares de Lorentz. Por eso el fallo no es el conocido de la dirección temporal, que las ligaduras quitan.

**¿Y si se aceptan pesos negativos?** La corriente evidente pide dos valores distintos del mismo coeficiente: a² = 1/8 para que salga la energía y a² = 1/4 para que no quede una corriente de carga. Con D = 3 basta el primero, y se recupera el modelo publicado. *(simbólico, solo para esa forma)*

## 4. El vecino: orden más alto

**Sin coordenadas dobles no cierra, para ningún orden.** *(a mano, con los números comprobados por programa)*

1. Para que la corriente dé la energía, cada parte de la energía debe salir con coeficiente 1. La de los compañeros sale con **1/2**.
2. La otra mitad tiene que venir de s±. El escalar más ligero que toca esos campos pesa 3/2.
3. En una corriente de espín 11/8 + d no cabe si d ≥ 0, y d ≥ 0 es justo «orden cuatro o más».
4. Así que el orden tres tendría sitio pero da pesos negativos, y el orden cuatro o mayor da pesos buenos pero no tiene sitio.

**Con coordenadas dobles sí cierra.** Si el interior tiene vectores propios, G± = ε±·∂(X ± iY). La segunda mitad la pone Y.

| Orden | Espín | Direcciones, como mucho | Contenido |
|---|---|---|---|
| 3 | 4/3 | 3, dobles | 8 (publicado) |
| 4 | 11/8 | 4, dobles | 11 = 4 + 4 + 3 |
| 6 | 17/12 | 6, dobles | 17 |

- La regla es: espín 3/2 − 1/(2N) y contenido 3N − 1. Es la superficie con dos supersimetrías y contenido 3N a la que se quita su corriente de carga. *(simbólico)*
- Con orden cuatro, Y tiene que ser un vector libre. Si sus componentes no conmutaran, quedaría un término de más. Lorentz le da el mismo signo que a X, y de ahí el segundo tiempo. *(a mano)*
- En el orden seis, cuatro direcciones dobles dejan un interior sin elegir. No lo he completado.

**El operador S de core-order3** es de esta familia: dos supersimetrías y contenido 6. Al quitarle la carga queda N = 2 y espín 5/4, con tope de dos direcciones. Por eso no podía llevar las cuatro. *(simbólico)*

## 5. Las primeras partículas, con orden cuatro

Momento solo en X. El primer nivel se fija para que el vector no tenga masa, así que eso está impuesto.

| Nivel | Estados | Físicos | Norma + | 0 | − |
|---|---|---|---|---|---|
| Sin masa | 4 | 3 | 2 | 1 | 0 |
| Primero con masa | 60 | 30 | 12 | 12 | **6** |
| Control: el mismo, con todos los signos + | 60 | 30 | 30 | 0 | 0 |

*(numérico; el programa comprueba también dos relaciones del álgebra)*

- **Espín 1 sin masa:** sí, con sus dos polarizaciones, para cada carga ±1.
- **Gravitón con los dos lados:** sí a nivel árbol, pero hay dos campos de espín 2 por lado. Varios gravitones no se acoplan entre sí de forma sana: [hep-th/0007220](https://arxiv.org/abs/hep-th/0007220), resumen.
- **Ni bosones ni fermiones:** los compañeros ε±, con fase de un tercio o un cuarto. Viven en la superficie. En el modelo publicado de tres direcciones, al espacio solo llegan bosones y fermiones. En el de orden cuatro no lo he calculado.
- **El contenido crítico de orden cuatro** no lo conozco. Las normas negativas indican que 11 es demasiado para este primer nivel.

## 6. Los tres costes y la mano

- **¿Aparece 1/6?** De dos formas, y ninguna es el coste de una partícula. Con orden tres es la unidad de k(3 − k)/6. Con orden seis es el descuento de cada pareja de compañeros.
- **El primer coste de orden tres es 1/3**, como se sabía. El 1/6 del tercer paso no sale de aquí.
- **Versión con un lado de 24:** no hay un lado de cuatro direcciones sano que unirle. No calculo su materia. En el modelo de tres direcciones no hay mano que distinguir, porque la quiralidad no existe en un número impar de dimensiones.

## 7. Límites

- Una sola pareja de corrientes G±, con una fase que es un número. Quedan fuera varias corrientes y fases que mezclan campos, como el caso K = 8.
- Compañeros de peso entre 1/4 y 1/2, e interior sin pesos negativos.
- Cuatro coordenadas planas y libres, con Lorentz completa.
- El apartado 4 supone que G⁺G⁻ da solo la energía, sin otra corriente de espín 1 o 2.
- La parte «no cierra» sin dobles supone que Lorentz solo gira X y los compañeros. La necesidad de un segundo tiempo está razonada para orden cuatro exacto.
- Todo a nivel árbol. No hay lazos ni fantasmas de la superficie.
- **Frases de la lista que rompe:** las reglas dejan de ser locales, y el orden cuatro añade un segundo tiempo.

## 8. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R17127 | Partners of an abelian spin-4/3 current along k different directions have joint weight k(3-k)/6, so non-negative internal weights allow at most three flat directions | symbolic |
| R17128 | For order N the weight is k(N-k)/(2N): at most N directions, and four need order at least four | symbolic |
| R17129 | The Lorentz scalar current made of order-3 partners has norm D(3-D)/3, zero in D = 3 and -4/3 in D = 4 | symbolic |
| R17130 | In D = 4 the weight-1/3 partner is the spinor of six fermions (3/8) times a field of weight -1/24 | symbolic |
| R17131 | One abelian current pair on four single coordinates cannot give only the energy when its order is four or more: the partners supply half their energy and the 3/2 scalar does not fit | symbolic, by hand |
| R17132 | The order-4 current of spin 11/8 closes with content 11 on four doubled coordinates; the second set is a free Lorentz vector and brings a second time | symbolic, by hand |
| R17133 | The doubled family has spin 3/2 - 1/(2N) and content 3N - 1: the N = 2 algebra with its charge removed; N = 3 is the published c = 8 case | symbolic |
| R17134 | The doubled order-4 string has a clean massless vector and 6 negative norms among 30 physical states at the first massive level, for zero momentum along the second set | numerical |
| R17135 | The cross-plane current S of core-order3, with its charge removed, has order two and spin 5/4 and carries at most two directions | symbolic |

## 9. Siguiente paso exacto

No seguir con una sola corriente. El tope de tres sugiere una prueba corta para el camino del giro. En el modelo que cierra, los tres compañeros forman un triplete de SU(3), y el producto de los tres es el vacío. Es la misma regla que une tres quarks. La pregunta: en M30, ¿actúa una corriente así sobre los tres planos internos, y prohíbe algún acoplamiento que hoy se da por permitido? *Es una idea, sin comprobar.* Si no prohíbe ninguno, esta vía se cierra.
