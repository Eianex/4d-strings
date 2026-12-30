**Decisión en 4D que cambia: M57 no pasa a cuerda de trabajo de la versión A; queda en reserva. El campo que le faltaba sí tiende a encenderse solo. Pero, en el mismo punto, los escalares con color tienden a encenderse más que él, y eso rompería la fuerza fuerte.**

# core-m57: ¿apaga M57 sus últimas fuerzas por sí sola?

> **Nota del 30 de diciembre de 2026, integración 68.** Según `core-fzero`, aunque solo el triplete oculto tuviera masa² negativa no bastaría: con F = 0 los 15 campos restantes no caben encendidos a la vez y queda una fuerza más sobre la materia (R11868, R11869). Hacen falta dos masas² negativas. M57 sigue en reserva.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R11840 a R11851, solo propuestas. Rama `opus-5.5-high/core-m57`. Un autor, sin revisar, a un lazo y en el punto simétrico. Programa: [core_m57.py](../scripts/core_m57.py); salida: [core_m57.txt](../data/core_m57.txt).

M57 es la clase 2 de una línea de `core-triple`, que allí se llama M56.

## 1. En una página

**De dónde venimos.** La versión A de la ley (el signo y el tercio, en los tres planos) da una cuerda con tres familias y k_Y = 5/3: M57. Sus fuerzas de más se apagan encendiendo 18 campos neutros. Quince se encienden gratis. Los otros tres son los tres colores de una fuerza oculta de tipo SU(3); los llamo *el triplete*. Encenderlos cuesta energía. Solo ocurre si un lazo cuántico les da masa² negativa, como al Higgs.

**Paso 1. La masa² tiene dos partes.** La cuerda puede cerrar el tiempo de 36 maneras.

1. En 32 giran los tres planos internos. Dan un número fijo, que solo depende de las cargas.
2. En 4 no gira ninguno. Son la cuerda sin girar sobre el toro. Su parte depende del tamaño de los planos.

**Paso 2. Los números.** Uso como unidad g² M_s² ÷ (8π²), es decir, 0,0127 g² M_s². L² es el tamaño de un plano, con 1 en su punto más simétrico. El plano 1 lleva la línea de Wilson. Tomo L² = 1,5 en él y 1 en los otros dos.

| Masa² del triplete | Parte girada | Parte del toro | Total |
|---|---|---|---|
| En los planos 2 y 3 | +2 | −6,57 | **−4,57** |
| En el plano 1 | +2 | −5,19 o −1,22 | **−3,19 o +0,78** |

**Paso 3. Por qué hay dos números en el plano 1.** La energía baja si ese plano encoge. Un campo sobre una cuesta no tiene una masa única: depende de qué se deja fijo al encenderlo. En los planos 2 y 3 no hay cuesta, y el número es único.

**Paso 4. La respuesta a la pregunta.** En los planos 2 y 3 el triplete **sí** tiene masa² negativa, sin ambigüedad. En el plano 1 el signo no está decidido. Hacen falta los tres planos: cada uno enciende un color distinto. Con dos queda viva la fuerza que toca a los quarks.

**Paso 5. Lo que no debía pasar.** La misma cuenta vale para los otros escalares sin girar.

| Campo, planos 2 y 3 | Girada | Toro | Masa² |
|---|---|---|---|
| Neutros y de carga 1/2, dobles de una fuerza oculta | −4 | −6,57 | −10,57 |
| Neutro solo | −2 | −7,87 | −9,87 |
| Dobletes de Higgs | +1 | −7,87 | −6,87 |
| **Tripletes de color**, cargas −1/3 y 1/6 | 0 | −5,26 | **−5,26** |
| Triplete oculto, con sus compañeros de carga 1/2 | +2 | −6,57 | −4,57 |

En esos dos planos **son negativos todos**: 68 de 68. Los tripletes de color lo son más que el triplete oculto.

**Veredicto.** El signo que se pedía sale, pero no sirve: el mismo empuje rompe el color y el electromagnetismo. El punto simétrico de M57 no puede ser nuestro vacío. No he demostrado que ningún otro punto lo sea.

**Lo primero que falla.** La masa² negativa de 18 tripletes de color, en los planos 2 y 3.

**Qué añade a la ley 26 → 10 → 4.** Nada a la cuenta. Dice qué precio paga la versión A: sin supersimetría interna, un lazo empuja a todos los escalares cargados, también a los que deben quedarse quietos.

| | Qué |
|---|---|
| **Impuesto** | las cinco frases de la versión A; la línea; el sitio de color, débil e hipercarga; los tamaños de los planos; el punto simétrico |
| **Observado y usado** | el color y el electromagnetismo no están rotos; no hay otra fuerza de largo alcance sobre la materia |
| **Deducido** | parte girada +2; parte del toro negativa en los planos sin línea; el triplete y los tripletes de color, negativos a la vez |
| **Primer fallo** | tripletes de color con masa² negativa |
| **Contraejemplo que lo tumbaría** | un mínimo con los otros campos encendidos donde los tripletes de color tengan masa² positiva |

## 2. Cómo sale cada parte

**La parte girada** *(numérico, exacto; fórmula de `core-min`)*. Es un producto de dos cosas: la carga del campo y una suma sobre los estados sin masa, carga × giro en el plano. Bosones suman, fermiones restan. En las 16 coordenadas de E₈ × E₈, y tras promediar los tres tipos de punto fijo, la suma es

        I = (0, 24, 24, 24, 24, 0, 0, 0 ; 0, −12, 0, 0, 0, 0, 0, 12)

1. El triplete es, por ejemplo, P = (1, 1, −1, 1, 1, 1, −1, 1)/2 en el primer E₈.
2. P · I = 24 × (1 − 1 + 1 + 1)/2 = 24.
3. En estas unidades se divide por 12. Queda **+2**.

Las tres clases de punto fijo pesan distinto. Con el tercio solo, dos dan cero y una da 54 en cuatro cargas.

**La parte del toro** *(numérico)*.

1. Sin girar, el campo es una línea de Wilson continua, salvo una rotación. Su masa² es la curvatura de la energía al moverla.
2. Se divide por tres: la operación completa tiene orden 6, y la del toro sin girar, orden 2.
3. **El signo, a mano.** Con el toro grande manda la materia sin masa de D = 10. Los bosones pesan 28 y los fermiones 16 + 16 + 32 = 64. Ganan los fermiones: 8 × (28 − 64) = −288. El programa da −288 para los tres tipos de campo.
4. A tamaño fijo, esta parte cae como 1/L² cuando el plano crece. Por eso el +2 acaba ganando.

**Según el tamaño, con los tres planos iguales:**

| L² | 1,3 | 1,5 | 2 | 3 | 4 | 6 |
|---|---|---|---|---|---|---|
| Triplete oculto, planos 2 y 3, tamaño fijo | −2,56 | −2,71 | −2,32 | −1,19 | −0,43 | +0,39 |
| Triplete de color, mismo caso | −3,32 | −3,44 | −3,29 | −2,50 | −1,91 | −1,27 |

En los once juegos de tamaños mirados, siempre que el triplete oculto es negativo en estos planos, **el de color lo es más**. En el plano 1 no: allí el de color sale entre +5,5 y negativo, según tamaño y definición.

## 3. Qué es ambiguo

- **La cuesta del tamaño.** Hay dos definiciones razonables: seguir el camino más corto en el espacio de campos, o dejar fijo el tamaño del plano. Difieren en (g²/4) × L² × (pendiente de la energía). En un plano en reposo, L² = 1, coinciden.
- Con planos grandes la primera definición da números enormes, −214 con L² = 6. No es masa del triplete: es la energía de vacío de D = 10 por el volumen.
- **El plano 1 no tiene reposo entre los tamaños mirados.** La energía baja hasta la zona del taquión, L² < 1,24. Eso ya es un problema por sí solo.
- **El dilatón.** Al campo encendido no le cambia la fuerza de 4D, así que no hay término cruzado con él en esta cuenta. Pero la energía es positiva, V = 0,17 M_s⁴, y no hay vacío estático. Un término de curvatura del espacio sería de orden (g²/4) × V: 3,4 en estas unidades. Es comparable a las masas. **Los números son la curvatura de la energía, no masas medidas en un vacío.** Un término común a todos no cambiaría el orden entre el triplete oculto y el de color.

## 4. Con los 15 campos gratis encendidos

*Orden principal; no he calculado el mínimo.*

1. **Ninguno da masa al triplete a primer orden.** Hay 0 términos de tres campos sin girar de 54 productos posibles. Tampoco a los tripletes de color: 0 de 162.
2. En los campos gratis sin girar la parte girada se cancela: +2 + 2 − 4 = 0. La del toro no. **También ellos tienen masa² negativa**, −6,57 cada uno, y nada a nivel árbol los frena. Se irían lejos, hasta valores del tamaño de la cuerda.
3. Para valores pequeños el signo del triplete se conserva, por continuidad. Para los valores a los que llegarían, **no lo sé**.
4. Otros campos encendidos mueven el equilibrio de cargas y pueden sumar o restar a las masas de aquí, incluidas las del color. Falta ese cálculo, con los campos de los puntos fijos.

**Los tres colores a la vez.** Las tres cargas del triplete tienen producto 2 consigo mismas y 1 entre ellas. Para que se enciendan las tres, cada |masa²| debe superar un cuarto de la suma de las tres. Con −3,19, −4,57 y −4,57: 12,33 ÷ 4 = 3,08. Se cumple por poco. Con +0,78 en el plano 1 no se cumple.

## 5. Si solo se encienden los 15

Quedan un SU(3) oculto y una fuerza de tipo electromagnético. Restándole hipercarga hasta que el Higgs no la note, su carga X es: 1/2 en Q, −1/2 en los antiquarks u y d, 0 en los tres L netos y 3/2 en el antielectrón. En los quarks es el número bariónico: el neutrón y el protón llevan 3/2. El Higgs no la rompe y además prohíbe la masa directa del electrón. Con su peso, 2|X|² = 12, cada nucleón la nota como la fuerza sobrante de M55: unas 10³⁶ veces la gravedad *(estimación de `core-m55`, misma normalización: 12 ÷ (3/2)² = 16/3)*. **Está excluida.** El SU(3) oculto solo no lo estaría: si se hace fuerte, confina.

**¿Otra salida sin elegir a mano?** Tres tripletes ocultos forman un compuesto neutro con X = 3. Si se condensara, rompería X. Pero con toda su materia ligera el SU(3) oculto no se hace fuerte a baja energía: 11 − 36/3 − 12/6 = −3. Haría falta que parte de esa materia pesara. *Idea, sin cálculo.*

## 6. Comprobaciones

- M52 sale igual que en `core-min`: −6, +3, −1 y +2.
- Las direcciones de fuerza dan cero en la parte girada, por debajo de 10⁻³¹.
- Las dos partes se transforman como deben: errores por debajo de 10⁻²⁸ y 10⁻¹³.
- Sin línea, la energía repite la tabla de `core-m50`: 0,1955 en L² = 1. En L² = 2 sale 0,4639 donde decía 0,4652; aquí la cola está sumada estado a estado.
- El taquión aparece entre L² = 1,23 y 1,25, donde decía `core-m50`: 1,24.
- Con otra malla de integración, las masas cambian menos de 0,02.
- **Signo relativo de bosones y fermiones de la cuerda en la parte girada,** que `core-min` dejó sin prueba independiente: con los dos periódicos, sus dos aportaciones son la misma función con signos opuestos y se anulan. La supersimetría de la superficie de la cuerda lo exige. *A mano.*
- **Error propio corregido.** Un redondeo perdía los estados con enrollamiento y no dejaba ver el taquión. Los números de aquí son posteriores. Cambió sobre todo el plano 1.

## 7. Correcciones y límites

- **R11714 y «contraejemplo» de `core-triple`:** la masa² del triplete no es el dato que decide. Es negativa en dos planos; decide el color.
- **`core-m50`, «mínimo local»:** vale para los tamaños del toro en el punto E₆. En el punto SU(3)³, los campos cargados sin girar de M50 ya reciben −9,2 de la parte del toro. En el E₆ no lo he calculado.
- `core-m55` acertó en el signo que esperaba a mano para el toro grande.
- He calculado los 102 escalares complejos sin girar. **Los 135 de los puntos fijos, no.** Entre ellos hay más con color.
- «Rompería el color» es una pendiente en el punto simétrico, no un vacío hallado.
- He recorrido el campo B del plano 1, y formas con B = 0 del plano 2, solo en pocos puntos: los signos no cambian.
- No he abierto literatura. No presento nada como nuevo.
- Ejecutado: los cinco mandatos de `core_m57.py`, unos diez minutos, y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11840 | One-loop mass squared of an untwisted scalar in a one-line daughter of M50: turned part P.I (a number) plus one third of the curvature of the torus energy along the conjugate Wilson line | symbolic; pieces checked by code |
| R11841 | M57: turned part of the hidden triplet is +2 in g^2 M_s^2/(8 pi^2), the same in the three planes; I = (0,24,24,24,24,0,0,0; 0,-12,0,0,0,0,0,12) | numerical, exact |
| R11842 | M57, planes without line at rest (L^2 = 1), plane of the line at 1.5: the hidden triplet has mass squared -4.57, with no ambiguity from slopes | numerical |
| R11843 | M57, plane of the line: -3.19 along the geodesic, +0.78 at fixed size; the sign is not defined because that plane is not at rest | numerical |
| R11844 | In the planes without line all 68 untwisted complex scalars of M57 are negative at that point, 18 of them colour triplets at -5.26 | numerical |
| R11845 | In the eleven sets of sizes tried, whenever the hidden triplet is negative in a plane without line the colour triplets are more negative | numerical, no proof |
| R11846 | The energy of M57 falls as the plane of the line shrinks from L^2 = 3 to 1.3 with the others at rest; a tachyon appears below 1.24 | numerical |
| R11847 | No cubic untwisted term gives mass to the hidden triplet or to the colour triplets when the neutral fields are on | numerical, complete list of untwisted terms |
| R11848 | The free untwisted fields of M57 have zero turned part in total and a negative torus part: they run away from the symmetric point | numerical, symbolic for the first half |
| R11849 | With only the 15 free fields the extra charge X left is baryon number on quarks, 0 on the net L and on all Higgs doublets, 3/2 on e; its massless photon is excluded | numerical charges; estimate of the force from R11684 |
| R11850 | The composite of three hidden triplets has X = 3; hidden SU(3) with all its light matter has 11 - 12 - 2 = -3 and is not strong at low energy | numerical count; idea |
| R11851 | M57 goes to reserve: the one-loop push that would switch on its hidden triplet also breaks colour at the symmetric point | verdict |

R11852 a R11859 quedan libres.

**Mapa.** M57: **en reserva**; los escalares con color tienen masa² negativa a un lazo en el punto simétrico.

**¿Le queda candidata a la versión A sola?** Ninguna probada: las clases 27, 10, 14, 25 y 34 dejan de 3 a 9 fuerzas de más con los campos gratis, y su parte del toro no está calculada.

**Siguiente paso.** Seguir con la versión B como línea de trabajo. Si se vuelve a la A, un solo cálculo: la energía a un lazo de M57 a lo largo de sus campos gratis sin girar, con el color puesto como prueba. Si el triplete de color sigue negativo en el mínimo, M57 cae.
