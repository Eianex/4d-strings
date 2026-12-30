# core-samethree: ¿puede la ley contarse con un solo tres?

**Decisión en 4D que cambia: no se busca nuestra cuerda atando el color al giro. Se siguen contando dos treses.**

- **Eslabón de la ley que decide:** paso 3 (el tercio) y «cargas y materia salen de la misma estructura».
- **Impuesto:** cuerda cerrada, D = 4, una operación, color a nivel 1. Y la frase nueva: *un solo tres*, el del color y el del giro.
- **Deducido:** qué materia permite, qué partícula nueva trae siempre y qué redes quedan fuera.
- **Seguir o cerrar:** **no se adopta hoy.** Se cierra con la red E6 (con el tercio o con el sexto) y en las 41 cuerdas guardadas. Queda una sola puerta, sin ejemplo.

## Para el propietario

**La idea.** Una sola operación hace dos cosas a la vez: gira el espacio interno un tercio y cambia el color un tercio.

**La regla, por pasos.** Cada partícula lleva dos números, de tres en tres: su color y su clase de giro. *Un solo tres* quiere decir que son el mismo número.

1. Las fuerzas no giran: 0. Luego no tienen color cruzado. *El color es siempre una fuerza aparte. Nunca se une a la débil en una mayor.*
2. La materia que gira un tercio: 1. *Lleva color.*
3. El electrón no tiene color: 0. *Tiene que nacer en un punto fijo, donde los números puedan compensarse.*

**¿Hay sitio para el electrón?** Con la red E6 hay que resolver una cuenta de tres en tres: a² + c² = 0. Los cuadrados solo valen 0 o 1. Las sumas posibles son 0, 1 y 2, y solo da 0 si a = c = 0, que es el sitio de las fuerzas. **No hay sitio: con E6 no hay leptones.** Con la otra red, A2 + A2 + A2, hay cuatro cuadrados, uno restando: 1 − 1 = 0, y sí lo hay.

**Lo que siempre aparece.** Un quark raro que solo tiene color: ni carga eléctrica ni fuerza débil.

- Unido a quarks normales da una partícula suelta de carga 1/3 o 2/3. Ninguna fuerza oculta lo puede encerrar, porque no siente ninguna.
- Pesa como mucho 1,15 veces la masa de la cuerda, unos 10¹⁸ GeV. La más ligera con carga en tercios **no se desintegra nunca**.
- No se ha visto ninguna. Tampoco está excluido: tan pesada no se puede fabricar, y basta con que el universo no la hiciera al principio.

**¿Protege al protón?** No. Tres quarks suman 3, que es 0, como el positrón. *Solo desaparece una vía: el portador que cambia quark por leptón no existe.*

**¿Da tres familias?** No.

| ¿Qué SU(3) puede ser nuestro color? | Cuerdas | Resultado |
|---|---|---|
| Red E6, tercio | 2 | no: faltan leptones |
| Red E6, sexto | 24 | no: faltan leptones |
| Red A2 + A2 + A2, color atado al *toro* | 15 | no: cada quark trae un doble con el color contrario |
| Red A2 + A2 + A2, color atado al *giro* | 1 de esas 15 | hay leptones, pero las cargas no salen |

**Qué significa para 26 → 10 → 4.** *Un solo tres* se puede decir sin contradicción, pero cuesta: se pierde E6, y con ella el sexto y las familias de tres en tres. No explica el 4. **Mejor mantener dos treses.**

*Confianza: pruebas a mano mías, sin revisar; comprobadas con cuentas exactas en las 41 cuerdas.*

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R14060 a R14069, propuestas. Nivel árbol. Programa: [core_samethree.py](../scripts/core_samethree.py). Salida: [core_samethree.txt](../data/core_samethree.txt). Sin pretensión de novedad.

## 1. Las dos pruebas de core-needs3

Leídas y rehechas desde cero. **Las dos se mantienen, con hipótesis.** Las dos salen más fuertes de lo que decían.

### 1.1 Prueba 1.2: con una derecha de solo doses, el color cierra a la izquierda (R14060)

**Se mantiene.** Los tres puntos dudosos:

| Duda | Respuesta |
|---|---|
| ¿Derechas giradas? | Sean A los operadores puramente derechos de la cuerda de partida y G la imagen derecha del grupo. La cuerda dividida contiene A^G, los que G deja quietos. Su dimensión total es \|G\|² · \|L\*/L\|, aunque el giro no cierre solo por la derecha. Si además entran sectores girados, se divide por un cuadrado entero. Sigue siendo potencia de dos |
| ¿Todo orden divide a una potencia de dos? | Sí. Las clases sencillas forman un grupo cuyo tamaño divide a la dimensión total, y el cociente es un entero algebraico. Si es racional, es entero. No cabe un orden 3 |
| ¿Espinores? | La parte de espín es una red D4, de discriminante 4. La proyección es de orden 2. Solo doses |
| ¿El grupo actúa en los dos lados? | No importa: izquierda y derecha tienen las mismas clases. **Solo cuenta la imagen derecha** |

*Hipótesis que hay que escribir:* derecha racional; vacío único; nivel del color no múltiplo de 3; y que A^G sea racional, resultado estándar para grupos resolubles. *Consultado solo el resumen de [arXiv:1507.03306](https://arxiv.org/abs/1507.03306) (dimensión global de un cociente) y de [math/0203060](https://arxiv.org/abs/math/0203060) (categorías de fusión); los enunciados exactos los cito de memoria.*

**Mejora.** El grupo entero no tiene que ser de solo doses. Un desplazamiento de orden 3 que solo toque la izquierda no cambia nada.

### 1.2 Prueba 1.3: el enlace trae cargas en tercios (R14061)

**Se mantiene, con un hueco pequeño.** «Hasta 2ʳ» supone que los denominadores están acotados. Es automático si la derecha es racional: hay un número finito de clases y de generadores. Con derecha irracional hay que añadir «o no están acotados».

**Prueba más corta, y más fuerte, con derecha racional.**

1. Con enlace, el centro del color es la identidad sobre todo operador puramente izquierdo.
2. El vacío desplazado por ese centro es entonces una clase permitida, J, de orden tres. Y toda clase izquierda aparece emparejada con una derecha.
3. Luego existe el estado que a la izquierda lleva *solo* eso. A nivel 1 es un triplete de color con Y = 0, sin fuerza débil y **sin ninguna carga oculta**.
4. Su carga suelta es 1/3. No hace falta mirar denominadores.

**Corrección a R14002.** Decía «salvo centros ocultos de orden tres». Con derecha racional esa salvedad **sobra**: el estado J no siente ninguna fuerza oculta, y nada oculto puede encerrarlo.

La prueba 1.1 (cargas enteras a toda masa ⇒ todo cierra a la izquierda) también la he seguido. No encuentro fallo.

### 1.3 Control con la mezcla oculta de Astra (R8398)

- En su cuerda, J sola tiene fase −5/12. Con la parte oculta W, la pareja (J, W) tiene fase 0 y norma 4. *Comprobado en fracciones.*
- Así que (J, W) es un vector puramente izquierdo **con trialidad**. El color cierra a la izquierda y **no está enlazado**, como manda 1.1. La norma 4 es su 17/3.
- En una cuerda enlazada ese truco no puede funcionar. El estado del punto 3 no lleva carga oculta, y mezclar Y con lo oculto no cambia su 1/3.
- La anomalía y la masa de esa Y quedan con ella.

## 2. La cuerda más sencilla: E6 × SU(3) × E8

Más otro E6, el del toro. La operación, sobre las cargas, es exactamente el centro de ese SU(3). Llamo t a la trialidad.

| De una mano | Copias | t |
|---|---:|---:|
| Fuerzas | – | 0 |
| (27\*, 3\*; 1), sin girar | 3 | 2 |
| (27, 3\*; 1), punto fijo | 3 | 2 |
| (1, 3; 27) + (1, 3; 27\*), punto fijo | 3 | 1 |

- **¿Es este SU(3) el color?** Puede llevar color, pero *toda* la materia lo lleva: 486 tripletes y 486 antitripletes, 0 estados sin color. No hay electrón, neutrino ni Higgs de una mano.
- **¿Y si el color está dentro de E6?** Entonces el SU(3) enlazado es una fuerza de familias, de tres en tres, y el color ya no es el enlazado. Dentro de E6 el color cierra con sus propias piezas. *Es la cuerda corriente con dos treses.*

## 3. La regla general

### 3.1 Dos maneras de estar enlazado (R14062)

El compañero derecho de J puede ser de dos tipos:

- **Atado al giro.** El centro del color es el tercio de vuelta. La materia sin girar lleva color.
- **Atado al toro.** El centro del color es la clase del momento interno en un plano. La materia sin girar no lleva color. *Aquí no hay un solo tres: el giro tiene otro.*

**El color enlazado es siempre un factor SU(3) entero y aparte** (R14063). Si estuviera dentro de una fuerza mayor, esa fuerza tendría portadores con trialidad. Serían operadores izquierdos con trialidad, contra el enlace. Vale también para portadores pesados que sean puramente izquierdos.

### 3.2 Con la red E6 no hay leptones (R14064)

**Hipótesis.** Derecha E6 con giro (1,1,1)/3 o (1,1,2)/6. Color enlazado a nivel 1. La izquierda es cualquiera, con todos los desplazamientos que solo la toquen a ella.

**Prueba.**

1. Las clases de orden tres son 27: (c, k, r), con c el toro, k el giro y r la fase. Su peso, en tercios, es −c² + k r.
2. J pesa 1/3. Se puede llevar a (0, 1, 1).
3. Lo que no ve el color son las clases (c, k, −k), de peso −(c² + k²).
4. Una partícula sin masa pide peso entero: c² + k² = 0 de tres en tres. Solo c = k = 0.
5. Esa es la clase de las fuerzas en la parte de tres. Ahí no hay saldo de una mano. Con el sexto queda la media vuelta sola, y su clase es igual a su contraria: las dos manos empatan. ∎

*Además*, los dos conjuntos con color son iguales a sus contrarios en todas las demás cargas. Por cada (3, X) hay un (3, −X). Tampoco sale un Q solo con Y = +1/6.

**Alcance.** A nivel 2 el argumento no vale: ahí la cuenta tiene soluciones. M56 y M60 usan E6. Su color a nivel 1, puesto que tienen leptones, **no puede ser el enlazado**.

### 3.3 Con A2 + A2 + A2 (R14065, R14066)

El peso es c₁² + c₂² + c₃² + k r. Sea n el número de planos con c distinto de 0. Las 27 clases de punto fijo aparecen una vez; la clase sin girar, tres.

**Atado al toro: se cierra.** Cambiar c₁ por −c₁ es una simetría del lado derecho que solo cambia el color. Luego cada (3, X) viene con un (3\*, X), de la misma mano. Un Q con Y = 1/6 trae un (3\*, 2) con Y = 1/6, que no es su espejo sino otro quark con mano. No se observa. *Vale para cualquier izquierda.*

**Atado al giro: la puerta abierta.** Con J en (c = 0):

| Clase | Cuántas | Color | Resto |
|---|---:|---|---|
| sin girar | 1, tres copias | 1 | A |
| punto fijo, n = 0 | 1 | 1 | contrario de A |
| punto fijo, n = 1 | **6** | **0: leptones** | |
| punto fijo, n = 2 | 12 | 2 | por cada X, también −X |
| punto fijo, n = 3 | 8 | 1 | |

*Los leptones nacen en seis clases: tres planos por dos sentidos.* Es una cuenta de sitios, no de familias.

**Consecuencia nueva.** El conjunto n = 2 es igual a su contrario. Con N familias netas trae **al menos N parejas de quarks con la carga cambiada**:

- si ahí viven los antiquarks, antiquarks de carga +2/3 y −1/3, y sus espejos;
- si ahí viven los Q, dobletes con Y = −1/6, y sus espejos.

Todas llevan carga suelta en tercios. No tienen masa en el punto simétrico; tendrían que ganarla con campos neutros.

## 4. Qué dice de lo observado (R14067)

| Pregunta | Respuesta |
|---|---|
| Quarks frente a leptones | Los quarks usan el tercio; los leptones lo compensan. *Es una regla, no una razón de que existan* |
| Número de familias | **No lo fija.** En la puerta abierta las copias no vienen de tres en tres |
| Protón | **No protegido.** La regla del giro es la del color; no añade nada. u u d e la cumple. Sí desaparece el portador que une color y leptón |
| Resto exacto de tres | Sí, pero de *carga suelta*. Hace estable a la más ligera con carga en tercios |

**La partícula que solo tiene color.**

- *Masa.* Peso izquierdo 1/3 + 1 = 4/3. α′M²/4 = 4/3 − 1 = 1/3, es decir M = 1,155/√α′. El lado derecho tiene ese escalón: un punto fijo más una vibración de 1/3, o un momento de 1/3. Con 1/√α′ cerca de 9·10¹⁷ GeV son unos 10¹⁸ GeV. *Es un techo:* en las cuerdas concretas suele haberlas sin masa.
- *Suelta.* El color la une a quarks corrientes. El conjunto tiene carga en tercios y nada más lo encierra.
- *Estable.* La más ligera de carga no entera no tiene a qué pasar. Dos opuestas sí se aniquilan.

**Lo que excluyen las búsquedas** (resúmenes abiertos):

- CMS, [arXiv:2402.09932](https://arxiv.org/abs/2402.09932): excluidas hasta 640 GeV con cargas desde e/3, para la producción que supone.
- Gotas de aceite, [hep-ex/9910064](https://arxiv.org/abs/hep-ex/9910064): menos de 4,7·10⁻²² por nucleón.
- [PDG 2025, Free Quark Searches](https://pdg.lbl.gov/2025/listings/rpp2025-list-free-quark-searches.pdf): ninguna evidencia.

A 10¹⁸ GeV no se excluye. Lo que se pide es que casi ninguna quedara del universo primitivo. *Argumento físico.*

**Prueba que la tumbaría o apoyaría.** Un portador X, Y del tipo SU(5) refutaría el enlace. Una carga suelta de 1/3 lo permitiría, sin probarlo. No ver nada no confirma nada.

## 5. Las 41 cuerdas guardadas (R14068)

No he construido ninguna nueva. He vuelto a contar los colores enlazados con otra cuenta: 2, 15 y 24, **igual que core-needs3**. Son 4, 31 y 34 SU(3).

| Red y giro | Colores | Atados a | Materia de una mano sin color |
|---|---:|---|---|
| E6, tercio | 4 | giro | **0 en todos** |
| E6, sexto | 34 | giro | **0 en todos** |
| A2 + A2 + A2, tercio | 30 | toro | 756 en 27; 0 en 3, que no tienen materia de una mano |
| A2 + A2 + A2, tercio | **1** | giro | 486 |

- Los empates de 3.2 y 3.3 se cumplen estado a estado: 38 de 38 con E6, 30 de 30 atados al toro.
- **El único caso:** E6 × E8 × SU(3)⁴, con el color en el SU(3) que era compañero de E6. Contenido: 3 (3\*, 27\*) + (3\*, 27); (3; dos tripletes de dos planos); (1; 27\*; un triplete).

**Y falla, a mano.** Sea y = 1/6.

1. Los dobletes con color vienen de A = 27\* (débil dentro de E6) o de los planos (débil en un SU(3) del toro).
2. Si son del 27\*, sean p y q los dobletes con +y y −y dentro de A. Los conjuntos dan 3p + q y 3q + p. Hace falta 3p + q = N y 3q + p = 0. Lo segundo obliga a p = q = 0.
3. Si son de los planos, +y y −y empatan. El Q trae un doblete con carga cambiada y nada lo cancela.
4. Con cualquier Y y débil a nivel 1, N = 0. ∎

**Respuesta al punto 2 del encargo: ninguno de los SU(3) de esas 41 cuerdas puede ser el color** con débil a nivel 1 e Y = 1/6 de una mano, sin tocar nada más.

## 6. Veredicto

**Abierto, con el paso que falta escrito. No se adopta como forma de la ley.**

| | |
|---|---|
| **Impuesto** | cuerda cerrada, D = 4, una operación, tercio solo a la derecha, nivel 1, un solo tres |
| **Observado** | leptones sin color; Q con Y = 1/6 de una mano; ninguna carga suelta en tercios |
| **Deducido** | color aparte; clase de giro = trialidad; sin leptones con E6; partícula que solo tiene color; N parejas con la carga cambiada con A2 + A2 + A2 |
| **Contraejemplo a «el enlace da nuestra materia»** | las 41 cuerdas |

**Qué se pierde al adoptarlo.** La red E6, el (1, 1, 2)/6 sobre ella (y con él la descripción por 1/6, 1/72 y 1/144) y la cuenta de familias de tres en tres (R13780 pide E6). Se gana una frase más corta y un color siempre separado.

**Lo que falta, exacto.** Un lado izquierdo de 20 direcciones, con clases de peso (c₁² + c₂² + c₃² − κ²)/3, cuyo contenido según la tabla de 3.3 sea N familias y parejas. El primer sitio es la cuerda E6 × E8 × SU(3)⁴ con *un* desplazamiento de orden tres solo izquierdo. Es una lista corta y no la he abierto: el encargo no lo permite. **Recomiendo no abrirla** salvo que se quiera la frase «un solo tres»: aun con éxito no explica el 4 ni el número de familias.

## 7. Límites

- Un solo autor. Las pruebas de la sección 3 no están revisadas.
- Derecha racional. Una operación, más desplazamientos solo izquierdos. *Las líneas que tocan la derecha cambian la red:* desde E6 llevan a A2 + A2 + A2; desde ésta, a clases que no he mirado.
- La red A2 + A2 + A2 con media vuelta (la de M1) no está cubierta, y M1 tiene color a nivel 2.
- Sin supersimetría hay clases de orden dos de más. No las he seguido.
- No he comprobado que las parejas con carga cambiada puedan ganar masa en ningún ejemplo, porque no hay ejemplo.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14060 | Review of R14001: it holds, and only the image of the group on the right side must have order a power of two; left-only shifts of order three do not matter. Hypotheses: rational right side, unique vacuum, colour level not a multiple of three | heuristic, second written proof, same line |
| R14061 | Review of R14002: it holds with bounded denominators (automatic for a rational right side). Stronger: with a rational right side a linked colour implies a state that carries colour and no other left charge; at level one it is a triplet with Y = 0, so hidden centres of order three do not rescue whole charges | heuristic, written proof |
| R14062 | A linked colour is tied either to the turn or to the momentum class of the torus; only the first is one single three | symbolic |
| R14063 | A linked colour is always a complete simple factor SU(3): no purely left carrier joins colour to anything else | symbolic |
| R14064 | With the right lattice E6 turned by (1,1,1)/3 or (1,1,2)/6 and a linked colour at level one, there is no net handed matter without colour for any left side, because c^2 + k^2 = 0 mod 3 only at zero | symbolic by hand; numerical control in 26 strings |
| R14065 | With A2 + A2 + A2 and the third, a colour tied to the torus brings (3, X) and (3bar, X) with the same hand for every X: excluded by one-handed Q | symbolic by hand; numerical control in 30 colours |
| R14066 | With A2 + A2 + A2 and a level-one colour tied to the turn, handed colourless matter sits in six fixed-point classes and N net families come with at least N vector-like pairs of quarks of changed charge, with loose charge in thirds | symbolic by hand; not realised in an example |
| R14067 | One single three does not protect the proton and does not fix the number of families; the lightest free charge in thirds is exactly stable and at tree level weighs at most 1.155 / sqrt(alpha') for these right sides | symbolic; relic statement heuristic |
| R14068 | None of the 41 stored strings with a linked colour gives one-handed quark doublets with Y = 1/6 together with leptons at weak level one | numerical, exact integers, plus R14064 to R14066 |
| R14069 | Hidden mixing of hypercharge (R8398) unlinks colour: (J, W) is a purely left vector of norm four with triality; in a linked string mixing cannot remove the loose third | symbolic, exact fractions |

R14070 a R14079 quedan libres.

## 9. Comprobaciones

- Corrido: `classes`, `lists`, `shadows` en las tres listas, `states`; `ruff` limpio. Ni pytest ni Lean.
- No repetido: las 459 cuerdas de orden 4 y 8, ni las cuerdas con nombre.

**Mapa.** Eslabón 3, «un solo tres»: *en reserva*, una puerta sin ejemplo. Ninguna cuerda cambia de estado.

— opus-5.5-high (Opus 5.6)
