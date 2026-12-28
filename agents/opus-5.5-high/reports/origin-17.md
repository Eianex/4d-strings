# ORIGIN 17: las cuerdas enrolladas frenan el espacio, pero no los planos que dan la mano

> **Nota (integración 39, 28 de diciembre de 2026).** Registrado como R9220 a R9229. Repetida la prueba dirigida: pasa, 5 de 5. R8424 lleva ahora el matiz: el tope no actúa sobre los planos internos de una cuerda que distingue manos. Vía apartada como selección de la dimensión.

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9220 a R9229, solo propuestas. Continúa [origin-4.md](origin-4.md), sección A. Un autor, sin revisar. Estimaciones a mano y cuentas enteras; ninguna simulación.

**Corrección al encargo.** Pedía juntar por primera vez el tope de las cuerdas (D ≤ 4) con el suelo de los quarks (D = 4 u 8). Ya estaba hecho aquí: R8424, en origin-4. Lo nuevo de este informe es la pregunta que quedó abierta: qué hace la propia materia con las cuerdas enrolladas.

| **Impuesto** | **Deducido** | **Contraejemplo que lo tumbaría** | **¿Buscado?** |
|---|---|---|---|
| Orbifold toroidal, cuerda heterótica, exceso de una mano | dentro no hay ninguna vuelta que se conserve sin límite, en cualquier D | un modelo con mano y un círculo interno sin girar | Es demostración |
| Lo mismo, simétrico, con giros que conmutan y respetan los planos | puede quedar un número finito de vueltas estables, pero **ninguna frena un plano que crezca solo** | una clase estable cuya cuerda más corta crezca con un solo plano | Es demostración. Además, dos ejemplos con todos los tamaños: ninguno |
| Cuerdas casi rectas, giro de 60°, 90° o 120° | una cuerda enrollada en el plano se corta con su propia imagen, y eso **no depende de cuántas dimensiones sean grandes** | que vibre tanto que falle siempre | A medias. Una simulación publicada lo apoya con dos planos y es más lenta con tres |
| Fase caliente de Brandenberger y Vafa **y** planos internos sujetos por otra causa **y** violación de C | D = 4 | D = 8 que acabe viéndose como nuestro mundo | Argumento: no, porque queda sin mano. No calculado |
| Solo la fase caliente y violación de C | **no sale D = 4**: el tope no actúa sobre los planos con mano | – | **Encontrado**: T⁶/Z₃, con el tamaño libre, puede abrir un plano |

D = 4 no está en ninguna hipótesis.

## Veredicto en tres líneas

1. **No es una selección.** Es una selección condicional, y una de las condiciones es fuerte.
2. El tope D ≤ 4 vale para direcciones donde la cuerda puede dar vueltas que se conservan. La materia con mano exige que las internas no sean así. **El freno desaparece justo donde haría falta.**
3. Para llegar a D = 4 hay que añadir a mano que los planos internos no crecen: sin tamaño que mover, o sujetos por otra fuerza.

## 1. Qué dice la bibliografía

**El argumento.** El espacio empieza enrollado y pequeño en todas las direcciones. Una cuerda que da la vuelta a un círculo pesa más cuanto más grande es, y lo frena. Para soltarlo tiene que encontrar otra de vuelta contraria. Cada cuerda barre 2 dimensiones; dos superficies así se encuentran de forma genérica si 2 + 2 ≥ D. Luego se sueltan como mucho tres direcciones de espacio.

| trabajo (abierto, salvo el primero) | qué dice | peso |
|---|---|---|
| Brandenberger y Vafa, Nucl. Phys. B 316, 391 (1989) | la propuesta | **solo he leído el resumen**; el resto, a través de los demás |
| hep-th/0409121 | con condiciones iniciales al azar suele pasar «todo o nada»; tres es posible, pero no lo favorecido | contra |
| hep-th/0409162 | el acoplo cae deprisa y las cuerdas dejan de encontrarse **en cualquier número de dimensiones**; «parece improbable» que explique el número | contra |
| arXiv:0908.0955 | con cuerdas diluidas hay supresión exponencial por encima de tres. Pero el universo suele quedarse atrapado en la fase caliente | a favor de la cuenta, en contra de la historia |
| arXiv:1212.2115 | con fluctuaciones rápidas y acoplo grande, tres es lo preferido. Los autores dicen que eso está por justificar, igual que la homogeneidad | a favor, condicionado |
| hep-th/0204099 | simulación en toros divididos por giros: las cuerdas sin vuelta conservada duran, **salvo** si cada plano gira por separado 90° | el antecedente directo de la sección 3 |
| arXiv:2303.04819, sección 7.2 (repaso de 2023) | «no se ha formulado en montajes realistas con materia quiral como la del Modelo Estándar» | dice que nuestro hueco sigue abierto |

- **Sólido:** la cuenta 2 + 2 y la supresión exponencial cuando las cuerdas están diluidas.
- **No sólido:** que el universo pase por ese régimen, con esas cuerdas y ese acoplo.
- **¿Alguien juntó el tope con la materia?** En una búsqueda en INSPIRE por títulos entre los trabajos que citan el original, y tres búsquedas web, no lo encontré. No es una búsqueda completa. **No afirmo novedad.**

## 2. La materia con mano quita las vueltas

**Vueltas sin límite (R9221).** Una vuelta que se conserva como un número entero, 1, 2, 3…, necesita una dirección interna que ningún giro toque, por la izquierda y por la derecha. Una dirección derecha así trae un fermión derecho libre. Ese fermión empareja cada estado de una mano con otro igual de la otra. Luego:

> materia con mano ⇒ ninguna vuelta interna conservada sin límite, en cualquier D.

Lo que queda conservado sin límite son cargas puramente izquierdas, es decir, cargas de fuerzas. No dependen del tamaño y no frenan nada. *Simbólico; es la prueba de R9000 leída de otra manera.*

**Vueltas finitas (R9222).** Puede quedar un resto que se conserva «módulo 2» o «módulo 3». Hay dos restos distintos y conviene no mezclarlos:

- **La red dividida por (1 − θ).** En un plano con giro de 120° es Z₃. **No frena.** Una cuerda con esa carga puede partirse en cuerdas pegadas a los puntos fijos, que no pesan más al crecer el plano.
- **El grupo fundamental del espacio.** Es lo que queda tras borrar los elementos con puntos fijos (arXiv:1209.3906, ec. 5.1). Estas cuerdas sí son estables. Son las mismas que se usan para romper un grupo unificado sin flujo.

**Lema.** *Una cuerda estable de este segundo tipo nunca impide que crezca un plano solo.*

Prueba, en tres pasos:

1. La mano sale de parejas de giros (g, h) que conmutan y no dejan quieta ninguna dirección común.
2. En cada plano, uno de los dos gira. Tiene ahí un único punto fijo, y el otro, que conmuta con él, lo respeta. Así que g y h comparten un punto fijo en todo el espacio. Los dos están entre los elementos que se borran, y en cada plano hay al menos uno que gira.
3. Sea s una clase estable y j un plano. Si s ya gira el plano j, su cuerda no se estira en él. Si no, s·n está en la misma clase, con n el elemento del paso 2, y sí lo gira. Luego la clase siempre tiene una cuerda que no pesa más cuando crece j. ∎

**Cuentas enteras (R9223).** «Más corta» es la longitud mínima de una cuerda estable, en unidades del lado del plano pequeño.

| espacio interno | vueltas y giros conservados | grupo fundamental | más corta, un plano × 100 | dos × 100 | tres × 100 |
|---|---|---|---|---|---|
| T², sin giro (control) | Z² | Z² | crece | – | – |
| T²/Z₃ (el de D = 8) | Z₃² | 1 | no hay | – | – |
| T⁴/Z₃ | Z₃³ | 1 | no hay | no hay | – |
| T⁶/Z₃ | Z₃⁴ | 1 | no hay | no hay | no hay |
| T⁶/Z₆-II | Z₂ × Z₆² | 1 | no hay | no hay | no hay |
| T⁶/Z₃×Z₃ | Z₃⁵ | 1 | no hay | no hay | no hay |
| T⁶/Z₃×Z₃ con tres giros libres | Z₃⁴ | **Z₃** | 0,58, igual | 0,58, igual | 0,58 → **57,7** |
| T⁶/Z₂×Z₂ con medio paso libre | Z₂⁵ × Z₄ | **Z₂** | 0,5, igual | 0,5, igual | 0,5 → **50** |

*Exacto en la aritmética; los grupos van abelianizados. Los tipos 1, Z₂ y Z₃ coinciden con los que lista arXiv:1209.3906.* En los dos últimos, las cuerdas estables solo frenan que los **tres** planos crezcan a la vez. Es un freno contra D = 10, no contra D = 6 ni 8.

**Lados asimétricos (R9226).** Si un giro de orden 3 actúa sobre una parte N de la red de rango r, sin dejar nada quieto, el resto finito tiene 3^(r/2) / det N elementos.

- Plano simétrico: r = 4, det N = 1. Da 9 = 3 de vuelta × 3 de momento.
- Giro solo derecho en el plano mínimo: r = 2, det N = 3. Da 3/3 = 1. **No queda nada**, ni finito.

*Simbólico.* Es el caso de las cuerdas «cerradas por clase» y el de los planos congelados. Ahí no hay vuelta que contar ni tamaño que frenar, mientras no se mezclen clases. Es coherente con R8423, que lo vio en M1, T3 y SU(3)⁷ por las cargas.

## 3. Una cuerda que se corta sola

**La idea (R9224).** En un círculo normal, una cuerda necesita encontrar a otra. Están a una distancia b, y la probabilidad cae como e^(−b²/w²), con w² = 4 log R² su anchura cuántica (arXiv:0908.0955, ec. 5). R es el tamaño, en unidades de la cuerda.

En un plano girado 120°, la cuerda y su imagen girada **son la misma cuerda**:

- dentro del plano, dos rectas a 120° se cruzan siempre;
- fuera del plano, en las direcciones que el giro no toca, la imagen está en el mismo sitio. La distancia es b = 0, haya las dimensiones que haya.

Así que no hay exponencial. Solo queda un factor suave por la anchura:

| R | cuerda con su imagen, tres dimensiones grandes más | dos cuerdas, 3 dim. | dos cuerdas, 5 dim. | 7 dim. |
|---|---|---|---|---|
| 10 | 0,18 | 1 | 3·10⁻³ | 2·10⁻³ |
| 30 | 0,10 | 1 | 2·10⁻¹⁵ | 9·10⁻¹⁶ |
| 100 | 0,065 | 1 | 5·10⁻¹¹⁹ | 10⁻¹¹⁹ |

La primera columna es un ritmo por unidad de tiempo de cuerda, dividido por g². El 0,325 de partida es la probabilidad de reconexión de hep-th/0405229 (ecs. 3.8 y 3.9) a 120° y velocidad pequeña. Las otras son factores relativos al caso de 3, con b = R; no se comparan número a número con la primera. *Heurístico.*

**¿Es bastante rápido?** Si el universo cambia en un tiempo ~R, hace falta g² × 0,1 × R > 1. Con g² = 0,5 basta R ≈ 15; con g² = 0,1, R ≈ 180. El plano se suelta tras crecer un poco, no a escalas cosmológicas. Si el acoplo cae a cero, esto falla también, igual que falla el encuentro de dos cuerdas.

**Dónde deja de valer.** Si el mismo elemento gira otro plano que ya es grande, la imagen está lejos también en él. Quedan 2 condiciones más y solo el tiempo para cumplirlas: falla de forma genérica. Con ese criterio, los planos que pueden abrirse uno tras otro son (R9225):

| | planos | espacio grande, si antes crecen 3 | D |
|---|---|---|---|
| T²/Z₃, sin supersimetría | 1 | 3 + 2 | 6 |
| T⁶/Z₃ | 1 | 3 + 2 | 6 |
| T⁶/Z₆-II, Z₃×Z₃, Z₂×Z₂ | 2 | 3 + 4 | 8 |

Con supersimetría en D = 4, ningún elemento gira un solo plano. Por eso el último plano nunca se abre así: **como mucho dos de tres**. *El recuento es exacto; el criterio es heurístico.* Con giro de media vuelta la imagen es paralela y no hay cruce obligado. Ahí el proceso es más lento, y afecta al tercer plano de Z₆-II y a Z₂×Z₂.

**Contraste con la simulación publicada** (hep-th/0204099):

- T⁴/Z₄ y similares, con dos planos grandes girados a la vez: tan lento como el toro. ✔
- (T²/Z₄)², cada plano con su giro: se deshace en unos 3 tiempos. Los autores dan la misma razón: ese giro obliga a la cuerda a cortarse a sí misma. ✔
- (T²/Z₂)²: apenas mejora. ✔ Es la media vuelta.
- (T²/Z₄)³, seis dimensiones: mejora, pero es **lento**. ✗ Mi estimación diría que es rápido. Allí las cuerdas empiezan muy agitadas, y agitadas pueden esquivarse. Mi cuenta supone cuerdas ya casi rectas.

Esa última fila es el punto débil.

**En SU(3)⁷ (R9229).** He leído del modelo cómo actúa su grupo, de seis elementos, sobre los tres planos derechos: ángulos 1/6, 1/6 y 1/3 de vuelta, con dos planos intercambiados.

- *Un plano solo:* todos los giran g y g², así que su freno se va.
- *Los dos planos intercambiados a la vez, L₂ = L₃:* ningún elemento gira uno y deja quieto el otro. El intercambio solo da media vuelta a la diferencia z₂ − z₃. Una cuerda estirada a lo largo de z₂ + z₃ no tiene un corte fácil. Ahí el freno **puede durar**, como en las simulaciones con dos planos girados a la vez, aunque no es permanente.

*La lista es exacta; la consecuencia, heurística.* Es el único sitio donde el intercambio ayuda. No elige D: frena el paso de 4 a 8, no el de 4 a 6.

## 4. Qué pasa con D = 8 y con D = 4

- **Un mundo de D = 8 con mano** tiene 7 direcciones con vueltas conservadas y un plano girado. El tope deja crecer 3. Las otras 4 quedan pequeñas y sin girar, y entonces cada partícula tiene su espejo. No se parece al nuestro. Ya estaba en origin-4.
- **Un mundo de D = 4 con mano** tiene 3 direcciones con vueltas conservadas. Crecen. El tope no dice nada de los tres planos girados.
- **Si uno de ellos crece**, el recuento de familias no cambia, porque no depende de nada continuo. Pero la materia con mano queda pegada a los puntos fijos, dentro de un espacio de D = 6. Lo que lo descarta es lo medido sobre las fuerzas, no la mano.

En resumen, el dato impuesto pasa de ser «D» a ser «cuántas direcciones internas no tocan los giros», y ese número hay que darlo.

**Condición exacta que falta (R9228).** Violación de C + fase caliente + *ningún plano interno puede crecer solo* ⇒ D = 4. La tercera es la propiedad que origin-10 a origin-12 buscaron sin éxito en las cuerdas conocidas: todas tienen algún camino que abre dimensiones.

## 5. Otros objetos, y el parecido entre 2 + 2 y C

Dos objetos de p dimensiones espaciales se encuentran si 2(p + 1) ≥ D (R9227).

| objeto heterótico | p | se encuentran si |
|---|---|---|
| momento (partícula) | 0 | D ≤ 2, pero pesa *menos* al crecer: no frena |
| **cuerda** | 1 | **D ≤ 4** |
| cinco-brana | 5 | D ≤ 12: siempre |
| cinco-brana enrollada en 4 internas | 1 | D ≤ 4, el mismo tope |
| cinco-brana enrollada en 3 internas | 2 | D ≤ 6: más flojo |

El tope lo pone siempre lo que se ve como cuerda.

**¿Tiene que ver con la regla de C?** Sea n = D/2.

- C pide n **par**: D = 4, 8. Es una paridad. La antipartícula cambia de mano o no según ese signo.
- El tope pide n **≤ 2**: el 2 es la dimensión de la superficie de la cuerda.

Juntas dan n = 2. D = 4 es la única dimensión donde la cuerda es un objeto de «dimensión mitad», y esa mitad es par. Pero son dos doses distintos: uno es una paridad y otro un tamaño. Una teoría hecha solo de objetos con p = 3 tendría el tope en D = 8 y la misma regla de C. **No hay relación deducida**, solo compatibilidad.

Otra coincidencia: con branas del tipo II, hep-th/0506053 encuentra que dominan las de 3 y 7 dimensiones, es decir, mundos de D = 4 y 8. La razón es otra (dilución), y en la heterótica esas branas no existen.

## 6. ¿Algo observable?

De la elección de D, **nada**. De la fase caliente en general:

- Predice ondas gravitacionales primordiales con pendiente ligeramente positiva, n_t ≈ 0,03 ± 0,01 (arXiv:1505.02381, ec. 13). La inflación corriente la da negativa. No predice su intensidad.
- Los datos: r < 0,028 y −1,37 < n_t < 0,42 (arXiv:2208.00188, resumen). **Ni excluida ni probada**: el límite superior es unas 14 veces mayor que el efecto.
- Si después hubo inflación, no quedaría rastro.

## Límites

- El lema de la sección 2 es para giros que conmutan y respetan planos, en espacios simétricos. En los asimétricos solo tengo la cuenta de R9226.
- En M1 y SU(3)⁷ el intercambio mezcla planos. Para SU(3)⁷ solo tengo la lista de giros y el recuento de condiciones, no un tiempo. M1 no lo he mirado.
- No he resuelto ninguna ecuación del universo. «Tiempo ~R» es un supuesto.
- No he mirado qué empuja a un plano a crecer. Que no haya freno no significa que crezca. Tampoco he estudiado si el punto de tamaño mínimo lo atrapa.
- La fórmula de reconexión se dedujo para cuerdas de tipo II y bosónicas; la uso como orden de magnitud.

## Títulos propuestos

| ID | estado | título |
|---|---|---|
| R9220 | literature | *Status of the two-worldsheet cap: exponential suppression above three space dimensions holds for dilute wound strings (0908.0955), but a rolling dilaton (hep-th/0409162) and generic initial data (hep-th/0409121) do not give three; no formulation with chiral matter (2303.04819)* |
| R9221 | symbolic | *Matter with a net handedness leaves no internal winding conserved as an integer, in any D: the only conserved charges of infinite order are left-moving gauge charges, independent of size* |
| R9222 | symbolic | *Symmetric toroidal orbifolds with commuting twists that respect the planes: if the index is non-zero, every class of the fundamental group has a string that is not stretched along any one chosen plane, so stable torsion strings never brake a single plane* |
| R9223 | numerical | *Abelianised string charges and fundamental groups of T6/Z3, Z6-II, Z3xZ3, Z2xZ2 and two quotients with groups Z3 and Z2: the shortest stable string grows only when all three planes grow* |
| R9224 | heuristic | *A string wound on a plane turned by 60, 90 or 120 degrees crosses its own image at zero distance in all unrotated directions: its unwinding has no exponential suppression with the number of large dimensions* |
| R9225 | heuristic | *Planes that can open in sequence by self-cutting: one for T2/Z3 and T6/Z3, two for Z6-II, Z3xZ3, Z2xZ2; with D = 4 supersymmetry at most two of three* |
| R9226 | symbolic | *An order 3 twist without fixed directions on a sublattice N of rank r of a unimodular lattice leaves 3^(r/2)/det N torsion charges: 9 for a symmetric plane, 1 for a right-only twist on the minimal plane* |
| R9227 | heuristic | *In the heterotic string only objects seen as strings give a cap, D <= 4, wrapped five-branes included; the cap bounds D/2 and C violation fixes its parity, with no derived relation* |
| R9229 | heuristic | *SU(3)^7: no element turns one of the two exchanged planes and leaves the other still, so a string along their sum keeps a slow brake if both grow together; any single plane loses it* |
| R9228 | heuristic | *Conditional selection only: hot string gas, C violation and no internal plane able to grow give D = 4; the third condition is not supplied by winding, because matter with a net handedness removes it (refines R8424)* |

R9230 a R9239 quedan sin usar. R9221 depende de R9000; R9228, de R8424.

## Siguiente paso exacto

1. **Dejar esta vía como selección de D.** Lo que la salvaría es una cuerda con mano, sin tamaño que mover en *ninguna* mezcla de clases. Es la pregunta abierta de origin-10, y ahora se ve que la dinámica no la esquiva.
2. Si alguien la retoma, lo primero es el punto débil: el ritmo de corte de una cuerda con su imagen cuando aún vibra, en un plano de 120° y con 3, 5 y 7 direcciones grandes más. Es una simulación pequeña del tipo de hep-th/0204099.

## Cómo repetirlo

`scripts/origin17_winding.py` (5 s) imprime todas las tablas; `scripts/origin17_su37.py`, los giros de SU(3)⁷. `scripts/origin17_test.py`: cinco pruebas, pasan en 6 s con `-o addopts=`. También `ruff`. No corrí nada más.

**Líneas para el mapa.** «Las cuerdas enrolladas eligen D = 4» — **condicional**, no selecciona: la materia con mano quita el freno interno. «Cuerdas estables módulo 2 o 3 como freno» — **descartado** para un plano solo; frenan solo los tres a la vez. «Relación entre 2 + 2 y la regla de C» — **descartado** como relación deducida.
