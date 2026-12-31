# core-d8check: ¿de verdad no caben ocho dimensiones?

> **Nota del 31 de diciembre de 2026, integración 95.** En R12782, «niveles positivos» vale si la débil y la hipercarga van en el mismo lado; y k₂ es el nivel izquierdo menos el derecho (R15380). La conclusión no lo usa.

> **Nota del 30 de diciembre de 2026, integración 79.** **CORRECCIÓN a la frase corta** (R12991, R13000): «no es el espejo de su antiquark» se cambia por «los quarks zurdos sienten la fuerza débil y ningún antiquark zurdo la siente», y «nada más con mano lleva color y fuerza débil», por «con mano, solo quarks y antiquarks llevan color». La exclusión de este informe no cambia: ya hablaba de la fuerza débil.

> **Nota del 30 de diciembre de 2026, integración 77.** Registrado como R12780 a R12785. Segunda derivación de la misma línea; no es una revisión de fuera. Repetido al integrar, con la misma salida. La frase corta de la ley ya lleva «cerrada» y las dos observaciones.

**Decisión en 4D que cambia:** ninguna frase cae. El paso 3 de la ley («entre 3 y 10 solo cabe 4») **se mantiene en D = 8**, con dos condiciones que hay que decir en voz alta.

**Resquicios abiertos:**
1. **Cuerdas con extremos abiertos (branas).** Ahí las sumas de D = 8 *sí* pueden salir. En el caso más simple, un toro plano, siempre hay un taquión. En general no está cerrado. La ley ya pide «cuerda cerrada».
2. **Otra materia con mano que lleve a la vez color y fuerza débil.** Con ella D = 8 también sale, y su contenido aparece en una cuerda sin taquiones. No la cierra la cuerda: la cierra que no se haya visto.

**Veredicto: CONFIRMADO, con hipótesis necesarias** (cuerda cerrada, color sin mano neta, nada más con color y débil a la vez).

## Una página para el propietario

**Qué se comprueba.** Una partícula tiene *mano* cuando su giro acompaña o se opone a su avance. Nuestro quark zurdo siente la fuerza débil y el antiquark zurdo no. La pregunta es si un mundo de ocho dimensiones admite un quark así.

**Paso 1. La mano deja pasar el 8.** La antipartícula cambia de mano en 4 y en 8 dimensiones. En 6 y en 10 no la cambia. Por eso 6 y 10 caen enseguida: allí quark y antiquark con la misma mano sienten lo mismo. El 8 necesita otra razón.

**Paso 2. Las cuentas que han de salir.** La materia con mano estropea la conservación de las cargas si ciertas sumas no se compensan. Cuántas fuerzas entran en cada suma depende de D:

- en 4 dimensiones, 4 ÷ 2 + 1 = 3 fuerzas;
- en 8 dimensiones, 8 ÷ 2 + 1 = 5 fuerzas.

**Paso 3. Tres fuerzas no ven la diferencia; cinco sí.** El color necesita entrar tres veces para distinguir un quark de un antiquark.

- En 4 dimensiones, 3 de color = 3. No queda sitio para nada más. La suma cuenta quarks: el doblete vale por 2 y los dos antiquarks sin fuerza débil restan 1 + 1. Total: 2 − 1 − 1 = 0. **Sale.**
- En 8 dimensiones, 3 de color + 2 débiles = 5. Esa suma solo la nota el doblete, porque los otros dos no sienten la débil. Queda 1 y nadie resta. **No sale.**

**Paso 4. ¿Puede pagarlo la cuerda?** Una cuerda cerrada tiene un solo campo que compensa cuentas. Paga siempre un lote: si paga «color³ × débil²», paga también «color³ × gravedad» y «color³ × color²». Esas dos ya estaban a cero, porque el color no tiene mano neta. Luego no puede pagar ninguna de las tres.

**El precio exacto.** Para que el 8 funcione, por cada doblete de quarks harían falta *12 tripletes de color netos*, con la fuerza débil en su nivel normal. Lo he visto salir en un ejemplo concreto de cuerda: 2 dobletes, 24 tripletes; 24 ÷ 2 = 12. En nuestro mundo hay 0.

**Qué significa.** La ley no gana un número nuevo. Gana firmeza: su paso más delicado se ha rehecho desde cero y aguanta. La frase corta «un quark que no es el espejo de su antiquark da 4» necesita, para quitar el 8, que además *el color esté equilibrado y no haya otra materia con mano que lleve color y débil*. Las dos cosas se observan.

---

## 1. Derivación propia (escrita antes de leer R8300, R8340 y R12522)

*Simbólico, exacto. Programa: `scripts/core_d8check.py`, 2 segundos; salida en `data/core_d8check.txt`.*

C = color, W = débil, Y = hipercarga, R = curvatura. Trazas en el triplete y el doblete. Un fermión zurdo aporta tr F⁵ ÷ 120 − tr R² × tr F³ ÷ 288 + …

n_Q es el número neto de (3,2), y N₃ el de tripletes contando *toda* la materia (cada doblete vale 2). La parte que multiplica a tr C³ es:

| compañero | coeficiente | para una familia observada |
|---|---|---|
| tr C² | N₃ ÷ 144 | 0 |
| tr W² | n_Q ÷ 12 | **1/12** |
| tr R² | −N₃ ÷ 288 | 0 |
| Y² | según hipercargas | **−1/24** |

Usa tr C⁵ = (5/6) tr C² tr C³, comprobado con pesos. La misma familia en D = 4 da cero en todos los términos.

**Lo que paga el campo de dos índices.** X₄ × X₆, con X₄ = 2 k₃ tr C² + 2 k₂ tr W² + (parte de Y) − tr R² y X₆ = α tr C³ + términos con Y. Los términos con Y no producen tr C³ × tr W². Entonces:

1. gravedad: α = N₃ ÷ 288;
2. débil: 2 k₂ α = n_Q ÷ 12;
3. juntas: **k₂ N₃ = 12 n_Q**.

Con N₃ = 0 sale α = 0 y n_Q = 0. El término sin pagador es **tr C³ × tr W²**.

**Dos cierres independientes.** α = 0 sale de la gravedad, y también de tr C² × tr C³ con solo k₃ > 0. Para el segundo no hace falta saber cómo entra la gravedad.

**Una segunda razón, nueva en esta cuenta.** En una familia, el término de Y² tiene signo contrario al débil: −1/24 frente a 1/12. Un solo α los pagaría con signos iguales, porque los niveles son positivos. Falla por separado, si toda la materia con color y mano son familias.

**Control con una cuerda.** SO(32) sobre un toro con flujos: n_Q = 2, N₃ = 24, cociente 12, y la forma completa se anula exactamente donde se anula X₄ (cuatro puntos al azar, fracciones exactas). Es un control de las cuentas, no un vacío: el flujo cuesta energía.

## 2. Resquicios, uno a uno

| Resquicio | Estado | Por qué |
|---|---|---|
| Más campos de dos índices | **cerrado** en cuerda cerrada débil; **abierto** con branas | un índice de cada lado gasta todo el coste; al interior le queda solo su vacío, que es único |
| Cinco-branas del heterótico | cerrado | llenan 6 dimensiones, no 8 |
| Varias U(1) con desplazamientos | cerrado | pagan solo términos con un factor U(1); tr C³ × tr W² no lo tiene |
| Materia oculta con color | cerrado | la gravedad ya la cuenta en N₃; cumple k₂ N₃ = 12 n_Q igual. Si desequilibra el color, va contra la segunda observación |
| Otra materia con color **y** débil | **abierto en teoría**, cerrado por lo observado | 4 (3,2) + (3̄,3) + 5 (3̄,1) da cero en todo; ver abajo |
| (3̄,2) con otra hipercarga | igual que la anterior | es la única salida de este tipo a niveles 1 y 1 |
| Gravitino, espín 3/2 | cerrado | su índice de espacio gasta todo el coste del lado de las cargas: es neutro, no toca tr C³ |
| Niveles | cerrado | k₂ y k₃ son libres; basta k₃ > 0 |
| Fuerzas en el lado del espín | cerrado | en D = 8 le quedan 15 − 12 = 3 unidades. La energía permitida al fermión es 1/8; una SU(2) cuesta 3/16 y una SU(3) 1/2. Una U(1) empareja las dos manos |
| Dos lados con espín | cerrado | una SU(3) pide al menos 4 unidades y hay 3 |
| Forma de tres índices | cerrado | pediría un término de grado 5 con traza impar en curvaturas: no existe. Además no cabe en el heterótico |
| Forma de cuatro o seis índices | cerrado | la de cuatro es la misma de dos vista al revés; la de seis equivale a un escalar y paga solo términos con U(1) |
| Anomalías globales | no ayudan | añaden condiciones, no pagan términos locales |
| Romper simetrías moviendo escalares | cerrado | el recuento con mano de las fuerzas que quedan cumple la misma ecuación |
| Interior con energías continuas, cuerda fuerte | **fuera de la cuenta** | son las frases (a) y (d) impuestas |

**El resquicio de las branas, medido.** Siete pilas en un toro, con N₃ = 0 y n_Q = 1. Las sumas salen porque hay *dos* campos de dos índices. Que varios campos participan está en Bianchi y Morales (hep-th/0002149). Pero dos branas no paralelas en un toro de dos direcciones siempre tienen un taquión en su cruce (Rabadán, hep-th/0107036, introducción). A mano: la masa² más baja es −ν/2 o −(1−ν)/2, con 0 < ν < 1. Ese taquión lleva color y débil, y rompería ambas. Vale para el toro plano. No he estudiado cuerdas abiertas más generales.

**El resquicio de la otra materia.** Repetí la ruptura de SU(9) × SU(9), la cuerda de D = 8 sin taquiones de R8224, con color de nivel 2 y débil repartida en dos: la forma entera da 0. El contenido viene de R8224 y no lo he recalculado. Que la ruptura llegue de verdad a esas fuerzas no está probado aquí. A nivel débil 2 origin-2 dice que queda un grupo mayor; a nivel 3, con el mismo contenido, encuentra direcciones que dejan justo SU(3) × SU(2) (solo teoría de grupos). Basta para saber que la hipótesis hace falta.

## 3. Cuerdas conocidas de D = 8 con 16 supercargas

No tienen materia con mano y cargas complejas. Todo fermión con carga es compañero de una fuerza y está en la adjunta, que es real: sin anomalía local. *Literatura, abierta:* García-Etxebarria, Hayashi, Ohmori, Tachikawa y Yonekura, arXiv:1710.04218, secciones 2 y 3. En D = 8 la supersimetría más pequeña ya tiene 16 cargas. Por tanto, un quark con mano en D = 8 pide una cuerda *sin* supersimetría.

## 4. Prueba rápida de las otras dimensiones

Conjugar conserva el peso del avance y cambia los otros D/2 − 1. La mano cambia si ese número es impar.

| D | D/2 − 1 | mano de la antipartícula | resultado |
|---|---|---|---|
| 10 | 4 | igual | fuera |
| 8 | 3 | contraria | fuera por las sumas |
| 6 | 2 | igual | fuera |
| 4 | 1 | contraria | la familia observada da cero en todo |
| 9, 7, 5, 3 | – | no hay mano | fuera |

## 5. Comparación con lo anterior

| | R8300 y R8302 | R8340 | R12522 | aquí |
|---|---|---|---|---|
| D = 8 fuera | sí | sí, por peso modular | sí | **igual** |
| Ecuación | N₃ = 12 n_Q ÷ k₂ | – | «12 k₃ ÷ k₂ tripletes» | N₃ = 12 n_Q ÷ k₂ |
| Otra materia | hay que prohibirla | – | solo la que lleva color y débil | **igual** que R12522 |

**Corrección a R12522 (no cambia la conclusión).** «12 k₃ ÷ k₂» es el índice de color de *quinto* orden. El de tercer orden, el que cuenta tripletes, es 12 ÷ k₂ sin k₃, como ya decía R8302. Leyendo k₃ en las sumas:

k₃ = (N₃ + 24 n₆) ÷ N₃, con n₆ sextetes netos y N₃ = 2 n_Q + n₃ + 7 n₆.

Si solo hay tripletes, **k₃ = 1 obligado**, y ambas fórmulas coinciden. A nivel 2 no puede haber «24 tripletes por doblete»: hace falta otra representación.

**Aviso a core-trunk.** La frase corta del principio omite para D = 8 dos observaciones que su tabla sí recoge: color equilibrado y nada más con color y débil. Conviene escribirlas.

**No es del todo independiente:** mismo modelo de IA y misma línea. El LEAD y el encargo ya anunciaban el resultado y el método. Lo nuevo es la derivación, el programa y el control con SO(32).

## 6. Qué añade a la ley 26 → 10 → 4

Paso 1, 24 + 2 = 26. Paso 2, 8 + 2 = 10. Paso 3, 8 − 6 + 2 = 4. Este trabajo sostiene el 6 del paso 3: con 8 − 2 + 2 = 8 no caben nuestros quarks. No explica 1/72 ni 1/144 y no usa los primos 2 y 3 como operación.

| Impuesto | Observado (en 4D) | Deducido |
|---|---|---|
| cuerda cerrada que interactúa poco; un solo lado con espín basta | el quark no es el espejo de su antiquark | D = 8 fuera |
| espacio plano | el color no tiene mano neta | k₂ N₃ = 12 n_Q |
| interior normal, un solo vacío | nada más con mano lleva color y débil | las fuerzas, en el lado de las cargas |

**Lo primero que falla:** si se quita «cerrada», la suma de D = 8 ya no prohíbe nada; solo queda el taquión, y solo en el toro plano.

## 7. Límites

- Los datos se han medido en cuatro dimensiones y se trasladan a ocho. La ley dice que van juntos, no por qué hay cuatro.
- Que la cuerda cerrada factoriza con un solo campo es resultado conocido (Schellekens y Warner). No he abierto el original: solo una cita suya en hep-th/9112006. El control con SO(32) lo cumple.
- El argumento de fuerzas en el lado del espín está hecho con campos libres en D = 8. El caso general es R12521.
- Todo a acoplo débil. Nada numérico sobre estabilidad.
- **Ejecutado:** el programa y `ruff` sobre él. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12780 | Second derivation of the exclusion of D = 8: in a weakly coupled closed string with one two-form, balanced colour and no other handed matter with both colour and weak force, tr C^3 tr W^2 has coefficient n_Q/12 and nothing pays it | symbolic; confirms R8300, R12520 |
| R12781 | In D = 8 the cubic colour index is 12 n_Q / k_2 whatever k_3; if the net coloured matter is triplets only, k_3 = 1; '12 k_3 / k_2' of R12522 is the fifth-order index | symbolic; corrects the wording of R12522, agrees with R8302 |
| R12782 | One observed family in D = 8 leaves two unpaid terms of opposite sign, 1/12 for tr C^3 tr W^2 and -1/24 for tr C^3 Y^2, so positive levels fail without using the gravity or tr C^5 terms | symbolic; only if all net coloured matter is in families |
| R12783 | SO(32) with flux on a two-torus has 12 net triplets per net quark doublet and its ten-form vanishes where the four-form does | symbolic, exact points; a check, not a vacuum |
| R12784 | Open strings evade the D = 8 sums: seven brane stacks on a two-torus give one net quark doublet with balanced colour through two two-forms, but non-parallel branes there always have a tachyon | symbolic for the count; literature hep-th/0002149, hep-th/0107036; other open strings not covered |
| R12785 | The hypothesis 'nothing else handed carries both colour and weak force' is needed: the content of SU(9)^2 in D = 8 broken to colour level 2 has zero ten-form | symbolic; content from R8224, the breaking itself not proved |

R12786 a R12799 quedan libres.

**Mapa.** Ley, paso 3 en D = 8: *vivo*, segunda derivación de acuerdo. Ninguna cuerda cambia de estado.

## 9. Siguiente paso

Escribir las dos observaciones en la frase corta de la ley y corregir R12522. Aquí no hace falta más cálculo. Si se quiere quitar la palabra «cerrada», la pregunta exacta es: ¿existe una cuerda abierta de D = 8, sin taquiones, con n_Q ≠ 0 y N₃ = 0?
