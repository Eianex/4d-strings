**Qué se ha construido:** M70, una cuerda de tres familias con las dos uniones, el top de la regla y una SU(6) oculta rota a SU(3), cuya tercera operación conserva *enteros* los dos tríos de 15. Las 18 parejas de tripletes ocultos pueden pesar con un solo valor. Lo que queda ligero son tres familias completas de E6.
**Qué elección cambia:** la tercera operación deja de trasladar los planos y pasa a ser un desplazamiento puro de orden tres. *No sustituye a M65*: esas tres familias de E6 gastan ellas solas unas 10 unidades de 1/α, y el presupuesto escrito antes de mirar era 3.
**Qué es nuevo y qué es comprobación:** nuevos en nuestra construcción, los contenidos de M70 y de otras cuatro cuerdas, la separación entre "el tres de los tríos" y "el tres de las familias", y la segunda SU(6) accidental. Conocido: que tres familias de E6 ligeras con una fuerza U(1) de más dan una masa natural a los Higgs (King, Moretti y Nevzorov, hep-ph/0510419; abierto el resumen). Comprobación: las hijas de M65 con traslación parten los tríos, ahora también contado.

# build-trio: una tercera operación que respeta los dos tríos

> **Corrección (build-m70two, 31 de diciembre de 2026):** las dos U(1) que aquí quedan "de más" en M70 son parte de una SU(3) entera, con bosones de hipercarga uno. D = 0 impide romperla en cualquier vacío. El hipercargado de las tablas de este informe la omite: a 10⁷ GeV faltan 28,7 unidades más. *M70 queda cerrado.* La idea de R17640 se retira para M70. Ver [build-m70two](build-m70two.md).
> Además, los vacíos de este informe cortan F en cinco campos. En M70 los productos de seis campos son grandes y esos vacíos no aguantan.

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17632 a R17640, solo propuestas. Un autor, un programa, sin lector. Programa: [build_trio.py](../scripts/build_trio.py). Salida de todas las órdenes: [build_trio.txt](../data/build_trio.txt). Cuerdas: [build_trio_strings_0.json](../data/build_trio_strings_0.json). Puntos de vacío: [build_trio_points.json](../data/build_trio_points.json).

**Elegido:** M65 como madre, el orden tres, la cuerda, la paridad, el top, el conjunto de campos encendidos y el tope de 0,8 para sus valores. **Calculado:** el contenido, las fuerzas que quedan, qué parejas pesan y con cuántos valores. **No calculado:** los coeficientes de los acoplos. Se sortean entre 0,7 y 1,4, uno por producto invariante, y se ha hecho dos veces. Las cuatro dimensiones y las seis coordenadas compactas están puestas de antemano.

## 1. Una página

**Paso 1. El problema.** En M65 la materia oculta de tipo 15 viene en dos tríos. Un trío vive en los tres planos. El otro vive en una clase de cuerdas retorcidas, t, en sus tres puntos fijos. Cada trío se da masa a sí mismo multiplicando sus tres miembros. Si la tercera operación da fases distintas a los tres, sobrevive uno y el producto desaparece.

**Paso 2. Por qué fallaban las hijas de M65.** Allí el tres de los tríos y el tres de las familias *son el mismo tres*: planos y puntos fijos. Una operación que distingue planos para dejar tres familias distingue también a los miembros del trío. Si se compensa la fase con un peso interno, el trío se salva y se pierden familias.

**Paso 3. La salida.** Hay otro tres. Además de t hay tres clases de cuerdas retorcidas, w, wt y wtt, y cada una deja quieto un plano distinto. En M70 la tercera operación no traslada nada: es un desplazamiento interno de orden tres. Los tríos quedan enteros, y *u, d, L y e salen a razón de una familia por cada una de esas tres clases*. El tres de los tríos y el tres de las familias quedan separados.

**Paso 4. Qué se gana.** En M69 dos tripletes ocultos necesitaban seis valores o más para tener masa. En M70 las 18 parejas permitidas la tienen con uno.

**Paso 5. Qué queda ligero.** Cada clase w, wt y wtt trae una familia entera de E6: los quarks y leptones, un neutrino derecho, una pareja de Higgs, un triplete D con su pareja y un neutro S. En total son tres copias. Las cargas prohíben que D y los Higgs pesen mientras S valga cero. Cuando S toma un valor, D pesa con un valor y los Higgs con cuatro. Así la masa de los Higgs queda atada a la de una fuerza U(1) nueva, y no a la escala de la cuerda.

**Paso 6. El protón.** Una D ligera suele ser peligrosa. Aquí D solo se acopla a u y e. Los otros productos que harían falta para desintegrar el protón no aparecen a ningún orden.

**Paso 7. Dónde falla.** Las fuerzas. S no puede tomar un valor grande: no hay otro campo con la carga contraria que lo equilibre. Entonces las tres D y las dos parejas de Higgs de más quedan ligeras, a la escala de los supercompañeros. Eso baja 1/α de 25 a unos 15. El freno de una SU(3) oculta pedía entre 22 y 26, y con 1/α menor los supercompañeros salen más pesados: a unos 5 × 10⁸ GeV en nuestro mejor punto.

**Paso 8. Qué sugiere el fallo.** Una fuerza oculta SU(2) frena menos que una SU(3). En la fórmula del freno, 3 pasa a 2, y el 1/α que hace falta baja en la misma proporción: de 22–26 a unos 15–17. Es justo lo que dejan tres familias de E6. *Es una idea por comprobar.*

## 2. A mano, antes del programa

| Tercera operación | Trío de los planos | Trío de t | Familias |
|---|---|---|---|
| traslada los planos, sin peso (hijas de M65) | entero | queda uno | plano 3, t 1 |
| traslada, con el peso contrario | entero | entero | plano 1, t 1 |
| no traslada, desplazamiento puro | entero o nada | entero o nada | plano 3 o 0, t 3 o 0; el resto en w, wt, wtt |

La razón: el trío de t lleva un peso de la SU(3) de la primera E8 *y* un punto fijo. Las familias del plano llevan solo el peso, y las de t solo el punto fijo. Compensar una fase con la otra salva el trío y parte las familias. *(Argumento a mano; las filas 1 y 2 coinciden con el recuento.)*

**Presupuesto de las fuerzas, escrito y subido antes de mirar:** 3 unidades de 1/α comunes a las tres fuerzas y como mucho 1 de diferencia entre ellas. Una pareja d + L a una décima de la cuerda gasta 0,37 en común. Caben unas 8 netas a esa masa, o una sola a 7 × 10⁻⁹.

## 3. Las cuerdas que pasan

Sin traslación cierran 242 desplazamientos, que dan 6534 cuerdas, todas sin anomalías. Con tres familias y las dos uniones hay 200, repartidas en seis contenidos. *(numérico; recuento completo de esta clase)*

| Contenido | Veces | Q | u | d | L | e | octetos | tripletes | Resultado |
|---|---|---|---|---|---|---|---|---|---|
| 0, el de M65 | 144 | 6, 3 | 6, 3 | 15, 12 | 18, 15 | 12, 9 | 3 | 3 | quedan de 12 a 26 parejas tardías |
| 1, 2 y 5 | 48 | – | – | – | – | – | – | – | piden romper más la fuerza oculta |
| **3 (M70)** | 4 | 9, 6 | 3, 0 | 12, 9 | 21, 18 | 6, 3 | 3 | 6 | 8 parejas tardías |
| 4 | 4 | 9, 6 | 6, 3 | 18, 15 | 9, 6 | 3, 0 | 6 | 3 | 12 tardías y 4 o 5 fuerzas U(1) de más |

En cada casilla, familias y espejos. "Tardía" quiere decir sin masa con hasta tres valores.

- **1, 2 y 5** tienen una U(1) anómala. Compensarla sin romper la SU(3) oculta es imposible: D = 0 no tiene ninguna solución. Si se deja romper más la fuerza oculta, sí la tiene. Esa vía no se ha seguido. *(numérico)*
- **0** se miró en 99 de sus 286 conjuntos de paridad y top. No está agotado.
- Con traslación deshecha (la segunda fila de la tabla anterior) hay algunas cuerdas de tres familias y dos uniones, siempre con *una* sola familia en los planos. Ese recuento está incompleto: 93 % con un signo y cerca del 57 % con el otro.

## 4. M70 por dentro

**Qué queda ligero.** Las cargas de las dos U(1) que sobreviven, iguales para los tres miembros de cada fila. Hay 9 candidatos a Q y 6 espejos, y quedan tres. *(numérico)*

| Pieza | Cargas | Clases |
|---|---|---|
| Q | 0,063; −0,085 | nueve candidatos con la misma carga: planos, t, y w, wt, wtt |
| u | 0,378; −0,507 | w, wt, wtt |
| d | 0,378; 0,676 | w, wt, wtt |
| L | −0,189; 0,254 | quince candidatos y doce espejos |
| e | −0,252; 0,338 | w, wt, wtt |
| D y su pareja | −0,126; 0,169 y −0,756; −0,169 | pareja en w, wt, wtt |
| Higgs Hd y Hu | −0,441; −0,592 y −0,441; 0,592 | w, wt, wtt |
| S | 0,882; 0 | w, wt, wtt |
| neutrino derecho | −0,252; −0,845 | w, wt, wtt |

- Los tres octetos sin pareja propia pesan a partir de cuatro valores. Las demás parejas de Q, L impar, e y tripletes débiles lo hacen con uno.
- **Una fuerza U(1) de más.** S rompe una de las dos. La otra solo la rompe el neutrino derecho, que es impar: si toma un valor, se pierde la paridad. Si no, queda una fuerza sin masa acoplada a nuestra materia. *Es un problema abierto de M70.*
- **Protón.** Los productos Dc u d, Dc Q L y D Q Q no aparecen a ningún orden. D u e aparece ya con ningún valor más. Tampoco aparecen QQQL, uude, udd, QLd ni LLe, ni con S ni con el neutrino encendidos. Cuenta solo cargas y reglas de los planos. No incluye efectos no perturbativos ni el intercambio de los bosones pesados.

**Una segunda SU(6) que nadie puso.** Ningún producto de hasta cinco campos une la materia oculta de los planos con la de t. La rotura de la SU(6) se hace entonces dos veces y sobran parejas sin masa: tres tripletes ocultos, en 122 de 123 vacíos con todos los campos de SU(6) encendidos. El primer término que une los dos bloques les da masa con *cuatro* valores, para las 162 parejas. En M69 hacían falta seis o más. *(numérico)*

**El vacío.** Con 84 ecuaciones F y todas las D a cero a la vez, 194 arranques dieron 189 vacíos con unos coeficientes. Con los otros, 155 dieron 150. *(numérico; F incluye términos de hasta cinco campos)*

| Mejor punto | 1/α | falta en hipercarga, débil y color | tripletes ocultos más ligeros |
|---|---|---|---|
| coeficientes 0 | 12,5 | 0,9; −1,4; 1,4 | 0,2; 0,1; 0,005 |
| coeficientes 1 | 10,9 | 1,0; −1,0; 0,6 | 0,05; 3 × 10⁻⁵; 6 × 10⁻⁶ |

Los dos con supercompañeros a 10⁷ GeV y gauginos a 3 TeV. Las masas ocultas, en unidades de la cuerda. En el segundo punto hay tripletes más ligeros que la propia fuerza oculta (2 × 10⁻⁴), así que el freno no se puede calcular con nuestra fórmula.

**El primer fallo.** Hay dos partes en el presupuesto, y se comportan distinto.

- **El gasto común falla por las cargas.** Fuera de S, los campos neutros que rompen las U(1) son los neutrinos derechos. Sus cargas, (0,882; 0) y (−0,252; −0,845), no se pueden sumar con pesos positivos hasta dar cero. Por eso D = 0 obliga a S a quedarse sin valor a la escala de la cuerda. Con las tres D y dos Higgs a 10⁷ GeV la ventana da 1/α ≈ 15,2 en vez de 25: un gasto de 9,8 y no de 3. En los 19 vacíos medidos 1/α nunca pasa de 12,5. *(numérico)*
- **La diferencia entre fuerzas no falla por principio.** En los mismos 19 vacíos, lo que falta en débil menos lo que falta en color va de −13,5 a +3,5. En dos vacíos queda dentro del margen (−0,1 y −0,5), aunque en ellos se aparta el hipercargado (7,0 y 2,8). Ninguno cumple las dos cosas a la vez.

En el mejor punto exigimos además que la masa de los supercompañeros sea la del gravitino que da el freno. *(heurístico: la fórmula del freno tiene un factor de orden uno)*

| Gauginos | Supercompañeros | 1/α | falta en débil y color |
|---|---|---|---|
| a 3 TeV | ≈ 2 × 10⁹ GeV | ≈ 15 | −1,9 y 1,9 |
| 1/20 | ≈ 4 × 10⁸ GeV | ≈ 16,5 | −1,9 y 1,9 |
| iguales | ≈ 2 × 10⁸ GeV | ≈ 17 | −1,9 y 1,9 |

Con otro sorteo de los coeficientes de masa cambia en 0,2.

**Por qué son tan ligeras algunas parejas (segunda pregunta del encargo).** Las hay de dos clases. A tres D y tres Higgs les prohíben la masa las cargas de las U(1) que sobreviven. Las otras son números pequeños del vacío: hay parejas de L a 0,003 y tripletes débiles a 0,008, aunque su masa esté permitida con un solo valor. La fuerza débil gasta de más por estas últimas.

## 5. Límites

- El encuentro de las fuerzas se ha medido en 19 vacíos. *No es toda la familia de vacíos de M70.* Se miden los que dejan como mucho tres tripletes ocultos pendientes y solo dos U(1).
- Los términos de seis campos que unen los dos tríos se cuentan, pero no se resuelve el vacío con ellos.
- La frase de los dos tríos usa "un trío se da masa con sus tres miembros". No descarta madres con otro patrón.
- Las cuerdas de los contenidos 1, 2 y 5 solo quedan fuera con la SU(3) oculta intacta.
- Una orden repetida se solapó unos segundos con otra en dos o tres ocasiones de esta pasada.

## 6. Entradas propuestas

| ID | Título | Estado |
|---|---|---|
| R17632 | En las hijas de M65, trío entero y tres familias en planos o t se excluyen: es el mismo tres | heuristic |
| R17633 | Sin traslación hay 242 desplazamientos, 6534 cuerdas y 200 con tres familias y dos uniones, en seis contenidos | numerical |
| R17634 | M70: dos tríos enteros, y las 18 parejas de tripletes ocultos permitidas con un valor | numerical |
| R17635 | La materia ligera de M70 son tres familias completas de E6, y u, d, L y e salen una por clase w, wt, wtt | numerical |
| R17636 | En M70 la D solo se acopla a u y e; los productos que desintegran el protón faltan a todo orden | numerical |
| R17637 | Los dos tríos no se mezclan hasta cinco campos: SU(6) accidental, tres tripletes pendientes, masa con cuatro valores | numerical |
| R17638 | En M70 D = 0 impide que S tome un valor grande; tres D y dos Higgs ligeros gastan 9,8 unidades de 1/α y el máximo en 19 vacíos es 12,5 | numerical |
| R17639 | En M70 queda una U(1) sin masa salvo que el neutrino derecho tome un valor y rompa la paridad | numerical |
| R17640 | Con tres familias de E6 ligeras, 1/α ≈ 15 pide una fuerza oculta SU(2) y no SU(3) | heuristic |

R17641 a R17644 y R17700 a R17709 quedan libres.

## 7. Siguiente paso exacto

Un solo objeto: **M70 con la SU(6) oculta rota a SU(2) en vez de a SU(3)**. Las cargas lo permiten de entrada: con la fuerza oculta libre para romperse, 201 de los 207 campos neutros pueden encenderse con D = 0. No se ha construido.

1. Elegir los campos que dejan una SU(2) oculta sin materia ligera, con las mismas dos uniones.
2. Rehacer la cuenta del freno para SU(2) y escribir el 1/α que pide antes de mirar.
3. Medir las tres fuerzas en ese vacío. Decide si 1/α llega a 15 con supercompañeros a 10⁶–10⁸ GeV y si el hipercargado se une a las otras dos.

Si 1/α se queda en 12 como aquí, M70 se cierra. Queda entonces su lección: *buscar cuerdas donde el tres de las familias sea el de las clases w, wt y wtt*, y no el de los planos.
