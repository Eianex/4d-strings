# build-only0 · La cuerda 0, la que conserva un octeto y un triplete

**Qué se construye.** La cuerda 0 con su paridad del protón, bajada hasta nuestras fuerzas, y el origen de la masa de su última pareja Q, de su octeto y de su triplete.
**Qué cambia.** La 0 *no sustituye* a la 24 ni a la 17. La masa de su pareja Q choca con un solo producto de seis campos. Y aunque ese producto valiera cero, en los puntos hallados el triplete se queda sin masa y las dos fuerzas ocultas se rompen. La lista descansa y el sitio 3 la deja.
**Nuevo y conocido.** Nuevo: la regla que cuenta octetos y tripletes, el producto que da masa a la Q y el que lo impide. Conocido: la subida de las fuerzas y el freno. **Elegido:** supercompañeros a 10⁸ GeV y, donde se dice, algunas masas. **Calculado:** lo demás, con coeficientes de tamaño estimado.

Una sola autoría, sin lector, nivel árbol. Sin pytest ni Lean. Programa: `scripts/build_only0.py`. Salida: `data/build_only0.txt`.

## Para el propietario, por pasos

**Paso 1. Contar las piezas.** La cuerda nace con dos copias del color y dos de la fuerza débil. Un campo que lleva las dos copias las funde en una. Cada campo así trae una pieza extra, un octeto si es color y un triplete si es débil. Los bosones que se vuelven pesados se comen una. Con dos copias:

- 1 campo que funde → quedan 0 piezas
- 2 campos → queda 1
- 3 campos → quedan 2

La cuerda 0 tiene dos de cada clase: conserva un octeto y un triplete. *Es lo que las tres fuerzas necesitan para encontrarse.*

**Paso 2. La pareja Q.** Sobra una pareja Q y tiene que pesar entre 10¹² y 10¹⁵ GeV. Una masa nace de un producto de campos encendidos: cuantos más campos, más pequeña. La única vía con hasta cuatro valores usa un singlete, un fusor débil y los *dos* fusores del color. Daría unos 10¹⁴ GeV. El tamaño es bueno.

**Paso 3. El choque.** Encender campos tiene un precio: ninguno puede quedar empujado (F = 0), y las cargas tienen que compensarse (D = 0). Con productos de tres y de cuatro campos se puede. Con los de seis, no. He buscado quién lo impide y es **uno solo**: un producto de tres campos corrientes con esos dos fusores del color. *Los mismos dos fusores que dan masa a la Q empujan otros campos.*

**Paso 4. ¿Y si ese producto vale cero?** Puede pasar: en M65 más de la mitad de los permitidos son cero. No tenemos regla para calcular este. Lo he supuesto cero para ver qué quedaría:

- La Q pesa entre 10¹⁴ y 10¹⁵ GeV. *Bien.*
- El octeto pesa unos 10¹⁵ GeV en 14 de 35 puntos. *Bien.*
- El triplete se queda sin masa en los 35. *Mal.*
- Las fuerzas no se encuentran: lo mejor es 5,1, 5,4 y 3,8, y se pedía una separación de uno.
- Las dos fuerzas SU(3) ocultas se rompen en los 35. *Sin ellas no hay freno.*

**Paso 5. Qué decide.** Calcular ese producto no salvaría la cuerda, así que no lo pido. Sí queda una regla útil para la próxima: al menos dos campos que fundan el color y dos que fundan la fuerza débil, y masas que salgan de campos *neutros* bajo la fuerza oculta.

## 1. La regla de contar (escrita antes de resolver)

**Enunciado** (`symbolic`, con estas hipótesis). Una fuerza SU(N) nace de fundir k copias de nivel uno.

- *Hipótesis.* (a) La supersimetría sigue entera y D = 0 en la fusión. (b) Las copias solo se funden con campos (N, N̄) de dos de ellas. (c) No hay otras representaciones que contengan una adjunta de la fuerza final. Una cuerda de nivel uno no tiene adjuntas sin masa propias (`literature`, no reabierta aquí).
- *Cuenta.* Cada campo (N, N̄) deja, tras la fusión, un singlete y una adjunta. De los k juegos de bosones, k − 1 se vuelven pesados y cada uno se come una adjunta.
- *Resultado:* **adjuntas que quedan = campos (N, N̄) que nacen − (k − 1).**

No depende de los valores ni de la paridad, salvo que una masa posterior las quite. Para dos copias: 17 → 0 y 0; 1 → 1 y 0; 0 → 1 y 1; 24 → 2 y 2 (octetos y tripletes).

**Qué cuentas dejan juntar las fuerzas** (`numerical`, un lazo, supercompañeros a 10⁸ GeV, separación de uno como mucho, sin umbrales).

| Octetos, tripletes | Coste mínimo en familias | Cómo |
|---|---:|---|
| 0, 0 | 16,5 | Q y d |
| 0, 1 | 16,5 | el triplete no ayuda: falta frenar el color |
| 1, 0 | 7,5 | Q y octeto |
| 1, 1 o más | 0 | octeto y triplete bastan |

El freno de un SU(3) oculto pide de 6 a 16. **Hace falta al menos un octeto;** sin él el coste mínimo ya se sale. Con uno de cada queda sitio para una pareja Q ligera.

## 2. La pareja Q, a mano (escrita antes de resolver)

Con paridad 3436275 (la 3492436 es igual con otros nombres). Hay tres espejos de Q. Dos pesan con un valor: el 112 con el campo 117 o el 116, y el 307 con el campo 302, que es parte del fusor del color. El tercero, el 138, casa con la Q 55 solo así, con hasta cuatro valores:

  282 × 424 × (288 × 403 + 295 × 399)

Son un singlete w, el fusor débil wtt y **los dos** fusores del color, el de w y el de wtt. Un producto de cuatro valores: justo el tamaño que se busca.

**Lo que F = 0 a tres campos exige si esos están encendidos:**

1. El empuje sobre 199 es 282 × 341. Por tanto 341 = 0.
2. El empuje sobre 318 y 322 es 248 × 424. Por tanto 248 = 0.
3. El triplete que queda pesa por 248 (un valor) o por 116 × 170 × 242 × 341 (cuatro). *Los dos están apagados.*

La única salida es encender también el otro fusor débil, 318 y 322. Entonces el triplete pesa por 116 × 172 × 179 × 246. Eso pide dos cancelaciones:

  318 × 424 + 322 × 428 + 201 × 226 = 0
  171 × 335 + 201 × 282 = 0

El octeto pesa por 117 × 179 × 246 × (fusor del color). El top es Q 56 × u 60 × Higgs 10; la Q 56 se mezcla en parte con el espejo 307 por el campo 322, así que baja algo sin desaparecer.

**La predicción que hice antes de resolver** era que Q, octeto y triplete saldrían los tres de cuatro valores, entre 10¹⁴ y 10¹⁶ GeV. *Falló en parte:* vale para la Q y, a veces, para el octeto. No para el triplete.

## 3. El U(1) que sobra y D = 0

Con los cuatro campos de la masa de la Q encendidos, D = 0 tiene solución con todos los campos pares bajo la paridad. El rango es 18: solo quedan nuestras fuerzas y el U(1) extra se rompe sin tocar la paridad (`numerical`). *D = 0 no es el problema.*

## 4. F = 0: qué producto lo impide

Se pide que cada producto deje de empujar por sí solo, sin cancelaciones. Es un problema de campos encendidos o apagados, y un programa entero lo resuelve en segundos (`numerical`; mismo resultado con las paridades 3436275 y 3492436).

| Se piden encendidos | Productos de 3 y 4 campos | También los de 6 |
|---|---|---|
| 282, 424 y los dos fusores del color | hay solución | **no hay** |
| Lo mismo sin 282, sin 288 o sin 399 | hay | hay |
| Lo mismo sin 424 | hay | no hay |

Lo mínimo que hay que quitar son tres términos, y los tres son componentes de color de un único producto:

  117 × 179 × 246 × (fusor w del color) × (fusor wtt del color)²

Quitado ese producto, y ningún otro, vuelve a haber solución.

*Con cancelaciones.* La búsqueda numérica, que sí deja que unos términos compensen a otros, tampoco encontró puntos (`numerical`, búsqueda acotada, no es una prueba):

| Campos encendidos | Puntos exactos | Menor fallo |
|---|---:|---:|
| Los dos fusores del color | 9 de 19 | exacto |
| Más 424 | 12 de 20 | exacto |
| Los dos fusores más 282 | 0 | 10⁻⁵ |
| Los cuatro de la masa de la Q | 0 | 8·10⁻⁶ |
| Más los del octeto y el triplete | 0 de 49 | 2·10⁻⁵ |

## 5. Qué está calculado y qué solo permitido

La regla de build-allorders cubre tres t con cualquier número de U. De los 52 productos de seis campos de la 0 cubre 14 (tres t y tres U); los otros 38 llevan w, wt o wtt. **No cubre ninguno de los dos que deciden:** ni la masa de la Q (cuatro campos w y wtt) ni el producto que la impide (un w y dos wtt). Así que «da masa» significa aquí «las cargas lo permiten y el tamaño es el estimado».

## 6. Las masas y las fuerzas, si el producto fuera cero

Es una hipótesis, no un resultado. Son 35 conjuntos distintos de campos con D = 0 y F = 0 (el mayor F que queda es 0), valores de 0,03 a 0,25 M_P (`numerical`). Con la otra paridad, 19 conjuntos y el mismo cuadro.

| Pieza | Qué queda |
|---|---|
| Q | las tres parejas pesan; la última, en los mejores, de 1 a 6·10¹⁴ GeV |
| u | todas pesan |
| d, L | sobran al menos una d y una L, además del Higgs |
| Top | acoplo 0 en los 35: no pedí que el Higgs del top quedara ligero, y pesa |
| Octeto | pesa en 14, unos 10¹⁵ GeV |
| Triplete | sin masa en los 35: 248 está apagado y faltan 318 y 322 |
| U(1) extra | ninguno en 29; dos en 6 |

Tampoco hay salida para el triplete quitando *todos* los productos de seis: los de tres y cuatro ya lo impiden, sin cancelaciones, si se piden a la vez los campos de la Q y los suyos.

**Las fuerzas, nada movido** (dos lazos, lo que no tiene masa a 10⁸ GeV). En 26 puntos llegan a la cuerda. La menor separación es 1,6: 5,1, 5,4 y 3,8. El coste pasa de 50 y un SU(3) oculto admite de 6 a 16.

**Las fuerzas, movidas a mano.** Aparte, y con masas elegidas: d, L, octeto y triplete a 10¹³ GeV y las e pesadas dan 16,6, 16,7 y 16,8. *Se encuentran, y confirman la regla de contar.* Pero el freno de un SU(3) oculto con dos copias a la vista pide de 22 a 26.

## 7. Una línea cada uno

- **Fuerza oculta.** Hay dos SU(3) ocultos. Con los campos de la Q encendidos y ese producto a cero, cada uno tiene al menos cuatro campos encendidos con carga suya: ninguno queda entero (`numerical`, sin cancelaciones). No hay freno de SU(3).
- **Paridad y N ligero.** La paridad del protón se conserva en todos los puntos, porque solo se encienden campos pares. No he mirado si queda un N ligero que deje decaer al compañero más ligero: abierto, y ya no decide nada aquí.

## Límites

- Los coeficientes de cuatro y seis campos son estimados, no calculados. Los productos se paran en seis campos de W.
- «Imposible» quiere decir sin cancelaciones entre términos. Con ellas solo hay una búsqueda corta sin éxito.
- Con más de cuatro valores la Q podría pesar por otro camino, de unos 10¹³ GeV con siete (`heuristic`). Pide productos de nueve campos y no está mirado.
- Los 35 conjuntos salen de sorteos: «los 35» no es «todos los posibles».

## Títulos propuestos para el registro

- **R17608** (`symbolic`) Adjoints left when k level-one copies of SU(N) fuse through (N, Nbar) fields: number of those fields minus (k - 1), with unbroken supersymmetry and no other source of adjoints.
- **R17609** (`numerical`, one loop) With superpartners at 1e8 GeV the least cost to join the forces is 16.5 with no octet, 7.5 with one octet and 0 with one octet and one triplet.
- **R17610** (`numerical`, charges) In string 0 with parity 3436275 or 3492436 the last Q pair has one mass product with at most four values; it needs both colour-fusing fields.
- **R17880** (`numerical`, charges) Without cancellations those fields cannot be on with F = 0 at six fields, and one invariant product alone is responsible.
- **R17881** (`numerical`, bounded search) With cancellations allowed and estimated coefficients no exact point was found either.
- **R17882** (`numerical`, conditional) If that product vanished, the Q pair would weigh 1e14 to 1e15 GeV, but the weak triplet stays massless in the 35 sets of fields found.
- **R17883** (`numerical`, conditional) In those sets the forces miss by at least 1.6 and both hidden SU(3) are broken.

R17884 a R17889 quedan libres.

## Siguiente paso exacto

El sitio 3 deja esta lista. Para la próxima cuerda, tres cuentas de cargas *antes* de buscar ningún vacío: (1) al menos dos campos (3, 3̄) y dos (2, 2) entre las copias; (2) que los productos cortos que dan masa a las Q usen campos neutros bajo una fuerza oculta; (3) que el programa `block` dé solución con esos campos encendidos hasta seis campos. Tarda segundos por cuerda.
