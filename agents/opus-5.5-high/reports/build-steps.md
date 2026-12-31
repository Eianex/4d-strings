> **Nota del 31 de diciembre de 2026, integración 104.** Registrado como R17217 a R17226. Un autor, sin lector.

**Qué se ha construido:** la escalera de masas con un solo valor encendido S, para quarks y para neutrinos, con los coeficientes que la cuerda da calculados. Incluye la lista de peldaños de neutrino que M30 permite.
**Qué predicción cambia:** con el S que pide el quark charm, el mejor peldaño de neutrino da entre 0,013 y 0,028 eV, y en M30 la mitad como mucho por pareja, frente a los 0,05 eV medidos. La tensión baja de «dos órdenes» a un factor entre 2 y 8. No hace falta una segunda escala por órdenes de magnitud. Los vacíos guardados de M30 no usan ese peldaño.
**Qué es nuevo y qué es comprobación:** nuevos en este repositorio son el reparto de peldaños de M30 y del laboratorio, y la relación entre el charm y el neutrino en la que S desaparece. Es conocido el mecanismo del balancín (un neutrino derecho pesado hace ligero al normal), también el tamaño de S con un U(1) anómalo, y que el balancín pide masas cercanas a 10¹⁵ GeV.

# build-steps: un valor S, ¿cuántas masas? (R17217 a R17226 propuestos)

> **AVISO, 31 de diciembre de 2026 (integración 105).** Lo contado «solo por cargas» es una cota inferior del número de valores: véase la regla de los ceros (R17257, `build-tower`). Los coeficientes calculados siguen.

`opus-5.5-high` (Opus 5.6), 31-12-2026. Rama `opus-5.5-high/build-steps`. Un autor, nadie lo ha revisado. Nivel árbol, supersimetría sin romper en la escala de la cuerda.

## 1. La página corta

**La pregunta.** Una cuerda da masas por peldaños. ¿Puede un solo valor S dar a la vez la masa del charm y la de los neutrinos?

**Paso 1. Los peldaños de los quarks.** Cada valor S que hace falta multiplica la masa por S / M_P, con M_P = 2,435 × 10¹⁸ GeV.

1. Con cero valores: y = g = 0,71. Es el quark top.
2. Con un valor: y = N × g × S / M_P, con N entre 3,16 y 3,98.
3. Con dos valores: el tamaño es (S / M_P)² por un número que **nadie ha calculado**.

**Paso 2. El charm fija S.** A 2 × 10¹⁶ GeV su acoplo es 0,0014. Si viene del segundo peldaño, S / M_P está entre 4 y 7 × 10⁻⁴. Es decir, S vale entre 1,0 y 1,7 × 10¹⁵ GeV.

**Paso 3. Los peldaños del neutrino.** El neutrino ligero L se une al Higgs y a un neutrino derecho pesado n. Su masa es

m = (acoplo de L con n) × (acoplo de L con n′) × v² / (masa que une n con n′), con v = 174 GeV.

Cada acoplo de arriba **añade** valores S y la masa de abajo los **quita**. Con un solo S, la cuenta se resume en una línea:

m = (número) × g × (v² / M_P) × (M_P / S)ᵏ, con k = valores de abajo − valores de arriba.

1. k = 0: unos 3 × 10⁻⁵ eV. S no aparece.
2. k = 1: de **0,013 a 0,028 eV**, si todo el Higgs participa en los dos acoplos.
3. k = 2: de 4 a 17 eV.

De un peldaño al siguiente se multiplica por M_P / S y por el cociente de los números. Lo medido, 0,050 eV, queda entre dos y cuatro veces por encima del peldaño k = 1.

**Paso 4. ¿Qué peldaños existen?** Miro parejas directas n, n′, sin cadenas de varios n.

- **k = 2 no aparece en M30.** Era la opción de unos 2 eV del encargo.
- **k = 1 sí aparece en M30.** Uno de los n se une a L sin valores. El otro necesita un valor, y la masa que los junta necesita dos. Pero esos dos acoplos usan Higgs distintos. El Higgs ligero se reparte entre ellos, y una pareja da como mucho la mitad: de 0,006 a 0,014 eV.
- La forma más simple de k = 1 sería un n con masa a un valor y los dos acoplos sin valores. No existe ni en M30 ni en E8 × E8 × E6.

**Paso 5. Lo que sale en palabras de partículas.** Si el charm y el neutrino usan el mismo S con esos peldaños, S se cancela:

masa del neutrino ≈ N × g² × v³ / (M_P × masa del charm) ≈ **0,015 a 0,018 eV**.

Se queda corta en un factor 3. Con las incertidumbres declaradas, entre 2 y 4. En M30, con una sola pareja, entre 4 y 8.

**Paso 6. Lo que falla.**

- En los tres vacíos guardados de M30 el peldaño k = 1 no está encendido. Hasta cuatro campos ningún neutrino recibe masa por balancín.
- En dos de ellos, S1a y S1c, un neutrino se une al Higgs con acoplo de 0,2 a 0,4. Su n queda sin masa. Ese neutrino pesaría decenas de GeV, lo que está excluido, salvo que términos de cinco campos o más lo arreglen.
- **M30 no fija el tamaño de S.** No tiene U(1) anómalo y deja la escala libre. Los 10¹⁵ GeV los pone el charm, no la cuerda.
- En las cuerdas hermanas S2 y S4 la cuerda sí fija el tamaño: S / M_P = 0,056 en los campos mayores. Eso es unas 100 veces más de lo que pide el charm en su segundo peldaño.

**Veredicto.** Un solo valor S pone el charm y los neutrinos en el mismo orden de magnitud, pero solo en el peldaño k = 1. M30 lo permite por cargas y no lo usa en sus vacíos guardados.

## 2. Tabla: elegido, calculado, medido

| Cantidad | Elegido | Calculado | Medido |
|---|---|---|---|
| g en la escala de la cuerda | 0,709 (α = 1/25) | – | – |
| Acoplo del charm a 2 × 10¹⁶ GeV | – | N g S / M_P | 0,00136 ± 0,00021 |
| S / M_P | sale del charm: 4,0 a 7,0 × 10⁻⁴ | libre en M30 | – |
| Masa de n con un valor | – | g S = 0,7 a 1,2 × 10¹⁵ GeV | – |
| Masa de n con dos valores | – | N g S² / M_P = 0,9 a 3,4 × 10¹² GeV | – |
| Neutrino, k = 0 | – | 2,8 a 3,5 × 10⁻⁵ eV | 0,050 eV |
| Neutrino, k = 1 | – | 0,013 a 0,028 eV | 0,050 eV |
| Lo mismo en M30, una pareja | – | hasta 0,006 a 0,014 eV | 0,050 eV |
| Neutrino, k = 2 | – | 4,5 a 17 eV | 0,050 eV |

**Balance:** un número continuo elegido (S), un peldaño elegido (k = 1), y una medida reproducida solo en orden de magnitud.

- La banda de S junta el error del charm y los dos valores de N. Supone que quark, Higgs y S son estados puros. Si se mezclan con otros, el acoplo baja y S tiene que ser mayor.
- Bajar desde 10¹² o 10¹⁵ GeV a un lazo multiplica la masa del neutrino por 0,78 en el Modelo Estándar y por 0,95 a 1,02 con supercompañeras y tan β = 10. La tabla no lo incluye.
- Los 0,050 eV son la raíz de 2,5 × 10⁻³ eV² (NuFIT 6.0, arXiv:2410.05380). Es la masa mínima del neutrino más pesado.
- El charm es de arXiv:0712.1419: 0,235 y 0,236 GeV a 2 × 10¹⁶ GeV, sin y con supercompañeras.

## 3. Corrección a los números del encargo

| Punto | Encargo | Aquí | Motivo |
|---|---|---|---|
| a. S / M_P | 0,001 | 4 a 7 × 10⁻⁴ | el charm es 0,0014 y no 0,002 a 0,003 |
| b. masa de n con S² | 7 × 10¹² GeV | 0,9 a 3,4 × 10¹² GeV | S menor, al cuadrado |
| c. neutrino con el primer peldaño | 2 eV | 4,5 a 17 eV | la masa de n es menor; en M30 esa pareja no existe |
| c. acoplo que pide 0,05 eV | 0,1 | 0,04 a 0,08 | lo mismo |
| d. L L H H directo | 10⁻⁵ a 10⁻⁴ eV | 3 × 10⁻⁵ eV | bien estimado; **prohibido por cargas en M30** |

Factores de combinación, *symbolic*: con cuatro campos distintos, W = λ n n′ S S′ da una masa λ S S′. Si n = n′ el resultado es el mismo. Si S = S′ hay un factor 1/2.

## 4. ¿Existen los términos? (encargo 2)

**M30.** Con la paridad guardada hay 61 campos n impares y 70 campos S pares. *Numerical*, cargas y coeficientes exactos.

| Término | Cuántos | Detalle |
|---|---:|---|
| L H n, sin valores | 15 | acoplo g; usa los Higgs 129, 164, 165, 338 y 339 |
| n n′ S, un valor | 65 | acoplo g |
| L H n S, un valor | 80 | N entre 0,51 y 3,95 por componente |
| n n′ S S′, dos valores | 568 | N entre 0,05 y 3,79 por componente |
| L L H H | 0 | las cargas no lo dejan |

**Parejas directas.** La columna k es la del apartado 1.

| Valores en (L H n, L H n′, n n′) | k | Parejas en M30 |
|---|---:|---:|
| (0, 0, 1) | 1 | **0** |
| (0, 0, 2) | 2 | **0** |
| (0, 1, 1) | 0 | 3 |
| (0, 1, 2) | 1 | **6** |
| (1, 1, 2) | 0 | 4 |

- **Las seis parejas de k = 1** juntan a 171 o 180 con 33, 59, 376 o 385. Todas tienen N = 3,161 en la masa, sumando en cuadrado las dos copias. El segundo acoplo tiene N = 3,161 con 376 o 385, y 3,983 con 33 o 59.
- **La más cómoda es 171 con 385, o 180 con 376.** Su acoplo sin valores usa los Higgs 164 y 165. El otro usa los del top, 245 y 246, con el campo 18 encendido. La masa pide otros dos valores: por ejemplo 31 o 57, con 279 o 280.
- **La mitad por pareja.** El producto de dos partes distintas de un Higgs de tamaño uno no pasa de 1/2. Las dos parejas anteriores unen los mismos neutrinos y podrían sumarse. *Symbolic, a partir de la lista.*
- **Qué familia.** El n 171 se une a los neutrinos 237 y 238, y el 180, a 188 y 189. No son los del tau: el doblete del tau es el 334 y 335, y su n es el 351.
- **Dos masas iguales.** Una pareja n, n′ que se une a dos neutrinos distintos da dos neutrinos con la misma masa. Para separarlos hace falta otro término. *Symbolic.*
- **El Higgs se reparte.** El top usa los Higgs 245 y 246. Ningún L H n sin valores los usa. Por tanto y_top² + y_ν² ≤ g². Si el top gasta una parte del Higgs, al neutrino le queda menos. *Symbolic, a partir de la lista.*

**E8 × E8 × E6.** Con color y fuerza débil en el primer bloque, las cargas enteras piden Y = Y₁ más una raíz del otro bloque, con k_Y = 17/3. Hay 121 campos neutros.

- L H n sin valores: 200 términos, con 50 campos n.
- n n′ S con un valor: 200 términos. Los 50 n de antes aparecen aquí, pero **nunca dos en el mismo término**.
- Con dos valores en la masa sí hay parejas k = 2 y k = 1. *Solo por cargas; no he calculado sus coeficientes.*

La ausencia del caso (0, 0, 1) en las dos cuerdas puede tener una razón común. No la conozco. *Idea por comprobar.*

**Los vacíos guardados de M30,** con toda la matriz de 61 × 61 hasta cuatro campos. La escala global es S mayor / M_P = 6 × 10⁻⁴; la segunda prueba, con 6 × 10⁻³, da los mismos ceros. En cada vacío he probado dos puntos y 100 direcciones del Higgs ligero.

| Vacío | n sin masa | Acoplo de un neutrino con ellos | Masa por balancín |
|---|---:|---|---|
| S1a | 37 | 0,21 a 0,25 | 0 |
| S1b | 27 | 0 | 0 |
| S1c | 35 | 0,35 a 0,37 | 0 |

## 5. ¿Fija la cuerda el tamaño de S? (encargo 4)

- **M30: no.** La suma de todas las cargas es cero, así que no hay U(1) anómalo. D = 0 vale igual si se multiplican todos los valores por el mismo número. En E8 × E8 × E6 tampoco puede haberlo, porque el grupo no tiene factores U(1).
- **S2 y S4: sí.** Son de la misma clase que M30, con k_Y = 11/3. La regla es conocida: la suma de X por carga vale menos la suma de cargas dividida por 12, y S / M_P = g √X / (4π). La solución más pequeña da:

| Cuerda | Suma mínima de X | Raíz de la suma, en M_P | Campo mayor, en M_P |
|---|---:|---:|---:|
| S2 | 2 | 0,080 | 0,056 |
| S4 | 13/3 | 0,117 | 0,056 |

**Qué pasa si S / M_P = 0,056.**

1. El segundo peldaño de los quarks da de 0,13 a 0,16. Es cien veces el charm.
2. El charm caería en el tercer peldaño, con dos valores, si su número fuera 0,6.
3. El neutrino pediría k = 3: con todos los números iguales a uno sale 0,05 eV.

Los números de los puntos 2 y 3 son de términos de cinco campos o más, **sin calcular**. No los doy por buenos: con cuatro campos salió entre 3 y 4, no 1. Si con cinco saliera su cuadrado, el charm sería unas veinte veces demasiado pesado. *Heuristic.*

El U(1) anómalo fija la suma de los valores, no cada uno. Un campo concreto puede ser pequeño, pero entonces ya no hay un solo valor.

## 6. Qué lo rompería

1. **Calcular un vacío de M30 con F = 0** donde el peldaño k = 1 no se pueda encender.
2. **Un término de cinco campos** que dé masa al charm o al neutrino por encima de estos peldaños.
3. **Cadenas de varios n.** Pueden dar otros valores de k. Aquí solo hay parejas directas, salvo en los vacíos guardados, donde la matriz está entera.
4. **Un S distinto para cada término.** En k = 1 de M30 entran tres campos S diferentes (18, 31 y 279, por ejemplo). Con valores distintos el resultado se mueve en proporción.

## 7. Estado de cada afirmación

| Afirmación | Estado |
|---|---|
| Fórmula de los peldaños con k | symbolic |
| Números de la tabla del apartado 2 | numerical; la lectura con un solo S, heuristic |
| Lista de términos y parejas de M30 | numerical |
| Ceros en S1a, S1b y S1c | numerical |
| Lista del laboratorio | sin valores y con un valor en la masa, numerical; el resto, solo cargas |
| Tamaño de S en S2 y S4 | numerical, con la regla conocida |
| Tercer peldaño | sin calcular |

**Comprobaciones.**

- La matriz de n sale simétrica (error relativo de 10⁻¹⁸) después de incluir el signo de espín de cada campo. Sin ese signo no lo era, y mis primeras cifras no valían.
- La búsqueda rápida por cargas coincide con la antigua en tres bloques: 7, 14 y 12 términos.
- **Aviso para quien use `m30_quartic.lam`:** cuando el coeficiente es cero y hay un polo sin masa, multiplica 10⁻¹⁶ por infinito. En algunos órdenes de los campos devuelve un falso 1,150 π o 2,301 π. `build_steps.lam` lo corrige. Esos números no aparecen en los datos de `build-mix`.

**Límites.** S1a, S1b y S1c son direcciones con D = 0, no vacíos. No incluyo la normalización de los campos con valores encendidos. La supersimetría se supone exacta en la escala alta. No he buscado en toda la literatura.

## 8. Registro propuesto

| ID | Estado | Título |
|---|---|---|
| R17217 | symbolic | *With one value S the seesaw mass is a number times g v^2/M_P times (M_P/S)^k, k = values in the heavy mass minus values in the two Yukawas* |
| R17218 | numerical | *The charm Yukawa at 2e16 GeV taken from the four-field coupling with N = 3.161 to 3.983 and alpha = 1/25 asks S/M_P = 4.0e-4 to 7.0e-4* |
| R17219 | heuristic | *With that S the steps k = 0, 1, 2 give 3e-5, 0.013 to 0.028 and 4.5 to 17 eV; the measured 0.050 eV lies a factor 2 to 4 above k = 1* |
| R17220 | symbolic | *If the charm uses one value and the neutrino k = 1, S cancels: m_nu = N g^2 v^3/(M_P m_c), 0.015 to 0.018 eV* |
| R17221 | numerical | *M30 has 15 terms L H n and 65 terms n n S at first order, and no L L H H term* |
| R17222 | numerical | *In M30 no direct pair of right-handed neutrinos with two first-order L H n couplings gets a mass with one or two values; six pairs realise k = 1 with one first-order and one second-order coupling, through different Higgs doublets, so one pair gives at most half of that step* |
| R17223 | numerical | *In the stored directions S1a, S1b, S1c of M30 no light neutrino gets a seesaw mass through four fields; in S1a and S1c one couples at 0.2 to 0.4 to a neutral field that is still massless* |
| R17224 | numerical | *In E8 x E8 x E6 with exp(2 pi i Y) and whole charges (k_Y = 17/3) both L H n and n n S exist at first order, but no n n S joins two n that have L H n* |
| R17225 | numerical | *M30 has no anomalous U(1), so D = 0 leaves the size of S free; in its sisters S2 and S4 the smallest solution has S/M_P = 0.056 in the largest fields* |
| R17226 | symbolic | *In M30 the first-order top and neutrino couplings use different Higgs doublets, so y_top^2 + y_nu^2 <= g^2* |

R17227 a R17236 quedan libres.

## 9. Siguiente paso exacto

Ver si D = 0 y F = 0 hasta seis campos admiten en M30 una dirección con estas condiciones:

1. el campo 18 encendido;
2. una pareja de masa encendida: (31 o 57) con (279 o 280), (32 o 58) con (277 o 278), o (34 o 60) con (273 o 274);
3. 171 y 385, o 180 y 376, sin masa a un valor;
4. un Higgs ligero que contenga a la vez 164 o 165 y 245 o 246.

Es una pregunta de sí o no sobre cargas y rangos, con la búsqueda de `m30_direction.py`. Si la respuesta es no, quedan las parejas con 33 y 59. Si tampoco sirven, M30 no puede dar masa a los neutrinos con su peldaño bueno.

## 10. Archivos

`scripts/build_steps.py` (`terms`, `seesaw`, `ladder`, `lab`, `fixed`, `numbers`; menos de un minuto cada uno con la máquina libre), salida en `data/build_steps.txt`. Necesita `build_amp.py` y `build_mix.py` de la rama `build-amp` @ 09c810ad. `ruff` limpio. No he corrido pytest ni Lean.

**Para el mapa:** M30, **sin cambio de estado**: tiene por cargas un peldaño de neutrino del tamaño correcto, sin encender en sus vacíos guardados. E8 × E8 × E6: **abierta**, laboratorio.
