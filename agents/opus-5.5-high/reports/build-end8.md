**Qué se ha construido:** el punto de D20 con un final conocido para su fuerza oculta. Un campo neutro de la propia cuerda, S, vale 0,003 a 0,02 veces la masa de la cuerda y rompe SU(8) en Sp(8). Toda la materia que siente Sp(8) pesa, y la media carga sigue atada.
**Qué predicción cambia:** no hay partículas ligeras cargadas del final malo de SU(8). Las medias cargas atadas pesan de 3 · 10¹⁴ a 2 · 10¹⁵ GeV. M_R sale entre 1,7 y 3,6 · 10¹² GeV. El neutrino mayor pasa de 0,001 eV a la zona de 0,05 eV; el segundo sigue siendo demasiado ligero.
**Qué es nuevo y qué es comprobación:** nuevo, que *un solo valor, S, decide el final de la fuerza oculta y también sube el neutrino mayor*. Nuevo también, que S tan grande como los otros campos mata la cuerda por los neutrinos. Comprobación: anomalías de los dos finales, y las fuerzas de build-nolock (0,12 allí, 0,10 aquí con S casi apagado).

> **Corregido por build-nu20 (1 de enero de 2027).** Las fuerzas y los neutrinos de este informe usan campos conjugados a nivel árbol, que la cuerda no permite. El fallo 0,54 pasa a 0,87 y el neutrino mayor no sale en 0,05 eV. Siguen valiendo S, Sp(8), el candado y D = 0.

> **Corregido el 1 de enero de 2027 (integración 117).** Las masas de este informe dejan entrar conjugados a nivel árbol. Con la regla buena y sin S, el punto de 31 campos falla por 0,73 (x = 0,3) y 0,76 (x = 0,6), no 0,54 (R18239). Con S encendido no está rehecho, y tampoco los neutrinos.

# build-end8: cómo acaba la fuerza oculta de D20

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R18220 a R18229 y R18280 a R18289, solo propuestas. Un autor, sin lector; nivel árbol y un lazo. *La sección A se escribió y se subió antes de buscar el punto (1bb335e1) y no se ha tocado.*

## Para el propietario

**Paso 1. El problema.** En la cuerda D20 las partículas de carga eléctrica 1/2 están atadas por una fuerza oculta, SU(8). Es parecida al color, pero con ocho cargas en vez de tres. Cuando esa fuerza se hace fuerte hay dos finales posibles:

- no queda nada ligero;
- quedan diez partículas ligeras, algunas con carga eléctrica 1. *Se habrían visto, y la cuerda muere.*

He leído los artículos. Los especialistas no se ponen de acuerdo sobre cuál ocurre.

**Paso 2. La salida.** La cuerda trae un campo neutro, S, que siente SU(8) y ninguna de nuestras fuerzas. Si S toma un valor, SU(8) se reduce a una fuerza menor, Sp(8). De los 63 portadores de fuerza quedan 36. Entonces pasan dos cosas:

- Las partículas de media carga ya pueden tener masa. Antes la simetría lo prohibía.
- Siguen atadas. Una media carga lleva siempre un número impar de cargas ocultas, y S las quita de dos en dos. *Impar menos par es impar.*

Todo lo que siente Sp(8) pesa. Abajo queda una fuerza sin materia, que se cierra sobre sí misma y no deja nada ligero. *Ya no hay que elegir entre los dos finales.*

**Paso 3. Primer intento, y falla.** Di a S el mismo tamaño que a los demás campos encendidos. Hay 375 puntos posibles. En cinco distintos las fuerzas se juntan con un fallo menor que 1. *Pero el neutrino mayor pesa de 1 a decenas de miles de eV, o más.* El límite de laboratorio está por debajo de 1 eV. Los cinco mueren.

**Paso 4. Por qué falla.** El neutrino ligero sale de una división:

    masa del neutrino = (masa parecida a la del top)² × μ ÷ M_R²

M_R es la energía donde se rompe la fuerza derecha. μ es la masa propia de un neutro oculto que se empareja con el neutrino derecho. Si S es grande, μ vale tanto como la masa de la cuerda, y el neutrino pesa demasiado.

**Paso 5. Segundo intento, y funciona.** S no tiene por qué ser grande. Aparece en μ multiplicado por sí mismo cuatro veces, S · S · S · S. *Por eso bajar S un poco baja μ mucho.* Con el mejor punto de las fuerzas:

| S, en unidades de la masa de la cuerda | Fallo de las fuerzas | M_R en GeV | Neutrino mayor en eV |
|---:|---:|---:|---:|
| 0,003 | 0,10 | 1,7 · 10¹² | 0,0001 a 0,006 |
| 0,005 | 0,29 | 2,1 · 10¹² | 0,0004 a 0,04 |
| **0,01** | **0,54** | **2,8 · 10¹²** | **0,007 a 0,4** |
| 0,015 | 0,68 | 3,3 · 10¹² | 0,02 a 1,2 |
| 0,02 | 0,78 | 3,6 · 10¹² | 0,06 a 3 |

El dato es 0,05 eV. *Con S = 0,01 cae dentro.* El margen de cada fila viene de números del orden de 1 que no conozco. Mi límite para las fuerzas era 1.

**Paso 6. Qué falta.**

1. El segundo neutrino debería pesar 0,009 eV y sale con 10⁻⁶ eV. *Este punto explica un neutrino, no dos.*
2. S está elegido. No he demostrado que la cuerda prefiera ese valor, ni que lo encienda.
3. La energía del vacío y las masas de los escalares las calcula otra línea.

**Elegido y reproducido.** Elegido: que S se encienda, su tamaño, el tamaño x de los otros campos y qué Higgs es el ligero. Reproducido: el candado, un solo quark pesado, las fuerzas con fallo menor que 1 y la escala del neutrino mayor. Con S libre, esa última *no es una predicción*. Lo que sí queda atado es que el mismo S da la masa de las medias cargas.

## 1. El punto

`numerical`. `build_end8.py`, salidas en `data/build_end8.txt`. Hacen falta los programas y las listas de build-nolock.

- Se parte del punto de fallo 0,12 de build-nolock, con 48 campos grandes y 5 que rompen SU(4) × SU(2)_R.
- **D = 0 en todas las direcciones.** En los 48 hay 23 parejas que se diferencian en una raíz, y cada una podía dar un D fuera de la diagonal. Me quedo con 31 campos sin ninguna de esas parejas. Con S = 0,01, D es cero con error 10⁻¹⁴ y los valores al cuadrado van de 0,25 a 1 (en la prueba, los que rompen valen 10⁻³; la condición es lineal y admite menos). *build-nolock solo miró la diagonal.*
- Las cargas permitidas son las mismas que con 48: coinciden en 1322 de 1322 parejas de prueba (una de cada siete).
- Fuerzas que quedan: color, fuerza débil, hipercarga y Sp(8). Son 8 vectores de Cartan, 4 nuestros y 4 de Sp(8). J mueve 27 de los 63 vectores de SU(8) y deja 36.

## 2. Masas de lo que siente Sp(8)

Con M = 5 · 10¹⁷ GeV, x = 0,6 y S en unidades de M. Los órdenes son `numerical`; las escalas, `heuristic`.

| Campo | Sin S | Con S | Con S = 0,01 |
|---|---|---|---:|
| cuatro antiochos, media carga | ninguna | S · x³ · M, los cuatro | 10¹⁵ GeV |
| 70 | x² · M | igual | 2 · 10¹⁷ GeV |
| 28 | ninguna | choque 28 · 70 · S: S² · M ÷ x² | 10¹⁴ GeV |
| los 27 vectores rotos | 0 | g · S · M | 10¹⁵ GeV |

- **Primer orden:** ningún escalar encendido en D20 da masa a los antiochos o al 28 si S está apagado. Lo prohíbe SU(8). Con S, el único choque de primer orden es 28 · 70 · S.
- **Sp(8):** b = 55/3 cuando ya no queda materia. Se hace fuerte a unos 7 · 10¹² GeV con S = 0,01, y entre 4 · 10¹² y 3 · 10¹³ en toda la ventana. Los antiochos pesan más que esa escala. *Forman estados pesados, como quarks pesados, y no un condensado que rompa nuestras fuerzas.*
- **Límite inferior de S:** por debajo de 0,002, SU(8) se hace fuerte antes de romperse y vuelve la duda de A1.
- La masa S · x³ une dos antiochos de carga +1/2 y −1/2. *No rompe la carga eléctrica.*
- Las parejas de más de color, que en build-nolock pesaban 10⁴ a 10⁶ GeV, pesan de 10⁸ a 2 · 10⁹ GeV con S de 0,005 a 0,01.

## 3. La regla de orden tres y S⁴

- S⁴, el pfaffiano de S, es el único producto nuevo que es neutro bajo SU(8). En los puntos mejores rompe la regla que deja ligeras algunas parejas.
- Con S grande hay que exigir que S⁴ respete la regla. Pasan 2529 de los 7483 puntos, de 41 tipos. De ellos, 375 tenían cota de fuerzas menor que 1. Calculados los 375: el mejor da 0,44, con M_R = 1,3 · 10¹³ GeV y el top en su sitio (0,5 a 0,8). Son cinco puntos distintos por debajo de 1. `numerical`
- Los cinco dan un neutrino mayor de 1 eV a 10¹⁰ eV. En los de 10¹⁰ la fórmula ya no vale, pero *el punto muere igual*. `numerical`, con el Higgs que da el top.
- Con S pequeño la regla se rompe solo en S⁴: 10⁻⁸ si S = 0,01. Entonces sirven los puntos buenos.

## 4. Neutrinos

En D20 hay 131 fermiones neutros. Las cargas exactas, a cualquier orden, dicen que 125 pesan sin ningún campo que rompe y 6 con uno. `numerical`

Tres escalones posibles para el neutrino que va con el top, con una masa de Dirac de unos 120 GeV y M_R = 1,3 · 10¹³ GeV (`heuristic`):

| Masa propia μ del neutro oculto | Neutrino ligero |
|---|---:|
| M, permitida sin freno | 4 · 10⁴ eV |
| M_R | 1 eV |
| M_R² ÷ M | 3 · 10⁻⁵ eV |

El dato, 0,05 eV, no está en ningún escalón. *S⁴ pone un escalón ajustable*: μ = S⁴ · x² · M, 2 · 10⁹ GeV con S = 0,01. La cuenta gruesa da 0,004 eV; las matrices enteras dan de 0,007 a 0,4 eV en ocho cálculos (cuatro juegos de números, dos Higgs).

**Respuesta a la pregunta del encargo:** sí, el mayor llega a 0,05 eV con el Higgs que da el top, si S está entre 0,005 y 0,015. El segundo no: sale entre 7 · 10⁻⁸ y 3 · 10⁻⁶ eV con S = 0,01, y hacen falta 0,009.

## 5. Robustez

- *x = 0,3 en vez de 0,6* (con 48 campos): el fallo sube a 0,84 con S = 0,01 y a 1,24 con S = 0,03. SU(8) ya es fuerte en 0,01, y por encima de 0,03 no cierran las fuerzas. *La ventana casi desaparece.* La salida pide x cercano a 0,6 o mayor.
- *El exponente de x en los términos con S⁴ no está calculado.* He puesto x². Cambiarlo a x⁰ o x⁴ equivale a mover S un 23 %.
- Con 48 y con 31 campos sale lo mismo: 0,65 y 0,54 con S = 0,01.

## 6. Lo que casi me engaña

- El punto de fallo 0,44 cumplía forma, fuerzas y top. *Solo los neutrinos lo mataron.* Conviene mirarlos antes de dar por bueno un punto.
- Primero salían neutros de más con masas de 0,02 a 6 GeV. Era un efecto de cortar la cuenta en cuatro campos. Con las cargas exactas desaparecen; la masa del neutrino ligero apenas cambia.
- **Corrección a build-nolock:** falta un fermión 70 real de SU(8). No cambia su b, porque pesa x² · M sin ayuda de S.

## 7. Límites

- Que S y los demás se enciendan se impone. Está comprobado D = 0, no que el resto del potencial lo permita.
- Fuerzas a un lazo, escalares pesados salvo los ya dichos, sin umbrales de la cuerda. La rotura de SU(8) no se siente en nuestras fuerzas a un lazo, salvo por la masa de los antiochos.
- Los escalares (2_L; 8̄) se suponen pesados en la cuerda, como en build-nolock. *Si alguno se enciende, rompe la fuerza débil.*
- No he calculado cuántos estados pesados atados quedan del universo temprano, ni las parejas de color de 10⁸ a 10⁹ GeV y el protón.
- Frase de la lista de 32 que rompe: la supersimetría del espacio y el tiempo, igual que D20.
- *Paso 3 del encargo* (otra cuerda sin 28 neto): no hace falta, porque el paso 2 funciona.

## 8. Títulos propuestos para el registro

- **R18220** (`symbolic`): un escalar 28 con valor v · J rompe SU(8) en Sp(8) y conserva el candado de la media carga.
- **R18221** (`numerical`): en D20 el escalar S existe, y con él pesan los cuatro antiochos, el 28 y el 70; queda Sp(8) sin materia.
- **R18222** (`numerical`): con S grande, 375 puntos, cinco distintos con fallo menor que 1, todos muertos por el neutrino.
- **R18223** (`numerical`): punto con 31 campos, D = 0 en todas las direcciones, S = 0,01 M, fallo 0,54, M_R = 2,8 · 10¹² GeV, un top.
- **R18224** (`heuristic`): S⁴ fija la masa del neutro oculto; el neutrino mayor llega a 0,05 eV con S entre 0,005 y 0,015 M.
- **R18225** (`literature`): el final de SU(8) con un 28 y cuatro antiochos no está decidido.

**Líneas para el mapa.** D20 · viva con condiciones · la duda del final de SU(8) se quita con S; falta que el potencial lo encienda. D20 con S grande · muerta · neutrino de más de 1 eV.

## 9. Siguiente paso exacto

El segundo neutrino. S⁴ solo da masa útil a una combinación de neutros. Hay que mirar en este punto qué cargas prohíben la segunda, y si un Higgs que mezcle los dos que dan top (246 y 254) la sube de 10⁻⁶ a 0,009 eV. Es una cuenta sobre las mismas matrices. *Para la línea de la energía del vacío: el escalar S (campos 67, 70, 78 y 87) es el que debe salir con masa al cuadrado negativa y pequeña.*

## A. A mano, antes del punto

### A1. Lo que se sabe de SU(8) con un 28 y cuatro antiochos

Textos leídos, no solo los resúmenes.

| Trabajo | Qué dice para N par | Qué clase de argumento |
|---|---|---|
| Csáki, Murayama, Telem, arXiv:2104.10171 (2021) | SU(N−4) de los antifundamentales baja a Sp(N−4); *ningún fermión sin masa* | exacto con supercompañeras y ruptura pequeña; después, continuidad |
| Bolognesi, Konishi, Luzio, arXiv:2101.02601 (2021); con Orso, arXiv:2410.14598 (2024) | una anomalía de signo prohíbe el final con compuestos ligeros | simetrías generalizadas |
| Smith, Karasik, Lohitsiri, Tong, arXiv:2106.06402 (2021) | esa anomalía no existe; hay un camino que llega al final con compuestos | construcción explícita del camino |

*N = 8 no está decidido.* `literature`

El final con compuestos pasa todas las cuentas de anomalías. Sea la carga de A igual a −4 y la de los antiochos F igual a 6. El compuesto A F F es un 10 simétrico de SU(4), con carga −4 + 6 + 6 = 8.

| Cuenta | Arriba | Abajo |
|---|---:|---:|
| SU(4)³ | 8 | 4 + 4 = 8 |
| SU(4)² × U(1) | 8 · 6 ÷ 2 = 24 | 3 · 8 = 24 |
| U(1)³ | 28 · (−64) + 32 · 216 = 5120 | 10 · 512 = 5120 |
| U(1) | 28 · (−4) + 32 · 6 = 80 | 10 · 8 = 80 |

`symbolic`. En D20 los antiochos son (2_R, 2′; 8̄), con cargas eléctricas +1/2 y −1/2. Los diez compuestos tienen entonces cargas −1, 0 y 1. *Ese es el final que mata la cuerda.*

### A2. Lo que añade la cuerda: no hace falta esperar a la fuerza fuerte

1. El contenido de SU(8) en D20 es: fermiones 28, cuatro antiochos y **un 70 real**; escalares **un 28 complejo S** y dos (2_L; 8̄). El 70 no estaba contado en build-nolock. `numerical`
2. S no siente ninguna de nuestras fuerzas. Solo tiene una carga U(1) de las que ya hay que romper. `numerical`
3. Un 28 es una matriz antisimétrica de 8 × 8. Si vale S = v · J, con J cuatro bloques (0, 1; −1, 0), entonces S S⁺ = v² · 1. *Es proporcional a la unidad: SU(8) no pide espejo.* La carga U(1) de S sí hay que compensarla con los otros campos. `symbolic`
4. J deja viva la fuerza Sp(8), de 36 vectores. Los otros 63 − 36 = 27 pesan g · v. `symbolic`
5. **El candado aguanta.** El −1 de SU(8) está en Sp(8). Una carga de 1/2 lleva siempre un número impar de índices de SU(8), y S lleva dos. Encender S no cambia si el número es par o impar. *Con un número impar de índices no se forma nada neutro bajo Sp(8).* `symbolic`
6. Bajo Sp(8) el 8̄ y el 8 son lo mismo. *Por eso los antiochos ya pueden pesar*: 8̄ 8̄ contiene un neutro. En SU(8) no lo contenía.
7. El 28 pasa a 27 + 1 y el 70 a 42 + 27 + 1. El choque de primer orden 28 · 70 · S existe. `numerical`

Si todo eso pesa, abajo queda Sp(8) *sin materia*. Una fuerza pura confina y no tiene fermiones ligeros. **La duda de A1 desaparece: no se elige final, se sale de la pregunta.** El precio es que S esté encendido, y eso se impone.

### A3. Lo que puede salir mal

El punto vive de una regla de orden tres que deja ligeras algunas parejas de color. El producto S⁴ (el pfaffiano) es neutro bajo Sp(8). Si S⁴ no respeta la regla, esas parejas pesan y las fuerzas dejan de unirse. *Hay que elegir puntos donde S⁴ la respete.*
