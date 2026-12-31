# build-w0: el número que une gravedad y materia en un vacío (W)

**Construido:** la condición exacta para que W se anule por sí solo (una cuenta de rangos, en segundos) y el valor de W en los 558 vacíos de M65.
**Qué cambia:** W no puede ser "un poco" distinto de cero en una cuerda con fuerzas de tamaño uno: es cero o es del tamaño de la cuerda. La constante pequeña del freno no sale de una potencia alta de los campos; tiene que salir de una fuerza de choque que ya sea pequeña.
**Nuevo y comprobación:** nuevo, que W no depende del tamaño de los campos y el salto entre cero y 0.008 M_P³ en M65. Comprobación, W₃ = −2 W₆ y el cero donde la cuenta lo exige.

> **Corregido en [build-longweak](build-longweak.md) el mismo día.** (1) El área libre (paso 6 y sección E, origen 1) no puede dar la constante: el equilibrio del área la borra. (2) "Ninguna potencia xⁿ" es demasiado fuerte: W depende solo de las fuerzas, pero puede llevar una potencia alta de un cociente de fuerzas. (3) La cuenta de rangos se hace con invariantes, no con componentes; así se explican 22 de los 32 ceros.

## Página para el propietario

**Paso 1. El número que falta.** El gravitino es el compañero de la gravedad. Su masa es un número, W, que se obtiene sumando todos los choques de partículas en el vacío. Si W es cero, los supercompañeros siguen sin separarse. Si W es grande, se separan ya a la escala de la cuerda. Al freno le hace falta un W pequeñísimo, entre 10⁻¹⁰ y 10⁻⁸ en unidades de Planck, y hasta ahora lo poníamos a mano.

**Paso 2. La cuenta.** En un equilibrio, cada campo está quieto. Eso obliga a que los choques en los que participa sumen cero. Con esas sumas se demuestra algo sencillo: *W solo puede ser distinto de cero si un mismo grupo de partículas se puede formar de dos maneras, con distinto número de choques.*

**Paso 3. Un ejemplo.** Un choque A de tres partículas, otro B de otras tres, y un choque C de las seis a la vez.

- De la primera manera, A y B: dos choques.
- De la segunda manera, C: un choque.
- Resultado: W = −(fuerza de A) × (fuerza de B) ÷ (fuerza de C).

No queda ningún campo en la fórmula. Solo quedan fuerzas.

**Paso 4. Los 558 vacíos.** En 532, W es cero. En 26, W vale entre 0.008 y 0.10 en unidades de Planck. En medio no hay nada. En esos 26 el gravitino pesaría más de 10¹⁷ GeV, como la propia cuerda. Además, los 26 están donde los campos son tan grandes que la serie deja de ser de fiar.

**Paso 5. Qué significa.** Es una buena noticia y una condición. La buena noticia: donde los campos son pequeños, W es cero por una razón, y la cuerda no rompe los supercompañeros demasiado pronto. La condición: subir a choques de nueve, doce o más partículas no hace W pequeño poco a poco. Lo que importa es el tamaño de las fuerzas.

**Paso 6. De dónde puede salir la constante.** De la fórmula del paso 3: si A es muy débil, W es muy pequeño. Una fuerza muy débil aparece cuando las tres partículas viven en puntos separados del espacio pequeño, porque la cuerda tiene que estirarse para unirlas. Y la misma debilidad hace pequeños los campos, así que la serie vuelve a ser de fiar. En M65 no puede ocurrir: su espacio pequeño tiene un tamaño fijo. *(idea por comprobar)*

## A. A mano, antes de leer ningún número

**Qué es W.** Una suma de productos de campos, W = T₁ + T₂ + … Cada T es (fuerza del choque) × (campos). Un equilibrio con supercompañeros pide que la pendiente de W en cada campo sea cero (F = 0). El valor de W que queda da la masa del gravitino, m = e^(K/2) · |W| ÷ M_P².

**Paso 1. Una cuenta por campo.** Campo × pendiente = 0 para cada campo a. Eso dice: la suma de los productos que llevan a, contando cuántas veces lo llevan, es cero.

    para cada campo a:   Σ_j n(j,a) · T_j = 0        n(j,a) = veces que el producto j lleva el campo a

**Paso 2. Pesos.** Se da a cada campo un peso q_a, el que se quiera. El producto j pesa p_j = Σ_a n(j,a) q_a. Entonces Σ_j p_j T_j = 0, y restando de W:

    W = Σ_j (1 − p_j) · T_j

**Paso 3. La condición exacta** (`symbolic`, dos líneas). Hay pesos con p_j = 1 para todos los productos encendidos ⇒ W = 0. Si no los hay, existe una combinación de los productos, con coeficientes c_j, que no contiene ningún campo (Σ_j c_j n(j,a) = 0) y cuya cuenta Σ_j c_j no es cero. Son las dos caras del mismo teorema de álgebra lineal.

- *W puede ser distinto de cero solo si el mismo producto de campos se puede formar de dos maneras con distinto número de choques.*
- Ejemplo: (UUU) · (ttt) = (UUU ttt). A la izquierda dos choques, a la derecha uno. Σc = 1 + 1 − 1 = 1.
- La cuenta: rango de la tabla n(j,a), y rango de la misma tabla con una columna de unos. Iguales ⇒ W = 0. Distintos ⇒ W permitido.
- Contiene lo que ya decía la parte 444. Un solo producto de otro peso, con sus campos independientes de los demás, no forma ninguna combinación nueva: F = 0 lo apaga y W = 0. Hacen falta dos ligados entre sí.
- Vale a primer orden y a todos, porque usa F = 0 y no el tamaño de los campos. Es condición necesaria para W ≠ 0; que sea suficiente depende de que haya equilibrio con D = 0.

**Paso 4. Cuerdas de tres giros, M65.** U = campo sin girar, uno por plano (U₀, U₁, U₂); t = campo girado; q = campo del otro giro, el de orden dos.

| productos encendidos | pesos que dan 1 a todos | W |
|---|---|---|
| solo ttt·Uⁿ, cualquier n | t = 1/3, U = 0 | 0 a todo orden |
| solo productos de U de tres campos | U = 1/3 | 0 |
| ttt y UUU, sin mezclas | t = U = 1/3 | 0 |
| ttt, UUU, y ttt·UUU | no hay: 1 + 1 ≠ 1 | permitido |
| ttt·Uⁿ y seis t con U | no hay: seis t pesan 2 | permitido |

**Paso 5. La regla de fases no lo impide.** Girar solo el plano i multiplica U_i por ω = e^(2πi/3), W por ω, y cada t por una potencia de ω según su esquina. Con U₀, U₁ y U₂ encendidos la regla está rota por los propios valores, y W ∝ U₀U₁U₂ × (invariante) está permitido. Solo si una combinación de esos giros y de las cargas deja quietos todos los valores, W = 0 por fases. (`symbolic` para M65.)

**Predicción para los 558 vacíos.** En la tabla de M65 los productos UUU de tres campos no son cero (son 1224 productos de tres campos; 369 son UUU y 369 son ttt). Por tanto:

1. Donde la cuenta de rangos dé iguales, |W| tiene que ser cero dentro del error.
2. Con peso 1/3 para todos los campos: los productos de tres pesan 1 y los de seis pesan 2. Luego en cada vacío W = −W₆ y W₃ = −2 W₆, donde W₃ y W₆ son las dos partes de la suma. Es una comprobación exacta, sin libertad.
3. W no será cero en general. Tamaño: el de los choques de seis, W ~ k₆ · v⁶, con v el valor típico. A 1/α = 14.5, W ÷ M_P³ ≈ 0.09 · Ŵ, con Ŵ en las unidades del cálculo; para v entre 0.2 y 0.4 sale de 10⁻⁵ a 10⁻³. No 10⁻⁸.

**Qué cuenta como fallo.** Un vacío con rangos iguales y |W| mayor que su error; o W₃ + 2 W₆ distinto de cero por encima del error.

**Precisión.** Los puntos guardados tienen F ≲ 10⁻¹¹. Se afinan hasta F ~ 10⁻¹⁴ antes de leer W. El error de W es a lo sumo Σ_a |φ_a F_a| más el redondeo de la suma de los |T_j|. Por debajo de eso, "cero" significa "cero dentro del error".

## B. Lo que salió

Los 558 puntos se afinan con Newton: F y D quedan en 10⁻¹⁶ de mediana (peor caso 6·10⁻¹²). Unidades: Ŵ = W en las unidades del cálculo; a 1/α = 14.5, W ÷ M_P³ = 0.088 Ŵ y el gravitino es 2.15·10¹⁷ GeV × e^(K/2) × |Ŵ|.

| | SU(3) oculto | SU(2) oculto | total |
|---|---|---|---|
| vacíos | 342 | 216 | 558 |
| la cuenta exige W = 0 | 322 | 178 | 500 |
| · |Ŵ| mayor entre ellos | 7·10⁻¹⁶ | 4·10⁻¹⁶ | |
| la cuenta permite W | 20 | 38 | 58 |
| · y W es cero | 12 | 20 | 32 |
| · y W no es cero | 8 | 18 | **26** |

(`numerical`)

1. **Primera predicción, cumplida:** 500 de 500 son cero dentro del error (peor error de Ŵ 3·10⁻¹², mediana del gravitino 8 GeV, peor caso 7·10⁵ GeV).
2. **Segunda, cumplida:** |W₃ + 2 W₆| ≤ 6·10⁻¹⁴ en los 558.
3. **Tercera, fallida.** Había escrito que W no sería cero en general y que valdría de 10⁻⁵ a 10⁻³. No existe ese tramo. En 249 de los 500 todos los productos se apagan uno a uno; en los otros 251 están encendidos y se cancelan.
4. **Los 26:** |Ŵ| de 0.086 a 1.14, es decir W de 0.008 a 0.10 M_P³. En 12 vale 1 con todas las cifras calculadas. Gravitino de 1.1·10¹⁷ a 1.5·10¹⁸ GeV, con K = Σ|φ|² (solo el primer término) entre 1.9 y 4.9. Con W tan grande, F = 0 sin gravedad ya no es el equilibrio verdadero: estos 26 quedan fuera por dos razones.
5. **Dónde están.** El mayor valor, en unidades de la cuerda, va de 1.37 a 2.0 en los 26. Por debajo de 1.3 hay 231 vacíos y los 231 tienen W = 0 (91 con productos encendidos).

Los 32 en que la cuenta permite W y sale cero enseñan que la cuenta es necesaria y no suficiente: ahí cada grupo de choques se cancela por separado.

## C. El tamaño de W: por qué no hay término medio

**C1. W no depende de los campos** (`symbolic`). En una familia continua de soluciones de F = 0, dW = F·dφ = 0. Luego W es constante en toda la familia. El término D solo elige un punto dentro de ella: su tamaño no entra en W. Con un número finito de productos hay un número finito de familias, y por tanto una lista finita de valores de W, fijada solo por las fuerzas de los choques.

Comprobación (`numerical`): los 26 vacíos y 20 de los de W = 0, sacudidos al azar tres veces cada uno (138 pruebas) y devueltos a F = 0. En 75 el punto final está lejos (los campos cambian un 74 % de mediana) y W cambia menos de 10⁻¹⁵. En 4 se cae en otra familia, con otro W. En 59 Newton no converge, y no dicen nada.

**C2. La fórmula más sencilla** (`symbolic`). Productos A = a·X, B = b·Y, C = c·X·Y, con X e Y grupos de campos distintos:

    a + c·Y = 0     b + c·X = 0
    X = −b ÷ c      Y = −a ÷ c      W = −a·b ÷ c

**C3. Con las fuerzas de nuestra regla.** Un choque de 3(m+1) campos tiene fuerza g·k₆^m × (número de tamaño uno). Midiendo los campos en unidades de k₆^(−1/3), la g y la k₆ salen fuera de todo: W = (g ÷ k₆) × (número), al orden que sea. Por eso un choque de orden 9 o 12 que rompa la regla no da xⁿ: da otra vez cero o el tamaño de la cuerda. (`symbolic` para la escala; que el número sea de tamaño uno está visto hasta seis campos, `numerical`, y es `heuristic` más allá: con muchos choques distintos podría bajar algo, no ocho órdenes.)

**C4. Y entonces la serie no es de fiar.** W ≠ 0 pide k₆·φ³ ~ 1, que es donde todos los órdenes pesan igual. Coincide con B5.

**C5. Comparación con la parte 467.** Allí el producto que compensa la anomalía lleva al menos 21 valores en M56. No es la misma cuenta: esos 21 valores multiplican a una fuerza e^(−S), que ya es pequeña. En la parte de W que viene de choques corrientes, el número de campos no decide el tamaño. Las mismas cargas no dan las dos cosas. (`heuristic`)

## D. El primer choque que rompe la regla en M65

Para los 251 vacíos con W = 0 exigido y productos encendidos, se añaden los choques de nueve campos que cargas y planos permiten y se repite la cuenta (`symbolic` en la cuenta; ninguna integral nueva):

| choques añadidos | vacíos en que la cuenta deja de exigir cero |
|---|---|
| ttt·U⁶ (regla exacta) | 1 |
| + seis t · UUU | 179 |
| + los que llevan el otro giro (fuerza sin calcular) | 182 |
| quedan protegidos hasta nueve campos | 69 |

- El primero es **seis t con tres U**, de nueve campos. Con una U de cada plano, su fuerza ya se vio distinta de cero en build-allorders en dos casos; no todos los de esta clase están calculados.
- En los 249 con todo apagado no rompe ninguno.
- No cuento U⁹ ni nueve t (sus parientes de seis campos son todos cero).
- Que la regla se rompa no hace W ≠ 0 en el mismo punto; permite familias nuevas, con W del tamaño de C3.

## E. Lo que se pide a la próxima madre

**La cuenta, en segundos.** Tabla n(j,a): una fila por choque permitido entre los campos encendidos, una columna por campo. Rango r. Rango r' con una columna más, de unos.

- r = r' hasta n campos ⇒ W = 0 hasta n campos.
- r' = r + 1 ⇒ W permitido; si las fuerzas son de tamaño uno, W sería del tamaño de la cuerda.

**Enunciado.** *La cuerda debe cumplir r = r' con todos sus choques de fuerza de tamaño uno, y dejar r' = r + 1 solo cuando se añade un choque de fuerza muy pequeña.* Entonces, si ese choque es A, W ≈ −a·b ÷ c. Es pequeño por a, y el grupo de campos Y = −a ÷ c es pequeño por lo mismo.

**Cuánto de pequeña.** Para W entre 10⁻¹⁰ y 10⁻⁸ M_P³ hace falta a·b ÷ c entre 1.1·10⁻⁹ y 1.1·10⁻⁷: un exponente entre 16 y 21. Dos orígenes posibles (`heuristic`):

1. *Distancia.* Tres campos girados en tres esquinas distintas de un plano de tercios se atraen con fuerza ~ e^(−2πT/3), con T el área del plano (fórmula conocida que escribo de memoria, sin haber abierto una referencia: hay que comprobarla). La suma de las áreas de los planos que intervienen debe valer entre 7.6 y 9.8; por ejemplo, tres planos con T ≈ 3. Hay que restar lo que se debilite c, y comprobar que la fuerza b y nuestras masas no se apaguen con ella. M65 no sirve: sus áreas están fijas.
2. *Una fuerza oculta.* El factor e^(−S) de la parte 467.

Es una condición sobre las áreas, y cambia una elección a mano (la constante) por otra (el tamaño T) hasta que algo fije T.

## Límites

- 558 puntos no son todos los vacíos de M65; salieron de arranques al azar.
- La tabla llega a seis campos. K se toma a primer orden y 1/α = 14.5 es una elección; otra solo cambia el factor común.
- "Encendido" es |φ| > 10⁻⁵.
- W = 0 con F = 0 deja a los supercompañeros sin separar: hace falta aún el freno.
- Elegido a mano: nada nuevo. Reproducido de nuestro mundo: nada nuevo.

## Títulos propuestos para el registro (sin tocarlo)

- R17884 · W = 0 en F = 0 si existe un peso por campo que da 1 a todos los productos; W ≠ 0 pide r' = r + 1. `symbolic`
- R17885 · Con fuerzas de tres y seis campos, W = −W₆ y W₃ = −2W₆. `symbolic`, visto en 558 puntos a 6·10⁻¹⁴
- R17886 · M65: 532 de 558 vacíos con W = 0; 26 con W de 0.008 a 0.10 M_P³; ninguno en medio. `numerical`
- R17887 · W es constante en cada familia de F = 0 y no depende del tamaño de los campos ni del término D. `symbolic`
- R17888 · Tres choques ligados: W = −ab/c. `symbolic`
- R17889 · Con fuerzas g·k₆^m, W = (g/k₆) × número a cualquier orden: sin potencia xⁿ. `symbolic` la escala, `heuristic` el tamaño del número
- R17956 · M65: el primer choque que rompe la regla tiene nueve campos (seis t, tres U) en 179 de 251 vacíos con productos encendidos. `symbolic` la cuenta; fuerza vista distinta de cero solo en dos casos
- R17957 · Una constante de 10⁻¹⁰ a 10⁻⁸ pide un exponente total de 16 a 21 en las fuerzas. `heuristic`

R17958 a R17969 quedan libres.

## Reproducir

`agents/opus-5.5-high/scripts/build_w0.py` con `read`, `tally`, `mass`, `first`, `move`. Salidas en `data/build_w0.txt` y `data/build_w0.json`. Entradas: los ficheros `build_m65three*`, `build_m65two*` y `build_sixcoef.json` de la rama build-planefam (4c59b1b7) en la carpeta `DATA2`. No se ha corrido pytest, Lean ni CI.

## Paso siguiente

En la madre que se elija con áreas libres: hacer la cuenta r y r' dos veces, primero con los choques de fuerza de tamaño uno (tiene que dar r = r') y luego añadiendo los de esquinas separadas (tiene que dar r' = r + 1), y leer a·b ÷ c como función de T.
