**Qué se ha construido:** la parte de W de M65 con tres campos t, como función de los campos sin girar, a todo orden. Sale de una sola función elemental de SU(3). Se entrega como un programa que devuelve W, sus derivadas y K.
**Qué predicción cambia:** el corte de la serie en u = 0,56 deja de hacer falta para esos términos. Seis t con campos sin girar de un solo plano se anulan siempre. *Pero con un campo sin girar de cada plano no se anulan*, y ese es ahora el primer término sin tabla.
**Qué es nuevo y qué es comprobación:** nuevos, la regla izquierda × derecha, la razón de los 486 ceros y los 6240 productos de nueve campos. Comprobación: los 648 de seis y la función hipergeométrica de build-ninecoef. Conocidos, K y que los acoplos girados dependan de los campos sin girar por funciones de este tipo. **Elegido:** nada.

# build-allorders: W de M65 a todo orden en los campos sin girar

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17845 a R17852, solo propuestas. Un autor, sin lector, nivel árbol. Programa: [build_allorders.py](../scripts/build_allorders.py). Salida: [build_allorders.txt](../data/build_allorders.txt). Tabla: [build_allorders.json](../data/build_allorders.json). Viene de [build-ninecoef](build-ninecoef.md).

## 0. Una página para el propietario

**Paso 1. De lista a función.** En M65 hay partículas giradas (t) y sin girar (U). El choque de tres t cambia cuando los U tienen valor. Hasta ahora lo sabíamos por partes: con tres U, con seis U. Aquí está la suma entera.

**Paso 2. Una cuerda tiene dos lados.** Las ondas van hacia la izquierda y hacia la derecha. El acoplo es un producto:

  número de la izquierda × número de la derecha.

La izquierda lleva las cargas. La derecha lleva los planos.

**Paso 3. Los números de la derecha.** Con todos los U en un plano, y sin mirar el signo:

- 0 campos: 1
- 3 campos: 1
- 6 campos: 2
- 9 campos: 8
- 12 campos: 152

**Paso 4. Izquierda igual a derecha.** En el caso más sencillo, la izquierda da los mismos números. El acoplo lleva entonces sus cuadrados: 1, 1, 4, 64, 23104. Eran los cuadrados raros del informe anterior, y ya tienen explicación.

**Paso 5. Seis partículas giradas.** Había 486 productos que daban cero sin saber por qué. La razón: los tres planos ven exactamente el mismo dibujo. La amplitud pide combinar tres dibujos *distintos* con signos alternos, como un determinante. Con tres filas iguales, el determinante es cero.

- Seis t solas: cero.
- Seis t con U de un solo plano: cero, porque quedan dos filas iguales.
- Seis t con un U de cada plano: las tres filas son distintas. *No es cero.*

**Paso 6. Cuánto pesa lo que falta.** Con los valores guardados multiplicados por 1,5, ese término empuja un 4,5 % de lo que empujan los de seis campos, en el vacío mediano. En el peor de los 57 empuja más que ellos.

**Paso 7. ¿Qué dice de las tres copias?** Menos de lo que esperábamos.

- Hay cuatro quarks Q posibles: uno por plano y uno girado. Los de los planos chocan con su quark u y su Higgs con la fuerza exacta g. La función no los toca.
- Solo el cuarto, el girado, lleva la función.
- La función no da jerarquías grandes: sus dos valores básicos están en proporción 0,74 o 0,94, no 1 a 100.
- Sí puede llevar una fase que no se quita con nombres. Pero solo si los valores de los U ya la tienen. La cuerda no la pone: todos los coeficientes son reales.

**Qué decide esto.** build-m65three puede buscar vacíos sin el corte de 0,56 en los términos t t t. Las masas de los quarks no vendrán de áreas en M65; tienen que venir de cómo se reparten los Higgs.

## A. Escrito antes de calcular

**Conjetura, a mano.** Con tres campos t en ∞, 1 y 0, la regla de build-ninecoef es la expansión de una exponencial. Si J(U) es la suma de las corrientes izquierdas de los campos sin girar, cada una con su valor,

  F(U) = ⟨t₃| t₂(1) exp(Λ J(U)) |t₁⟩.

1. F solo ve el álgebra izquierda que generan los campos sin girar. Si es un producto de álgebras simples, *F es un producto de funciones*, una por álgebra.
2. En cada álgebra, F solo depende de combinaciones invariantes de los U. Para SU(3) con un U por raíz es una sola: S = Λ³ U₁U₂U₃.
3. Por tanto, un número finito de funciones de pocas variables.

**Pasa** si F y sus signos dan los 648 acoplos de seis campos (108 ceros, 432 de tamaño 1, 108 de tamaño 2) y los 150 de nueve de la muestra (121 ceros; el resto 4, 8, 12, 20, 28 y 40), sin ajustar nada. *Falla* si uno no sale.

**K pasa** si el logaritmo conocido da la métrica simple a orden cero y su corrección a segundo orden coincide con un cálculo aparte de la cuerda, o con el borde ya fijado.

**Seis t.** Pasa una razón que anule los 486 sin integrar. Después, la misma razón aplicada a seis t con tres U: o los anula todos, o doy el primero que sobrevive.

**Copias.** Hay fase si un producto de acoplos que no cambia al renombrar campos sale complejo. Sin ajuste a masas medidas y sin búsqueda.

## B. El cálculo

**1. La forma general** (simbólico). Para tres t y n campos U, con Nᵢ de ellos en el plano i:

  acoplo = Λⁿ × (ℓ ÷ n!) × r(N₁) r(N₂) r(N₃)

- ℓ es la suma de la función izquierda sobre los n! órdenes: un entero.
- r(N) es el promedio de N cambios de imagen en un plano. *Antes tomé la constante derecha como ±1. Es ±2 con seis U en un plano.* Los números de nueve campos de build-ninecoef ya la incluían y no cambian.

Sumado, con J(U) la corriente izquierda de los U y vᵢ una variable formal por plano:

  F(U) = promedio en v de ⟨t₃| t₂(1) exp(Λ J(v₁U₁ + v₂U₂ + v₃U₃)) |t₁⟩, con promedio de vᵢᴺ = r(N).

Mi conjetura de la sección A olvidaba el promedio en v. *Sin él, los de nueve campos salen a la mitad.* Lo encontré al comparar los dos cálculos.

**2. Los números r(N)** (simbólico, comprobado; orden `pieces`). Cada plano es una SU(3) de nivel uno. Los t llevan una de tres esquinas.

| Esquinas de los tres t | N | r(N) |
|---|---|---|
| distintas | 0, 3, 6, 9, 12, 15 | 1, −1, 2, −8, −152, −1240 |
| la misma | 1, 4, 7, 10, 13 | 1, 0, −6, 0, −216 |

Su función generadora es un producto de tres funciones sigma de Weierstrass del toro hexagonal, con g₂ = 0 y g₃ = −1/27: con ceros en 0 y los dos puntos ℘ = 0 (misma esquina), o en los tres puntos ℘³ = 1/54, ℘′ = 1/3 (distintas). La encontré ajustando los primeros coeficientes. Después predijo r(12) = −152, y la cuenta directa sobre 34650 órdenes da −152. No la he demostrado a todo orden. Los valores con N = 13 y 15 salen de ella. Sus cuadrados dan los de build-ninecoef: 23104 = 152² y 1537600 = 1240².

*r(4) = 0 explica por qué se anulaban 110 de los 150 productos de la muestra: los que tenían 1, 1 y 4 campos por plano.*

**3. La izquierda** (simbólico). Los U del conjunto 18 viven en dos E8 que no se mezclan (numérico, por las raíces). Por eso ℓ ÷ n! se parte en dos factores. Dentro de una E8, los valores planos de los U se pueden llevar, con la fuerza de gauge, a tres SU(3) perpendiculares. Ahí la izquierda es un producto de funciones elementales de una variable, S = Λ³U₁U₂U₃. *Esta reducción a tres bloques es un argumento por la teoría de álgebras; no la he comprobado con un vacío.*

En un bloque, con esquinas distintas: 1 − S/6 + S²/360 − S³/45360 + …

**4. ¿Órdenes o vectores?** Los enteros son sumas de órdenes con signo. Un U en cada uno de seis bloques da 720: todos los órdenes suman. Dos tríos cerrados perpendiculares, uno en cada plano, dan 20 = 6!/(3! 3!). *La idea del coordinador se cumple en parte:* F es el acoplo de tres campos en otro punto del espacio de tamaños y ángulos. En un plano es la función conocida. No la he escrito como suma sobre vectores de la red; probé esa forma para r(N) y no la encontré.

**5. Pruebas de la tabla de nueve campos** (numérico, órdenes `table` y `store`)

| Prueba | Resultado |
|---|---|
| 648 productos U³ttt contra la tabla de seis campos | iguales, tamaño y signo |
| constante derecha contra r(N₁)r(N₂)r(N₃) | sin diferencias en los calculados directamente; los de 1, 1 y 4 campos, por muestra |
| productos U⁶ttt, con repetidos | 6240; 4608 cero, 1632 no |
| identidades de gauge de U⁶ttt | 8028, *cero fallos*; con un signo cambiado, 14 |
| W del programa contra la función cerrada, u = 0,47 | 1,3152 hasta nueve campos; 1,3168 a todo orden |

Los 150 de la muestra de build-ninecoef usan la misma regla: no son una prueba aparte.

**6. En un plano, todo orden** (simbólico). Las dos funciones independientes son

  a = 1 + S/6 + S²/180 + …,  b = ∛S (1 + 0·S + S²/140 + …),  (b/a)³ = x,

con x el argumento de la hipergeométrica. Orden `use`:

| u | hasta 6 campos | hasta 9 | todo orden |
|---:|---:|---:|---:|
| 0,31 | 1,085 | 1,087 | 1,087 |
| 0,47 | 1,298 | 1,315 | 1,317 |
| 0,56 | 1,503 | 1,554 | 1,563 |
| 0,70 | 1,983 | 2,176 | 2,282 |
| 0,85 | 2,760 | 3,379 | 4,563 |

*El límite nuevo:* con la tabla de nueve campos, el error en esta dirección es menor del 1 % hasta u = 0,56 y del 5 % en 0,70.

**7. K** (literatura para la forma; comprobado su radio). K = −M_P² log det(1 − uu†), con u la matriz de planos por cargas. Es la forma −log det(T + T̄) de Ibáñez y Lüst (hep-th/9202046, ecuación para el caso de nueve módulos), en coordenadas de disco. Los t llevan peso −2/3 por plano, y −5/3 en el plano donde tienen un oscilador (misma referencia).

- *Segundo orden:* K = u² + u⁴/2 + … El término u⁴/2 queda fijado por el radio. El radio sale de las amplitudes: S = 17,1946 u³ tanto por Λ como por el borde (build-ninecoef). No he calculado aparte la amplitud U Ū U Ū.
- Es exacta en direcciones planas. Fuera de ellas solo vale el orden más bajo.
- *K no decide si hay vacío.* Con W = 0 y F = 0, las ecuaciones son las derivadas de W, sin K. K solo entra en D = 0 y en las masas. (simbólico)

**8. Seis t** (simbólico, comprobado con números; orden `six_t`)

1. En M65 los t neutros solo llevan tres tríos de esquinas: (3, 2, 1), (2, 1, 3) y (1, 3, 2). La esquina en un plano fija las otras dos. Los tres planos ven, por tanto, el mismo reparto de t.
2. La amplitud de seis t lleva tres cambios de imagen, uno por plano. El del plano i aporta una forma ωᵢ, un polinomio de grado dos como mucho.
3. Los fermiones obligan a antisimetrizar: la amplitud es det[ωᵢ(xⱼ)]. *Con el mismo reparto en los tres planos, las tres formas son la misma y el determinante es cero.*
4. Un U no toca los fermiones. Solo cambia la forma de su plano. Si todos los U están en un plano, dos filas siguen iguales: *cero con cualquier número de U*.
5. Con U₁U₂U₃, uno por plano, el determinante no se anula. De 80 productos al azar, los 80 tienen lado derecho.

Cuatro integrales de seis puntos: +3,98 ± 0,93; +2,98 ± 1,43; +0,34 ± 1,10; −5,24 ± 0,94. *Dos son distintas de cero con más de cuatro errores.* Las partes imaginarias son compatibles con cero. Hay 7992 productos de este tipo con campos distintos; con los pasos 1 a 4 se van 4320.

**W de M65, entonces** (campos neutros U y t):

  W = g [ U U U + F(U) t t t + (6 t con U de dos o tres planos) + … ]

La primera parte es exacta: solo con U no hay nada más allá de tres campos (build-ninecoef). La segunda, a todo orden. La tercera está sin tabla. Quedan aparte los productos con la segunda operación.

**9. Peso de lo que falta** (argumento, con números). Tomo tamaño 4 para todos los U₁U₂U₃t⁶ y signos al azar, sobre los 57 vacíos guardados y 1/α = 14,5.

| Valores | U⁶ttt ÷ seis campos: mediana, mayor | U₁U₂U₃t⁶ ÷ seis campos: mediana, mayor |
|---|---|---|
| como están | 0,005; 0,46 | 0,013; 0,55 |
| por 1,5 | 0,018; 1,6 | 0,045; 1,8 |

*No son vacíos de la cuerda.* Dan el orden de magnitud.

## C. Las tres copias

**Qué quarks llevan F** (numérico, tabla de tres campos). Hay cuatro Q posibles y un antiquark que se come una combinación. Con u y Higgs, cada Q tiene un solo acoplo:

| Q | u | Higgs | Acoplo |
|---|---|---|---|
| plano 1 | plano 2 | plano 3 | g, sin F |
| plano 2 | plano 3 | plano 1 | g, sin F |
| plano 3 | plano 1 | plano 2 | g, sin F |
| girado | girado | girado | g × F(U) |

Con los U encendidos hay además mezclas: las derivadas de F, con dos partículas visibles sin girar y tres t.

**Tamaños** (simbólico, un bloque y un plano). |b/a| = 0,74 con u = 0,31 y 0,94 con u = 0,47. *No hay exponenciales de áreas:* M65 vive cerca del punto hexagonal, donde todos los tríos cuestan lo mismo. Las exponenciales aparecen al llegar al borde.

**Fase** (simbólico). x = (b/a)³ es una combinación que no cambia al renombrar los tres t. Con la fase de S en 0°, 45°, 90° y 180° y u = 0,47, la de x es 0°, 17°, 40° y 180°. Así que *la función transporta una fase y no la crea*: con S real todo es real. S es un producto neutro y su fase no la fijan las fuerzas. La tendría que fijar F = 0.

- *La prueba de build-phase3 no está hecha para los quarks:* pide la matriz de masas en un vacío, y no resuelvo vacíos.
- En M65 b no aparece solo: la regla de planos lo pide en los tres planos a la vez.

**Qué quedaría por elegir:** nada en los acoplos. En el vacío, los valores que F = 0 y D = 0 dejen libres, entre ellos las fases de los productos S.

## D. Entrega para build-m65three

```
from build_allorders import Couplings
w = Couplings(14.5)                 # 1/alpha
w.W(z), w.dW(z), w.u(z), w.K(z)     # z = {campo: valor}, en la unidad de build-m65two
```

- Solo necesita numpy y los dos archivos `build_sixcoef.json` y `build_allorders.json`. Mismos nombres y signos en los dos.
- Conjunto 18. Incluye tres campos, seis y U⁶ttt. *`order=6` quita los de nueve.* `closed(S)` da a y b a todo orden.
- Derivada comprobada con diferencias: error 7 × 10⁻¹².
- *Tope:* el mayor valor singular de `w.u(z)`, por debajo de 0,7. Falta U₁U₂U₃t⁶: un vacío con U encendidos en los tres planos y muchos t necesita ese término antes de fiarse.

## E. Límites

- La función sigma está ajustada y comprobada hasta N = 12, no demostrada.
- Para valores que no se llevan a bloques perpendiculares, el programa usa la suma hasta nueve campos, no la función cerrada.
- El error del 1 % en u = 0,56 es el de una dirección, no una cota general.
- Las cuatro integrales de seis t tienen errores del 20 % o más. Los tamaños exactos no se conocen.
- El conjunto 3 y la segunda operación con nueve campos no están.
- Nivel árbol. Un autor. No se ha pasado ningún test, ni Lean, ni CI. Sí `ruff`.

**Literatura abierta.** L. E. Ibáñez y D. Lüst, hep-th/9202046: K y los pesos de los campos girados. J. Erler, D. Jungnickel y M. Spaliński, hep-th/9207049: funciones de campos girados con dependencia de los módulos por instantones de la hoja. De esta solo he leído el resumen y pasajes. *No he buscado si la regla izquierda × derecha con cuadrados está publicada.*

## F. Fichas propuestas (en inglés, para el registro)

| ID | Título | Estado |
|---|---|---|
| R17845 | In M65 a coupling t t t U^n is Lambda^n times (left integer / n!) times r(N1) r(N2) r(N3), the right numbers being the equal-value couplings of SU(3) at level one | symbolic, checked numerically |
| R17846 | r(N) = 1, -1, 2, -8 (three corners) and 1, 0, -6, 0 (one corner); both series match products of three sigma functions of the hexagonal torus with g3 = -1/27; their squares give the 1, 1, 4, 64, 23104 of R17841 | symbolic to N = 12, numerical match |
| R17847 | All 6240 couplings U^6 t t t of set 18: 1632 non-zero, 8028 gauge identities without failure | symbolic rule, numerical check |
| R17848 | Six class-t fields of M65 with any number of untwisted fields of a single plane do not couple: the right movers are a determinant with two equal rows; this explains the 486 zeros | symbolic, checked numerically |
| R17849 | Six class-t fields with one untwisted field of each plane do couple, with size about 4 | numerical, four integrals |
| R17850 | In M65 the quark couplings of the three planes stay equal to g; only the turned copy is multiplied by F(U) | numerical at three fields |
| R17851 | F carries a phase that no renaming removes only if the untwisted values have one; its own coefficients are real | symbolic, one block |
| R17852 | In the stored vacua scaled by 1.5 the missing six-t term pushes a median 4.5 per cent of the six-field terms, at worst 1.8 times them | heuristic |

R17853 a R17859 quedan libres.

## G. Siguiente paso exacto

*La tabla de U₁U₂U₃t⁶.* El lado derecho ya es un determinante conocido. Falta ver a mano si la suma izquierda se puede hacer sin integral, como con ttt: la esfera con seis giros ya no es un trozo de toro, y puede que no. Si no se puede, son 7992 productos y pocas integrales distintas; hay que contarlas primero. Decide si los vacíos de M65 con los tres planos encendidos son de fiar.

**Mapa**

| Modelo o idea | Estado | Razón |
|---|---|---|
| M65 | en estudio | W conocido a todo orden en U para tres t; falta seis t con U de varios planos |
| Jerarquía de masas por áreas en M65 | cerrada a tres campos | solo la copia girada lleva la función, y sus valores son del mismo orden |
| Fase de los quarks en M65 | abierta | solo puede venir de los valores del vacío; los coeficientes son reales |
