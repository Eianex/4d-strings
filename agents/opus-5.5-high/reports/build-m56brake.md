**Qué se construye:** M56 con todo su SO(8) oculto, una constante pequeña que frena el dilatón y sus tres octetes con la masa que les dan los valores de la cuerda. La masa de las supercompañeras deja de elegirse: sale de 1/α y de los octetes.
**Qué elección cambia:** M56 con este freno *se aparta*. La fuerza oculta sí funciona. Lo que falla son nuestras tres fuerzas, con las supercompañeras que el propio freno fija.
**Nuevo frente a comprobación:** nuevo, *una sola cuenta de cargas limita cuánto pesa la materia oculta*, y sale el mismo número que pide el equilibrio de las cargas. Nuevo, el techo de 1/α que eso impone. Comprobación: M56 ya fallaba en las fuerzas con gauginos elegidos a 3 TeV (`core-forces56`).

# build-m56brake: M56 con un SO(8) oculto, tres octetes y el freno

> **Corrección ([build-anombrake](build-anombrake.md), 31 de diciembre de 2026).** La ventana de SU(3) oculta con dos copias va de 23,2 a 27,7, no de 22 a 26,5: se usó la intensidad de nuestras fuerzas donde va la de la cuerda (R17866). M56 tiene una copia y no cambia.

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. Un autor, sin lector, nivel árbol y un lazo. Cuatro dimensiones, por la cuerda elegida. Programa: [build_m56brake.py](../scripts/build_m56brake.py). Salidas: [build_m56brake.txt](../data/build_m56brake.txt).

## 1. La página corta

**Palabras.** *1/α*: inversa de la intensidad común de las fuerzas en la escala de la cuerda. *Gravitino*: su masa fija la de todas las supercompañeras. *Octete*: materia que solo siente el SO(8) oculto. *Valor*: campo neutro encendido en el vacío. *Rebaja*: cuánto pierde el gravitino porque los octetes pesan menos que la cuerda.

**Paso 1. El SO(8) da un gravitino de buen tamaño.** Se quiere entre 4·10⁷ y 10⁹ GeV. Con los octetes a la escala de la cuerda:

| 1/α | Gravitino | Masa común de octete que da 4·10⁷, 10⁸ y 10⁹ GeV |
|---:|---:|---|
| 17,5 | 9·10¹⁰ GeV | 9·10¹⁰, 6·10¹¹, 6·10¹³ |
| 19,5 | 1·10¹⁰ | 5·10¹², 3·10¹³, 3·10¹⁵ |
| 22 | 9·10⁸ | 8·10¹⁴, 5·10¹⁵, no llega |
| 22,75 | 4·10⁸ | 4·10¹⁵, 2·10¹⁶, no llega |
| 25 | 4·10⁷ | 4·10¹⁷, no llega, no llega |

Hay ventana. *M56 no cae por su fuerza oculta.*

**Paso 2. Cuánto cuesta la masa de los octetes.** Una masa que necesita n valores lleva n factores menores que uno. Multiplico las tres masas de los octetes. Ese producto tiene una carga fija, y para compensarla hacen falta muchos valores:

- por cargas, al menos **21**;
- quitando los productos que la cuerda anula, al menos **24**, ocho por octete;
- en el punto guardado, **27**: 8 + 8 + 11.

Son muchos, porque esa carga es justo la de la anomalía, la misma que el vacío tiene que compensar para estar en equilibrio. Por eso los octetes *no pueden* pesar como la cuerda: la rebaja es de 0,2 como mucho.

**Paso 3. El freno pone techo a 1/α.** Si las fuerzas son más débiles, el gravitino sale demasiado ligero. Con la mejor rebaja posible:

| Gravitino | 1/α como mucho, por los octetes | 1/α como poco, por el color |
|---:|---:|---:|
| 4·10⁷ GeV | 23,4 | 18,0 |
| 10⁸ | 22,6 | 19,2 |
| 2·10⁸ | 22,0 | 20,1 |
| 4·10⁸ | 21,3 | 21,0 |
| 5·10⁸ | 21,1 | 21,3: *no cabe* |
| 10⁹ | 20,5 | 22,2: *no cabe* |

La última columna: M56 solo tiene cuatro parejas de color de más, y ninguna puede pesar menos que las supercompañeras. **Por encima de unos 4·10⁸ GeV se cierra a mano.**

**Paso 4. Lo que piden nuestras fuerzas en ese hueco.** El freno fija también los gauginos: wino a 0,05 y gluino a 0,1 veces el gravitino, no 3 TeV. Entonces el color necesita mucha más ayuda. A 10⁸ GeV y 1/α = 21,7, las cuatro parejas de color tendrían que pesar unos 2·10⁹ GeV cada una, en media. A la vez, las 25 parejas sueltas de carga 1/2 tendrían que quedarse casi todas a la escala de la cuerda. En el punto guardado ocurre lo contrario: dos parejas de color pesan 4·10¹⁷ GeV y varias sueltas son ligeras.

**Paso 5. El resultado.**

- **Los 51 puntos guardados de M56:** en todos cabe el gravitino, y en *ninguno* se juntan las fuerzas. El mejor falla por 5,9 en 1/α. Se admitía 1.
- **Todos los juegos posibles** de los 50 campos neutros que respetan la paridad del protón: un programa entero no encuentra ninguno con error de 0,5, ni a 10⁸ GeV con error de 1.

**Qué significa.** El freno y nuestras fuerzas tiran de 1/α en sentidos opuestos. El freno pide fuerzas intensas en la cuerda. Con esas intensidades el color llega a baja energía demasiado fuerte, salvo que muchas parejas de color sean ligeras. M56 no las tiene.

**Lo que se queda para otras cuerdas.** El número del paso 2 sale solo de las cargas, en segundos, y es *el mismo para todas las fuerzas ocultas* de una cuerda. Se puede mirar antes de buscar ningún vacío.

## 2. Impuesto, deducido y lo que sobrevive

| Enunciado | Tipo | Confianza |
|---|---|---|
| M56, cuatro dimensiones, SO(8) entero, una constante que frena | **IMPUESTO** | la constante no existe en ningún juego guardado (R11992) |
| Tamaños de los valores hasta X = 6, coeficientes de masa hasta 3 | **IMPUESTO** | convenio de `core-m56` |
| Gravitino según 1/α | **DEDUCIDO** | *literature* para el condensado; *heuristic* en el conjunto, factor de 3 a 12 |
| Producto de las tres masas: 21 valores o más | **DEDUCIDO** | *numerical, programa lineal con las cargas exactas; vale a todo orden* |
| Ocho por entrada, 24 en total | **DEDUCIDO** | *numerical, reglas de ceros de `core-check70`* |
| Techo y suelo de 1/α | **DEDUCIDO** | *heuristic* |
| Las tres fuerzas no se juntan en esa zona | **DEDUCIDO** | *numerical, coma flotante; no es prueba formal* |

*Elegidos:* 1/α, los campos encendidos, sus tamaños y la constante. *Medidas reproducidas:* ninguna.

## 3. La cuenta

### 3.1 El gravitino

m = A · |W| ÷ M_P², con A = 4πx ÷ 6 y W = 6 Λ³. Además

Λ³ = M³ · (x ÷ 4π) · P · e^(−2π(x + d) ÷ 6),  P = (m₁ m₂ m₃ ÷ M³)^(1/6).

- x = 1/α. M = 5,27·10¹⁷ · g GeV. P es la rebaja.
- d = −0,52 es la corrección de la torre de la cuerda al SO(8) (`core-thresh`, punto simétrico).
- W = 6 Λ³ con ese factor x ÷ 4π es el condensado de la fuerza pura, el del cálculo a acoplo débil ([hep-th/9905015](https://arxiv.org/abs/hep-th/9905015)); el paso entre la intensidad holomorfa y la física es de [hep-th/9707133](https://arxiv.org/abs/hep-th/9707133). *De los dos he abierto solo el resumen; el factor lo escribo de memoria.*
- **Aviso a `build-brake`.** Su tabla ponía ese factor a 1. Con él, su ventana de 10⁸ a 10⁶ GeV se mueve así: SO(8) con una copia, de 21–25 a 23,5–28; SU(3) con dos copias, de 21–25 a 22–26,5; SU(5), de 18–21,5 a 19,5–23. *Heuristic.* M65 no se ha rehecho.

### 3.2 Los octetes (punto 2 del encargo)

- La matriz 3 × 3 tiene, con los 50 neutros pares, su primer producto a **ocho** valores en las seis entradas. A siete hay productos que las cargas dejan, y los seis tipos son cero.
- En el punto de 28 valores solo quedan a ocho las entradas (0,1) y (0,2). Dan masa a dos octetes: 2,5·10¹⁵ GeV cada uno a 1/α = 20. *La prueba exacta de `core-hidden` dice que no es cero.*
- El tercero espera a once valores. *Si ese producto es cero no está decidido* (R12701). Si lo fuera, el gravitino bajaría unas 30 veces a 1/α = 20.

**El porqué de los 21.** Sea q la carga del producto de las tres masas. Es −A/12, con A la suma de todas las cargas (R11983, comprobado otra vez). Hay una combinación de cargas en la que ningún neutro par vale más de 1 y q vale 21. Luego hacen falta 21 campos. *Es un certificado: no depende del orden al que se cuente.*

**El mismo número en el equilibrio.** D = 0 pide que Σ Xᵢ × (carga i) = −A/12. Con la misma combinación sale **Σ X ≥ 21**. En el punto guardado, donde la cota es 27, la suma vale 69; en los otros tres, 40, 46 y 56.

**Por qué sirve para cualquier fuerza oculta.** La anomalía es la misma fracción, 1/12, para todos los grupos de nivel 1. Así que el producto de *todas* las masas de la materia de SU(3), o de SU(2), lleva también carga −A/12 y pide los mismos valores. Lo que cambia es la raíz: P = (producto)^(1/C). Con C = 6 la rebaja duele menos que con C = 3. *Symbolic, una línea; supone que toda la materia tiene masa por valores neutros bajo ese grupo.*

### 3.3 La lección de M65 (punto 3)

¿Hacen las ecuaciones F = 0 que un octete pese menos? En M56, **no a los órdenes mirados**. Los productos de 8, 11 y 12 valores de las entradas de los octetes no se cancelan en el punto resuelto (`core-hidden`, orden `high`). Lo que aligera los octetes son las cargas, no F = 0. *Es otra causa que en M65.*

### 3.4 El hueco y las fuerzas (punto 4)

Con el top, el Higgs y el freno, el gravitino es la escala m_S. Las tres fuerzas, a un lazo, con las parejas de más a la masa que les dan los valores.

**El punto de 28 valores, sin mover nada.** Su gravitino sale de sus propios octetes:

| 1/α | Gravitino, GeV | Desvío de hipercarga, débil y color | Menor desvío si cada masa puede ser 3 veces mayor o 10 menor |
|---:|---:|---|---:|
| 20 | 4·10⁸ | +3,6, +5,1, +13,2 | 11,8 |
| 21 | 1·10⁸ | +1,3, +3,4, +11,5 | 10,1 |
| 22 | 4·10⁷ | −1,0, +1,7, +9,8 | 8,4 |
| 24,5 | 2·10⁶ | −6,8, −2,6, +5,5 | 4,8 |

Se admitía 1. *Quien falla es el color.* El top de ese punto ya estaba calculado, 152 GeV (118 a 170), y no lo he rehecho: las fuerzas fallan antes.

**Los puntos guardados, cada uno con su gravitino.** D = 0 y F = 0 hasta cuatro campos. La rebaja es una cota por cargas, generosa. Cada masa puede moverse como en la última columna de arriba.

| Puntos | Cuántos | Valores mínimos para los octetes | Rebaja, como mucho | Gravitino en la ventana | Menor desvío |
|---|---:|---:|---:|---:|---:|
| `core-point56` | 4 | 27 | 0,02 a 0,05 | 4 | 7,8 a 8,6 |
| `build-stairs56` | 35 | 8 a 24 | 0,03 a 0,24 | 35 | 5,9 a 13,7 |
| `core-charm56` | 12 | 31 | 0,02 | 12 | 12,8 a 17,6 |
| **Pasan** | **0 de 51** | | | | |

*Varios de los 35 son casi el mismo punto. No son 51 casos independientes.*

**Todos los juegos a la vez.** He usado el programa entero de `core-forces56` con dos cambios: los gauginos del freno, y los octetes tan pesados como pide ese gravitino. Pide D = 0, ningún término suelto en F hasta cuatro campos y solo nuestras fuerzas sobre la materia.

| Gravitino | 1/α cubierto, entero entre suelo y techo | Error admitido | Respuesta |
|---:|---|---:|---|
| 4·10⁷ GeV | 17,9 a 23,5 | 0,5 | ninguno |
| 7·10⁷ | 18,3 a 23,1 | 0,5 | ninguno |
| 10⁸ | 19,2 a 22,6 | 0,5 | ninguno |
| 10⁸ | 18,7 a 22,6 | 1 | ninguno |
| 2·10⁸ | 20,0 a 22,0 | 0,5 | ninguno |
| 3·10⁸ | 20,5 a 21,7 | 0,5 | ninguno |

- La franja de 22 a 23,5 que `core-forces56` dejaba sin decidir a 10⁸ GeV queda cerrada *con este freno*, hasta su techo de 22,6. Sin la condición de los octetes, de 22,2 a 23,2 el programa no decide.
- **Control.** Dos puntos guardados, metidos a mano con un 20 % de holgura en los tamaños, son admitidos, con error 7,3 y 7,1. El verdadero es 8,0 y 7,8: la cuenta es más generosa que la realidad, como debe. *Un control que no sirvió:* dejar buscar al programa con error 10; en 40 segundos no encontró ningún punto.
- Entre los gravitinos de la tabla no he corrido nada.

## 4. Las condiciones de las partes 454 y 456 (punto 5, por cargas)

- **Paridad de materia exacta:** M56 la tiene en las 192 clases que protegen al protón. Con este freno sobran gauginos estables. *En contra.*
- **Un neutrino diestro ligero:** no. En el punto guardado los 65 neutros impares tienen masa con ocho valores o menos (`core-neutral`). *En contra.*
- **Tamaños sueltos:** quedan 13 direcciones libres. La regla pedía ninguna en el freno. *En contra.*

## 5. M65, el otro acoplo del top

Mi razón **no** cierra el juego 3. Allí la materia oculta quedaba ligera por las relaciones F = 0 entre los campos del juego 18, y en el 3 están encendidos otros. Lo que sí se puede mirar en segundos es su número mínimo de valores (3.2).

## 6. Límites

- La posición de la ventana lleva un factor de 3 a 12 en el gravitino, que son de 1 a 2,5 unidades de 1/α. Con el factor de `build-brake` el techo baja a 20,4 para 10⁸ GeV, y el hueco es menor. Con uno tres veces mayor subiría a unos 23,5, y ahí el programa no lo cubre todo.
- Las parejas de más usan el tamaño de `core-m56`, con coeficiente 1 y márgenes. No están calculadas.
- La cota de 24 es para los 50 neutros pares de las paridades que protegen al protón. Con otros neutros encendidos bastan 9 por cargas. En esos casos solo he mirado los puntos guardados.
- F = 0 solo hasta cuatro campos en los puntos guardados.
- La corrección de la torre a nuestras fuerzas, unas décimas en el punto simétrico y en contra, no está incluida. En el vacío no se conoce.
- La constante que frena sigue sin salir de M56.
- El programa de `core-forces56` no se ha comprobado con un segundo programa.

**Ejecutado:** `hand`, `budget`, `ends`, `why8`, `octets`, `point`, `stored`, `door` y `control` de `build_m56brake.py`; `masks` de `core_forces56.py`; `ruff`. Ni pytest ni Lean.

## 7. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R17757 | The product of the three octet masses of M56 needs at least 21 values of the 50 even neutral fields, at every order, by charges alone (24 with the zero rules, 27 at the stored point) | numerical, linear programme |
| R17758 | The same number bounds D = 0: the sizes X of any D-flat set of those fields add up to at least 21 | symbolic, from R17757 |
| R17759 | At level one the product of all hidden masses carries the same charge -A/12 for every hidden group, so one number per string bounds the rebate of every condensate | symbolic; needs all that matter massive by neutral values |
| R17770 | The rebate of the SO(8) of M56 is at most 0.2, and its gravitino reaches 4e7, 1e8, 2e8 GeV only for 1/alpha below 23.4, 22.6, 22.0 | heuristic, order-one factors |
| R17771 | With the superpartners of the brake M56 is closed above about 4e8 GeV by hand: four colour pairs cannot supply what the strong force asks | heuristic |
| R17772 | None of the 51 stored points of M56 with its gravitino from 4e7 to 1e9 GeV joins the forces: least miss 5.9 | numerical, one loop, sizes with margins |
| R17773 | With the brake no set of the 50 even neutral fields of M56 joins the forces within 0.5 for a gravitino of 4e7, 7e7, 1e8, 2e8 or 3e8 GeV, nor within 1 at 1e8 | numerical, integer programme, floating point |
| R17774 | The pure condensate W = C Lambda^3 with its factor x / 4 pi moves the 1/alpha windows of build-brake up by 1 to 3 units | heuristic; corrects R17618 |
| R17775 | In M56 the octets are light because of the charges, not because F = 0 cancels their products (orders 8, 11, 12 at the stored point) | numerical, uses R12700 |
| R17776 | M56 with this brake is set aside: exact matter parity, no light right-handed neutrino and 13 loose directions are also against it | VERDICT |

R17777 a R17779 y R17860 a R17869 quedan libres.

**Para el mapa.** M56: *apartada con este freno*. Falla en nuestras tres fuerzas, no en la oculta.

## 8. Siguiente paso exacto

Antes de resolver otro vacío, dos números por cuerda, solo con cargas y en segundos:

1. **El número mínimo de valores** del producto de masas ocultas. Hace falta N × ln(1/s) ÷ C pequeño, con s el tamaño de un valor. Para dos copias a la vista y SU(3), con s = 0,5 y una rebaja de 10⁻³, N ha de ser 30 o menos.
2. **La cuenta del color:** cuántas parejas de color de más hay y si pueden ser ligeras sin arrastrar a las sueltas.

La primera a la que se lo haría es la cuerda 17 de `build-onlyus`, donde el protón está a salvo.
