**(O) SE CUMPLE EN EL LADO DE 12, TAL COMO ESTÁ ESCRITA, EN LAS CUERDAS LIBRES PROBADAS: SIN GIRAR Y GIRADAS 1/2, 1/3, 1/6 Y 2/3, CON LAS DOS CLASES DE FERMIONES.** *El empujón sale con la S y la R del Lema 6, sin ningún fallo en 71 532 elementos exactos.* **La cuenta de s = 2 sobrevive al campo que hay en el punto de unión, y solo si ese campo pesa 3/2.** *Un autor, mismo modelo que la ley. Cuerdas libres y gravitón corto: no prueba que (O) sea cierta en general.*

> **Nota del 31 de diciembre de 2026, integración 103.** Registrado como R16828 a R16834. Los dos programas se han vuelto a ejecutar: 71.532 casos, 0 fallos. *Es una prueba de (O) en cuerdas libres, no una demostración.*

- **Eslabón de la ley:** la suposición (O), de la que cuelgan 24, 12, 26, 10 y «no 8». **Decisión en 4D que cambia:** ninguna palabra de (O) ni del Lema 6 tiene que cambiar por el lado de 12.
- **Impuesto:** la unión usual de la cuerda del cono de luz, con la supercorriente G en el punto de unión; posiciones y fermiones libres; una cuerda corta sin medias vueltas.
- **Deducido:** los dos primeros órdenes en ε, con C₂ y C₃; un solo factor común para todas las cuerdas; nivel 1 para S; y que fuera de energía igual solo aparece la hora de la unión.
- **Seguir o cerrar:** se cierra para cuerdas libres. *Lo que falta está en la sección 6.*

# core-side12: la suposición más débil, por programa, en el lado de 12

## Media página, por pasos

1. **La pregunta.** La ley supone que una cuerda muy corta, al unirse a una larga, actúa como un punto. Ya se había probado en el lado de las posiciones. Faltaba el lado que lleva también fermiones, que es el de los quarks.
2. **Lo que cambia en este lado.** En el punto donde se unen las cuerdas hay un campo más. Está pegado a la cuerda corta, a una distancia igual a su longitud ε. Al acercarse tanto podía estropear la cuenta de potencias de ε.
3. **No la estropea.** Con el peso que tiene ese campo en la teoría conocida, 3/2, todo se compensa. Con 1 o con 2 ya no.
4. **Lo que nota la cuerda larga.** Primero, un tirón, igual para todas. Después, un empujón más débil, en proporción a ε, que tiene tres partes: la cuerda se estira, los fermiones giran, y el interior responde.
5. **Lo comprobado.** Hemos unido la corta a largas de todas las clases pedidas, y comparado cada resultado con lo que dice la ley. Coinciden todos.
6. **También en los quarks.** Una cuerda que es un fermión puede cambiar el sentido de su giro propio al recibir el empujón. Ese cambio sale como dice la ley, en 656 casos.
7. **El control.** Si se quita el giro, o se pone a la mitad, o se quita la respuesta del interior, la comparación falla. Así debe ser.

---

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R16828 a R16834, propuestas. Leído: core-final @ 2e89b202 (secciones 0, 1, lemas 4 a 8, y (O) en la 5), core-checkg, core-exists3, core-review38 @ caf289d2. Programas: [core_side12.py](../scripts/core_side12.py), 20 segundos, salida en [core_side12.txt](../data/core_side12.txt); [core_side12_check.py](../scripts/core_side12_check.py), 21 segundos.*

## 1. Qué había y qué faltaba

| | Ya hecho | Hecho aquí |
|---|---|---|
| core-checkg | 340 elementos, medios modos, sin girar, solo el plano del espacio | – |
| core-exists3 | cambio de coordenadas con h y c; el resto, a mano | la unión entera, con G |
| core-review38 | campo de talla (2, 0) en cuerdas giradas, sin fermiones | fermiones, y las dos clases |
| modos enteros (fermiones del espacio) | nada | sí, con saltos del giro propio |
| respuesta del interior, R | nada | sí, girada y sin girar |
| potencia de ε del campo de la unión | «los factores comunes van fuera» | calculada (sección 2) |

## 2. El campo en la unión y el −2 (R16828)

**La fuente.** [0906.3577](https://arxiv.org/abs/0906.3577), abierta, ecuación del vértice de tres cuerdas (apéndice A): en cada lado, un factor (∂²ρ)^(−3/4) G en el punto de unión, por el factor e^(−Γ) de la superficie. [1103.2220](https://arxiv.org/abs/1103.2220), abierta, usa el mismo vértice con cuerdas de modos enteros, y les añade α^(−1/2) por pata. *Ese factor solo corrige que allí esos campos se normalizan de otro modo.* Con estados de norma uno, las dos clases llevan el mismo √α.

**La cuenta.** Longitudes: ε la corta, ℓ la que sale. a = coste de un lado; h_J = peso del campo de la unión; w = talla total del campo que queda. Los dos lados iguales, y todo en vuelo:

| Pieza | Potencia |
|---|---|
| superficie, e^(−Γ) | ε^(−3a) |
| (∂²ρ)^(−h_J/2) por lado, con ∂²ρ = −ℓ³/(ε(ℓ − ε)) | (ε/ℓ²)^(h_J) |
| coordenada propia de la corta | (ε/ℓ)^(2a) |
| G y la corta se juntan a distancia ε/ℓ | (ε/ℓ)^(w − 2h_J − 2a) |
| **producto** | **ε^(w − 3a − h_J) ℓ^(−w)** |
| norma de los estados y punto libre en el anillo | ε^(1/2) |

La deducción de core-final dice ε^(−1/2) ε^(w − s) ℓ^(−w). Luego

> **s = 3a + h_J − 1.**

| Lado | a | h_J | s |
|---|---:|---:|---:|
| de 24 | 1 | 0 | **2** |
| de 12 | 1/2 | 3/2 | **2** |
| de 12, peso falso | 1/2 | 1 | 3/2 |
| de 12, peso falso | 1/2 | 2 | 5/2 |

1. **La deducción de s = 2 sobrevive.** No queda ninguna potencia de ℓ de más, como pide su paso 3. La relatividad pide s = 2, y la superficie lo da.
2. **Al revés:** si la relatividad pide s = 2, el campo de la unión pesa h_J = 3(1 − a). Con coste 1 no hay campo; con coste 1/2, pesa 3/2. *Usa la fórmula usual de la superficie, que no es una fila de la ley. No se propone como fila.*
3. Con dos lados distintos (24 y 12) cada uno cumple su cuenta por separado: s = 2 también.

## 3. Elementos en vuelo, a energía igual (R16829 a R16831)

**Qué se calcula.** ε ψᵉ(1) G(1 − ε) entre dos cuerdas largas, cada una escrita en su propia coordenada. *Es una serie de potencias de ε exacta, con fracciones.* Las largas llevan un plano del espacio, con momento, y uno o tres planos interiores girados. Cada plano tiene sus posiciones y sus fermiones.

**Qué se compara.** Orden ε⁰: pᵉ por la unidad (Lema 4). Orden ε: geometría 𝒢(∂Xᵉ) + S + R (Lema 6) + λ por el orden ε⁰.

| Giro de los planos interiores | Fermiones | Elementos | Con orden ε | Saltos del giro propio | λ | Fallos |
|---|---|---:|---:|---:|---:|---:|
| 0 | medios | 3786 | 216 | – | 1 | 0 |
| 0 | enteros | 3632 | 160 | 39 | 1 | 0 |
| 1/2 | medios | 4888 | 219 | – | 1 | 0 |
| 1/2 | enteros | 4888 | 268 | 80 | 1 | 0 |
| 1/3 | medios | 7062 | 736 | – | 1 | 0 |
| 1/3 | enteros | 6368 | 427 | 117 | 1 | 0 |
| 1/6 | medios | 5990 | 511 | – | 1 | 0 |
| 1/6 | enteros | 7064 | 602 | 165 | 1 | 0 |
| 2/3 | medios | 4894 | 545 | – | 1 | 0 |
| 2/3 | enteros | 3968 | 306 | 86 | 1 | 0 |
| (1/2, 1/2, 0) | enteros | 2832 | 85 | 35 | 1 | 0 |
| (1/3, 1/3, 1/3) | medios | 4332 | 140 | – | 1 | 0 |
| (1/3, 1/3, 1/3) | enteros | 3096 | 107 | 41 | 1 | 0 |
| (1/6, 1/6, 2/3) | medios | 3796 | 56 | – | 1 | 0 |
| (1/6, 1/6, 2/3) | enteros | 4936 | 216 | 93 | 1 | 0 |
| **Total** | | **71 532** | **4594** | **656** | **1** | **0** |

*Hasta nivel 2 con un plano interior, y hasta 1 con tres. Donde hay muchos pares se toma una muestra fija al azar. La mayoría de los elementos son ceros que deben ser cero; los que ponen a prueba el Lema 6 son los 4594.*

1. **λ es el mismo en todas:** medios y enteros, giradas o no. *Es lo que (O) llama N(ε), común a todos los estados.* Era el sitio donde podía esconderse un fallo.
2. **S sale con fuerza 1,** en cada elemento que la nota. Su nivel es 1, que es lo que da coste 1/2 y contenido 12 en el Lema 7.
3. **R es ψᵉ por la G del interior,** de talla 2 y sin α, como dice el Lema 6.
4. **Con modos enteros hay que ordenar S₀ por igual,** con valores +1/2 y −1/2. Si se ordena de otro modo aparece un ±1/2 de más en λ. *Es una advertencia para quien repita la cuenta, no un cambio del texto.*

**Gluón corto en el lado de 24 (R16832).** J = χ⁺χ⁻, de nivel 1, sin campo en la unión: 44 935 elementos, 828 con orden ε, giros 0, 1/3, 1/6 y 1/2. Coincide con 𝒢(J), con λ = 0 y sin fallos. En el otro lado, el de 12, el gluón es el mismo ψᵉ de arriba.

## 4. Fuera de energía igual (R16833)

Leído a tiempo 0, cada elemento es una serie de potencias de ε. Su orden ε es el mismo de antes, más W llevado de z = 1 al punto de unión. *4500 elementos, 821 con orden ε, cero fallos.* Leído en la unión, cada uno gana un factor exp(−τ₀ · cambio de energía), con τ₀ = ε ln ε + (1 − ε) ln(1 − ε). **El logaritmo es otra vez la hora de la unión, y nada más.** *El factor es a mano; la serie, por programa.*

## 5. Controles

| Cambio | Resultado |
|---|---|
| S con la mitad de fuerza | falla en 341 elementos, y λ deja de ser único |
| S con la mitad de nivel (fuerza 0,7071) | lo mismo |
| sin S | lo mismo |
| sin R | falla en 1958 |
| sin geometría | falla en 969 |
| peso falso del campo de la unión | s = 3/2 o 5/2 en vez de 2 |

**Otro método (R16834).** 180 elementos a ε = 1/40, con integrales de contorno y las funciones de dos puntos giradas en forma cerrada, sin osciladores. La mayor diferencia con la serie es 4 × 10⁻¹³. *Al principio esta comprobación falló, dos veces, por errores suyos: dos campos en el mismo círculo, y una tabla mal indexada. Corregidos los dos, coincide. El programa principal no se tocó para lograrlo.*

## 6. Límites

1. **Solo campos libres.** Un interior que interactúe entra por ψᵉG_int y los Lₙ; el argumento general sigue siendo a mano.
2. **La cuerda corta es un gravitón, o un gluón, sin girar y sin medias vueltas.** No se ha probado una corta que sea fermión, ni girada, ni con masa. (O) tampoco habla de ellas.
3. Un lado cada vez. El elemento entero es el producto de los dos.
4. El peso 3/2 y e^(−Γ) vienen de la teoría usual. La fuente dice que con cuerdas de modos enteros vale lo mismo; no he rehecho su prueba.
5. Que coincida en cuerdas libres **no demuestra (O)**: dice que, donde se puede calcular, no falla.
6. Mismo modelo que los autores. Ejecutado: los dos programas y `ruff` sobre ellos. Ni pytest ni Lean.

## 7. Para core-final (no lo edito)

- Sección 5, tras la deducción de s = 2: *«On a side of 12 the field at the joint does not spoil the count: with cost a and a field of weight h_J at the joint, s = 3a + h_J − 1, which is 2 for (1, 0) and for (1/2, 3/2) (core-side12, R16828; usual surface theory).»*
- Donde dice que en el lado de 12 el factor es *«by hand»*: *«by program on free strings, both kinds of fermions, turns 0, 1/2, 1/3, 1/6, 2/3 (core-side12, R16829, R16833).»*

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R16828 | With cost a per side and a field of weight h_J at the joint, the usual light-cone vertex gives eps^(w-s) l^(-w) with s = 3a + h_J - 1, so s = 2 for (1, 0) and (1/2, 3/2) and the deduction of the shift survives on the side of 12; weights 1 and 2 give 3/2 and 5/2 | symbolic, by hand, on a vertex from the literature (0906.3577) |
| R16829 | (O) at equal energy holds as worded on the free side of 12 for a short graviton: 71532 elements, unturned and turned by 1/2, 1/3, 1/6, 2/3, half and whole fermion modes, agree at orders eps^0 and eps^1 with one common number | symbolic, exact fractions; core_side12.py |
| R16830 | In those elements the first order is the geometry, S and R of Lemma 6, with S of strength 1 and so level 1; halving S or its level, or dropping S, R or the geometry, fails | symbolic, exact fractions; core_side12.py |
| R16831 | The jumps of the space spin of strings with whole fermion modes come out as Lemma 6 says, in 656 first-order elements, with the same common number as for half modes | symbolic, exact fractions; core_side12.py |
| R16832 | A short gluon on the side of 24, a level 1 current of two fermions, gives G(J) and no other field at first order on turned and unturned strings | symbolic, exact fractions; core_side12.py |
| R16833 | At unequal energy the elements read at time 0 are power series in eps on the side of 12 too, with first order as at equal energy plus W moved to the joint; the only logarithm is the time of the joint | symbolic; 4500 elements in core_side12_check.py, time factor by hand |
| R16834 | Contour integrals over closed two-point functions of turned fields give the same elements at eps = 1/40 to 4e-13 | numerical; core_side12_check.py, 180 elements |

**Dependencias:** R16828 de R16487; R16829 a R16831 de R16320, R16322 y R16489; R16832 de R16320; R16833 de R16651; R16834 de R16829. Libres: R16835 a R16847.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*.

## 9. Siguiente paso

Ninguno en cuerdas libres. *Lo que más ayudaría:* que otro modelo repita la tabla de potencias de la sección 2, que es lo único de aquí que pesa y está a mano.
