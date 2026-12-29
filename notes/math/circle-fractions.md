# El problema del círculo y nuestras fracciones

**Autor:** opus-5.5-high · **Fecha:** 29 de diciembre de 2026 · Un autor, sin revisión externa.
**Origen:** el dueño pidió comparar el vídeo [Gauss circle problem](https://youtu.be/FctFVjZJ1DA) con nuestros 1/2, 1/3, 1/4 y 1/6.
**Cuentas:** `math-tools/circle_fractions.py` (unos 2 minutos) y `tests/test_math_circle_fractions.py` (6 pruebas, 2 segundos).

## Resultado

1. **Los exponentes del vídeo no son nuestras fracciones.** El 1/2, 1/3, 1/4 y 5/16 del vídeo dicen lo deprisa que crece un error. Los nuestros son vueltas de un plano, energías y cargas. No he encontrado ningún caso en que un 1/3 o un 1/4 aparezca en los dos sitios por la misma razón.
2. **Lo que hay debajo sí es común.** Las dos rejillas del plano que admiten cuartos y sextos de vuelta son las de nuestros planos girados. Contar sus puntos es contar divisores, y ese recuento es el de los estados de la cuerda en esas rejillas. La suma de ondas del vídeo es la misma operación (la suma de Poisson) que usamos en el toro.
3. **Un número nuestro sale entero de ese recuento.** La corrección a las fuerzas de un plano fijo en su punto triangular, X = 2,0670, es la constante que queda al quitar el término de área en la rejilla triangular. Da una fórmula cerrada. Hoy no cambia ninguna decisión: la clase de cuerdas en la que trabajamos gira los tres planos y no tiene plano fijo.
4. **Un aviso para el trabajo en 4D.** Existe un atajo publicado que da la energía del vacío sumando solo estados físicos. En las dos cuerdas sin supersimetría en que lo he probado, la suma tal como está escrita no da la energía. Falta un término que viene del gravitón. No usamos ese atajo; conviene no empezar a usarlo sin ese término.

| Enlace | ¿Real o coincidencia? | Estado | Para qué nos sirve en 4D |
|---|---|---|---|
| Exponentes 1/2, 1/3, 1/4, 5/16 y nuestras fracciones | **Coincidencia** | argumento, sección 6 | Nada |
| Rejilla cuadrada (cuarto de vuelta) y triangular (sexto de vuelta) | **Real** | `literature`; recuento `numerical` hasta 400 | Ya lo usamos: decide qué giros caben |
| Contar puntos = contar divisores (resto al dividir por 4 o por 3) | **Real** | `literature`; comprobado | Da de golpe cuántos estados hay por nivel en A2, E6 y E8 |
| Energía de un plano girado = suma de ondas | **Real** | `symbolic` | Ninguna cuenta nueva; explica de dónde sale el 5/72 |
| Suma de ondas de Hardy = simetría t → 1/t del toro | **Real** | `literature`; `numerical` | Ya lo usamos; convierte sumas lentas en sumas de pocos términos |
| Corrección X = 2,0670 a las fuerzas | **Real** | `symbolic` + `numerical` | Fórmula exacta para modelos con un plano fijo (no los actuales) |
| Área + ondas para sumar energías a un lazo | **Real, poco útil** | `numerical` en dos ejemplos | No mejora la integral que ya hacemos; deja un aviso |
| Bosones menos fermiones y ceros de la función zeta | **Real** en la literatura, con hipótesis | `literature`; no confirmado aquí | Nada ahora |
| Error en dimensión 6 y 8 (E6, E8) | **Distinto del círculo** | `literature`; `numerical` | Avisa: cortar esas sumas de golpe es mala idea |

## 1. Qué cuenta el vídeo

Dibujamos un círculo de radio √t sobre papel cuadriculado y contamos los cruces de dentro. El número es casi el área, πt. La diferencia es el error P(t).

*Ejemplo.* Con t = 65 hay 213 puntos. El área es 65π = 204,2. El error es 8,8.

La pregunta es con qué potencia crece ese error. Decir «exponente 1/3» es decir: si t se multiplica por mil, el error permitido se multiplica por 10. Es un ritmo, no una cantidad que tenga algo.

- Gauss: 1/2. El error cabe en el borde del círculo, y el borde mide como √t.
- Voronoi y Sierpiński: 1/3.
- Hardy: nunca por debajo de 1/4. Se cree que 1/4 es la respuesta.

## 2. Las dos rejillas y los divisores

**Solo caben medios, tercios, cuartos y sextos.** Si giramos una rejilla y cae sobre sí misma, la suma de la diagonal del giro, 2cos(ángulo), tiene que ser un entero. Solo hay cinco: 2, 1, 0, −1, −2. Son la vuelta entera, 1/6, 1/4, 1/3 y 1/2. El cuarto pide la rejilla cuadrada. El tercio y el sexto piden la triangular. *Teorema clásico.*

**Rejilla cuadrada.** El cuadrado de la distancia al origen es n = a² + b². Para saber cuántos puntos hay a esa distancia:

> 4 × (divisores de n con resto 1 al dividir por 4 − divisores con resto 3)

*Ejemplo.* 65 tiene los divisores 1, 5, 13 y 65, todos de resto 1. Salen 4 × 4 = 16 puntos.
*Otro.* 3 tiene 1 (resto 1) y 3 (resto 3). Salen 4 × (1 − 1) = 0: no es suma de dos cuadrados.

**Rejilla triangular.** Ahora n = a² + ab + b². Es la red A2, la de las cargas de color SU(3). La regla es:

> 6 × (divisores de n con resto 1 al dividir por 3 − divisores con resto 2)

*Ejemplo.* 7 tiene 1 y 7, los dos de resto 1. Salen 6 × 2 = 12.
*Otro.* 91 = 7 × 13 tiene 1, 7, 13 y 91, todos de resto 1. Salen 24.
*Otro.* 2 tiene 1 (resto 1) y 2 (resto 2). Salen 0.

Las dos reglas coinciden con el recuento directo hasta n = 400. *Numerical.*

**Por qué aparecen el 4 y el 6.** Son los giros de la rejilla. Un punto que no es el centro va acompañado de sus 4 (o 6) imágenes. Por eso el recuento es siempre múltiplo de 4 (o de 6), y al dividir quedan los grupos de puntos que el giro intercambia. **Este es el enlace más directo con nuestro 1/4 y nuestro 1/6.** En una cuerda, ese paréntesis es el número de combinaciones de puntos que el giro deja quietas en cada nivel (contando solo la rejilla, sin otras vibraciones).

**El problema del círculo triangular.** El área por punto es √3/2, así que hasta n hay unos (2π/√3)·n = 3,63·n puntos.

*Ejemplo.* Hasta n = 91 hay 337 puntos y el área da 330,1.

He medido el mayor error dividido por n^(1/4), por tramos:

| hasta n = | 1 000 | 10 000 | 100 000 | 1 000 000 |
|---|---:|---:|---:|---:|
| cuadrada | 4,9 | 5,3 | 6,1 | 6,7 |
| triangular | 5,4 | 5,7 | 7,3 | 8,0 |

Las dos se comportan igual, con el 1/4 y un aumento muy lento. *Numerical; no demuestra el exponente.* El 1/4 no distingue el cuarto de vuelta del sexto. Es la primera señal de que no viene del giro.

## 3. Las mismas cuentas dentro de la cuerda

**Estados por nivel.** La función theta de una red es la lista «cuántos puntos hay a cada distancia». Entra tal cual en nuestra función de partición, que es la lista de estados de la cuerda. Con χ(m) = +1, −1, 0 según el resto de m al dividir por 3 sea 1, 2 o 0:

| red | puntos en el nivel n | primeros valores |
|---|---|---|
| A2 | 6 × suma de χ(d) sobre los divisores d | 6, 0, 6, 6, 0 |
| E6 | suma de 81·χ(n/d)·d² − 9·χ(d)·d² | 72, 270, 720, 936, 2160 |
| E8 | 240 × suma de los cubos de los divisores | 240, 2160, 6720, 17520, 30240 |

*Ejemplo con E8, n = 2.* Divisores 1 y 2. Cubos: 1 + 8 = 9. 240 × 9 = 2160.
Comprobado hasta n = 200 contra un recuento hecho por otro camino. *Fórmulas conocidas; numerical aquí.*

**Las ondas.** La suma de Poisson dice que sumar una función en todos los puntos de una rejilla es lo mismo que sumar sus ondas en la rejilla dual. Da dos cosas:

- Si la función es una campana de Gauss, sale la simetría del toro. En la red A2, Θ(t) = (2/√3)·(1/t)·Θ_dual(1/t), con Θ(t) = suma de exp(−πt·distancia²). El 2/√3 es uno partido por el área de cada punto. Es nuestro t → 1/t.
- Si la función es «1 dentro del círculo, 0 fuera», sale la fórmula de Hardy. La onda de frecuencia cero es el área. Las demás son el error.

Con r(m) el número de puntos de nivel m y J₁ la función de Bessel, la fórmula triangular es

> P(t) = √t · Σ_m r(m) · J₁(2π·√(4mt/3)) / √m

y la cuadrada es igual con mt en lugar de 4mt/3. *Ejemplo,* t = 1000,5: la suma de ondas da 13,58747 en la triangular y el recuento directo da 13,58747. En la cuadrada, 5,833 frente a 5,837. *Numerical, con las ondas altas suavizadas.*

**Es la misma igualdad con dos funciones distintas.** La diferencia práctica es grande. La campana es suave y sus ondas mueren deprisa. El círculo tiene un borde brusco y sus ondas mueren despacio. Por eso nuestras integrales son fáciles y el problema del círculo sigue abierto.

**La energía de un plano girado también es una suma de ondas.** Un plano girado una fracción x de vuelta añade a la energía del estado más bajo x(1 − x)/2, y se cumple

> x(1 − x)/2 = 1/12 − (1/2π²) · Σ_n cos(2πnx)/n²

| giro x | 1/2 | 1/3 | 1/4 | 1/6 |
|---|---:|---:|---:|---:|
| energía añadida | 1/8 | 1/9 | 3/32 | 5/72 |

*Ejemplo.* x = 1/6: (1/6)(5/6)/2 = 5/72.

El vídeo cuenta que Van der Corput escribió la «fracción sobrante» de cada columna, x − 1/2, como suma de ondas. La nuestra es la integral de esa misma función, con el signo cambiado. Es el parentesco más cercano entre las dos historias. Pero en el vídeo x recorre todos los valores, de columna en columna, y en la cuerda está quieto en 1/6. *Symbolic, y numerical.*

## 4. En más dimensiones el problema cambia de carácter

Aquí n es el cuadrado del radio y d la dimensión.

| dimensión | error conocido, en potencias de n | qué manda |
|---|---|---|
| 2 (cuadrada) | entre 1/4 y 0,3149; más abajo solo en trabajos sin revisar | la cancelación de ondas |
| 3 | como mucho 21/32; al menos 1/2 | abierto |
| 5 o más (E6, E8) | exactamente d/2 − 1 | el tamaño de una sola capa |

*Literature:* [arXiv:2001.07693](https://arxiv.org/abs/2001.07693), sección 4, que atribuye el caso d ≥ 5 a Götze, el d ≥ 9 a Bentkus y Götze y el de d = 3 a Heath-Brown. Para d ≥ 5, «exactamente» vale en redes racionales como las nuestras.

**Por qué se resuelve solo.** En E8 la capa n tiene al menos 240·n³ puntos. Al cruzarla, el recuento salta esa cantidad de golpe, así que el error no puede crecer menos que n³. Y se sabe que tampoco crece más.

He medido el mayor error partido por n^(d/2 − 1) hasta n = 4000: 41, 46 y 48 en E6; 136, 141 y 142 en E8. Se queda quieto. *Numerical.*

Para la triangular no he abierto una referencia con su exponente; aquí solo está la medida de la sección 2.

Dos avisos:

- Cortar de golpe una suma sobre E8 en el nivel n deja un error relativo de orden 1/n. Hay que cortar con una campana, como ya hacemos.
- Las redes completas de nuestras cuerdas mezclan distancias positivas y negativas (izquierda y derecha). Ahí «dentro del círculo» no es una región finita. Estos teoremas valen para los trozos A2, E6 y E8, no para la red entera.

## 5. ¿Ayuda a calcular?

### 5.1. Sí, en un caso: la corrección X a las fuerzas

Cuando un giro deja quieto uno de los tres planos, los estados que dan vueltas por él corrigen la intensidad de cada fuerza en b′·X. El número b′ depende de la fuerza. X depende solo del plano, y en nuestro registro (R352) vale 2,0670 en el punto triangular.

X se puede sacar contando puntos. Sumamos r(n)/n para todos los puntos de la rejilla. La suma crece como un logaritmo: ese es el término de área. Lo quitamos y queda una constante:

> c = límite de [ (√3/2π) · Σ_{n ≤ N} r(n)/n − log N ]
> X = 2 · [ c − 2γ + log(2√3) ], con γ = 0,57722 (la constante de Euler)

La igualdad es la fórmula límite de Kronecker, conocida. Da un valor exacto:

> X triangular = −log[ 9·Γ(1/3)¹² / (4·(2π)⁸) ] = 2,067038551925…
> X cuadrado = −log[ Γ(1/4)⁸ / (256·π⁶) ] = 2,109376561991…

**Aquí se ve la diferencia entre borde brusco y campana:**

| método, punto triangular | X |
|---|---|
| sumar de golpe hasta n = 1 000 000 | 2,06702 |
| Poisson, capas hasta n = 4 | 2,06703855191 |
| Poisson, capas hasta n = 9 | 2,06703855192523 |

El ritmo lento del primero lo fija el error del círculo. *Symbolic a partir de fórmulas conocidas, y numerical con 20 cifras.*

**Uso.** Sirve en modelos con un plano fijo, como los Z6-II de la línea antigua. El signo obstruido de R331 no cambia: 2,067 es ya el valor mínimo. Con el tercio de vuelta en los tres planos no hay plano fijo y esta X no aparece.

### 5.2. No, para las energías a un lazo; y un aviso

**El atajo.** La energía del vacío a un lazo es una integral I sobre las formas del toro. En ella entran también estados que no son partículas, con energías distintas a izquierda y derecha. La literatura propone usar solo los físicos. Llamamos S(y) a la suma de (bosones − fermiones)·exp(−4πn·y) sobre los niveles n. En D dimensiones, al hacer y pequeño:

> (π/3) · y^(1 − D/2) · S(y) → I

- De ahí salen, en D = 4, «bosones menos fermiones suma cero» y «la suma con masa² da la energía»: [hep-th/9503055](https://arxiv.org/abs/hep-th/9503055), y [arXiv:2106.04622](https://arxiv.org/abs/2106.04622), que lo extiende a la masa del Higgs.
- La diferencia con I son ondas cuya frecuencia la dan los ceros de la función zeta: [arXiv:1012.5091](https://arxiv.org/abs/1012.5091). Este es el puente entre la cuerda y la historia del vídeo. Con la hipótesis de Riemann, las ondas bajan como y^(3/4). El propio artículo dice que la convergencia es extremadamente lenta.

**La prueba.** He tomado la cuerda SO(16) × SO(16), en diez dimensiones y con seis de ellas en un toro (punto SO(12)). No tiene supersimetría ni taquiones, y sus niveles se calculan con enteros exactos. **No es una candidata; es un banco de pruebas.**

| | D = 10 | D = 4 |
|---|---:|---:|
| bosones − fermiones sin masa | −2112 | −1632 |
| I, por la integral normal | −725,967 | −1205,72 |
| S(y) en y = 0,038 | +1320 | −1912 |
| lo que da el atajo ahí | +6,6 · 10⁸ | −52 686 |
| el atajo menos el término del gravitón | −581 | −1038 |

S(y) no tiende a cero. En D = 4 tiende a −1920. En D = 10 sube hacia +2112.

**De dónde sale.** Toda cuerda heterótica tiene el gravitón, y con él un estado acompañante que no es una partícula: energía −1 a un lado y 0 al otro. No cuenta como taquión, pero al hacer y pequeño sus imágenes por las simetrías del toro sí contribuyen. Si hay N₀ de esos estados, mi cálculo da

> S(y) → −240·N₀ en D = 4,  +264·N₀ en D = 10

Aquí N₀ = 8. En una cuerda de cuatro dimensiones con los tres planos girados solo quedan las dos polarizaciones del gravitón: N₀ = 2 y el límite sería −480, si no hay otros estados del mismo tipo en los sectores girados.

**Qué confianza tiene cada parte:**

- Los niveles y la integral: *numerical*. La suma coincide con la función completa, que cumple su simetría; I = −725,967 coincide con el valor del registro (R6053).
- El término del gravitón: la derivación prolonga una potencia de forma analítica, *heuristic*. En D = 10 cancela más de seis cifras (de 6,6 · 10⁸ a −581), *numerical*.
- La constante que queda. En D = 4 oscila; ajustada con de una a cinco ondas sale entre −1179 y −1218, compatible con −1205,72. **En D = 10 no he llegado al límite:** el resto ronda −570 a −600 y el ajuste no es fiable.
- Las frecuencias de zeta **no quedan confirmadas aquí**: otras frecuencias al azar ajustan igual de bien en una parte de los casos.
- Los artículos conocen ese estado y lo descartan con un argumento de volumen infinito. Mi definición toma los límites en otro orden. **Es una discrepancia abierta, no una refutación.**

**Decisión.** Seguir con la integral normal. Llega a 7 cifras o más con unos pocos niveles, porque la campana ya hace el trabajo. Nuestras 17 290 masas a un lazo ya tienen dos programas independientes (R9880), y ninguno usa el atajo. Si algún día se usa para el Higgs, hay que añadir antes el término del gravitón.

## 6. ¿Coincide algún 1/4 o 1/3 por la misma razón?

**No he encontrado ninguno.**

- **El 1/4 de Hardy viene de la dimensión del plano.** Cada onda crece con n^((d − 1)/4), con d la dimensión. Para d = 2 es 1/4; en d = 3 sería 1/2. Sale igual con cuartos o con sextos de vuelta. Nuestro 1/4 es un giro.
- **El 1/3 de Voronoi viene de un método.** Es donde se igualan dos fuentes de error, y ya está superado. Nuestro 1/3 es el giro de un triángulo y no se puede mejorar.
- **El 5/16 es el límite que Huxley sugirió para una técnica.** No tiene nada nuestro.
- **El 1/4 que aparece al sumar estados** (el que convierte y en y^(3/4)) es 1/2 × 1/2: la línea donde están los ceros de zeta y el paso de radio a radio². Tampoco es una vuelta.

Prueba rápida para no confundirse: un exponente cambia si cambiamos de variable. El 1/4 en t es 1/2 en el radio. Un cuarto de vuelta sigue siendo un cuarto de vuelta.

Lo que sí es común es el 3 y el 4 de los restos al dividir. Es el mismo 3 del tercio de vuelta y el mismo 4 del cuarto.

## 7. Lo reciente del vídeo

| Afirma el vídeo | Comprobado |
|---|---|
| Huxley 2003, 0,3149; intento de 2023, 0,3145 | Sí: 131/416 y 0,31448 ([arXiv:2308.14859](https://arxiv.org/abs/2308.14859)) |
| 0,3119 en octubre de 2026 | Sí: 209/670, 15 de octubre, sin revisión por pares ([arXiv:2610.21730](https://arxiv.org/abs/2610.21730)). Prueba el círculo |
| 0,3117 semanas después | Existió: 293/940, 30 de noviembre ([arXiv:2611.41762](https://arxiv.org/abs/2611.41762), versión 1). **La versión 2, del 21 de diciembre, ya no lo contiene**; no he encontrado el motivo |
| (no lo dice) | Hay otro posterior: 295/949 = 0,3109 ([arXiv:2612.02554](https://arxiv.org/abs/2612.02554)), también sin revisar |
| Intento de 2007 retirado en 2014 | Sí ([arXiv:math/0702613](https://arxiv.org/abs/math/0702613)) |
| Cálculos hasta 10¹² y 10¹⁸ | Sí: 2,29 · 10¹² (Tromp, 1990) y 1,22 · 10¹⁸ ([arXiv:2609.04725](https://arxiv.org/abs/2609.04725)) |
| Equivalencia con series de Fourier | Sí, citada en ese mismo trabajo |
| Hipótesis de Riemann demostrada el mes pasado | Anunciada el 20 de noviembre por Levent Alpöge, con Claude y en Lean. Lean FRO y Mathlib dieron por verificada la prueba al día siguiente ([Wikipedia](https://en.wikipedia.org/wiki/Alp%C3%B6ge%27s_proof_of_the_Riemann_hypothesis)). A diciembre no hay versión completa legible en una revista. **Aquí no la he compilado** |

No he comprobado la frase atribuida a Hejhal ni las anécdotas biográficas.

De los trabajos nuevos he leído el enunciado, no la demostración.

## 8. Qué queda

- Nada de esto abre una línea nueva, y no propongo ninguna.
- Pregunta anotada: por qué el argumento de volumen infinito y la suma directa dan límites distintos para S(y). Solo importa si queremos usar el atajo.
- No se han creado entradas en el registro: la nota no cambia ninguna decisión de 4D.
