# core-allways: ¿son iguales de buenas todas las maneras de cerrar la cuerda?

> **Nota del 30 de diciembre de 2026, integración 87.** **CORRECCIÓN** (`core-review7`, misma línea). El recuento de 6.1 se mantiene. «Con dos planos el exponente es par» vale si el tercio va solo: (1, 2, 3)/6 tiene un tercio que deja un plano quieto y sale impar (R14160). En 6.2 las masas son tercios exactos si el exponente es impar (R14161). En 6.3 basta que los giros *derechos* sean de doses, y la última frase es falsa (R14168). Títulos de R14085, R14086 y R14087 corregidos. Con la izquierda girada, la marca se cuenta con peso (R14162).

- **Eslabón de la ley:** paso 3, por qué 2 × 3 y no 2 × 2 × 2, 3 × 3 u 11. **Decisión en 4D que cambia:** se deja de buscar el 2 × 3 en los intercambios entre maneras de cerrar.
- **Impuesto:** cuerda cerrada, supercuerda a la derecha y una red racional. La prueba elemental pide además que el giro actúe solo a la derecha.
- **Deducido:** si el giro contiene un tercio que mueve los tres planos, hay estados con energías en tercios de la unidad de cuerda. Con doses en todo no hay ninguno.
- **Seguir o cerrar:** **se cierra** «ninguna manera de cerrar es especial». Tiene contraejemplos y choca con el techo que da 26, 10 y 4.

## Para el propietario

**La idea que se probaba.** Una cuerda puede cerrarse tal cual o después de girar. Pasar de un círculo pequeño a uno grande cambia unas maneras de cerrar por otras. Con el 2 × 3 esos cambios enlazan todas. Con el 8 y el 9 no llegan a las del medio. ¿Es esa la razón del 2 × 3?

**No.** Por cuatro motivos, del más simple al más fuerte:

1. **También pasan otros.** Pasan el 5, el 7, el 10, y también dos medias vueltas, el camino 10 → 6 → 4. La condición solo dice «ningún primo repetido dentro de una misma operación».
2. **Choca con la escalera.** La escalera pide que solo la manera sin girar empiece bajo cero: esa manera *es* especial. Si todas fueran iguales, el sitio sería otro:

| Paso | Solo la primera bajo cero | Todas iguales |
|---|---|---|
| 1. Nada | 24 ÷ 1 = 24, D = 26 | 24, D = 26 |
| 2. Se añade el 2 | 24 ÷ (1 + 2) = 8, D = 10 | 16, D = 18 |
| 3. Se añade el 3 | 24 ÷ [(1 + 2) × (1 + 3)] = 2, D = 4 | 8, D = 10 |

3. **No puede crear nada.** Si girar devuelve la misma cuerda, la girada no tiene nada que no tuviera la primera. Pero el paso 3 existe para traer algo nuevo: materia distinta de su antimateria.
4. **No es una propiedad de la cuerda.** Una misma cuerda se puede escribir con un giro de orden 6 o con uno de orden 12. El 6 pasa la prueba y el 12 no.

**Lo que sí separa el 2 × 3 del camino de los doses, y no depende de cómo se escriba.**

1. Cada clase de estado tiene una energía fija, salvo unidades enteras.
2. Si algo gira un tercio en los tres planos, el número de clases es 3 × (un cuadrado): 3 × 1, 3 × 4, 3 × 9. El tres no se puede quitar.
3. Entonces hay estados con energía 1/3 o 2/3 más un entero. Con doses en todo solo hay medios, cuartos y octavos.

*Demostrado a mano, sin revisar. En 1177 cuerdas con tercio y 459 de solo doses no hay excepción.*

| | |
|---|---|
| **Impuesto** | supercuerda a la derecha, red racional, giro solo a la derecha |
| **Observado** | nada: esas energías son de la escala de la cuerda, lejos de todo experimento |
| **Deducido** | tercio en los tres planos ⟹ masas en tercios |
| **Contraejemplo** | dos medias vueltas y el orden 5 cumplen «todas iguales»; M50, de orden 2 × 3, no la cumple |

**Límite.** Distingue «hay un tercio» de «solo hay doses». No separa el 2 × 3 del 3 solo ni del 9, y no dice por qué la naturaleza usaría el tercio.

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. Un autor, sin revisar, a nivel árbol salvo §4. Programa: [core_allways.py](../scripts/core_allways.py); salida: [core_allways.txt](../data/core_allways.txt).

## 1. Lo que ya estaba resuelto

1. **R1400:** los intercambios de Atkin–Lehner enlazan todas las puntas de Γ₀(N) si y solo si N no tiene primos repetidos. *Es la pista del coordinador, ya registrada el 17 de diciembre.*
2. **R1401:** el equilibrio de Fricke solo no elige N; en permutaciones pasan 2, 3, 4, 6 y 8.
3. **R1402:** como igualdad de la teoría existe en cuerdas CHL, con cuatro supersimetrías en 4D y sin mano.
4. **R1406:** el 6 es el único número perfecto sin primos repetidos.
5. **R11285:** techo D − 2 ≤ 24 ÷ ψ(N), con ψ el número de maneras.
6. **R2463 (Astra):** en el techo la traza a energía cero es 24 μ(N) ÷ J. No es nula si y solo si N no tiene primos repetidos. **Es la misma condición que R1400 por otro camino**; no lo había visto escrito.
7. **R11327, R11329:** hay cuerdas de órdenes 8 y 9 en D = 4, sin taquión, en el techo. Sus sectores girados suman +0,0281 y +0,0274 M_s⁴.
8. **R11321:** en 8 y 9 el intercambio de Fricke tiene constante imaginaria y no obliga a cero.
9. **R11328, R11480:** si el signo es un paso propio, el 8 y el 9 caen.
10. **R12180–91, R14000–07:** el camino de los doses da materia con mano, y las cargas observadas no piden un tercio a la derecha.

Quedaba por decidir si el intercambio es una igualdad de la cuerda, si resiste otra escritura y qué deja en los estados.

## 2. Qué es el intercambio, y cuándo es una igualdad

**En la cuerda.** Se une la operación g, de orden N, a un paso de 1/N de vuelta en un círculo. Con radio grande se ve la cuerda T. Con radio pequeño se ve T/g, la cuerda ya girada. Invertir el radio cambia una por otra. Es una igualdad de la teoría solo si **T/g = T**. Para una parte H del grupo hace falta T/H = T, con la operación que queda del mismo tipo.

**El tipo de la operación (R14080).** Al deshacer una parte H de un grupo abeliano G queda (G/H) × Ĥ, si no hay anomalía. Ĥ es la simetría nueva, isomorfa a H. Para que sea otra vez G al deshacer *cualquier* parte:

- Tiene que valer para cada primo por separado. Si hay un factor de orden p² o mayor, se deshace en él la parte de orden p y sale un grupo distinto.
- Si todos los factores son de orden primo, vale siempre.

En grupos cíclicos es «N sin primos repetidos». Entre los no cíclicos pasan Z₂ × Z₂, Z₂ × Z₂ × Z₂ y Z₃ × Z₃. **No separa el tercio de dos medias vueltas.** *Comprobado en 17 grupos.*

**Nunca es una igualdad en los pasos 2 y 3 (R14081).** T/g = T exige el mismo contenido:

| | Antes | Después |
|---|---|---|
| Paso 2 | E8 × E8: gravitino, 496 fuerzas | SO(16) × SO(16): sin gravitino, 240 fuerzas |
| Paso 3, M50 | SO(16) × SO(16) en el toro, sin mano | materia con mano |
| Paso 3 con supersimetría | cuatro gravitinos en 4D | uno |

En general, una operación que **reduce** los gravitinos, o que hace aparecer mano donde no la había, no puede ser un intercambio de la cuerda consigo misma. Las que sí lo son (CHL) conservan toda la supersimetría y no dan mano. Y la CHL de orden 6 existe en D = 4, 5 y 6: ni siquiera ahí se elige D.

En M50 el intercambio de `core-zero` lleva una función *izquierda* a una *derecha*. Es una igualdad de funciones, no de la cuerda.

## 3. El choque con el techo (R14082)

Sea F la función izquierda con g insertada, de peso −(D − 2)/2. Polos menos ceros valen (D − 2)ψ/24.

- **Techo:** un solo polo, el de la clase sin girar. D − 2 ≤ 24 ÷ ψ.
- **Todas las familias iguales:** un polo por familia. D − 2 ≤ 24 × (familias) ÷ ψ.

Para N > 1 las dos no pueden cumplirse a la vez: un intercambio llevaría el único polo a otra familia. En orden 6 son 24 × 4 ÷ 12 = 8. La cota se alcanza como función: 1 ÷ (η₁η₂η₃η₆)² tiene peso −4.

Lo que pasa los dos criterios *por separado*, con D − 2 = 24 ÷ ψ del techo:

| N | D − 2 como mucho | D | Qué lo quita |
|---|---|---|---|
| 2 | 8 | 10 | nada: es el paso 2 |
| 3 | 6 | 8 | materia con mano (D = 8 pide además color equilibrado) |
| 5 | 4 | 6 | materia con mano |
| **2 × 3** | **2** | **4** | – |
| 7 | 3 | 5 | mano; con seis direcciones giradas, D = 4 y sobra sitio, R11327 da 0 parejas |
| 10 | 4/3 | 3 | no queda plano de espacio |
| 11 | 2 | 4 | traza −1/5 (R2463); además pide girar diez direcciones |
| 14, 15, 23 | 1 | 3 | no queda plano |

Son techos, no cuerdas. Con «un plano de espacio y el sitio lleno» quedan 6, 8, 9 y 11, y el 6 es el único que pasa los dos criterios y existe. Pero son **tres frases impuestas**, y las dos primeras no se refieren a la misma cosa. Es aritmética, no una causa.

## 4. ¿Suman cero solo con 2 × 3? No (R14083)

- **Órdenes 8 y 9:** no suman cero. Ya estaba (R11329).
- **Orden 6:** tampoco siempre. (7, 1, 2)/6 da +0,0132 y (2, 3, 3)/6 da +0,0202. El cero es del signo por el tercio.
- **Dos medias vueltas con cualquier signo:** las maneras que usan las dos a la vez, que son las que dan la mano, suman **cero exacto**. La razón es otra. En esas 6 parejas de 16, cada una de las cuatro condiciones de los fermiones deja un plano con un modo cero, y su contribución se anula. *Demostrado; comprobado caso por caso.*
- **Lo que no he calculado:** las parejas con una sola media vuelta. Dejan un plano interno quieto y dependen de su tamaño.

Sin supersimetría, un cero a un lazo quiere decir que esos sectores no pesan. No es exclusivo del 2 × 3 ni se mide por separado (R11370).

## 5. ¿Resiste otra escritura? (R14084)

**El orden, no.** En la red E6, con exp(2πiY) en los dos E8, (1, 1, 2)/6 y (1, 4, 5)/12 dan la misma cuerda a todos los niveles (R11003, R11302). El 6 no repite primos y el 12 sí. Por eso «todas enlazadas» no es una propiedad de la cuerda. Además R11054 escribe con orden total 18 otra cuerda de orden 6, comparada solo en estados ligeros.

**El tres, sí.** Es lo que sigue.

## 6. Lo que queda en los estados físicos

N es la red de los vectores puramente izquierdos de la cuerda final. |N\*/N| cuenta las clases de estados, sin contar las fuerzas. No depende de cómo se escriba.

### 6.1 El tres entra un número impar de veces (R14085)

**Hipótesis.** Solo se gira la derecha; la izquierda lleva desplazamientos cualesquiera, también líneas. Algún elemento tiene orden tres a la derecha y no deja ninguna dirección interna quieta.

**Prueba.**

1. R es la red de vectores puramente derechos antes de girar. Como el giro w no toca la izquierda, (1 − w)Γ está en R. Luego R tiene rango seis y w la conserva.
2. R es un espacio de dimensión 3 sobre los números a + bω. Su producto es la traza de una forma hermítica. Entonces det R = 3³ × d², con d racional. Es 3 por un cuadrado: **el exponente del 3 es impar.**
3. La red izquierda L de partida tiene el mismo determinante que R.
4. N y L ocupan el mismo espacio de 22 dimensiones. Sus determinantes difieren en el cuadrado de un racional. La paridad no cambia. ∎

No usa supersimetría ni el orden total. Vale para (1, 1, 1)/3, (1, 1, 2)/6, (1, 4, 5)/12, (1, 2, 4)/9, y para grupos no conmutativos que contengan ese tercio. **El paso 2 depende de que haya tres planos:** con dos planos (D = 6) el exponente es par. *Comprobado en 6000 redes al azar.*

### 6.2 Un tres en el recuento da masas en tercios (R14086)

1. La energía izquierda de la clase λ es λ²/2 − 1, más un entero. En un estado físico es también la derecha, y M² = 4E ÷ α′.
2. Si 3 divide a |N\*/N| y todas las λ²/2 de esa parte carecieran de tres en el denominador, sus productos tampoco lo tendrían. Esas clases no se distinguirían de cero. Contradicción.
3. Toda clase de N\*/N aparece en el espectro, porque N es el conjunto completo de operadores izquierdos. ∎

### 6.3 Solo doses: ninguna (R14087)

**Hipótesis.** El grupo entero, también a la izquierda, tiene orden potencia de dos y no deja vector derecho fijo común.

1. La suma sobre el grupo de (1 − g)x es |G| x, así que |G| R\* está en R. |R\*/R| solo tiene doses.
2. Pasar de L a N cuesta índices que dividen a |G|. |N\*/N| solo tiene doses, y las energías también. ∎

~~Si se añade una línea de orden tres solo a la izquierda, pueden salir tercios. Pero entonces el 3 entra un número **par** de veces, y el recuento lo delata.~~ *Falso con doses a la derecha (R14168, integración 87): esa línea lleva a otra red del mismo tipo, sin treses. Lo que puede meterlos por parejas es una fase izquierda atada a un tercio derecho.*

### 6.4 Comprobación en las listas de core-four

| Derecha | Cuerdas | Clases de estados | Energías en unidades de |
|---|---|---|---|
| E6, tercio | 20 | 3, 27 | 1/3 |
| A2 + A2 + A2, tercio | 20 | 27, 243 | 1/3 |
| E6, sexto | 1137 | 3, 12, 27, 108 | 1/6 en 1117; 1/3 en 20 |
| D6, cuarto | 141 | 4, 16, 64 | 1/4 |
| A3 + A3, cuarto | 79 | 256 | 1/8 |
| D4 + A1 + A1, cuarto | 208 | 16, 64, 256 | 1/4 |
| A3 + A3, octavo | 31 | 4, 16, 64 | 1/4 |

El denominador **no** sigue al orden del giro: hay cuartos con octavos y octavos con cuartos. Hay cuerdas de orden seis sin sextos. Lo que se conserva es si hay tres o no. *Enteros exactos; la inversa de Gram se redondea y se comprueba.*

### 6.5 ¿Se puede medir?

En principio, sí: es el espaciado de masas. En la práctica, no: la primera masa posible con E = 1/3 es 1,15 ÷ √α′. El argumento dice que existen esos estados, no que uno esté en ese nivel. **No es una observación a favor del tercio.**

## 7. Respuesta a la pregunta de Astra

*¿Sobrevive la diferencia entre 6 y 8 a otra presentación, y se mide en estados?* La diferencia entre **órdenes** no sobrevive. La diferencia entre **tener un tercio de los tres planos y tener solo doses** sí, en |N\*/N| y en las masas. Es más débil que R8397, que da el elemento (1, 1, −2)/6, pero no pide una supercarga común ni orden par. No excluye la cuerda de octavos: le pone una etiqueta distinta. Tampoco vale al revés: en la escritura (1, 2, 3)/6 de la misma cuerda ninguna potencia gira los tres planos un tercio, y aun así el recuento lleva el tres. Es una etiqueta de la cuerda, no una lista de sus giros.

## 8. Límites

- Pruebas a mano, un autor, sin revisar.
- §6 pide izquierda sin girar. **M1 gira la izquierda y queda fuera.** Con izquierda girada espero el mismo resultado contando clases del álgebra derecha: *idea por comprobar*.
- En un toro de tamaño libre las masas con momento varían y la derecha no es racional. No lo cubro.
- «Solo doses» no incluye espejos cuyo producto es un tercio: ahí ya hay un tres.
- En §2, «igual tipo» es condición necesaria, no suficiente. Supone que la simetría nueva no lleva anomalía.
- §3: cotas de funciones, no listas de cuerdas.
- La lista `masses` necesita `core_needs3.py`, de la rama `core-needs3`, aún sin integrar.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14080 | Undoing any part H of an abelian operation G gives an operation of the same type, (G/H) x H^ = G, iff every factor has prime order: cyclic orders without a repeated prime, but also Z2 x Z2 and Z3 x Z3, so 'all ways to close alike' does not separate a third from two half turns | symbolic, 17 groups checked by code |
| R14081 | The size exchange combined with g is an equality of the string only if T/g = T; an operation that reduces the gravitini or creates handed matter never is, so it fails at step 2 (496 to 240 forces) and at step 3 (M50 and the supersymmetric strings) | heuristic, short argument |
| R14082 | 'Only the unturned class below zero' and 'all families of ways alike' exclude each other for N > 1; with one pole per family the bound is D - 2 <= 24 x families / psi, 24, 16, 8 instead of 24, 8, 2 | symbolic |
| R14083 | With two commuting half turns and any signs, the 6 of 16 pairs that use both have an identically zero right side, so their one-loop energy is exactly zero: zero energy of the turned pieces is not exclusive to 2 x 3 | symbolic |
| R14084 | 'No repeated prime' is not a property of the string: (1,1,2)/6 and (1,4,5)/12 are one string | symbolic, from R11003 and R11302 |
| R14085 | With right-only turns, a third that leaves no inner direction still makes the number of classes N*/N of the final string three times a square, whatever the left shifts; with two planes the exponent is even | symbolic, written proof; 1177 strings agree |
| R14086 | If 3 divides N*/N the string has states with alpha' M^2 / 4 equal to 1/3 or 2/3 plus an integer (or a finer fraction with a three below) | symbolic, written proof; 1177 strings agree |
| R14087 | If the whole operation has order a power of two and leaves no right vector fixed, N*/N is a power of two and no mass has a three in its denominator | symbolic, written proof; 459 strings agree |
| R14088 | Verdict: 'no way of closing is special' does not select 2 x 3; what survives a change of writing is the presence of the three, not the order | verdict |

R14089 a R14099 quedan libres. **Para el mapa:** ningún modelo cambia de estado.

## 10. Comprobaciones y siguiente paso

- Ejecutado: `core_allways.py` con `closings`, `groups`, `halves`, `parity` y `masses`; `ruff` sobre ese archivo. Ni pytest ni Lean.
- **Siguiente paso, uno:** extender 6.1 a la izquierda girada y aplicarlo a M1, contando las clases del álgebra derecha. Si el exponente del 3 sigue siendo impar, la etiqueta vale para los candidatos.
