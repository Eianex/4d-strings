**Qué se ha construido:** la regla «izquierda × derecha» para las cuerdas con giro (1, 1, 2)/6. Da, sin integrales, todos los acoplos de tres campos girados con cualquier número de campos sin girar.
**Qué predicción cambia:** en M56, 46 de 147 productos de masa que las cargas permiten son cero. El primer par de octetos de SO(8) sí pesa: su número es 134 ± 9 en el juego calculado, casi el 128 que se había supuesto.
**Qué es nuevo y qué es comprobación:** nuevo, que un sexto, un tercio y un medio juntos dan un paso ∛2 veces mayor que tres tercios, que en ellos el plano 3 no entra, y la tabla de M56. Comprobación: 3,161 y 3,983, el charm nulo, 3,9486 y cuatro tamaños de M30. **Elegido:** nada nuevo.

# build-rule6: la regla de los acoplos cuando el giro tiene el 2 y el 3

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17853 a R17859 y R17870 a R17872, solo propuestas. Un autor, sin lector, nivel árbol. Programa: [build_rule6.py](../scripts/build_rule6.py). Salida: [build_rule6.txt](../data/build_rule6.txt). Tabla: [build_rule6.json](../data/build_rule6.json). Viene de [build-allorders](build-allorders.md).

## 0. Una página para el propietario

**Paso 1. Tres clases de partículas giradas.** M65 solo tenía tercios. En M56 y M30 el giro es de un sexto, y al repetirlo salen tres clases:

- un paso: sextos
- dos pasos: tercios
- tres pasos: medios

**Paso 2. Qué tríos chocan.** Los pasos tienen que sumar seis:

- 2 + 2 + 2: tres tercios
- 1 + 2 + 3: un sexto, un tercio y un medio
- 3 + 3 + 0: dos medios y una sin girar

**Paso 3. El dibujo.** Cada trío convierte la superficie de la cuerda en un triángulo doblado.

- tres tercios: triángulo de 60°, 60° y 60°
- sexto, tercio y medio: triángulo de 30°, 60° y 90°
- dos medios: no se cierra ningún triángulo

**Paso 4. El número.** Cada partícula sin girar multiplica el choque por el área de ese triángulo dividida por 2π, y por un número sencillo del lado derecho. El área entre 2π es:

- tres tercios: 3,872
- sexto, tercio y medio: 4,878

El segundo es el primero multiplicado por ∛2 = 1,26. *Es la huella del 2 al juntarse con el 3.*

**Paso 5. Dos silencios nuevos.**

- En el trío 1 + 2 + 3, el tercer plano no gira para el campo de medio. Una partícula sin girar de ese plano no se acopla: *cero*.
- Dos medios y una sin girar chocan con fuerza g. Añadir más partículas sin girar no lo corrige.

**Paso 6. Las masas de M56.** Miré los doce juegos de valores guardados, con hasta cuatro valores por producto.

- *Charm.* Con el Higgs 60, los productos que las cargas permitían son cero: tres juegos, tres valores.
- *Strange y muon.* Con el Higgs 18 los dos valen 3,95. Con el Higgs 17 el muon tiene además un producto de 5,58 que el strange no tiene, en dos juegos.
- *Octetos ocultos.* El primer par recibe masa con ocho valores en 10 de los 12 juegos. El número delante, calculado en un juego, es 134 ± 9.

**Paso 7. Dónde se para la regla.** Con cuatro o más partículas giradas la superficie ya no es un triángulo. Ahí hace falta integrar. El programa comprueba antes si el resultado es cero.

**Qué decide esto.** Las masas de los octetos que ya se usaban para el freno de M56 no cambian: 5 × 10¹⁴ a 10¹⁵ GeV en el primer par, casi siempre. El tercer octeto queda sin número.

## A. Escrito antes de calcular

**Clases de campos.** El giro a la derecha es (1, 1, −2)/6. Un campo del sector k, con k = 1, 2, 3, lleva en los tres planos los giros

- k = 1 (sexto): 1/6, 1/6, 2/3
- k = 2 (tercio): 1/3, 1/3, 1/3
- k = 3 (medio): 1/2, 1/2, 0
- U (sin girar): 1 en un solo plano.

El sector 4 no trae campos de esta mano: son las antipartículas del 2.

**Qué productos de campos girados caben** (a mano, por suma de sectores 6 o 12):

- tres girados: 2 2 2; 1 2 3; y 3 3 con un U del plano 3;
- cuatro: 1 1 1 3; 1 1 2 2; y 3 3 3 3 con un U;
- cinco: 1 1 1 1 2, y otros con suma 12;
- seis: 1 1 1 1 1 1; 2 2 2 2 2 2; y otros con suma 12.

A cada uno se le pueden añadir U si las cargas lo permiten.

**Conjetura, a mano.** Con tres girados, la esfera es un triángulo doblado. El cambio de coordenadas sigue dando una forma única por plano, así que «izquierda × derecha» debe seguir valiendo.

1. 2 2 2 con U: triángulo de ángulos (1/3, 1/3, 1/3), como en M65, en los tres planos. Los números r son los de SU(3), combinados según las copias.
2. 1 2 3 con U: en los planos 1 y 2, triángulo (1/6, 1/3, 1/2). En el plano 3 el campo de medio giro no gira. No hay ninguna forma, y *todo U del plano 3 debe dar cero*.
3. 3 3 con U del plano 3: no hay forma en ningún plano. *El acoplo de tres campos no se corrige a ningún orden.*
4. Cuatro o más girados: la forma existe, pero la esfera ya no es un triángulo. No espero regla sin integral con U añadidos.

**Dónde puede fallar.** La media izquierda es constante solo si ningún U tiene un polo de más al acercarse a un campo girado. Hay que mirarlo.

**Controles que deben salir:** N = 3,161 y 3,983 (build-mix); los ocho acoplos de cuatro campos de M30; el cero del charm y el 3,9486 del strange y del muon (core-ratio56), con seis campos.

**Pasa** si la regla da los controles sin ajustar nada. *Falla* para una clase si no da uno, o si la media izquierda no es constante. Digo cuál y me quedo con lo que sí vale.

## B. La regla

**1. Tres girados y n sin girar** (simbólico; comprobado con números)

  ν = (A ÷ 2π)ⁿ × ⟨L⟩ × R,  A = π ∏ Γ(αⱼ) ÷ Γ(1 − αⱼ)

- αⱼ son los tres ángulos del triángulo: (1/3, 1/3, 1/3) o (1/6, 1/3, 1/2).
- ⟨L⟩ es la media de la función izquierda sobre los n! órdenes, evaluada en puntos cualesquiera.
- R es la constante derecha.
- ν va en unidades g^(n+1) α′^(n/2).

*El argumento de build-ninecoef pasa entero:* cada U aporta la misma forma dw a la derecha, la media izquierda no tiene polos y es una constante. Queda la condición de la sección A: ningún polo de más junto a un campo girado. En 6291 acoplos de M30 el exponente menor es 0, así que *no hay polos de más*.

**2. ∛2** (simbólico). Con A₃ el de tres tercios y A₆ el de sexto, tercio y medio,

  A₆ ÷ A₃ = [Γ(1/6) Γ(2/3)²] ÷ [Γ(5/6) Γ(1/3)²] = ∛2,

por la fórmula de duplicación de Γ. De ahí 3,983 = ∛2 × 3,161: las dos cifras conocidas son las áreas de los dos triángulos. *Encaja con una pauta sin explicar de higher-couplings,* donde los acoplos de cuatro campos valían Λ × 2^(n/6), con Λ = 2,2353. Aquí 1,5806 = Λ × 2^(−3/6) y 1,9914 = Λ × 2^(−1/6). Encaja, no la demuestra: allí hay más potencias.

**3. La derecha: qué sustituye a la SU(3)** (numérico, orden `right`). Sextos y medios son ondas de la misma red E6. Hay 3 estados derechos de sexto, 9 de tercio y 2 de medio. Para cada trío que cierra, |R| × 6^(n/2):

| U en los planos (1, 2, 3) | sexto, tercio, medio | tres tercios |
|---|---:|---:|
| (0, 0, 0) | 1 | 1 |
| (1, 0, 0) | 1 | 1 |
| (0, 0, 1) | **0** | 1 |
| (2, 0, 0) y (1, 1, 0) | 0 | 0 |
| (3, 0, 0) | 2 | 2 |
| (3, 1, 0) | 2 | 2 |
| (4, 0, 0) | 0 | 4 |
| (0, 0, 4) | 0 | 4 |

- *Con sexto, tercio y medio,* en el plano 1 solo: 1, 1, 2, 8, 24 para N = 0, 1, 3, 6, 7, y cero para 2, 4 y 5. En el plano 2 solo: 1, 1, √2 para 0, 1, 3.
- Los números dependen de la base de copias. M56 usa la que da a cada cambio de imagen un solo plano. Lo que no depende es la suma de cuadrados.
- *Tres tercios* son los t de M65 vistos con las copias mezcladas por el giro de un sexto.
- No tengo una función cerrada para la columna nueva.

**4. Dos medios** (simbólico, comprobado hasta cinco U; orden `half`). Dos puntos girados no dejan ninguna forma sin girar que integrar. De todos los repartos de uno a cinco U entre los planos, solo queda un U del plano 3 solo: el acoplo de tres campos.

**5. Dónde se pierde la regla** (simbólico). Con cuatro o más girados hay varias formas, y sus puntos no se pueden fijar todos. *Falla para:* 1 1 2 2, 1 1 1 3, 1 1 1 1 2, 2 2 2 2 2 2 y los de suma 12. La separación en izquierda y derecha sigue valiendo dentro de la integral, no fuera. Lo que sí queda es la prueba de cero: si el lado derecho se anula en puntos al azar, el acoplo es cero.

**6. Controles** (orden `checks`)

| Control | Regla | Conocido |
|---|---:|---:|
| tercios, por 2 | 3,161 | 3,161 |
| sexto, tercio, medio, por 2 | 3,983 | 3,983 |
| top, bottom, tau de M56 | 1,58057 | 1,58057 |
| charm, tres valores | 0 | 0 |
| strange y muon, tres valores | 3,94857 | 3,9486 |
| M30, cuatro campos | 0,2559; 1,9749; 0,5328; 1,4881 | los mismos |

De los ocho acoplos de M30 hay solo cuatro tamaños distintos. *Todo pasa sin ajustar nada.* No he corrido controles por integral nuevos para tres girados: los de core-ratio56 y build-sixcoef ya lo son.

## C. M56

**1. Masas de quarks y leptones** (órdenes `terms` y `family`; los doce juegos guardados)

| Clase | Productos | Cero | Tamaño de los demás |
|---|---:|---:|---|
| tres girados, 0 o 1 valor | 27 | 0 | 1; 1,58; 1,99; 2,24 |
| tres girados, 3 valores | 9 | 2 | 3,95 y 5,58 |
| 1 1 2 2, un valor | 4 | 0 | 1,99 |
| 2 2 2 3 3 | 10 | 7 | tres sin orden convergente |
| 1 2 2 2 2 3 | 16 | 0 | 5,6 a 5,8; 14,7 y 14,8; 3,9; uno compatible con cero |
| 2 2 2 2 2 2 | 50 | 27 | 2 a 16, con error de 3 a 4 |
| 1 1 2 2 2 2 2 | 20 | 0 | 0,3 a 14, con error grande |
| otros, 4 o más girados | 11 | 10 | 3,4 |
| *total* | *147* | *46* | |

La regla da los de tres girados. Los demás no nulos son integrales; los ceros son del lado derecho, sin integrar.

- *Cuántos pares pesan.* En 13 de 130 casos (juego, tipo y Higgs) el rango de la matriz baja en uno al poner los ceros.
- *Charm con el Higgs 60:* cero en los tres juegos que lo permitían por cargas a tres valores, 5, 10 y 11.
- *Strange:* 3,95, con el Higgs 18 en los juegos 5 y 11 y con el 17 en el 10.
- *Muon:* 3,95 en los mismos casos. En los juegos 5 y 11 hay además 5,58 con el Higgs 17, para L276 y e245. 5,58 = √2 × 3,95. *Así que «strange igual a muon» depende también de qué Higgs es el ligero.* El strange no tiene producto con el 17 hasta cuatro valores en esos dos juegos.

**2. Los octetos de SO(8)** (órdenes `octets` y `size`). Son tres: uno sin girar, del plano 3, y dos de tercio.

- *Tres girados no bastan.* El producto más corto lleva siete girados. La regla no llega; uso la prueba de cero y una integral.
- *El producto más corto* tiene ocho valores: dos sin girar, tres sextos, dos tercios y un medio. Une el octeto sin girar con uno de los otros. Sale en 10 de los 12 juegos; en el 6, dos veces.
- *No es cero.* Tres integrales en el juego 5: 144 ± 23, 133 ± 9 y 134 ± 10. Media, **134 ± 9**. No sumo los errores como si fueran independientes. El lado izquierdo es igual en todos los juegos. El derecho tiene el mismo tamaño en nueve, y ahí uso 134 por extensión. En el juego 10 y en el segundo producto del 6 es otro (3,74 en vez de 3,26 en los puntos de prueba): *su número no está integrado.*
- *Lo que se suponía* en core-m56 es un factor 2 por valor añadido: 2⁷ = 128. *Coincide al 5 %.* Las masas usadas en core-hidden56 para ese par no cambian por esto.

| Juego | Masa del primer par, con 134 y x = 24 |
|---|---|
| 0, 1, 4, 5, 6, 7 | 5 a 6 × 10¹⁴ GeV |
| 8 y 11 | 1,1 y 0,8 × 10¹⁵ GeV |
| 10 | 5 × 10¹⁴ GeV si el número fuera el mismo |
| 2 | 3 × 10¹³ GeV |
| 3 y 9 | solo desde diez valores |

- *Un cero nuevo.* En los juegos 1 y 4, el producto de diez valores que unía el octeto sin girar con el segundo tercio es cero por la derecha.
- *El tercer octeto consigo mismo:* hasta 14 valores solo lo encuentro en los juegos 2, 3 y 9, con 11 o 13 valores. El de 11 no es cero por la derecha; los de 13 no están probados. *Su número ν no está calculado.* En el juego 2 la masa sería 6 × 10⁸ GeV × ν.

*Aviso:* los juegos guardados resuelven F = 0 hasta cuatro campos, con coeficientes que no son los de aquí. Sus valores pueden cambiar.

## D. Las otras cuerdas, en una línea

- **M30:** la regla vale entera; es la misma red derecha E6 y los controles pasan.
- **M61 y M62:** *no trasladada.* Son de la familia de M1, donde el medio es un giro de verdad y no todos los campos son ondas simples. No he comprobado su red. Los triángulos dependen solo de los ángulos y deberían seguir (*idea por comprobar*); la media izquierda no la he mirado.

## E. Entrega para build-m56brake

- `data/build_rule6.json`: los 147 productos, con número, error, modo de cálculo y juegos. `null` quiere decir que no hallé orden convergente, *no* que sea cero.
- Octetos: ν = 134 ± 9 para el producto de ocho valores del juego 5. Cero para los dos de diez valores indicados. El tercer octeto, sin número.
- W lleva g (g √α′)^k ν. Con los X guardados, cada valor después del primero cuesta g √X ÷ 2π.

## F. Límites

- Nivel árbol. Un autor. Los estados derechos y la base de copias son los del programa de M30.
- Regla probada con números hasta seis campos en M56 y cuatro en M30. A más orden, el argumento es el mismo; no la he comparado con una integral.
- Los números de siete campos con seis tercios tienen errores de 3 a 4 unidades. No los uso para concluir nada.
- La prueba de cero es numérica, en puntos al azar, con umbral 10⁻⁷.
- No se ha resuelto ningún vacío. No se ha pasado ningún test, ni Lean, ni CI. Sí `ruff`.

## G. Fichas propuestas (en inglés, para el registro)

| ID | Título | Estado |
|---|---|---|
| R17853 | With right turn (1,1,2)/6 on the E6 lattice, any coupling of three turned fields and n unturned ones is (A/2 pi)^n times an average of the left movers over orders times a right constant | symbolic, checked to six fields |
| R17854 | A sixth, a third and a half give one unturned field a weight 2^(1/3) times that of three thirds: A/2 pi = 4.878 against 3.872 | symbolic |
| R17855 | In the class sixth, third, half every unturned field of the third plane decouples | symbolic, checked numerically |
| R17856 | Two half-turned fields and unturned ones couple only at three fields; there is no higher correction | symbolic, checked to seven fields |
| R17857 | With four or more turned fields the split holds only under the integral; a vanishing right side still gives an exact zero | symbolic, zeros tested numerically |
| R17858 | In the twelve stored sets of M56, 46 of 147 family mass products with up to four values vanish | numerical |
| R17859 | At sets 5 and 11 of M56 the muon has a term of size 5.58 with Higgs 17 that the strange quark lacks up to four values; with Higgs 18 both have 3.95 | symbolic values, numerical list |
| R17870 | The shortest mass product of the SO(8) octets of M56, eight values, has coefficient 134 +- 9, against the 128 assumed before; it appears in ten of the twelve sets | numerical, computed in set 5 |
| R17871 | In sets 1 and 4 of M56 the ten-value product joining the untwisted octet to the second turned one vanishes | numerical |
| R17872 | Up to 14 values a product of the third octet with itself appears only in sets 2, 3 and 9 | numerical, by charges |

R17873 a R17879 quedan libres.

## H. Siguiente paso exacto

*El número del tercer octeto en el juego 2:* once valores, trece campos, diez puntos que integrar. La integral directa será difícil; antes, ver a mano si los dos sin girar y los repetidos salen como factor, como en core-octet. Decide el freno de M56, porque es el octeto ligero el que manda. Solo si build-m56brake sigue necesitando M56.

**Mapa**

| Modelo o idea | Estado | Razón |
|---|---|---|
| M56 | cuerda de trabajo, pendiente de build-m56brake | primer par de octetos confirmado con su número; tercero sin calcular |
| M30 | en reserva, con acoplos por regla | regla válida para tres girados a todo orden en los sin girar |
| Regla izquierda × derecha | ampliada a sextos, tercios y medios | falla sin integral con cuatro o más girados |
