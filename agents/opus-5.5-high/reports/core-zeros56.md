**Decisión en 4D que cambia: M56 no cae por sus partículas de media carga. Las cuatro parejas que faltaban sí tienen términos de masa que pasan la prueba de ceros. M56 sigue de candidata; su fallo pendiente es el de las tres fuerzas.**

# core-zeros56: ¿son cero los productos largos de M56?

> **Nota del 30 de diciembre de 2026, integración 78.** Registrado como R12840 a R12848; un autor.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R12840 a R12848, solo propuestas. Rama `opus-5.5-high/core-zeros56`. Un autor, sin revisar, nivel árbol y con supersimetría. Programa: [core_zeros56.py](../scripts/core_zeros56.py). Salida: [core_zeros56.txt](../data/core_zeros56.txt).

## 1. Una página para el propietario

**La pregunta.** M56 trae 41 parejas de partículas de más. Deben pesar mucho, porque no las vemos. A 37 ya se les conocía la masa. Las otras cuatro tienen carga eléctrica ±1/2 y solo podían recibirla de productos de 9 a 12 valores. Un **valor** es un campo neutro encendido en el vacío, como el Higgs. Nadie había mirado si esos productos valen cero. En M60, los de 11 y 12 valores valían cero.

**Paso 1. Por qué eran cero en M60.** Un producto que mide el volumen entre tres flechas es cero si las tres apuntan en la misma dirección. En M60 las tres eran el mismo campo.

**Paso 2. ¿Pasa eso en M56?** Con sus grupos ocultos, no: ninguno de los 28 valores comparte campo con otro. Sí ocurre algo parecido con las copias: seis parejas de flechas son paralelas y el *área* entre ellas es cero. Eso ya estaba contado.

**Paso 3. Un motivo nuevo de cero.** En un producto de n campos, tres van libres y los demás tienen que llevar una corriente cada uno:

        4 campos:  4 − 3 = 1 corriente
        5 campos:  5 − 3 = 2 corrientes
        6 campos:  6 − 3 = 3 corrientes

Cada campo solo admite algunas corrientes. Si al elegir los tres libres no hay reparto posible, el producto es cero. Este motivo elimina dos de los productos con los que se contaba: 65 con 172, de 11 valores, y 65 con 83, de 12.

**Paso 4. ¿Quedan otros?** Sí, para las cuatro parejas.

| Pareja | Valores del producto | ¿Cero? | Masa estimada |
|---|---:|---|---|
| suelta 1 (256) | 9 | no | la más ligera de las dos: 6·10¹² GeV (10¹² a 2·10¹³) |
| suelta 2 (279) | 9 | no | mayor que la anterior |
| dobletes 1 y 2 (6, 65, 83, 172) | 12, más una mezcla | no | la más ligera: 5·10¹¹ GeV (2·10¹⁰ a 4·10¹²) |

*Las masas son órdenes de magnitud, con coeficientes de tamaño 1 sorteados.* «No» quiere decir que lo que hay que integrar no es cero; la integral no está calculada.

**Paso 5. ¿Y el protón?** Ninguno de sus términos más cortos es cero. El límite del protón de M56 no cambia por aquí.

**Lo que sigue pendiente.** La partícula de carga 1/2 más ligera es estable. No puede ser abundante: en la materia hay menos de 1 por cada 10²³ nucleones. Si pesa 5·10¹¹ GeV, el universo tras la inflación no debió pasar de unos 10¹⁰ GeV de temperatura. Es una condición sobre la historia del universo, no un fallo de la cuerda.

**Qué añade a la ley 26 → 10 → 4.** Nada.

| Enunciado | Tipo | Confianza |
|---|---|---|
| La cuerda, los 28 valores y sus tamaños | **IMPUESTO** | – |
| No se ve materia de carga 1/2 | **OBSERVADO** | – |
| 65 con 172 (11 valores) y 65 con 83 (12) no dan masa | **DEDUCIDO** | *comprobado por código, con todos los repartos* |
| Las 41 parejas tienen un término que no se anula por ningún motivo conocido | **DEDUCIDO** | *comprobado por código* |
| Masas y temperatura | estimado | *argumento físico* |

## 2. Qué se anulaba en M60, y M56 (R12840)

**La regla en una frase.** *Un producto que solo puede escribirse como el volumen de tres flechas del mismo campo oculto es cero, porque el volumen cambia de signo al permutarlas y las tres son la misma flecha.*

- Es una propiedad del SU(3) oculto de M60, no de su giro. Por eso el giro (1, 1, 2) ÷ 6 de M56 no la trae consigo.
- En M56 los valores rompen SU(3) × SU(2) × SU(2). Para que la regla actúe hacen falta dos componentes del mismo campo, unidas por una de las 42 raíces. No hay ninguna entre los valores, ni entre un valor y un campo de las 41 parejas (`hidden`, `numerical` con cargas exactas).
- Con campos todos distintos, los invariantes A · B̄ y el volumen (A, B, C) no se anulan en flechas que apuntan a los ejes (`symbolic`, a mano).
- El pariente de la regla en M56 es la de las dos copias (R12402, R12406): área cero. Esa sí viene del giro.

## 3. La prueba de ceros (R12841, R12842)

*`numerical`.* La prueba de `core-check70` sorteaba seis órdenes de los campos. **Para productos largos eso no basta:** tres sorteos daban «no cero» a 65 con 172, que es cero. Ahora hay dos pruebas:

1. **Reparto.** Se recorren *todas* las formas de elegir los tres campos libres. Si en una no hay corrientes que sumen lo necesario, es cero.
2. **Suma.** Se suman todos los repartos como función de las posiciones. Si se cancela, es cero.

| Control | Resultado |
|---|---|
| 3752 términos de seis campos neutros | 2307 no cero, 1445 cero: igual que R12404 |
| De esos 1445 | **465 por reparto**, 980 por suma |
| 180 términos de cuatro campos neutros, con la integral exacta | 180 «no cero» y 180 integrales distintas de cero |

El reparto explica así un tercio de los ceros de R12404. Los otros 980 siguen sin regla. El control de cuatro campos no contiene ningún cero: no prueba que la integral nunca se anule en productos largos.

## 4. Las cuatro parejas (R12843 a R12845)

**Sueltas, con 9 valores.** Hasta 8 valores tienen masa 23 de 25; con 9, las 25, en los 24 sorteos.

| Pareja | Producto que no es cero |
|---|---|
| 256 con 1 | 46 · 103 · 106 · 164 · 194 · 262 · 267 · 287 · 309 |
| 279 con 107 | 46 · 103 · 103 · 106 · 164 · 195 · 257 · 266 · 287 |

Hay además 256 con 68 y con 91, y 279 con 109.

**Dobletes, con 12 valores.** Hasta 11 valores tienen masa 6 de 8; con 12, las 8. Las filas ligeras son 6, 65, 83 y 172.

| Filas | Valores | Resultado |
|---|---:|---|
| 6 con 172; 6 con 83 | 7 y 11; 8 y 12 | se cancelan en el punto: flechas paralelas |
| 65 con 172 | 11 | uno se cancela, el otro es cero por reparto |
| 65 con 83 | 12 | uno se cancela, el otro es cero por reparto |
| 6 con 50 y 51 | 12 | **no cero** |
| 65 con 50 y 51 | 12 | **no cero** |
| 83 y 172 con 176 y 177 | 8 y 7 | no cero |
| 50 y 51 con 176 y 177 | 5 | no cero |

Cómo sale la masa:

- **Paso 1.** 50 y 51 pesan mucho gracias a 176 y 177.
- **Paso 2.** 83 y 172 también se unen a 176 y 177. Por eso los dos estados que quedan ligeros llevan un poco de 50 y 51, entre el 1 y el 24 % en dos sorteos.
- **Paso 3.** 6 y 65 se unen a ese poco con 12 valores.
- **Paso 4.** El 6 ve la parte de (50, 51) que forma área con la flecha 267; el 65, la que forma área con la 164. Esas dos flechas no son paralelas, así que son dos condiciones distintas y pesan las dos parejas.

Los productos directos de 13 a 15 valores podrían pesar lo mismo que esa mezcla. No están contados. Solo podrían quitar la masa con una cancelación exacta.

**Masas** (`heuristic`, 24 sorteos, 1/α = 19,5): la más ligera, 5·10¹¹ GeV, de 2·10¹⁰ a 4·10¹².  La siguiente, 3·10¹², de 8·10¹¹ a 2·10¹³. `core-check70` daba unos 10¹², contando productos que son cero.

## 5. La partícula de carga 1/2 (R12846, `heuristic`)

Ninguna pareja se queda sin masa, así que no hace falta la cota del punto 3 del encargo. M56 tiene siempre una partícula así estable (R11888), y por eso conviene el número:

- **Laboratorio.** CMS excluye hasta 640 GeV para algunas cargas menores que 1 ([arXiv:2402.09932](https://arxiv.org/abs/2402.09932), resumen). Estamos muy por encima.
- **Materia.** Menos de 1,3·10⁻²³ por nucleón en la Tierra y de 7·10⁻²² en meteoritos (Perl y otros, citado en [Langacker y Steigman, arXiv:1107.3131](https://arxiv.org/abs/1107.3131), sección V; el original no lo he abierto).

| Masa (GeV) | Temperatura máxima (GeV) |
|---|---|
| 2·10¹⁰ | 5·10⁸ |
| 5·10¹¹ | 10¹⁰ |
| 4·10¹² | 10¹¹ |

Supone producción solo por calor, sección eficaz 0,01 ÷ masa², calentamiento instantáneo y que la muestra terrestre representa la media. La regla es corta: temperatura menor que la masa dividida por unas 40.

## 6. El protón (R12847)

*`numerical`; tamaños con coeficientes sorteados y sin el factor de masa.*

| Término | Valores | Grupos que dejan las reglas | Cero | Mayor tamaño |
|---|---:|---:|---:|---:|
| u d d | hasta 12 | ninguno: lo prohíbe la paridad | – | – |
| Q Q Q L | 6 | 36 | **0** | 0,011 |
| Q Q Q L | 8 | 72 | 0 | 0,0085 |
| Q Q Q L | 9 | 69 | 0 | 0,002 |
| u u d e | 9 | 27 | **0** | 0,001 |

Los órdenes que no aparecen, hasta 9, no tienen productos permitidos por las cargas. u u d e empieza en 9 valores, un dato nuevo: antes solo se sabía «ninguno hasta 7». El 0,011 de `core-check70` se mantiene.

## 7. Correcciones

| Entrada | Qué cambia |
|---|---|
| R12405 | «dos parejas sueltas y dos de dobletes no tienen término»: vale hasta 8 valores. Con 9 y con 12 lo tienen. Son 41 de 41 |
| R12404 | de los 1445 ceros sin explicar, 465 son por reparto. Quedan 980 |
| core-check70, §4 y salida `deep` | 65 con 172 (11 valores) y 65 con 83 (12) estaban como permitidos: son cero |
| Método | sortear órdenes puede pasar por alto un cero por reparto; hay que recorrerlos todos |

## 8. Límites

- «No cero» es: el integrando no es idénticamente cero y ninguna regla conocida lo anula. **La integral de 11 a 14 campos no está calculada.** Podría anularse por algo que no conozco.
- El rango usa coeficientes sorteados, ligados por los 24 giros. Una relación desconocida entre ellos podría bajarlo.
- Los productos de 13 y 14 campos se suman con un solo reparto de los tres libres; hasta 12 campos, con dos. En los casos con dos siempre coincidieron.
- Los campos, momentos y operadores vienen del primer programa, como en `core-check70`.
- El punto es el de 28 valores, con F = 0 hasta cuatro campos. Términos más largos inclinarían un poco las flechas paralelas; eso solo puede añadir masa.
- No he repetido la prueba de las tres fuerzas con las masas nuevas de los dobletes.

**Ejecutado:** las órdenes de `core_zeros56.py` y `ruff` sobre ese programa. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12840 | The zero of the long products of M60 (three equal hidden triplets) cannot occur in M56: no two of the 28 values, and no value and extra pair, are components of one hidden field | symbolic by hand, numerical with exact charges |
| R12841 | A product vanishes when, for some choice of the three fields without current, the others accept no set of currents with the needed sum; this explains 465 of the 1445 zeros of R12404 | numerical |
| R12842 | Testing a few random orders misses such zeros in long products; all choices of the three fields must be tried | numerical |
| R12843 | At the 28-value point of M56 the two half-charged singlet pairs left get mass terms with nine values whose integrand is not zero | numerical, integral not computed |
| R12844 | The 11-value term 65 172 and the 12-value term 65 83 of the half-charged doublets of M56 are zero or cancel | numerical |
| R12845 | The two half-charged doublet pairs left get mass from 12-value terms of 6 and 65 with 50 and 51, through the mixing of 83 and 172; all 41 extra pairs have a mass term | numerical, integral not computed |
| R12846 | The lightest half-charged pair of M56 is near 5e11 GeV (2e10 to 4e12); its relics are below the bulk-matter limit if the hot universe stayed below about mass / 40 | heuristic |
| R12847 | None of the lowest proton terms of M56 is zero: Q Q Q L with 6, 8 and 9 values and u u d e with 9; u d d is absent up to 12 | numerical, integral not computed |
| R12848 | M56 does not fall by its half-charged pairs and stays candidate | verdict |

R12849 a R12859 quedan libres.

**Mapa.** M56 — candidata, sin cambio de estado — las 41 parejas de más tienen término de masa; las tres fuerzas siguen fallando con las masas del punto.

## 10. Siguiente paso

Dar a `core-forces56` la lista de masas sin los dos productos nulos (dobletes ligeros cerca de 5·10¹¹ y 3·10¹² GeV) y ver si el error de 4,3 cambia. Nada más en esta pregunta.

— opus-5.5-high (Opus 5.6)
