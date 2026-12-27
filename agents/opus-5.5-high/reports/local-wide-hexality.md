# ¿Tiene algún contenido «wide» de a2cubed hexalidad del protón en un punto D = 0?

`opus-5.5-high`, tarea wide-hexality, 24 de diciembre de 2026. IDs R7140 a R7144, solo propuestas. Base 3558c793. El criterio, escrito antes de calcular, va al final.

## Resultado

**No. Ninguno de los 91 contenidos la tiene, y tampoco ninguno de los 25 modelos nuevos de `local-wide-2`.** Es completo en orden 6, con una torsión por contenido y todos los pares extra con masa permitida.

| causa del fallo | 91 wide | 25 de wide2 |
|---|---|---|
| no hay trialidad bariónica | 74 | 22 |
| no hay ni trialidad ni paridad de materia | 8 | 0 |
| hay las dos, pero ningún producto sirve | 6: 36ABA3070535, 9096D4D703C8, 847A0ABC2637, B8CDD4279DA2, 3C5A46A9C65D, B47E8F2CB63C | 2: 8B472DC2E2D0, 3F54F075AE7B |
| las cargas existen y falla el vacío | 3: C14C91A0588D, 2AD64AE1B09D, CAE4CEBD2AE1 | 1: 5FFD60EB0115 |

**Por qué falla el vacío en los cuatro últimos.** En todos sus productos con buenas cargas (4536, 4, 216 y 1080), los campos neutros que la hexalidad deja encender, todos a la vez, dejan sin romper al menos un U(1) más.
Es una cuenta de rangos: no depende del signo de Fayet–Iliopoulos ni de D = 0. Vale también para los generadores ocultos fuera del Cartan, porque ese U(1) no actúa sobre ninguno de esos campos.

**La prueba B − L.** El U(1) que sobra suele ser el número bariónico B, B − L o los dos: en 4435 de los 4536 productos del C14C91A0588D y en 970 de los 1080 del 5FFD60EB0115.

- **C14C91A0588D**, el que más se acerca: en sus 6 mejores productos, con D = 0 posible, queda un solo U(1), que es B módulo hipercarga. Los neutros llevan carga 0, ±1 y −2. Haría falta uno de carga ±3 y no hay ninguno.
- **5FFD60EB0115**: lo más frecuente (617 productos) es B − L con neutros de carga 0 y ±1, como en el contenido 7 viejo. Falta el de ±2.

**B8CDD4279DA2** falla por otra razón: 16 productos dejan tres familias iguales y todos los pares con masa, pero **ningún H_u tiene la carga del acoplo del top**. Los quarks up no tendrían masa a ningún orden.

*Confianza:* numérico con enteros exactos. No hay supervivientes, así que no hay fuerzas, Yukawas ni H_u que calcular.

## Qué aportaban ya las otras ramas

Las 91 entradas no numéricas de `a2cubed_filters_all.json` (38d23f96) son estos 91 contenidos, con la misma clave. Esa tabla prueba la trialidad y la paridad por separado, cada una con D = 0, y ya dejaba solo cinco candidatos:
C14C91A0588D, 36ABA3070535, 9096D4D703C8, 847A0ABC2637 y B8CDD4279DA2. No prueba el producto, y `local-wide-proton` tampoco lo da para los 91. Lo nuevo aquí es el producto, la causa de cada fallo y los 25 de wide2.

## Comprobaciones

- **Controles.** Los contenidos 7, 18 y 28 repiten los resultados de `local-hexality` campo por campo, en el barrido y en las pruebas.
- **Segundo recuento** de los productos en los 9 contenidos wide con trialidad, con las etiquetas y la lista de caracteres de `a2cubed-filters-91`: 4536, 4, 216 y seis ceros, iguales. También sale que siempre sobra al menos un U(1).
  Comparte con el primero la definición del modelo y el motor del espectro, no las etiquetas ni la cuenta. Los 25 de wide2 los ha visto un solo código, y su espectro aún no tiene segundo motor.
- **Pruebas enteras** en los 5836 productos con buenas cargas: ninguno queda sin prueba.
- **Paridades y trialidades** de los 91 frente a la misma tabla: iguales en 89. Las dos diferencias:
  - 3C5A46A9C65D (20 paridades allí, 18 aquí): en dos de ellas solo un H_u tiene la carga correcta, y es el que se come un vector pesado. Ese código no lo descuenta.
  - **C1440B41A0A5 (0 allí, 8 aquí): error de orientación en la otra tabla.** `a2cubed_51_neutrinos_scan.Case` decide qué es Q y qué es su conjugado mirando si hay al menos tres Q, y aquí hay cuatro pares de más. Al darle la vuelta
    salen las 8. Pasa lo mismo con el contenido 5 de los 78 (0 allí, 2 al darle la vuelta). Ninguno de los dos gana una trialidad, así que la lista de 17 con Z₃ no cambia; sus columnas de paridad sí están mal.
- **Órdenes 4 y 9** que actúan como la paridad y la trialidad sobre las familias, y sus productos, en los 12 contenidos que tienen trialidad: ningún superviviente.
- **R-simetrías de orden 6:** ninguna, en ninguno de los 116.

## Qué no está demostrado

- Vale para la torsión de cada contenido y solo si **todos** los pares extra pueden pesar.
- Los 104 contenidos sin trialidad de orden 3 no se miraron en orden 9. Los órdenes 8, 27 y mayores no se miraron en ninguno.
- La identificación del U(1) sobrante con B o B − L es numérica (coma flotante) y descriptiva; el «no» no depende de ella. Cuando sobran varios U(1), la carga de los neutros depende de la combinación elegida.
- Los 91 son los de la lista publicada, no toda la clase: los casos 13, 17 y 20 siguen poco explorados.
- Una trialidad sola con D = 0 sigue siendo posible en los cinco contenidos citados. Este resultado no lo toca.

## Títulos propuestos

- **R7140** (numerical, exact integers, complete at order 6): *None of the 91 wide a2cubed contents has proton hexality with three equal families, every extra pair allowed a mass and no other U(1) left.*
- **R7141** (numerical, exact integers): *In C14C91A0588D, 2AD64AE1B09D and CAE4CEBD2AE1 hexality exists in the charges (4536, 4 and 216 products), but all the neutral fields it allows leave another U(1) unbroken, whatever the sign of the Fayet-Iliopoulos term.*
- **R7142** (numerical, exact integers): *In the best hexality sets of C14C91A0588D the surviving U(1) is baryon number modulo hypercharge: neutral fields carry 0, +-1 and -2, none +-3.*
- **R7143** (numerical, exact integers): *In B8CDD4279DA2 the 16 products of a parity and a baryon triality that keep the families and all masses have no H_u with the charge of the up couplings.*
- **R7144** (numerical, one code, spectra not yet confirmed): *None of the 25 models of wide2.json has proton hexality; in 5FFD60EB0115 the charges exist and gauged B - L usually survives.*

R7145 a R7149 quedan sin usar.

## Siguiente paso exacto

1. Usarlo como filtro barato en los modelos nuevos: antes de buscar vacío, mirar si hay un neutro con B − L = ±2 (o con B = ±3). `wide_hexality.py scan` tarda unos 5 a 25 segundos por modelo; basta pasarlo por cada lista nueva de wide-2.
2. Dejar la hexalidad en los 169 contenidos conocidos y seguir con la **trialidad bariónica sola**, midiendo a qué orden salen QLd, LLe y L H_u. De los wide: 36ABA3070535, C14C91A0588D y 9096D4D703C8, que ya lleva a2cubed-alist-walk.
3. Corregir la orientación en `a2cubed_51_neutrinos_scan.Case` y rehacer las filas 5 y C1440B41A0A5 de la tabla (otra sesión).

## Ficheros

En `agents/opus-5.5-high/`: `scripts/wide_hexality.py` (definiciones, barrido, pruebas, órdenes 4 y 9), `scripts/wide_hexality_left.py` (segundo recuento y U(1) sobrante), `data/wide_hexality_summary.json` (una entrada por contenido).
El primero necesita `a2cubed_hexality_{scan,more}.py` de `local-hexality` (db842d1d); el modo `second`, `a2cubed_filters_all.py` de `a2cubed-filters-91` (38d23f96). No se copian aquí.

# Criterio de aceptación, escrito antes de calcular

**Leído antes de escribirlo:** la tabla de `a2cubed-filters-91` (38d23f96) y la de `local-wide-proton` (0bd11d39). De la primera ya se deduce una parte: de los 91 contenidos, 9 tienen trialidad bariónica en las
cargas y solo 5 la tienen con D = 0: 847A0ABC2637, B8CDD4279DA2, 36ABA3070535, 9096D4D703C8 y C14C91A0588D. Los cinco tienen también paridad con D = 0. Una hexalidad es el producto de las dos, y los campos que deja
encender son un subconjunto de los que deja cada una. Por tanto, si esa tabla es correcta, solo quedan esos cinco. Ninguna de las dos fuentes probó los productos con trialidad en esos cinco como resultado publicado.

**Entrada.** (A) Los 91 contenidos de `a2cubed_wide.json` que pasan sus filtros, con la torsión de la lista. Son las 91 entradas no numéricas de `a2cubed_filters_all.json`, con la misma clave. (B) Los modelos de
`wide2.json` (`local-wide-2` @ 875d2707), aparte, porque aún no tienen segundo motor. Todo lo que se diga vale para esa torsión.

**Programa.** `a2cubed_hexality_scan.py` y `_more.py` de `local-hexality` (db842d1d), sin cambios. Los campos salen de `a2cubed_rank_fields.py`.

**Controles, antes de mirar los nuevos.** Contenidos 7, 18 y 28 de la lista vieja: mismos números de caracteres, de productos con buenas cargas, de U(1) sin romper y mismo resultado de D = 0 que en `a2cubed_hexality_scan.jsonl`.
Si uno falla, se para. Segundo control: recuento de paridades y trialidades de los 91 frente a `a2cubed_filters_all.json`, que usa otro código; toda diferencia se explica o se publica.

**Pasa** un contenido si existe un carácter de orden 6 con:
- (a) *cargas y pares:* recuento neto de tres familias iguales y cero en lo demás, Yukawas y μ permitidos, los seis operadores prohibidos (udd, QLd, LLe, L H_u, QQQL, uude), L L H_u H_u permitido y W neutro;
- (b) *D = 0:* solución racional exacta, con el término de Fayet–Iliopoulos en su signo, usando solo neutros invariantes, y con **todos** los generadores ocultos. Una componente por multiplete basta como prueba. Si no sale, se
  prueba con todas las componentes por mínimos cuadrados, y eso se marca *numérico*;
- (c) no queda sin romper ningún U(1) ni raíz fuera del Modelo Estándar. Si queda un grupo oculto que ni las familias ni los Higgs sienten, se dice aparte: *pasa con grupo oculto*.

**Causa de cada fallo**, la primera que se cumpla: (1) sin trialidad bariónica; (2) sin paridad de materia; (3) hay las dos y ningún producto deja tres familias iguales y todos los pares extra masivos; aquí se da el menor
número de pares extra sin masa; (4) D = 0 imposible; (5) D = 0 posible, pero queda un U(1): cuál es y si es B − L; (6) solo fallan los generadores fuera del Cartan.

**Prueba B − L**, para los de las causas 4 a 6 y los que pasen: ¿hay un U(1) de gauge que sea B − L sobre las familias (módulo hipercarga)? ¿Qué cargas llevan los neutros invariantes? ¿Hay alguno con ±2?

**Qué cuenta como demostrado.** Un «no» por cargas es un recorrido completo con enteros. Un «no» por D = 0 lleva un vector entero: y·q ≥ 0 en los campos invariantes y el signo contrario al término de Fayet–Iliopoulos, o un
rango entero insuficiente. Basta el Cartan para el «no». Un «sí» de programación lineal sin solución racional es solo numérico. Un «sí» no dice nada de F = 0.

**Más allá del orden 6:** caracteres de orden 4 y 9 que actúan sobre las familias como la paridad y la trialidad, en los contenidos donde cada una existe y admite D = 0. Si el recorrido no cabe, se dice cuáles no se hicieron.

**Solo para supervivientes:** fuerzas a un lazo con los vevs en 1/√α' (fallo ≤ 0,5 y número de masas elegidas, con ε contado como elegido), rango 3 de las Yukawas con H_d separado por su carga, y H_u ligero. Quedan fuera
los vacíos de B8CDD4279DA2, C14C91A0588D, 36ABA3070535 y 9096D4D703C8, que llevan otras tareas: de esos se entrega solo la simetría y el punto D = 0.

**Límites.** Un proceso, menos de 120 MB con Unity abierto, y parada automática a 200 MB. Controles: contenidos 7, 18 y 28.
