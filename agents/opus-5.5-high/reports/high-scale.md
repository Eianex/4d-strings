# ¿Piden las fuerzas y la masa del Higgs la misma escala de supercompañeras?

> **Nota (integración 33, 28 de diciembre de 2026).** **La pista de la SU(3) oculta (R8750) cae.** Con la pareja Q ligera, esa fuerza conserva siempre al menos un par sin masa de W, y W no tiene constante: la escala baja de unos 10⁹ GeV a 10⁴–10⁷ ([hidden-su3.md](hidden-su3.md), R8780, R8786). La lista era además larga: 16379E18B17C sale porque su SU(3) lleva hipercarga. D5399B351EE1 tampoco sirve con su SU(3): si se conserva, tres antiquarks d y tres dobletes H_u forman tripletes suyos sin pareja y quedan sin masa (visto al integrar, con sus cargas guardadas). Quedan tres contenidos y solo como cuenta condicional. «SU(2) no lo da nunca» vale solo cerca de 10⁹ GeV y con suelo 10⁻². El resto del informe no cambia.

> **Nota (integración 32, 27 de diciembre de 2026).** Dos erratas. (1) En la tabla de preguntas, la SU(3) oculta da la escala en **cinco** de los quince contenidos, no en siete, como dice la tabla de la sección 4 y sus datos. (2) La constante 25,5 del techo corresponde a x = 8 (M_s = 6,6·10¹⁷ GeV); con M_s = 5,4·10¹⁷ (x = 12) es 24,3. El techo, calculado con las dos cosas a la vez, no cambia: 6·10⁸ GeV a un lazo.

Tarea `high-scale`, `opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs propuestos R8740 a R8752; solo propuestas. Continúa [triangle.md](triangle.md), [m16.md](m16.md), [d-couplings.md](d-couplings.md), [m15-physics.md](m15-physics.md) y [high-scale-susy.md](high-scale-susy.md).

**Notación.** m_S es la masa común de las supercompañeras. tan β es el cociente entre los valores de los dos campos de Higgs. M_s ≈ 5,4·10¹⁷ GeV es la escala de la cuerda y x la inversa de su acoplo. «Suelo» es la masa mínima que se permite a las parejas extra, en unidades de M_s. «Margen» es el mayor error admitido en cada 1/α. Escribo m_S = 10^8,6 como «8,6».

# Resultado

**1. Son compatibles, pero la coincidencia prueba poco.** El Higgs acepta cualquier m_S entre 2·10³ y 5·10¹¹ GeV si se deja elegir tan β. Con suelo 10⁻², todas las ventanas de las fuerzas caen dentro, pero apenas podían caer fuera. El Higgs no escoge m_S: **traduce cada m_S en un tan β**. Con m_S cerca de 10⁹ GeV pide tan β entre 1,2 y 1,6.

**2. Lo que sí es nuevo aquí: la preferencia por 10⁹ GeV no viene de los contenidos, sino de la pareja Q ligera.** La simetría Z₃ que protege el Higgs y el protón obliga a dejar una pareja Q a la escala m_S.

| por debajo de M_s, además de las compañeras | m_S preferida si todo lo demás pesa M_s | fallo que queda |
|---|---|---:|
| nada | la más baja probada, 3 TeV | 3,7 |
| **una pareja Q** | **8,2 a 9,9** (dos lazos: 8,4 a 10,1) | 2,3 (2,6) |
| una L y una e | sin preferencia clara | 8,8 (9,1) |

Con los mismos contenidos y sin esa Q, las fuerzas prefieren el TeV.

**3. Un techo que no depende de los suelos.** Si aparte de la Q ligera solo hay parejas d, L y e, entonces, **pesen lo que pesen**,

    2 ln(M_s/m_S) ≥ 25,5 + (4/3) ln(m_S/3 TeV)     →     m_S ≤ 6·10⁸ GeV   (un lazo)
                                                          m_S ≤ 10⁹ GeV     (dos lazos)

Con margen 0,3 sube a 1,6·10⁹ y 2,6·10⁹. Vale para seis de los quince contenidos, y para 90 de los 553 que tienen alguna Q si se supone esa Q ligera. **Una segunda Q, un octeto o un triplete débil suben el techo.**

**4. El extremo inferior sí depende mucho de los suelos.** La advertencia del encargo era correcta: bajar el suelo diez veces baja el extremo inferior entre 0,6 y 3,7 décadas. Un valor único engañaría.

**5. Predicciones: ninguna limpia.** Entran al menos cinco números elegidos y salen cinco medidos. Queda la desigualdad del punto 3.

| pregunta | respuesta | estado |
|---|---|---|
| ¿misma m_S por los dos caminos? | compatible siempre que hay ventana; el Higgs solo no la habría escogido | *numerical* |
| ¿depende de los suelos? | el extremo inferior, mucho; el techo, nada en seis contenidos | *numerical*; el techo, *symbolic* a un lazo |
| ¿lo aguanta el protón? | sí con la Z₃, si las d peligrosas pesan unos 3·10¹⁵ GeV | *heuristic* |
| ¿hay un grupo oculto que dé esa m_S? | SU(3) sí por escala, en 7 de 15; el acoplo se escapa | *heuristic* |
| ¿había sido publicado algo así? | sí, en 2012 y 2013, con otros contenidos | *literature* |

## 1. El Higgs

**La condición.** Escribo el potencial como V = λ|H|⁴. La supersimetría fija λ en m_S:

    λ(m_S) = (g₂² + g′²)/8 · cos²(2β) + correcciones de un lazo

La fórmula sale de [1407.4081](https://arxiv.org/abs/1407.4081), que usa λ/2 y por eso escribe 1/4; aquí es 1/8. Uso sus correcciones de un lazo, con todas las compañeras a la misma masa. Por debajo de m_S solo está el Modelo Estándar, a dos lazos (fuerzas, Yukawa del top y λ), con los valores de partida de [1307.3536](https://arxiv.org/abs/1307.3536).

**Datos** (PDG 2026, abierto): m_t = 172,60 ± 0,27 GeV, m_h = 125,13 ± 0,11 GeV, α₃ = 0,1180 ± 0,0009.

**Controles.**

| cantidad, con los datos de cada artículo | aquí | publicado |
|---|---:|---:|
| escala donde λ se anula | 10^9,68 GeV | 10^9,8 (1307.3536) |
| mayor m_S posible, masas iguales | 1,3·10¹⁰ GeV | unos 2·10¹⁰ (1407.4081) |
| λ en la masa de Planck | −0,0151 | −0,0143 (1307.3536) |

Con los datos de 2026, λ se anula en 2,5·10¹⁰ GeV. Un error estándar en m_t o en α₃ lo mueve entre 10¹⁰ y 8·10¹⁰.

**m_S permitida:**

| tan β | centro, sin mezcla de stops | un error estándar | y con cualquier mezcla de stops |
|---:|---:|---|---|
| 1 | 9·10¹⁰ | 2·10¹⁰ a 5·10¹¹ | desde 1,6·10⁹ |
| 1,3 | 1,0·10¹⁰ | 3·10⁹ a 4·10¹⁰ | desde 4·10⁸ |
| **1,5** | **1,1·10⁹** | 5·10⁸ a 3·10⁹ | desde 7·10⁷ |
| 1,75 | 1,1·10⁸ | 6·10⁷ a 2·10⁸ | desde 10⁷ |
| 2 | 1,9·10⁷ | 1,2·10⁷ a 3·10⁷ | desde 2·10⁶ |
| 3 | 5·10⁵ | 4·10⁵ a 6·10⁵ | desde 7·10⁴ |
| 10 | 2·10⁴ | 2·10⁴ a 2,5·10⁴ | desde 3·10³ |

La mezcla de stops pesa más que los errores de m_t y α₃: baja m_S unas diez veces.

## 2. Las fuerzas

**Cuenta exacta.** Las seis desigualdades de `triangle` olvidaban que x tiene que ser coherente con M_s. He escrito la condición completa, con las tres fuerzas a la vez, en forma cerrada. Coincide con un programa lineal en 40 casos al azar, y a un lazo reproduce la tabla de `m16`.

**Todos los contenidos (838).** Con margen 0,3 y un lazo. Entre paréntesis, dos lazos en las partículas ligeras. Los intervalos son medianas de los dos extremos.

| luz extra | suelo | contenidos con ventana | intervalo mediano |
|---|---:|---:|---|
| ninguna | 10⁻¹ | 1 (0) de 838 | – |
| ninguna | 10⁻² | 141 (138) | 3,5 a 5,2 |
| ninguna | 10⁻³ | 315 (318) | 3,5 a 5,6 |
| ninguna | 10⁻⁴ | 379 (379) | 3,5 a 8,4 |
| una Q | 10⁻¹ | 35 (8) de 553 | 8,6 a 9,6 |
| **una Q** | **10⁻²** | **471 (377)** | **6,7 a 10,1** (7,3 a 10,3) |
| una Q | 10⁻³ | 544 (528) | 4,8 a 11,0 |
| una Q | 10⁻⁴ | 551 (544) | 3,5 a 11,6 |
| L y e | 10⁻¹ y 10⁻² | 0 de 804 | – |
| L y e | 10⁻³ | 9 (9) | muy ancho |

* **Sin pareja ligera, toda ventana con suelos de 10⁻² o menos incluye los 3 TeV.**
* **Con una Q, la preferencia alta es clara con suelos de 10⁻¹ y 10⁻².** Con suelo 10⁻⁴ ya son 378 de 553 los que también cierran a 3 TeV: la preferencia desaparece.
* La Q ligera solo está justificada por simetría en los quince contenidos de la sección siguiente. En los demás es una hipótesis.

**Los quince con la simetría Z₃.** Las dos últimas columnas ponen las d peligrosas por encima de 3,2·10¹⁵ GeV, por el protón, y el resto con suelo 10⁻².

| contenido | 10⁻², un lazo | 10⁻², dos lazos | 10⁻³, un lazo | protón, un lazo | protón, dos lazos |
|---|---|---|---|---|---|
| M16 = B5D572C08D8E | no cierra | no cierra | 4,2 a 11,0 | 8,3 a 8,9 | no cierra |
| DC325ED092F7 | 4,9 a 11,5 | 5,8 a 11,2 | 3,5 a 12,8 | 4,8 a 11,6 | 5,4 a 11,6 |
| D5399B351EE1 | 7,1 a 9,2 | 8,8 a 9,2 | 4,8 a 9,2 | 6,2 a 9,2 | 7,8 a 9,4 |
| 9099763C47ED | 7,3 a 9,2 | 7,8 a 9,4 | 6,7 a 9,2 | 7,3 a 9,2 | 7,7 a 9,4 |
| 16379E18B17C | 7,8 a 11,5 | 8,3 a 11,3 | 6,8 a 12,8 | 7,7 a 11,6 | 8,2 a 11,4 |
| 6374FA772407 | 7,3 a 9,2 | 7,8 a 9,4 | 6,7 a 9,2 | 7,3 a 9,2 | 7,7 a 9,4 |
| BD376B8C326D | 7,5 a 10,4 | 8,8 a 10,3 | 6,7 a 11,0 | 7,4 a 10,4 | 7,8 a 10,5 |
| 2F95BE78E13E | 7,7 a 11,6 | 8,1 a 11,7 | 6,7 a 12,8 | 7,5 a 11,6 | 8,0 a 11,7 |
| M15 = 3D9BBDB6B447 | 8,6 a 8,9 | no cierra | 4,9 a 10,0 | 7,7 a 9,2 | no cierra |
| 1AC4FB002B50 | 7,3 a 9,2 | 7,7 a 9,4 | 6,7 a 9,2 | 7,3 a 9,2 | 7,7 a 9,4 |
| B33DCE8B5871 | 7,1 a 9,2 | 8,8 a 9,2 | 4,8 a 9,2 | 6,3 a 9,2 | 8,0 a 9,3 |
| M18 = 774B35277CC6 | 7,5 a 10,4 | 8,8 a 10,3 | 6,7 a 11,0 | 7,4 a 10,4 | 7,8 a 10,4 |
| 3992656066ED | no cierra | no cierra | 4,9 a 11,0 | 7,7 a 9,6 | no cierra |
| M17 = A2875013B181 | 7,1 a 10,1 | no cierra | 4,8 a 11,8 | 6,5 a 10,2 | 8,2 a 9,7 |
| F290380298E1 | 7,5 a 9,2 | 8,8 a 9,2 | 6,7 a 9,2 | 7,4 a 9,2 | 7,8 a 9,4 |

* **Donde hay ventana, todas contienen un trozo común:** 8,6 a 8,9 a un lazo (13 contenidos), 8,8 a 9,2 a dos lazos (11). No son quince aciertos: es la misma Q ligera vista quince veces.
* Con suelo 10⁻¹ no cierra ninguno con margen 0,3. Con margen 1 cierran seis.
* Con margen 1 y suelo 10⁻² cierran los quince, y las ventanas se ensanchan entre 1 y 4 décadas.
* **Qué más las mueve, con suelo 10⁻² y un lazo:** separar gauginos y Higgsinos un factor 3 de las demás compañeras, hasta 0,3 décadas; la Q un factor 3, hasta 0,5; un error estándar en α₃, hasta 0,3. Pedir x mayor que 1, 3 o 5 no cambia nada.
* A 3 TeV los quince fallan entre 1,7 y 4,6.

**De dónde sale el techo.** Es la fila k + l de la tabla de `triangle`. En ella d y L cuentan cero y e resta. La única ayuda es la Q ligera, con 2 ln(M_s/m_S), que mengua al subir m_S mientras la exigencia crece. Los seis contenidos son D5399B351EE1, 9099763C47ED, 6374FA772407, 1AC4FB002B50, B33DCE8B5871 y F290380298E1.

## 3. Las dos condiciones juntas, y el protón

**Higgs.** Con suelo 10⁻², todas las ventanas quedan dentro de la del Higgs; con suelos menores, todas la cortan. En los seis contenidos con techo, tan β = 1 exacto solo es posible con mucha mezcla de stops. Sin mezcla hace falta tan β por encima de 1,3 a 1,4.

**Protón, con la Z₃** (los quince). Acoplos de orden uno, con la regla de tamaños corregida.

| vía | qué pide a m_S = 10⁹ GeV | ¿pasa? |
|---|---|---|
| dimensión 5, por los compañeros fermiónicos de las d | la Z₃ la prohíbe en W | sí; lo que genera K es despreciable si las d pesan cerca de M_s |
| dimensión 6, por el escalar de las d | d peligrosas por encima de 2,3·10¹⁵ (νK⁺) y 3,2·10¹⁵ GeV (e⁺π⁰) | **es la condición que manda**; no depende de m_S |
| dimensión 6, contacto en K | 1/M_s² | sí, unos 10⁴⁴ años |
| intercambio de la pareja Q | m_S por encima de 4·10⁷ GeV aun con acoplos uno | sí, 500 veces por debajo del límite en amplitud |
| u d d y Q d L generados por K | cociente con el límite 10⁻⁵, igual a cualquier m_S | sí |

Esos 3,2·10¹⁵ GeV son 6·10⁻³ M_s, así que encajan con el suelo 10⁻² de las demás. Con las dos condiciones siguen abiertos los quince a un lazo y doce a dos lazos. **Es una cuenta de cargas y masas libres, no un vacío.** En los 38 ceros de `m16` fuerzas y protón no se cumplieron nunca a la vez.

**Sin la Z₃.** La dimensión 5 queda abierta, y a 10⁹ GeV exige un producto de acoplos menor que 0,03 aunque las d pesen M_s. Con acoplos de orden uno y sin pareja ligera, solo 10 a 15 de los 838 contenidos conservan ventana, según el tamaño del lazo. **La m_S alta ayuda al protón, pero no sustituye a la simetría.**

**La pareja Q.** Su masa viene de K y es del orden de m_S. A 10⁹ GeV vive menos de 10⁻¹⁴ s incluso usando solo los términos de K. Desaparece el peligro para la formación de los núcleos ligeros que había a 3 TeV. También desaparece la posibilidad de verla en un acelerador.

**Lo que se pierde.**

* **Materia oscura.** La compañera más ligera se desintegra en unos 10⁻⁹ s: no queda candidato entre ellas. En los contenidos con paridad exacta sería estable, y a esa masa sobraría salvo que el universo se calentara poco. El axión sigue siendo posible, sin garantía.
* **La razón de la escala débil.** Un Higgs ligero con m_S = 10⁹ GeV pide una cancelación de una parte en 10¹⁴. Es un coste teórico, no una exclusión experimental.
* **Señales directas** de las compañeras.

**Un aviso sobre las masas.** Con tan β ≈ 1,45, los datos piden en M_s una Yukawa del top de 0,56, o sea 0,54 g_st. El cúbico de cuerda da hasta 0,89 g_st, así que cabe con una mezcla de Higgs. Pero la Yukawa del b tiene que ser 50 veces menor que la del top. En M15 la elección de menor grado da una de orden uno, que pedía tan β grande (R8684). **Con m_S alta esa elección no vale.** Es una condición nueva para buscar vacíos.

## 4. ¿De dónde saldría m_S?

Supongo que m_S es la masa del gravitino que da un condensado oculto (R7260 a R7268), con todo lo oculto pesado. P es el producto de masas ocultas en unidades de M_s, como mucho 1. Un valor de m_S es posible si m_S = P · m₃/₂(x), con la x que piden las fuerzas en ese mismo punto.

| contenido | mayor grupo oculto de nivel 1 | m_S = m₃/₂ con P = 1 | con P de dos vevs (0,2²) |
|---|---|---|---|
| DC325ED092F7 | SU(3) | 8,5 a 9,6 | 7,8 a 8,9 |
| D5399B351EE1 | SU(3) | 8,5 a 8,6 | 7,8 a 7,9 |
| 16379E18B17C | SU(3) | 8,5 a 9,0 | 7,8 a 8,1 |
| 2F95BE78E13E | SU(3) | 8,5 a 9,2 | 7,8 a 8,3 |
| 1AC4FB002B50 | SU(3) | 8,5 a 8,9 | 7,8 a 8,2 |
| M15 | SU(3) | no cruza: falta un factor de 2 a 3 | – |
| M16, 3992656066ED | SU(3) | sin ventana con suelo 10⁻² | – |
| M17 | SU(4) | demasiado grande | 9,2 a 9,6 |
| 9099763C47ED, 6374FA772407, BD376B8C326D, B33DCE8B5871, M18, F290380298E1 | SU(2) | **nunca**: faltan de 4 a 12 potencias de 5 | – |

(Suelo 10⁻², un lazo, con una constante W₀ puesta a mano.)

* **SU(3) sin materia ligera da el tamaño correcto; SU(2) no lo da nunca.** De los 690 contenidos con el grupo guardado, 231 tienen SU(3) como mayor grupo oculto, 35 tienen SU(4) o SU(5), 319 solo SU(2) y 105 ninguno.
* **Las masas ocultas lo estropean.** Los órdenes mínimos guardados son K = 4 con paridad para 1AC4FB002B50 (baja a 7,3–7,5) y 7,3 para 2F95BE78E13E (sin solución). Los demás no están calculados.
* **Que se crucen no sorprende.** El condensado cambia un factor 8 cuando x cambia en 1, así que cruza la recta de las fuerzas en algún punto. Lo que informa es que sea hacia 10⁹ y no hacia 10⁵.
* **La huida.** Un condensado solo empuja el acoplo hacia cero. Hace falta W₀, que no está calculada en ninguno. Sin ella, el valor instantáneo es unas 50 veces menor, y el cruce baja a 7,7–8,8 donde existe.
* **La Z₃ y el grupo oculto.** Con la Z₃ exacta casi ningún contenido estudiado conserva una fuerza oculta (R7261). En M15 las cargas lo permiten; en la mayoría de los demás falta mirarlo.

## 5. Cuenta de números y predicción

| elegido | medido que se usa |
|---|---|
| m_S, x, tan β, y al menos dos sumas de masas pesadas (más la mezcla de stops) | tres fuerzas y m_h |
| la Yukawa del top en la cuerda | m_t |

Entran al menos seis y salen cinco: **no hay predicción numérica.** Dejando todo lo pesado en M_s entran dos y salen tres fuerzas, y falla en 2,3.

**¿Qué medida futura lo refutaría?**

* **m_t y α₃: en la práctica, no.** Haría falta m_t por encima de 174,3 GeV para cerrar el Higgs con m_S ≥ 10⁹, o de 175,7 con m_S ≥ 10⁸. Está a más de seis errores estándar del valor de hoy. Un top más ligero solo cambia tan β.
* **p → e⁺π⁰ y p → νK⁺: tampoco solas.** Un hallazgo daría la masa de las d dividida por sus acoplos, no m_S. Si no aparece, sube el suelo de las d.
* **Compañeras por debajo de 10⁴ GeV:** serían incompatibles con los quince contenidos si las parejas pesadas quedan por encima de 10⁻² M_s, con margen 0,3. Es la única afirmación comprobable, y es condicional.

## 6. Qué había ya y qué añaden los contenidos

* **Ibáñez, Marchesano, Regalado y Valenzuela** ([1206.2655](https://arxiv.org/abs/1206.2655)): en modelos de cuerda (teoría F, SU(5)), la unión de las fuerzas fija m_S ≈ 5·10¹⁰ GeV, y λ se anula hacia 10¹¹. **La coincidencia ya estaba publicada.** Continúa en [1301.5167](https://arxiv.org/abs/1301.5167).
* **Hall y Nomura** ([1312.6695](https://arxiv.org/abs/1312.6695)): m_S ~ 10^(10±1) GeV por el Higgs con tan β cerca de 1. Un octeto y un triplete débil a esa masa unen las fuerzas y alivian el protón.
* **Giudice y Strumia** ([1108.6077](https://arxiv.org/abs/1108.6077)) y **Bagnaschi y otros** ([1407.4081](https://arxiv.org/abs/1407.4081)): la ventana de m_S contra tan β.
* **En este repositorio:** la misma década para S5c ([high-scale-susy.md](high-scale-susy.md)) y los 10⁷ a 10⁹ GeV de R8633 y R8645.
* **Lo que añaden estos contenidos:** el motivo de que haya materia extra a m_S es una simetría que protege a la vez el Higgs y el protón, y esa materia es una Q. De ahí salen el techo y el paso de 10⁴ a 10⁹ GeV. No afirmo que nadie lo haya escrito antes.

## 7. Límites

* Parejas pesadas a un lazo siempre. Pasar a dos lazos lo ligero mueve los extremos hasta 1,7 décadas y cierra dos contenidos con suelo 10⁻².
* Umbrales de cuerda sin calcular en estos quince. El margen 0,3 es una declaración, no un resultado.
* Una sola m_S, salvo la prueba con factores de 3.
* Masas pesadas libres. Ningún vacío las da todavía.
* Vidas del protón: elemento de matriz de 0,1 GeV², sin evolución. Un factor de pocas unidades en la masa de la d. En dimensión 5 el tamaño del lazo lleva un factor 10 de duda, y por eso doy dos valores.
* La diferencia entre la masa polo del top y la que miden los aceleradores no está en la banda.
* m_S = m₃/₂ es una hipótesis. Un autor, sin revisar.

## 8. Siguiente paso exacto

1. **Medir P en un contenido con SU(3) oculta y Z₃.** DC325ED092F7 y D5399B351EE1 tienen margen de vevs positivo y ventana. Pedir por enteros: Z₃ exacta, SU(3) sin romper, y el menor número de vevs que da masa a su materia oculta. Si P necesita más de dos vevs, m_S cae por debajo de 10⁸.
2. **Añadir a toda búsqueda de vacíos con m_S alta** que la Yukawa del b sea unas 50 veces menor que la del top.
3. **Umbrales de cuerda** de D5399B351EE1: deciden si el techo es 10⁹ o 10¹⁰.

## Títulos propuestos para el registro

* R8740 (numerical, two loops): *Superpartner scale against tan beta from the 2026 Higgs and top masses: 2e3 to 5e11 GeV for tan beta from 50 to 1; published instability scale and high-scale window reproduced*
* R8741 (symbolic, one loop): *Closed form of the least miss of the three forces for free pair masses above a floor, common coupling included; checked against linear programmes*
* R8742 (numerical): *A Q pair at the superpartner scale moves the scale preferred by the forces from the TeV to 1e8-1e10 GeV, whatever the content; an L and e pair closes no content with floors at 1e-2 or above*
* R8743 (symbolic one loop, numerical two loops): *With one light Q pair and only d, L and e pairs besides, the forces need m_S below 6e8 GeV (one loop) or 1e9 GeV (two loops) for any masses of those pairs*
* R8744 (numerical): *Windows of m_S for 838 contents against four floors, two allowances and one or two loops; the lower end depends strongly on the floor*
* R8745 (numerical): *Thirteen of the fifteen contents with the order 3 symmetry close at one loop with a floor of 1e-2, eleven at two loops, all with a common stretch near 1e9 GeV*
* R8746 (numerical): *With a floor of 1e-2 all those windows lie inside the Higgs window, which gives tan beta 1.2 to 1.6 near 1e9 GeV but does not select the scale*
* R8747 (heuristic): *With order-one couplings the dangerous d pairs must weigh 3.2e15 GeV; forces, Higgs and proton then leave fifteen contents open at one loop and twelve at two, before any vacuum*
* R8748 (heuristic): *Without the order 3 symmetry dimension five needs a product of couplings below about 0.03 at 1e9 GeV even with the d pairs at the string scale*
* R8749 (heuristic): *At 1e9 GeV the extra Q pair decays in less than 1e-14 s through K alone and its exchange is safe for the proton with order-one couplings above 4e7 GeV*
* R8750 (heuristic): *A hidden SU(3) of level 1 with heavy matter gives m_3/2 equal to m_S at 1e8.5-1e9.6 GeV on the line of the forces; hidden SU(2) never does; the dilaton runs away without a constant*
* R8751 (numerical): *Near m_S = 1e9 GeV the measured masses need y_t of 0.54 g_st and y_b about fifty times smaller at the string scale*
* R8752 (literature): *The coincidence of unification and Higgs mass at an intermediate superpartner scale was published in 2012-2013 with other matter*
* R8753 a R8759: libres.

## Archivos

Prueba dirigida, desde `agents/opus-5.5-high/scripts` con `PYTHONPATH=../../../src:.`: `python high_scale_test.py`. Pasa: controles publicados, fórmula contra programa lineal, techo, tabla de `m16`. No cubre las vidas del protón ni el condensado.

* [high_scale_higgs.py](../scripts/high_scale_higgs.py): Higgs. [high_scale_forces.py](../scripts/high_scale_forces.py): fuerzas, dos minutos. [high_scale_joint.py](../scripts/high_scale_joint.py): techo, cruce, protón, condensado, Yukawas. [high_scale_test.py](../scripts/high_scale_test.py).
* Datos: [high_scale_higgs.json](../data/high_scale_higgs.json), [high_scale_forces.json](../data/high_scale_forces.json) (con los 838 contenidos en resumen, los quince y los que tienen nombre), [high_scale_joint.json](../data/high_scale_joint.json).

Referencias: he abierto el código fuente de los cuatro artículos con fórmulas o números usados (1407.4081, 1307.3536, 1206.2655, 1312.6695), el resumen de 1301.5167 y, del PDG 2026, las tablas de quarks, protón (νK⁺ > 5,9·10³³ años) y constantes, y el repaso electrodébil. 1108.6077 se cita por 1407.4081 y por `high-scale-susy`. El límite de e⁺π⁰ es el que abrió `m15-physics`.

## Línea del mapa

Escala de las supercompañeras: **relación condicional**. La Z₃ deja una pareja Q ligera, y eso lleva las fuerzas hacia 10⁹ GeV; el Higgs lo admite con tan β entre 1,2 y 1,6. Compatible, no predicho.
