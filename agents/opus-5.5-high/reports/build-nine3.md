**Qué se ha construido:** la razón, a mano, de que una línea de Wilson deje tres familias en la cuerda de `build-e6cube`, y la lista completa por tipos de lo que pasa cuando esa misma línea rompe la E6 visible.
**Qué elección cambia:** la clase no sirve de madre para la cuerda de trabajo a nivel uno. Las tres familias aguantan. Lo que falla es otra cosa: o las cargas son enteras y queda una SU(5) sin romper, o las fuerzas se separan y aparecen cargas sueltas.
**Qué es nuevo y qué es comprobación:** nuevo aquí, la ley exacta 9, 3 o 0 con sus 189 excepciones contadas a mano. Conocido: que las familias son los puntos fijos que la línea no distingue, que esta clase de giro da tres (Beye, Kobayashi y Kuwakino, 1311.4687) y el choque entre cargas enteras y nivel uno (Schellekens, ya en R2100).

# build-nine3: por qué salen tres familias, y hasta dónde llegan

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. Tercera pasada de [build-e6cube](build-e6cube.md). IDs R17400 a R17409, solo propuestas. Un autor, sin lector, nivel árbol. Programa: [build_nine3.py](../scripts/build_nine3.py) (un minuto en total, en dos partes). Salida: [build_nine3.txt](../data/build_nine3.txt).

## 1. La página corta

**Paso 1. Nueve sitios.** La cuerda tiene tres dónuts. Dos giran en los dos lados y cada uno tiene tres puntos quietos: 3 × 3 = 9. El tercero gira solo a la derecha y no añade ninguno. *En el orbifold de los libros los tres giran igual y son 27; aquí ya se ha perdido un factor tres.*

**Paso 2. Qué pide una familia.** En un sitio nace una familia si la carga oculta de ese sitio es la más corta posible: una sola raíz partida por tres. Con el desplazamiento elegido, los nueve sitios la tienen. Nueve familias.

**Paso 3. La línea cambia la carga de sitio en sitio.** Una línea en el primer dónut deja igual los sitios de un tercio y cambia los otros dos tercios. La condición de consistencia obliga a que el cambio sea perpendicular a la raíz. Entonces:

- Si el cambio toca de verdad la otra E6, la carga de los otros sitios ya no es una sola raíz: es una raíz *más algo*. Demasiado larga. Ahí no nace nada.
- Quedan los sitios de un tercio: 9/3 = **3**.

**Paso 4. Las excepciones, contadas a mano.** Solo escapan las líneas cuyo cambio no se nota en la longitud. Son 3 × 3 × 21 = **189**. En un tercio de ellas, 63, quedan nueve. En las otras 126, tres de una mano y tres de la opuesta. Son los números del ordenador, exactos.

*El tres es el número de puntos quietos del dónut que la línea no toca. Nunca salen seis ni cuatro.*

**Paso 5. Qué parte es consecuencia y qué parte elección.** Hay que decirlo entero. El 99,7 % es *una vez elegido* un desplazamiento que da familias. De los desplazamientos consistentes que dejan entera la E6, solo el 0,5 % da nueve; los demás dan cero. **La operación fija cuántas familias hay si las hay. No fija que las haya.**

**Paso 6. Bajar hasta nuestras fuerzas.** La línea puede romper también la E6 visible. Las tres familias siguen, enteras, porque nacen donde la línea no actúa. Pero:

| Queda de la E6 visible | cargas | ¿se llega a SU(3) × SU(2) × U(1) encendiendo campos? |
|---|---|---|
| E6, SO(10) | enteras | no: acaba en SU(5) o más |
| SU(5) × SU(2), SU(6) | enteras en unas lecturas | no: acaba en SU(5) o más |
| SU(3)³, siempre; las otras a veces | **sueltas** (fracciones) | no: ningún campo baja el rango |

No es mala suerte. Con una sola copia y la hipercarga de siempre, que todas las cargas sean enteras obliga a que exista la SU(5) entera. Es un resultado conocido.

**Paso 7. El top.** No sale con tres campos: las tres familias llevan la misma carga oculta y tres veces lo mismo no es neutro. Hay un campo con justo la carga que falta, pero el giro de los planos prohíbe usarlo solo. Pide al menos dos campos encendidos. *La regla del top único no se cumple aquí: falta la segunda etiqueta.*

## 2. Impuesto y deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supersimetría entera, nivel árbol, red E6³ y giros | impuesto | – |
| Desplazamiento V con nueve familias | **elegido** (0,5 % de los consistentes) | – |
| Ley 9, 3 o 0 y las 189 excepciones | deducido | *symbolic*, a mano y por código |
| Tabla de roturas | deducido | *numerical*: 282 tipos de línea, anomalías comprobadas en todos |
| «No baja a nuestras fuerzas» | deducido | *numerical*: ni siquiera la parte conmutante de D = 0 lo permite |
| Top con dos campos o más | deducido | *symbolic*, a mano; un campo por cargas, prohibido por el giro |

## 3. La ley, con sus números

**3.1. El espacio.** Los vectores de E6 módulo 3 E6* son un espacio de 243 elementos (dimensión 5 sobre los enteros módulo 3) con longitud q = x²/2 módulo 3.

| q | elementos | vector más corto |
|---|---|---|
| 0 | 1 + 80 | nulo, o x² = 6 |
| 1 | 72 | x² = 2: **exactamente las 72 raíces** |
| 2 | 90 | x² = 4 |

**3.2. Un sitio.** Carga oculta (x₂, x₃)/3. Igualdad de niveles: q(x₂) + q(x₃) = 1. Un 27 sin masa pide que el resto tenga cuadrado 2/9, es decir (raíz, 0) o (0, raíz). La clase de los representantes decide si es 27, su opuesto o ninguno.

**3.3. La línea.** Sitios n = 0, 1, 2 con cargas (r + n y, n z). Los niveles piden r·y = 0 y q(y) + q(z) = 0, módulo 3.

1. Si z ≠ 0, los sitios n = 1, 2 necesitarían r + n y = 0. Entonces r·y ≠ 0. Contradicción. Solo queda n = 0: tres familias.
2. Si z = 0, hace falta q(y) = 0 con y perpendicular a r. Hay 21 vectores así. Con los tres representantes de y y los tres de z, 189. En los tres sitios nace algo: el mismo 27 (63 casos) o uno de cada clase (126 casos: 27, su opuesto y nada).

**3.4. ¿Es un índice?** En el caso 1 el número es limpio, no solo neto. No es un invariante topológico de la clase de cuerdas: depende de V. Es una cuenta de sitios.

**3.5. ¿Lo reciben las dos E6?** La tercera E6 solo queda entera si z = 0. Por tanto nunca hay tres limpias en dos E6 enteras a la vez.

**3.6. Desplazamientos.** Con la primera E6 entera hay 19 764 clases de V consistentes; 144 dan (raíz, 0) o (0, raíz), y dos tercios de sus representantes dan familias: 0,49 %.

## 4. La línea rompe la E6 visible

W = (t, y, z)/3, todas las clases de t salvo las que llevan la orientación opuesta. Agrupadas por contenido salen 282 tipos. Para cada una busco nuestras fuerzas con la hipercarga de E6 y miro qué campos neutros pueden encenderse a la vez con D = 0.

| Queda | lecturas con cargas enteras (familias netas) | lecturas con cargas sueltas |
|---|---|---|
| E6 | 84: tres, nueve o cero | 0 |
| SO(10) | 54: tres (36), seis (9), cero (9) | 54, todas con tres |
| SU(5) × SU(2) | 54: tres (36), seis (9), cero (9) | 162, todas con tres |
| SU(6) | 39, todas con tres | 39, todas con tres |
| SU(3)³ | **0** | 40, todas con tres |
| SO(8) | no contiene nuestras fuerzas | – |

- *Dónde acaban al encender campos:* con cargas enteras y tres familias, en SU(5) o más. Con cargas sueltas, sin cambio.
- Las lecturas son tipos, no frecuencias.
- k_Y/k₂ = 5/3 en todas.
- *La razón:* el vector que mide carga eléctrica más color tiene cuadrado (5/3 + 1 + 4/3)/2 = 2. Si todas las cargas son enteras está en la red de las fuerzas, y ahí un vector de cuadrado 2 es un bosón de fuerza: el que completa SU(5). Es R2100 con k = 1.

**Segunda línea, en el otro dónut.** Es el que da las tres familias. Un ejemplo con SU(3)³: un punto conserva una familia entera; los otros dos dan 75 y 69 multipletes, *todos* de carga suelta. Para no gastar las familias, la E6 hay que romperla en el primer dónut.

## 5. El top

- Tres 27 llevan la misma carga oculta r/3. Suma: r, no cero.
- El campo sin girar de carga −r existe siempre: r·y = 0 lo conserva. Cancela la carga.
- La regla de los planos: tres campos girados ya gastan una unidad en cada plano. Uno sin girar pone dos en el suyo, y hace falta uno módulo tres. Prohibido.
- Si otro término lo permite, las familias son los tres puntos de un dónut. Con el Higgs y los campos encendidos en un solo punto, la forma es (1, ε, ε): una pesada y dos ligeras *iguales*, con ε pequeño si el dónut es grande. *Heuristic.* Es la jerarquía conocida por distancia, no la regla del top único.

## 6. Los filtros de M64

| Filtro | Resultado |
|---|---|
| Fuerza oculta entera sin materia nuestra | **pasa** con la E6 entera: ningún campo lleva las dos cargas |
| ¿Basta para sujetar algo? | no: en los siete tipos limpios todas tienen b entre −9 y −36, se debilitan. *Corrijo la lectura del encargo: b negativo es mala señal* |
| Pareja Q ligera cerca de 10¹² GeV | en los tres 27 limpios no hay ningún Q opuesto |
| Paridad para el protón | **existe** con los campos permitidos encendidos, mientras la E6 está entera |

## 7. Tres copias permutadas solo fijan proporciones

Sean S₁, S₂, S₃ los volúmenes de tres copias y una operación de orden tres que los lleva en círculo.

1. *Solo permutar.* Quedan iguales: S₁ = S₂ = S₃. La suma S₁ + S₂ + S₃ no cambia bajo la operación, así que sigue libre. Fija 1 : 1 : 1 y nada más.
2. *Permutar y mover cada una con la dualidad.* Entonces S₂ = γS₁ y S₃ = γ²S₁, con γ³ = 1. S₁ sigue libre.
3. *Que las tres compartan el mismo S.* Entonces S = γS, y sale el punto fijo √3/2 de la primera pasada: demasiado intenso.

No hay un cuarto caso para una permutación con esa dualidad. **Vía cerrada.** *Symbolic.*

## 8. Veredicto

**No es madre para la cuerda de trabajo a nivel uno.** Primer fallo: cargas enteras y fuerzas separadas no caben a la vez con una sola copia de E6. Segundo: no hay top a primer orden.

**Lo que queda.** Una regla barata para contar familias antes de calcular: *familias = puntos quietos de los dónuts que ninguna línea distingue, siempre que la carga oculta sea una sola raíz*.

**Siguiente paso exacto.** El fallo desaparece con dos copias de nuestras fuerzas, que es lo que ya hace M64. La pregunta es si la ley de los sitios se mantiene allí: tomar la red de `build-onetop`, poner una línea que toque solo la parte oculta y ver si las tres familias dejan de ser una elección. Es una cuenta de sitios, no una búsqueda.

## 9. Límites

- Un autor; dos partes del mismo programa. La ley está hecha a mano y coincide con el código en las 59 049 líneas.
- Las 282 clases son tipos por contenido; comprobar un representante por tipo supone que el contenido lo define.
- D = 0 solo para cargas conmutantes, sin condiciones F. Basta para el «no», no para un «sí».
- La segunda línea se ha mirado en un ejemplo. El argumento de Schellekens cubre el resto a nivel uno con 5/3.
- Otras hipercargas no se han mirado.

## 10. Registros propuestos (en inglés)

- R17400 *With one Wilson line a whole E6 gets 9, 3 or 0 net families: 3 for every line felt by the other E6* (symbolic)
- R17401 *The exceptions are 3 x 3 x 21 = 189, of which 63 keep nine and 126 give three and three mirrors* (symbolic)
- R17402 *The three are the fixed points of the torus the line does not touch; only 0.5 per cent of the shifts give families at all* (symbolic)
- R17403 *Never three clean families in two whole E6 at once* (symbolic)
- R17404 *When the line also breaks the visible E6 the three whole families stay* (numerical, 282 kinds)
- R17405 *In this class whole charges leave at least SU(5), and SU(3)^3 always has loose charges* (numerical; literature for the reason)
- R17406 *A second line in the family torus keeps one whole family and gives loose charges at the other two points* (numerical, one example)
- R17407 *27^3 has no neutral term and the plane rule forbids adding one field: the up masses need at least two* (symbolic)
- R17408 *With the E6 whole no field carries both our charges and hidden ones, but every hidden b is negative* (numerical, seven kinds)
- R17409 *An order-three permutation of three copies fixes S1 : S2 : S3 and leaves one common size free* (symbolic)

R17410 a R17416 quedan libres.

## 11. Referencias abiertas

- F. Beye, T. Kobayashi, S. Kuwakino, 1311.4687 (resumen, páginas 5 a 8, 15 y 16): tres familias por la degeneración D = 3 de la red derecha E6.
- J. Giedt, hep-th/0108244 (resumen): los 175 modelos ℤ₃ con materia de más e hipercargas raras genéricas.
- hep-ph/0110381 (resumen): tres familias de todo, también de Higgses, en ℤ₃.
- A. N. Schellekens, Phys. Lett. B 237: citado a través de `notes/a8-charge-quantisation.md` y R2100, no abierto hoy.
