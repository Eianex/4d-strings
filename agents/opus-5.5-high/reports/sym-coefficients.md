# Coeficientes que respetan todo el grupo oculto: qué masas y qué rangos sobreviven

Tarea `sym-coefficients`, `opus-5.5-high` (Opus 5.6), 26 de diciembre de 2026. IDs propuestos R8080 a R8089 (solo propuestas). Sin PR.
Un autor. Código: `scripts/sym_invariants.py`, `sym_coefficients.py`, `sym_wide.py`; prueba dirigida `scripts/sym_invariants_test.py` (PASA). Datos: `data/sym_coefficients.json.gz`.
Nombres: M1 = 551D40AD725A, M2 = 0D0A9B9832EE, M3 = B565D9970A05, M4 = C14C91A0588D, M5 = E62FC0CF2572, M7 = 0EF54B38C4FD, M11 = 5FFD60EB0115, M12 = 681DC3917E31.

## Resultado

**1. M3 cae como «vacío con todos los pares con masa».** En su vacío de grado 10, con coeficientes que respetan el grupo oculto, tienen masa **exactamente cero** hasta grado 10: tres pares d, el octeto, el triplete débil W3, μ y otro par H-L. La matriz de los quarks up pierde un rango (de 3 a 2). Las masas publicadas (10⁶ a 10¹⁰ GeV) venían de sortear cada componente por separado, algo que la simetría no permite. No depende de los coeficientes: **se anula cada invariante por separado**. Vale en los 21 puntos guardados de grado 10 (los dos códigos) y, en parte, en los dos de grado 8.

**2. M1 aguanta en los rangos.** En sus cinco puntos ningún par gana ni pierde la masa y ninguna Yukawa cambia de rango. Se mueven valores: μ por un factor 0,6 a 2,4 a grado 7, y más a grado 8. **La cuenta de B2 baja de 12 a 11 de 13**: cae la comprobación de los neutrinos.

**3. M4 aguanta en los rangos**, con los pares sin masa que ya tenía. **M2 aguanta** en su vacío certificado: sus programas ya sorteaban un número por invariante.

**4. M5, M7, M11 y M12 ya usaban un número por invariante,** pero los programas de las búsquedas amplias llevan otro defecto, más leve: un signo mal puesto cuando los dos dobletes débiles de un término son componentes de un mismo multiplete. Pierden términos permitidos. En M7 eso deja sin masa, por error, un par H-L en 2 de los 33 puntos leídos; no en los dos mejores.

**5. F = 0 no se toca.** La W guardada de M1, M3 y M4 ya cumple la simetría con error 10⁻³¹; no hizo falta mover ningún punto.

## 1. La rutina (tarea 1)

El grupo oculto que queda en el punto de orbifold relaciona las componentes de cada multiplete. Un término permitido no es un monomio con las cargas correctas, sino una combinación de monomios invariante. La rutina junta los monomios que el grupo mezcla («familia»), halla las combinaciones que todas las raíces anulan y asigna **un número por combinación independiente**. Los coeficientes calculados y los ceros conocidos entran como ecuaciones; solo se sortea lo que dejan libre.

| prueba | resultado |
|---|---|
| Número de invariantes contra la fórmula de caracteres de Weyl, 7121 productos de hasta 4 multipletes (M1 486, M3 4828, M4 1807) | 0 diferencias |
| Casos conocidos de SU(2) y SU(3), con signos de intercambio | todos bien |
| Los coeficientes exactos de grado 3 y 4 son combinación de los invariantes hallados | error 5·10⁻⁹ en M1, M3 y M4 (el redondeo de los datos) |

Filas de tabla → incógnitas a grado 7: M1 4100 → 1880, M3 6329 → 652, M4 1804 → 495. *Exacto en las cuentas; numérico en los coeficientes.*

**Fallo encontrado en M3.** En 5 familias N N de grado 6 los valores calculados que hay guardados no son compatibles con ningún invariante (desajuste hasta 7,5). Faltan en la tabla 54 monomios que las reglas permiten, y los valores guardados tienen un error propio de 0,3 %. Solo afecta al sector neutro. No está resuelto.

## 2. Rangos (tarea 2)

«Antes» es un número por componente; «después», uno por invariante. Seis sorteos por punto de M1 a grado 7, cuatro a grado 8, tres en M4. Rango = número de valores singulares por encima del redondeo de 50 cifras (los coeficientes invariantes son exactos a 10⁻³¹).

| punto | antes | después | ¿cambia el rango? |
|---|---|---|---|
| M1 principal, A2, 28, B2 (grado 7) | todos los pares con masa; up y down rango 3; leptones 2 | igual | **no** |
| M1, grado 8 | todos; leptones rango 3 | igual; tercera Yukawa de leptones 2·10⁻¹⁸ | **no** |
| M4, grado 10 | sin masa: 1 par d, pares e en tres bloques, 1 par L; Yukawas 3, 3, 3 | igual | **no** |
| **M3, grado 10** | todos los pares con masa; Yukawas 3, 3, 3 | **sin masa: 3 pares d, octeto, W3, 2 pares H-L (uno es μ); up rango 2** | **sí** |
| M2, vacío certificado | up 2, down 1, leptones 1; sin masa 1 par d, 1 par e, 1 par u | mismo método, no hace falta rehacer | no |
| M7, dos mejores puntos (carácter 16) | H-L rango 1 de 2, μ = 0 | igual con el signo corregido | no |
| M5, caracteres usados (tipo B + L − 2Y) | — | no hay pareja de dobletes con el signo malo | no |

Valores que se mueven (GeV salvo indicación):

| cantidad | antes | después |
|---|---|---|
| M1 principal, μ | 3,3 a 5,2·10¹⁰ | 3,1·10¹⁰ a 1,2·10¹¹ |
| M1 B2, μ | 2,2 a 3,5·10¹⁰ | 2,1 a 8,3·10¹⁰ |
| M1 A2, μ | 2,2 a 3,5·10¹² | 2,1 a 8,2·10¹² |
| M1 grado 8, μ | 290 a 390 | 12 a 200 |
| M1 principal, Yukawa down menor | 4,5·10⁻¹² a 6,9·10⁻¹¹ | 2,7·10⁻¹¹ a 5,6·10⁻¹⁰ |
| M4, μ | ~10⁻¹⁰ | 2·10⁻¹¹ a 6·10⁻¹⁰ |
| M4, un par e | 1,1 a 2,6·10⁷ | 1,8 a 2,9·10⁶ |
| M3, tres pares d | 3,5·10⁶ a 2,5·10⁸ | 0 |
| M3, octeto y W3 | 1,5 a 3,6·10¹⁰ | 0 |
| M3, μ y el otro par H-L | 3,6 a 8,8·10³; 5·10⁵ a 10⁶ | 0; 0 |
| M3, Yukawa up menor | 7,5·10⁻¹⁵ | 0 |

### Por qué se anulan las masas de M3

Cinco dobletes pares del mismo SU(2) oculto están encendidos y **cuatro son exactamente paralelos**. Una sola rotación (del grupo complejificado) apaga a la vez nueve vevs, de 66 a 57. Un invariante holomorfo vale lo mismo antes y después de rotar. Tras la rotación basta mirar las cargas: no queda ningún término para el octeto ni para W3, y los rangos genéricos son 3 de 6 (d), 3 de 5 (L) y 2 de 3 (e; el tercero lo absorbe un vector). El sorteo por componentes rompía justo esa cancelación.

* **23 puntos guardados, todos los que hay.** Los 21 de grado 10 (cinco sorteos, dos leyes, los descensos y las tres variantes del segundo código) dan exactamente esos rangos. El punto de grado 8 de la semilla 1 da d 5 de 6, L 4 de 5, sin octeto ni W3. **El de la semilla 2 es el único que da masa al octeto y a W3**; deja d en 4 de 6 y L en 4 de 5 (el par H-L que falta puede ser el propio Higgs, que tiene que ser ligero; los dos pares d, no).
* **Moverse cerca no lo arregla.** Las direcciones de masa nula de W en el vacío son 44 y ninguna desalinea los cuatro dobletes (≤ 3·10⁻¹⁹). Es una prueba a primer orden y alrededor de un punto; no excluye otra rama.
* **Desde qué grado podrían aparecer.** Cota inferior por programación entera, sobre el soporte rotado: octeto y W3, grado total 15; entradas d que faltan, 12 a 23; entradas H-L, 13 a 20. Que las cargas lo permitan no prueba que el término exista.

*Los ceros: argumento algebraico con coeficientes genéricos, más comprobación numérica con 50 cifras. La alineación: numérica, en puntos certificados.*

## 3. F = 0 con W simétrica (tarea 3)

| punto | términos de W | incógnitas | distancia de la W guardada a la simetría | mayor F |
|---|---|---|---|---|
| M1 principal, A2, 28, B2 | 197 | 138 | 10⁻³¹ | 5·10⁻³³ (principal) |
| M1 grado 8 | 466 | 306 | 1·10⁻³¹ | 9·10⁻³⁴ |
| M3 grado 10 | 27 115 | 1407 | 1·10⁻³¹ | 8·10⁻³⁰ |
| M4 grado 10 | 1668 | 456 | 1·10⁻³¹ | 8·10⁻³³ |

La W guardada ya es simétrica, así que los certificados valen sin cambios y no hizo falta ningún Newton. El defecto estaba solo en las tablas de masas y Yukawas. *Numérico.*

## 4. Las trece comprobaciones (tarea 4)

Ocho evaluaciones: cuatro rellenos en B2 y cuatro en A2, cada uno antes y después, con las masas tal como salen.

| punto y relleno | antes | después | falla después |
|---|---|---|---|
| B2, su relleno propio | 12 (reproduce lo publicado) | **11** | neutrinos |
| B2, A:100 / B:100 / B:101 | 9 / 10 / 9 | 9 / 10 / 10 | up/top y neutrinos siempre |
| A2, A:100 / A:101 / B:100 / B:101 | 7 / 8 / 7 / 8 | 7 / 8 / 7 / 8 | μ, up/top, neutrinos y la 7 siempre; la 12 en dos |

* **B2, relleno propio:** 7 neutrinos estériles sin masa y un neutrino de Dirac de 6,8 eV (antes 0,47). Fuerzas 0,395 → 0,365; μ 3,2 → 4,4·10¹⁰; charm/top 4,0 → 2,4·10⁻⁴; los demás siguen dentro.
* **Elegido contra reproducido en B2:** elegidos 3 números (acoplo, m_S y ajuste electrodébil) y 20 posiciones reales ajustadas; reproducidos sin ajustar, solo las dos primeras comprobaciones. Sigue sin ser una reproducción.
* **Depende de los coeficientes:** up/top, charm/top, neutrinos, y si las fuerzas quedan bajo 0,5. **No depende:** la masa del par Q, octeto = W3, el acoplo cúbico del top (0,891) y el electrón sin masa a grado 7.
* **M3 no se rellenó:** las comprobaciones de pares y fuerzas con masas generadas fallan por ceros exactos. Habría que elegir a mano 3 pares d, octeto, W3, μ y un par L. **No he recalculado su cuenta**; las 4 a 7 de 12 publicadas ya no valen.

*Numérico.*

## 5. Los programas de búsqueda amplia: el signo de dos dobletes

Dos dobletes débiles sin color se contraen con signo menos. Si ambos son componentes de **un mismo** multiplete oculto, su parte oculta tiene que ser impar al intercambiarlos; los programas la toman par. Quitan términos permitidos y podrían admitir alguno prohibido.

| modelo | afectado | efecto comprobado |
|---|---|---|
| M7 | par 36.1–36.0 (H, L) en los 84 caracteres | 33 puntos leídos: en 2 el par tiene masa y el programa decía cero; en los dos mejores, nada. En tres caracteres la lectura se cortó en un punto guardado sin posición y no seguí |
| M12, clase de 73 campos pares | H-L 21.1–21.0 y 65.1–65.0; leptones con H_d 63.0 o 63.2 | faltan 4 términos a 4 vevs y 18 a 5; el rango de leptones a 4 vevs pasa de 3 a 4 |
| M11, clase de 24 paridades | cinco parejas H-L | ningún término permitido hasta 4 vevs: sin efecto; leptones hasta 3, igual |
| M2 | 16 de 64 caracteres (leptones) | ninguno es el 41, que es el usado |
| M5 | 96 de 212 caracteres (leptones, paridad de materia) | los usados no están; los demás, sin rehacer |

No he corregido los programas compartidos.

## 6. Afirmaciones del registro

**Corregir (propuesta; el registro no lo toco):**

| ID | qué cambia |
|---|---|
| R7252, R7514, R7563 | «todos los pares con masa» en M3: falso para los dos puntos de la clase 18 y su continuación a grado 10. R7252 es de otro paseo que no he rehecho: queda **sin apoyo**, no refutada |
| R7566 | «rango 3 desde seis vevs»: puede valer con vevs genéricos; en el vacío de grado 10 el rango es 2 |
| R7594 a R7598, R7602 a R7604, R7609, R7628 | cuentas y masas de M3 con coeficientes por componente: no valen como están |
| R7666, R7762 | el «segundo par de Higgs de 2·10⁵ a 4·10⁶ GeV» es un cero exacto. Las masas neutras ya las trata `goldstone-review` |
| R7933 | B2 pasa 10 de las 11 comprobaciones 3 a 13, no todas: cae la de neutrinos |
| R7905 | A2: siete N sin masa, no cinco (como `goldstone-review`) |

**Siguen en pie:** R7663 (cero de W de M3), R7634, R7936, R7782, R8040 a R8048, R7783 (μ = 0 en M7).
**`parity-ceiling`:** R7872 (soporte de 42 campos de M2) sigue: está en la clase del carácter 41, sin el defecto. R7866, R7867, R7871, R7873 y R7874 no usan parejas de dobletes afectadas en lo que afirman sobre F. R7869 (M2) no tiene parejas H-L afectadas; solo podría cambiar en leptones, y a más rango. R7870 (M12, μ desde siete vevs) sigue para los H_u del top cúbico, 3.0 y 69.0, que no son la pareja afectada; con el H_u 65.1 hay términos ya a cinco vevs, y la mezcla entre ambos no la he rehecho. R7868 usa el mismo programa: los términos que faltan solo pueden subir los rangos, pero también podrían adelantar μ en algún contenido. Conviene repetirla.
**`lean-fine`:** R7858 a R7864, sin efecto encontrado; R7861 y R7864 comprobadas por los órdenes de L que usan.
**Sin rehacer:** R7636 y R7637 (los 859 ceros de M4; solo miré el mejor), R7654, R7684, R7903, R7904, R7906 (otros puntos de M1), y las masas de M5.

## 7. Límites

* Un autor y un código. En M3 los puntos vienen de dos programas, pero los rangos los calcula solo el mío.
* Todo es a grado cortado: 7 y 8 en M1, 10 en M3 y M4. «Cero» quiere decir cero hasta ese grado.
* Los tamaños de los coeficientes libres se sortean (módulos de orden uno); los rangos no dependen de ellos, los valores sí.
* La alineación de M3 es un hecho de los puntos guardados; no he probado que F = 0 la obligue.
* Las 5 familias N N de grado 6 de M3 siguen sin cuadrar.

## 8. Títulos propuestos para el registro

* **R8080** (numerical): A routine turns allowed monomials into invariants of the whole hidden group, one unknown per invariant; its counts agree with Weyl's formula in 7121 products and the exact cubic and quartic coefficients of 551D40AD725A, B565D9970A05 and C14C91A0588D lie in the span to 6e-9
* **R8081** (numerical): B565D9970A05 class 18: at the certified degree-10 vacuum three d pairs, the octet, the weak triplet, mu and one more H L pair are exactly massless to degree 10 and the up Yukawa has rank 2, for every choice of gauge-invariant coefficients
* **R8082** (numerical): In the 21 stored degree-10 points of B565D9970A05 class 18, from two programs, four of the five even hidden doublets are exactly parallel; one complexified rotation switches off nine vevs, which explains the massless pairs
* **R8083** (numerical): No flat direction of W at first order misaligns those four doublets at the point tested; octet and weak-triplet masses need total degree at least 15 on that support
* **R8084** (numerical): The stored W of 551D40AD725A, B565D9970A05 and C14C91A0588D is already invariant under the whole hidden group to 1e-31, so their certified zeros of F stand unchanged
* **R8085** (numerical): 551D40AD725A: at the five stored points no mass or Yukawa rank changes with gauge-invariant coefficients; mu moves by a factor 0.6 to 2.4 at degree 7
* **R8086** (numerical): C14C91A0588D: at the best degree-10 point no mass or Yukawa rank changes with gauge-invariant coefficients
* **R8087** (numerical): 551D40AD725A, point B2: with gauge-invariant coefficients its own filling passes 11 of 13, not 12; seven sterile neutrinos are massless and the Dirac neutrino is 6.8 eV
* **R8088** (numerical): The wide-search programs use the wrong exchange sign for two colourless weak doublets of one hidden multiplet; they drop allowed terms in 0EF54B38C4FD and 681DC3917E31, and 2 of 33 stored points read of 0EF54B38C4FD regain an H L mass
* **R8089** (numerical): Of the 23 stored points of B565D9970A05 class 18 only the degree-8 point of seed 2 allows octet and weak-triplet masses; it leaves two d pairs and one H L pair, possibly the Higgs pair itself, massless

## 9. Paso siguiente

1. **M3:** buscar en la rama de la semilla 2 (dobletes no alineados, octeto y W3 con masa) un cero a grado 9 y 10, exigiendo el rango de las matrices **después** de la rotación, no antes. Aviso: R7564 no encontró esa continuación sin pares sin masa.
2. Poner el signo correcto en los programas de búsqueda amplia y repetir R7868 y la mezcla de R7870.
3. Usar `sym_invariants.Sym.fit` en todo sorteo nuevo de masas; no volver a sortear por componente.
