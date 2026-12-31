> **Corrección, 31 de diciembre de 2026 ([build-sixcoef](build-sixcoef.md)).** Los vacíos de este informe se resolvieron con números sorteados para los productos de seis campos. Calculados, 717 de 1287 son cero. *Estos puntos no son vacíos de la cuerda*, y no deben usarse sus separaciones de 1,0 y 0,8 ni su masa de supercompañeros (R17725 a R17730, sustituidas). Quedan en pie las cuentas por cargas, R17707 a R17709.

**Qué se ha construido:** vacíos de M65 con la SU(6) oculta rota a SU(2), con F = 0 hasta ocho campos y todas las raíces contadas: *ninguna fuerza de más*. En dos de ellos las tres fuerzas se encuentran a 1,0 y 0,8 unidades de 1/α, sin mover nada, y todos los dobletes ocultos pesan.
**Qué predicción o elección cambia:** M65 *todavía no vuelve*. El freno de la SU(2) sale rebajado unas 5000 veces y da supercompañeros de 5 × 10⁴ a 10⁵ GeV, por debajo de mi ventana y de lo que pide el top. Pero la familia no se cierra: el 1/α que dejan esos vacíos casa por números con su SU(3) oculta rebajada, que es el siguiente objeto.
**Qué es nuevo y qué es comprobación:** nuevos aquí, los vacíos con productos de seis campos, la regla de que en M65 los productos van de tres en tres y el encuentro de las fuerzas en ellos. Comprobación: los tres puntos antiguos de M65 no dejaban ninguna fuerza de más.

# build-m65two: M65 con la fuerza oculta SU(2)

> **Correcciones (build-m65three, 31 de diciembre de 2026).** (1) Los acoplos de seis campos iban sorteados. Con los de la cuerda, 717 de 1287 son cero y *ninguna de las tres conclusiones sobre las fuerzas se mantiene*: ni el encuentro a 1 unidad (R17726) ni la masa de los supercompañeros (R17727) ni el gasto (R17728). (2) Los productos de seis campos de este programa no incluían la traza única, así que F = 0 «hasta ocho campos» no era completa (R17725). (3) La sección E dice que una SU(3) tendría 5 masas ocultas. Son 15. Ver [build-m65three](build-m65three.md).

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17707 a R17709 y R17725 a R17730, solo propuestas. Un autor, un programa, sin lector. Programa: [build_m65two.py](../scripts/build_m65two.py). Salida: [build_m65two.txt](../data/build_m65two.txt). Vacíos: [build_m65two_points.json](../data/build_m65two_points.json). Conjuntos: [build_m65two_sets.json](../data/build_m65two_sets.json).

**Elegido:** M65, la SU(2) dentro de SU(6), la paridad, el top y el tope de 0,8 para los valores. **Calculado:** qué campos se encienden, qué fuerzas quedan, las masas y 1/α. **No calculado:** los coeficientes, sorteados entre 0,7 y 1,4 (tres sorteos). Las cuatro dimensiones y las seis compactas están puestas de antemano.

## 0. Una página

**Paso 1. La pregunta.** Una fuerza oculta fija la masa de los supercompañeros y, para eso, pide un valor de 1/α. Nuestras partículas dejan otro. Con una SU(3) oculta, M65 no los hacía coincidir. ¿Y con una SU(2), que pide menos?

**Paso 2. El margen.** Se escribió y se subió antes de mirar (sección A).

**Paso 3. Primero, las fuerzas.** En M70 se me escapó una fuerza entera. Ahora se cuentan todas las raíces antes de resolver nada. En M65 se pueden encender los 141 campos neutros a la vez, y no queda ninguna fuerza de más.

**Paso 4. Los productos van de tres en tres.** Como en M70, cada producto permitido tiene 3, 6 o 9 campos. Resolver hasta seis es resolver hasta ocho.

**Paso 5. Hay vacíos.** En M70 los campos se apagaban al añadir los productos de seis. En M65 no: 57 vacíos en 209 arranques. En cuatro de ellos pesan las 14 parejas de dobletes ocultos, y tres de esos cuatro no dejan ninguna U(1) de más.

**Paso 6. Las fuerzas.** Medidas esas tres, sin mover nada, débil, color e hipercarga se separan 1,0, 0,8 y 2,8 unidades. El 1/α sale entre 14 y 15,5.

**Paso 7. Dónde falla.** La materia oculta pesa menos que la cuerda, y eso debilita el freno. El gravitino sale a 10⁵ GeV y no a 10⁶–10⁸. *Es el primer fallo.* En 1/α son de 2 a 3 unidades, y mi margen era 1,3.

**Paso 8. Qué enseña.** Una SU(3) con esa misma clase de rebaja pediría entre 16 y 18 con supercompañeros de 4 × 10⁷ a 10⁸ GeV. Es lo que M65 deja a esas masas: entre 16,1 y 17,9. *Es una cuenta a mano, no un vacío.*

## A. Los números y el margen, escritos antes de mirar ningún vacío (31 de diciembre de 2026)

Dos copias a la vista. 1/α sin parejas de más lo fija el hipercargado, con gauginos a 3 TeV. El freno se calcula con su factor de delante puesto a 1. *(heuristic el freno, numerical el resto)*

| Gravitino = supercompañeros | 1/α sin parejas | SU(2) pide | **las parejas pueden gastar en común** | con rebaja 0,01 | con rebaja 10⁻⁴ |
|---|---|---|---|---|---|
| 10⁶ GeV | 24,2 | 18,0 | **6,2** | 9,0 | 11,8 |
| 10⁷ GeV | 25,0 | 16,6 | **8,4** | 11,2 | 14,0 |
| 10⁸ GeV | 25,8 | 15,2 | **10,6** | 13,4 | 16,2 |

- **Error del freno:** ±1,3 en 1/α.
- **Qué significa.** Una pareja d + L que pesa m gasta ln(cuerda/m)/2π en las tres fuerzas por igual. Nueve parejas gastan 8,4 si pesan de media 0,003 de la cuerda. Sin rebaja bastan masas de dos o tres valores.
- **Octeto y triplete.** Aparte del gasto común, a la débil le sobran 3,9 y al color 5,6. Con dos octetos y dos tripletes ligeros, sus masas medias deben ser 0,003 y 0,002 de la cuerda. Con uno de cada, 8 × 10⁻⁶ y 5 × 10⁻⁶.

**Margen, dicho ahora:**

1. Gravitino y supercompañeros iguales, entre 10⁶ y 10⁸ GeV, con la rebaja que dé el propio vacío y ±1,3 en 1/α.
2. Las tres fuerzas a 1 unidad entre la mayor y la menor.
3. Todos los dobletes ocultos por encima de la escala de la fuerza oculta.
4. Ninguna fuerza de más que toque nuestras cargas, contando *todas* las raíces.
5. F = 0 con los productos de hasta ocho campos. Si falla cualquiera de los cinco, M65 no vuelve.

**El número del sitio 4, al lado.** `build-m70test` llegó cuando mi margen ya estaba subido. Pide supercompañeros de 4 × 10⁷ GeV o más, y para una SU(2) sin rebaja un *gasto* de 25 a 31. El gasto es el número de familias 5 + 5̄ por los factores de diez que las separan de la cuerda. En M65 sale **23 y 26** en los dos vacíos buenos. *Casa casi exacto.* Lo que lo estropea es la rebaja: con ella haría falta un gasto de unos 40.

## B. Por cargas, antes de resolver (R17707, R17708)

| M65 con SU(2) oculta | |
|---|---|
| Campos neutros encendidos con D = 0 | 141 de 141 |
| Fuerzas enteras de más, U(1) de más | ninguna, ninguna |
| Los tres puntos antiguos (`build-sisters`) | ninguna fuerza ni U(1) de más |

Con la paridad y el top elegidos hay 1175 conjuntos. *(numerical)*

| Campos | U(1) de más | Fuerza entera de más | Conjuntos |
|---:|---:|---|---:|
| 118 | 1 | no | 24 |
| 82 | 2 | no | 96 |
| **70** | **0** | **no** | **96** |
| 66 | 0 | no | 168 |
| 60 a 62 | 0 | no | 96 |
| 70, 61, 57 y 45 | 2 o 4 | sí: SU(2), SU(3) o las dos | 695 |

**La elección.** El conjunto más ancho sin ninguna fuerza de más: 70 campos. Son 96 iguales en estos números, la mitad con el top en los planos y la mitad en t. He usado uno, el 18.

**Parejas visibles** en ese conjunto:

- *Prohibidas para siempre:* ninguna comprobada.
- *Con un valor:* 2 de Q, 2 de u, 11 de d, 14 de L y 2 de e.
- *Con más de tres valores:* 12 parejas. Son 1 de Q, 1 de u, 1 de d, 3 de e, 3 octetos y 3 tripletes. De ellas, los bosones pesados se comen un octeto, un triplete y algunas e.

## C. El vacío (R17709, R17725)

- **La regla.** Todos los campos llevan la misma carga módulo 3. No hay productos de 4, 5, 7 ni 8 campos. *(symbolic, y comprobado por recuento)* Hay 32 de tres y 1287 de seis.
- **Resultado.** Con el conjunto 18 y tres sorteos: 209 arranques, 57 vacíos con error menor de 10⁻¹¹. Con el de 66 campos: 8 vacíos de 63, y ninguno con toda la materia oculta pesada. Con el de 118: ninguno en 8 arranques. *(numerical)*
- **Direcciones planas.** Quedan 22 reales en los dos vacíos buenos, aparte de 17 giros de fase.
- **Lo primero que se omite: nueve campos. Y no es pequeño.** En los dos vacíos buenos empujan F en 0,07 y 0,3. Los de seis empujan 0,2 y 0,7. *La serie baja despacio, porque los valores llegan a 0,8.* Estos puntos cumplen el margen 5 tal como lo escribí, pero no los doy por vacíos definitivos.

## D. Las fuerzas (R17726 a R17728)

Gravitino y supercompañeros con la misma masa y gauginos 20 veces más ligeros.

| Vacío | Rebaja | Masa común | 1/α | falta en hipercarga, débil y color | entre extremos |
|---|---|---|---|---|---|
| "11", tal como sale | 2 × 10⁻⁴ | 5 × 10⁴ GeV | 14,6 | −0,5; 0,5; −0,3 | **1,0** |
| "45", tal como sale | 2 × 10⁻⁴ | 1,2 × 10⁵ GeV | 14,1 | 0,4; 0,2; −0,4 | **0,8** |
| "33", otro sorteo | 10⁻³ | 1,0 × 10⁵ GeV | 15,4 | −1,4; 1,4; −1,4 | 2,8 |
| "45" movido, uniones de 0,05 o más | 2 × 10⁻⁴ | 1,6 × 10⁵ GeV | 13,9 | −0,1; 0,2; −0,2 | 0,4 |
| "45" movido, uniones libres | 2 × 10⁻⁴ | 3,3 × 10⁶ GeV | 12,1 | −0,1; 0,1; −0,1 | 0,2 |

**Lo que dejan y lo que piden**, a masas fijas:

| Masa | "11" deja | "45" deja | SU(2) pide con su rebaja |
|---|---|---|---|
| 10⁵ GeV | 14,9 | 14,0 | 14,2 |
| 10⁶ GeV | 15,9 | 15,0 | 12,8 |
| 10⁷ GeV | 16,9 | 16,0 | 11,4 |
| 4 × 10⁷ GeV | 17,5 | 16,6 | 10,6 |

**Contra el margen escrito**, para los vacíos tal como salen:

1. *Ventana de 10⁶ a 10⁸ GeV:* **no**. En 10⁶ faltan 2,2 y 3,1 unidades; el margen era 1,3.
2. *Fuerzas a 1 unidad:* sí en dos de tres.
3. *Dobletes ocultos por encima de su fuerza:* sí, de 600 a 1000 veces.
4. *Ninguna fuerza de más:* sí.
5. *F hasta ocho campos:* sí, con el aviso de los de nueve.

**El último de la primera tabla pasa los cinco, y no lo acepto.** He ido a buscarlo por las direcciones planas. Para llegar, la unión débil baja a 0,001 de la cuerda y dos parejas de d quedan a 10⁻⁸ y 10⁻⁹ por cancelación. Exigiendo las uniones por encima de 0,05, las búsquedas se quedan entre 10⁵ y 10⁶ GeV. Y sigue por debajo de los 4 × 10⁷ GeV del top.

**¿Es una predicción que las fuerzas se junten?** No. Dos de tres vacíos sin mover nada es una buena señal, pero son pocos, y hay 22 direcciones para elegir.

## E. Por qué la SU(2) frena tan poco

La rebaja es la raíz de (producto de las 14 masas ocultas) ÷ (producto de los 4 bosones pesados al cuadrado). Diez masas menores que 1 la bajan a 10⁻³ o 10⁻⁴. Una SU(3) tiene solo 5 masas y 3 bosones, y toma la raíz cúbica. *Debería rebajar menos.*

| Fuerza oculta | Rebaja | pide a 4 × 10⁷ GeV | pide a 10⁸ GeV | M65 deja |
|---|---|---:|---:|---|
| SU(2) | 2 × 10⁻⁴ | 10,6 | 10,0 | 16,6 a 17,5 y 17,1 a 17,9 |
| SU(3) | 10⁻² | **18,7** | **17,8** | lo mismo |
| SU(3) | 10⁻³ | **16,6** | **15,8** | lo mismo |

*(heuristic)* La SU(3) de M65 se descartó con vacíos viejos de 23 o 24 campos y F solo término a término. Allí 1/α salía de 21 a 24. En los vacíos nuevos hay más parejas a medio camino y sale unas 5 unidades más bajo. **Eso reabre la SU(3).**

## F. Límites

- Los productos de nueve campos no están resueltos y empujan F en 0,07 o más.
- Solo tres vacíos con las fuerzas medidas, de un solo conjunto entre 96.
- Faltan los invariantes de dos 6bar y cuatro 15 que no son producto de dos cúbicos.
- Las masas visibles usan el producto más corto de cada pareja, y su coeficiente está sorteado. Con otro sorteo la separación sube de 0,2 a 0,8 en el punto movido.
- Un lazo. El segundo baja 1/α unas 0,3 unidades.
- Top, bottom, tau y protón *no* se han mirado: el encargo para en el primer fallo.

## G. Entradas propuestas

| ID | Título | Estado |
|---|---|---|
| R17707 | M65 con SU(2) oculta enciende sus 141 campos neutros con D = 0 y no deja ninguna fuerza de más | numerical |
| R17708 | Los tres puntos antiguos de M65 tampoco dejaban ninguna | numerical |
| R17709 | En los conjuntos de M65 mirados los productos tienen 3, 6, 9… campos: ninguno de 4, 5, 7 ni 8 | symbolic |
| R17725 | M65 tiene vacíos con F = 0 hasta ocho campos, dos uniones y toda la materia oculta pesada; los de nueve empujan F de 0,07 a 0,3 | numerical |
| R17726 | En dos de tres de esos vacíos las tres fuerzas se encuentran a 1 unidad con 1/α ≈ 14, sin mover nada | numerical |
| R17727 | La rebaja de 2 × 10⁻⁴ deja supercompañeros de 5 × 10⁴ a 10⁵ GeV: fuera de la ventana | heuristic |
| R17728 | El gasto de las parejas de M65 es de 23 a 26 | numerical |
| R17729 | El 1/α de estos vacíos casa con una SU(3) oculta rebajada de 10⁻² a 10⁻³ | heuristic |
| R17730 | Los vacíos viejos de M65 daban un 1/α unas 5 unidades demasiado alto por encender pocos campos | heuristic |

R17731 a R17734 y R17750 a R17759 quedan libres.

## H. Siguiente paso exacto

La familia no se cierra, así que no propongo otra madre. **Un objeto: M65 con la SU(6) rota a SU(3), en los vacíos nuevos.** Mismo programa, sin elegir nada más.

1. Escribir antes el margen: 1/α entre 16 y 18, rebaja entre 10⁻³ y 10⁻², supercompañeros entre 4 × 10⁷ y 10⁸ GeV, y fuerzas a 1 unidad.
2. Bajar el tope de los valores a 0,5, y resolver F *con los productos de nueve campos* o demostrar que empujan menos de 0,01.
3. Si pasa, mirar el top, el bottom, la tau y el protón. Si la rebaja sale 10⁻⁴ o menos, M65 se cierra por el freno, y entonces sí toca otra madre.
