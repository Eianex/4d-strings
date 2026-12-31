**Decisión en 4D que cambia: qué cuerda tiene un equilibrio de verdad. El vacío guardado de M62 cae con siete campos. Los puntos P1 y P2 de M1 aguantan los ocho que he resuelto. M1 vuelve a ir delante.**

**Lo primero que falla en M62:** a siete campos hay cinco ecuaciones con un solo producto, y ese producto no es cero. Un producto solo no se puede cancelar con nada.

# core-pairtest: ¿se cancelan de verdad los productos en M62 y en M1?

> **Nota del 31 de diciembre de 2026, integración 98.** La pareja parecida al Higgs que queda sin masa en el punto arreglado de M62 *puede* pesar: ninguna carga lo prohíbe (R15821) y sus primeros productos llevan diez valores (R15822). Los dos más cortos tienen el mismo tamaño y podrían anularse; sin decidir ([core-pair62](core-pair62.md)).

> **Nota del 30 de diciembre de 2026, integración 84.** Las fuerzas y el protón de P1 y P2, que aquí no se recalcularon, ya están en `core-m1sheet`: las fuerzas pasan solo con el factor 3 (R13662) y el protón pide de 8,3 · 10⁹ a 1,6 · 10¹⁰ GeV (R13665). Los 1,9 · 10⁹ GeV citados son del punto de siete campos.

> **Nota del 30 de diciembre de 2026, integración 83.** Registrado como R13440 a R13449; un autor. Repetidos `point`, `swap` y `fall`, misma salida; un test rehace la razón −1, los cinco productos sueltos y las cinco relaciones de signos. No repetidas las integrales.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13440 a R13449, solo propuestas. Un autor, sin revisar, nivel árbol. M62 = 8F71D8187AE6, M61 = 7FC8358B7819, M1 = 551D40AD725A. Programa: [core_pairtest.py](../scripts/core_pairtest.py). Datos: [core_pairtest.json](../data/core_pairtest.json), [core_pairtest.txt](../data/core_pairtest.txt).

## 1. Una página para el propietario

**Paso 1. Qué se pide.** En un vacío nada empuja. Cada campo da una ecuación, que es una suma de productos y debe valer cero. Con dos productos pueden cancelarse. Con uno solo, no.

**Paso 2. M62 con seis campos: aguanta.** Faltaban dos números que nadie había calculado. Hacía falta que fueran opuestos, y lo son:

        129 · 28.1 · 41 · 62 · 102 · 117   →   −0,137
        129 · 28.1 · 41 · 62 · 104 · 116   →   +0,131      (error de cada uno, un 3 %)

**Paso 3. M62 con siete campos: cae.** Aparecen cinco ecuaciones con un solo producto. Los cinco están calculados y ninguno es cero. Encender un poco los campos que faltan no basta: con los 33 valores encendidos harían falta al menos 19 más.

**Paso 4. ¿Tiene arreglo?** Apagando un campo (el 23) y encendiendo un poco otros dos (72 y 118), sí hay equilibrio hasta siete campos, con nuestras 12 fuerzas y sin ningún número sorteado. Pero una pareja de tipo Higgs se queda sin masa, y las tres fuerzas dejan de juntarse.

**Paso 5. M1.** Los puntos P1 y P2 pasan la prueba con cinco, seis, siete y ocho campos. Los valores se mueven menos de un factor 1,8. Con diez campos, `core-m1ideal` encuentra un número que debería ser cero y no lo es. Si se confirma, también afecta a P1 y P2, porque encienden los mismos campos.

| | M62 guardado | M62 arreglado | M1, puntos P1 y P2 |
|---|---|---|---|
| Aguanta hasta | 6 campos, **cae a 7** | 7 campos | **8 campos** (9 por argumento) |
| Números sorteados en el equilibrio | – | ninguno | 28 de 101 a ocho campos |
| Fuerzas nuestras | 12 | 12 | 12 |
| Parejas de más con masa | 17 de 17 | **16 de 17** | todas (*) |
| Error de las fuerzas, factor 3 (se admite 0,5) | 0,0 a 0,3, sin vacío | **0,8 a 2,4** | 0 a 0,35 (*) |
| Compañeras que pide el protón (el Higgs pide ≤ 1,5·10⁸ GeV) | ≥ 3·10⁸ | ≥ 0,4 a 0,6·10⁸, **cabe** | ≥ 1,9·10⁹ (*) |
| Números medidos que reproduce | ninguno | ninguno | ninguno |

(*) De [core-m1both](core-m1both.md), en los puntos antes de moverlos. No lo he repetido.

**¿Hay una regla para los signos?** Una pista. En M62, cambiar un campo por su pareja oculta da siempre el mismo tamaño, y el signo parece ser un producto de un signo por campo. Encaja en 20 casos. *Es un patrón visto, no una demostración.* No dice cuándo hay vacío.

**Qué añade a 26 → 10 → 4:** nada. Las dos cuerdas llevan el 4 puesto a mano.

## 2. Impuesto, observado, deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| Las dos cuerdas, cuatro dimensiones, supersimetría N = 1 | **IMPUESTO** | – |
| Los 33 campos de M62, los 37 de M1; cuál se apaga y cuáles se encienden | **IMPUESTO** | elegidos |
| Intensidades, masa del Higgs, vida del protón | **OBSERVADO** | – |
| M62: razón −1 a seis campos | **DEDUCIDO** | *numérico, al 4 %* |
| M62: cinco ecuaciones de un producto a siete campos | **DEDUCIDO** | *numérico, cada producto a más de 30 errores de cero* |
| Al menos 19 campos más | **DEDUCIDO** | *programa entero, óptimo probado, con la lista de productos de la sección 4* |
| M62 arreglado: equilibrio hasta siete, 20 de 20 generadores rotos | **DEDUCIDO** | *numérico, V < 10⁻⁹⁵; falta una ecuación, ver sección 5* |
| P1 y P2: equilibrio hasta ocho | **DEDUCIDO** | *numérico, V < 10⁻⁷⁴, tres sorteos* |
| Un signo por campo | conjetura | *20 casos, 5 comprobaciones* |

## 3. M62 con seis campos (R13440, R13441)

Unidades: Λ^(N−3), Λ = 2,23526. Cada integral lleva cuatro campos girados. El programa es el toro recubridor de R8946.

**Control.** Dos productos de cuatro campos de la tabla exacta: 0,7934 ± 0,0018 en tamaño y con su signo, frente a 0,7937. Uno de cinco campos conocido: −0,50.

| Producto | con 102 · 117 | con 104 · 116 |
|---|---|---|
| 129 · 28.1 · 41 · 62 | −0,1375(32), −0,1381(32), −0,127(12), −0,131(7) | +0,1338(63), +0,1328(37), +0,1246(50) |
| 71 · 38 · 41 · 129 | −0,144(7) | +0,139(6) |

| Producto | con 102 · 109 | con 104 · 108 |
|---|---|---|
| 101 · 74.1 · 88 · 91 | −0,495(4) | +0,504(3) |

- **Por qué se cancelan.** Las ecuaciones de 79, 75 y 71 ya piden que las parejas (102, 104), (108, 109) y (116, 117) sean proporcionales. Con razón −1, el producto nuevo es una de esas ecuaciones multiplicada por un factor.
- **No es una igualdad punto a punto.** Los integrandos son distintos. Solo coinciden las integrales, y no tengo demostración exacta.
- La regla exacta de ceros anula cinco productos de cinco campos y tres de seis.
- 26.1 · 41 · 62 · 105.2 · 117 · 129 sale 0,01 ± 0,005. Lo tomo como cero.

## 4. M62 con siete campos (R13442, R13443)

| Ecuación del campo | Único producto | Integral |
|---|---|---|
| 0.7 | 1.1 · 23 · 43 · 45 · 82 · 112 | +0,498 ± 0,003 |
| 7 | 10.3 · 45 · 82 · 88 · 107 · 109 | −0,664 ± 0,003 |
| 54 | 10.3 · 41 · 45 · 112 · 119 · 129 | −0,061 ± 0,002 |
| 73 | 11.1 · 26.1 · 28.1 · 88 · 109 · 112 | +0,632 ± 0,005 |
| 51 | 23 · 38 · 41 · 43 · 52.1 · 102 | −0,795 ± 0,007 |

- **Las ecuaciones con dos productos sí se cancelan**, las cuatro. En una la razón es −2, no −1, porque lleva el campo 102 repetido: al derivar sale un factor 2, y como término de W vuelve a ser −1.
- **¿Puede absorberlo un campo apagado?** Cada una de las cinco tiene campos que podrían hacerlo (118 en la de 7, 72 en la de 54). A primer orden todo cuadra. A segundo no: en cada intento alguno de los 33 valores se va a cero.
- **Prueba de recuento.** Llamo T al valor de cada producto. Multiplicando cada ecuación por su campo queda una cuenta entera sobre los T. Hasta seis campos no pide nada nuevo. Hasta siete pide 19 campos más, y el programa prueba que con menos no se puede.
- *Alcance:* 83 productos entre los 74 campos pares. De los de cinco campos entran los que tienen dos apagados o menos; de los de seis y siete, uno o menos. No cubre conjuntos lejanos.

## 5. M62 con un campo menos y dos pequeños (R13444, R13445)

**Acotado:** he probado a quitar cada uno de los 33, uno a uno, con el mismo recuento. El más barato es el 23, con dos encendidos. Los siguientes (38, 52.1 o 112) piden cuatro. No he buscado más.

- **Equilibrio.** 34 campos y 25 ecuaciones hasta siete, ninguna de un producto. Ocho arranques y ocho soluciones. V entre 2·10⁻⁹⁸ y 2·10⁻⁹⁶. En la mejor, los 32 valores grandes van de 0,023 a 0,36; los otros dos, de 10⁻³. Quedan 32 direcciones reales, 20 de ellas de las fuerzas rotas.
- **La ecuación que no cierra sola es la del 25.1.** Tiene tres productos: −0,095, −0,095 y +0,189. Se cancelan usando las ecuaciones de 116 y 117 a cuatro campos. Al añadir a estas su producto de seis, queda un resto. El resto es un solo producto de nueve campos, de 10⁻⁷ o menos. Cuenta como nueve campos, y ahí falta un coeficiente por calcular.
- **Lo primero que falla: una pareja de dobletes, como la del Higgs, sin masa.** Su único producto corto usaba el 23. Sin él no hay ninguno hasta ocho campos. Las clases de cargas lo permiten más allá.
- **Fuerzas.** Error de 0,8 a 2,4 con el factor 3. En el punto guardado el mismo programa da 0,0 a 0,3. La causa principal es esa pareja: poniéndola a mano a 10¹⁵ GeV pasan 5 de 8 puntos. *Eso es un ensayo, no un resultado.*
- **Protón.** Pide compañeras por encima de 4 a 6·10⁷ GeV, por debajo de lo que admite el Higgs. *Tres puntos, uno o dos sorteos. No vale como éxito mientras fallen las fuerzas.*
- **Neutrinos.** Queda además un campo neutro sin masa hasta seis valores. No lo he seguido.

## 6. M1: P1 y P2 (R13446)

Los dos puntos encienden los mismos 37 campos que el de `core-m1vac`, así que las ecuaciones y los coeficientes son los suyos. Lo que cambia es la solución.

| Hasta | Calculados o exactos | Ceros exactos | Sorteados | Ecuaciones | P1, P2 |
|---|---|---|---|---|---|
| 5 campos | 31 | 8 | 0 | 11 | aguantan |
| 6 campos | 37 | 9 | 3 | 12 | aguantan |
| 7 campos | 47 | 9 | 12 | 12 | aguantan |
| 8 campos | 73 | 9 | 28 | 13 | aguantan |

- V de 10⁻⁷⁵ a 10⁻⁸³ tras refinar. 22 generadores rotos: quedan 12 fuerzas.
- **Los valores se mueven** entre 0,57 y 1,56 veces. Los dos pequeños que bajan el octeto siguen pequeños: 111 en 2 a 3·10⁻⁴ y 118 en 5 a 8·10⁻⁴.
- **La ecuación del 87.1** se cancela con tres números calculados (0,066 + 0,300 frente a 0,365).
- **El empujón de ocho campos** lo absorbe 94.1, con 1 a 6·10⁻⁵. Queda un resto de 1 a 7·10⁻⁸, de más campos.
- **Nueve campos:** vale el argumento de `core-m1vac`, que no depende de los valores. No lo he resuelto.
- **Diez campos:** `core-m1ideal` (en su rama, sin integrar) da B = −0,22 ± 0,02 donde hace falta cero. Su argumento solo usa qué campos están encendidos, así que alcanza a P1 y P2. El empujón es allí de 200 a 1100 veces menor que en el punto guardado, porque 118 es pequeño. *Menor no es cero.*

## 7. ¿Qué decide los signos? (R13447, R13448)

**1. Una pareja sola no tiene signo propio.** Cambiar el signo de un campo cambia el de sus productos. Solo cuenta el signo de una vuelta cerrada de varias ecuaciones.

**2. Tamaño igual.** En M62 las tres parejas se diferencian en una misma carga oculta d, de norma 4. `core-m1ideal` explica el tamaño igual cuando los demás campos no notan esa carga. En M62 también sale igual cuando la notan (62, 28.1, 88, 91…), en los nueve casos vistos. Eso va más allá de su argumento, y no sé por qué ocurre.

**3. El signo.** No siempre es −1. En los productos con 25.1 · 42 · 72 sale +1. Pruebo esta forma: *signo del cambio = producto de un signo por cada campo*.

- 20 cambios conocidos, 17 con −1 y 3 con +1. Dos de los −1 son productos que se transforman en sí mismos y valen cero.
- Hay solución, y sobran cinco relaciones que podían haber fallado. Ninguna falla. Al azar pasaría 1 vez de cada 32.
- *Las cinco no son del todo independientes en su origen.* En M1 no lo he probado.

**4. M61 no entra en ese molde.** Sus dos productos de F(40) no son un cambio de pareja: tienen dos y cuatro campos girados. Los atan tres ecuaciones distintas y sale +2,00. Ese 2 tampoco es de un campo repetido.

**5. Clase módulo 3.** No distingue: los dos productos de cada ecuación tienen siempre la misma.

**Conclusión.** Donde aguanta (M1, M62 a seis), lo nuevo es una ecuación vieja por un factor. Donde cae, no. No hay regla que evite calcular. Sí hay un filtro barato: el recuento de la sección 4 descarta un conjunto en un minuto, antes de cualquier integral.

## 8. Elegido contra reproducido

| | M62 arreglado | P1 y P2 |
|---|---|---|
| Elegido | la cuerda, 34 campos, 12 direcciones reales libres, un Higgs ajustado | la cuerda, 37 campos, los puntos (para bajar el octeto), un Higgs ajustado |
| Medidas reproducidas | **ninguna** | **ninguna** |

## 9. Correcciones

- **R13345** (el cambio de signo): se confirma a seis campos y a siete. No es general: con 25.1 · 42 · 72 el signo es +1.
- **R13343** (vacío de 33 valores): sigue siendo cierto hasta cinco campos, y ahora seis. No hasta siete.
- **R13346 a R13348** (fuerzas, protón, neutrinos de M62) describen un punto que no es un vacío más allá de seis campos.
- **core-m62**, «no tenemos método» para cuatro campos girados: sí lo hay, en R8946.
- **R13351**, M62 por delante de M1: se retira.

## 10. Límites

- Integrales por muestreo, con errores del 1 al 4 %. Las razones −1 se han fijado exactas al resolver.
- P1 y P2 llevan 28 coeficientes sorteados a ocho campos, con tres sorteos.
- Las masas de M62 arreglado llevan coeficientes sorteados más allá de cuatro campos. Un lazo, sin umbrales de la cuerda.
- No he llevado M62 arreglado a ocho campos. No he recalculado fuerzas ni protón en P1 y P2 movidos.
- **Ejecutado:** las tres órdenes de `core_pairtest.py`, las de [core_pairtest.txt](../data/core_pairtest.txt) y `ruff`. Ni pytest ni Lean.

## 11. Propuestas para el registro

| ID | Title | Status |
|---|---|---|
| R13440 | In M62 the six-field coefficients of 129 28.1 41 62 with (102 117) and (104 116) are -0.137(3) and +0.131(4) Lambda^3: ratio -1 within 4 per cent | numerical |
| R13441 | The 33-field point of M62 stays a zero of F at six fields: every new product is an older equation times a factor | numerical, ratios set to -1 |
| R13442 | At seven fields five F equations of that set (0.7, 7.0, 51.0, 54.0, 73.0) have exactly one product, each computed and non-zero, so the set is no vacuum | numerical |
| R13443 | With the 33 fields on, at least 19 more must be non-zero to seven fields (none to six) | numerical, integer programme with proven optimum; listed products only |
| R13444 | M62 with 23.0 off and 72.0, 118.0 on has D = F = 0 to seven fields with no drawn coefficient, V below 1e-95, 20 of 20 hidden generators broken; F(25.1) closes up to one product of nine fields | numerical |
| R13445 | There one doublet pair has no mass product up to eight fields and the forces miss by 0.8 to 2.4 at factor 3; the proton floor is 4e7 to 6e7 GeV | numerical, drawn coefficients, one loop |
| R13446 | P1 and P2 of M1 continue to eight fields with the coefficients of core-m1vac, values moved by 0.57 to 1.56, 22 generators broken, 111.0 and 118.0 still below 1e-3 | numerical, three draws; 28 of 101 coefficients drawn |
| R13447 | In M62 the exchange of hidden partners keeps the size of a coefficient also when other fields carry the exchanged charge | numerical, nine couples of four to seven fields |
| R13448 | In M62 the sign of that exchange fits a product of one sign per field: 20 couples, rank 15, five relations tested, none broken | conjecture |
| R13449 | F(40) of M61 is not an exchange of partners: its two products have two and four twist fields and are tied through three equations | numerical |

R13450 a R13459 quedan libres.

## 12. Siguiente paso

1. **M1, para decidir ya:** apagar uno de los diez campos de B, como propone `core-m1ideal`, partiendo de P1 y P2 y no del punto guardado. Antes de resolver, pasar el recuento de `core_pairtest.py fall` a cada conjunto.
2. **M62, solo si M1 cae:** mirar los tres arreglos de cuatro campos (sin 38, sin 52.1 o sin 112). Conservan el 23, que es el que da masa a la pareja de dobletes.

**Líneas para el mapa.** M62: *el vacío guardado cae a siete campos; arreglado aguanta, pero deja una pareja ligera y las fuerzas fallan*. M1: *delante; P1 y P2 aguantan hasta ocho campos, pendiente el número B de diez*.
