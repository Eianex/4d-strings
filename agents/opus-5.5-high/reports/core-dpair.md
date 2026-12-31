**Decisión en 4D que cambia: M1 ya puede tener a la vez las fuerzas, el Higgs y el protón. Basta encender un campo más, el 104. Tiene un precio: con doce campos aparece un empujón nuevo que nada conocido absorbe.**

**Lo primero que falla:** el producto (3 · 48 · 52 · 61.1 · 109 · 104)², de doce campos. Su número no se puede calcular con nuestros programas. Si no es cero, el punto cae. *El de diez campos que ya tenía M1 sigue ahí: esto no lo arregla.*

# core-dpair: ¿por qué es ligera la pareja d de M1, y qué la cura?

> **Nota del 31 de diciembre de 2026, integración 96.** **El top falla en esos puntos:** 25 GeV en P1 y 124 (de 78 a 168) en P2, contra 172,6 ([core-topmass](core-topmass.md), R15563, R15564). La cuerda no queda decidida. El acoplo mayor de los quarks up que se daba aquí, 0,27 en P1 y 0,67 a 0,70 en P2, llevaba un coeficiente puesto a mano; calculado sale compatible con cero (R15562, R15567).

> **Nota del 30 de diciembre de 2026, integración 88.** **CORRECCIÓN:** el número del producto de doce campos sí se puede calcular con el programa de cuatro campos girados (R13907). No se ha hecho.

> **Nota del 30 de diciembre de 2026, integración 86.** El suelo del protón de este informe supone mezcla total de familias. Con la que sale en M1 baja a 1,5 · 10⁷ GeV en P1 y 1,4 · 10⁷ en P2, y queda un hueco de unas siete veces hasta el Higgs, solo si tan β está cerca de 1 (R13882, R13887).

> **Nota del 30 de diciembre de 2026, integración 85.** Comprobado hasta ocho campos por un segundo programa de la misma línea y modelo ([core-review104.md](core-review104.md), R13840 a R13849). **No es todavía un vacío:** quedan empujones con diez, once y doce campos, y el de doce no es lo primero que falla. Corregido: P1 necesita un factor de 1,5 a 1,7, no de 1,8 a 2,0, y en P2 pasan 7 sorteos de 8 sin margen, no 3 (la rejilla de `core_forces1.best` inflaba el fallo). El techo 1,5·10⁸ GeV es el de un error de medida, con tan β = 1 y sin mezcla de stops; el central es 1,0·10⁸. V < 10⁻¹¹³ no incluye las ecuaciones de 87.1 y 124.0 ni los tres valores pequeños.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13760 a R13769, solo propuestas. Un autor, sin revisar, nivel árbol. M1 = 551D40AD725A. Programa: [core_dpair.py](../scripts/core_dpair.py). Datos: [core_dpair.json](../data/core_dpair.json), [core_dpair.txt](../data/core_dpair.txt).

## 1. Una página para el propietario

**El problema.** M1 tiene ocho parejas de quarks de más. La más ligera pesa unos 3 · 10¹² GeV. Ella sola estropea las fuerzas y el protón. Harían falta unos 10¹⁶.

**Paso 1. ¿Por qué es ligera?** La masa de una pareja es un producto de campos encendidos. Cada campo vale menos de uno, así que *más campos, menos masa*:

- una pareja normal necesita 1, 2 o 3 campos
- esta necesita 13 por el camino directo; por el camino con rodeo, 6 y 10

**Paso 2. ¿Quién prohíbe el camino corto?** Hay una cuenta de tres en tres: cada campo lleva 0, 1 o 2, y la suma debe cuadrar. A esta pareja le falta exactamente un 2. De los 37 campos encendidos, uno lleva 1 (el 60) y los otros 36 llevan 0. *Ninguno lleva 2.* El 60 tiene que entrar dos veces, y las demás cargas alargan el resto.

**Paso 3. La cura.** Entre los 128 campos neutros de M1, uno solo le da masa directa: el 104. Lleva un 2, y su número es exacto: 0,89.

| | P1 antes | P1 con 104 = 0,05 | P2 con 104 = 0,2 y 56 = 0,01 | Hace falta |
|---|---|---|---|---|
| Esa pareja d, GeV | 3 · 10¹² | **1,2 · 10¹⁶** | unos 2 · 10¹⁶ | 10¹⁶ |
| Suelo del protón, GeV | 8,5 · 10⁹ | **1,3 · 10⁸** | **1,0 · 10⁸** | menos de 1,5 · 10⁸ |
| Fuerzas, factor 3 | 0,2 a 0,3 | 0,06 a 0,16 ✓ | 0 ✓ | menos de 0,5 |
| Fuerzas sin margen | 1,2 a 1,6 | 1,4 a 1,5 ✗ | **0,3 a 0,7** (3 de 8) | menos de 0,5 |
| Margen mínimo | 2,1 a 2,4 | 1,8 a 2,0 | **1,0 a 1,2** | 1 |
| Equilibrio | 8 campos | 8 campos | 8 campos | todos |

**Paso 4. El precio.** El 2 que cura la pareja es el que M1 no tenía. Dos veces 2 son 4, que en la cuenta de tres vale 1, y 1 es lo que se permite. Así nace el producto de doce campos. *Lo que da masa a la pareja es lo que abre el empujón.* En P1 con 104 = 0,05 empuja unas 10⁻⁵, parecido al empujón que M1 ya tenía. En el punto de la derecha, unas 300 veces más.

**Paso 5. ¿Podrían los quarks ligeros esquivar la pareja?** No. Ninguna regla de cargas prohíbe el contacto, y forzándolo a mano el suelo solo baja de dos a tres veces.

**Elegido contra reproducido.** Elegido: la cuerda, 38 campos, el valor del 104, el del 56, un Higgs ajustado, m_S y los gauginos. Medidas reproducidas: **ninguna**. **Qué añade a 26 → 10 → 4:** nada; el 4 se pone a mano.

**Veredicto:** *cura con precio.*

## 2. Impuesto, observado, deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| M1, D = 4, los 37 campos y el 104, sus valores | **IMPUESTO** | elegidos |
| Intensidades, masa del Higgs, límite del protón | **OBSERVADO** | – |
| Solo 104 da masa a la pareja con uno o dos valores | **DEDUCIDO** | *lista completa y tabla exacta de W* |
| 104 no entra en ninguna ecuación hasta ocho campos | **DEDUCIDO** | *dos programas de reglas* |
| Puntos con 104: D = F = 0 a ocho campos | **DEDUCIDO** | *numérico*, V < 10⁻¹¹³, un sorteo de coeficientes |
| Suelo bajo el techo | **DEDUCIDO** | *numérico*, ocho sorteos, vara de `core-proton` |
| El producto de doce campos empuja | **DEDUCIDO** que está permitido | su número, *sin calcular* |

*Contraejemplo que tumbaría lo principal:* que la integral de doce campos sea del tamaño típico y nada la absorba. Es lo más probable.

## 3. La matriz de masas (R13760)

Las once d y las ocho d̄ se parten en dos bloques que no se hablan: ningún producto, de ninguna longitud, los une.

- **Bloque de los ligeros:** 4 filas por 7 columnas. De ahí salen los tres quarks d.
- **Bloque de la pareja:** 4 por 4. *Todo él es pesado, sin nada que sobre.*

Bloque de la pareja. Cada casilla: valores con los 37 | veces que falta el 60, contando de tres en tres | valores con cualquier campo.

| | 22.0 | 30.1 | 74.0 | 102.0 |
|---|---|---|---|---|
| 46.0 | 10 / 1 / 2 (*) | 10 / 1 / 2 | 21 / 2 / 2 | **2** / 0 / 2 |
| **50.0** | **13 / 2 / más de 3** | **13 / 2 / 1** | 18 / 0 / 3 | 6 / 1 / 3 |
| 75.0 | **1** / 0 / 1 | **1** / 0 / 1 | 12 / 1 / 2 | 13 / 2 / 3 |
| 108.0 | 3 / 0 / 3 | 3 / 0 / 3 | **2** / 1 / 2 | 12 / 2 / 2 |

(*) Ese 2 no sirve: su número es cero, ver sección 4.

1. 102.0 se empareja con 46.0; 74.0 con 108.0; una mezcla de 22.0 y 30.1 con 75.0, a través de 119.0 y 80.0.
2. Quedan 50.0 y la otra mezcla de 22.0 y 30.1. *Esa es la pareja.*
3. 108.0 no ayuda en primera instancia: sus productos cortos, 67.0 · 70.1 · (119.0, 80.0), llevan los mismos dos campos que los de 75.0.

**¿Es la misma regla que protege el equilibrio?** Sí en la clase, no en la longitud.

- La regla (R13280): 60.0 lleva 1, los otros 36 llevan 0, y todo producto suma 1. Protege el equilibrio porque sin el 60 no hay empujón.
- La casilla corta de la pareja pide un campo de clase 2. Los 37 no tienen ninguno. *Encenderlo es justo lo que la regla evita.*
- Poner dos veces 60.0 cumple la clase con dos valores. Los otros once los piden las cargas U(1). La clase sola no explica los trece.

## 4. Qué campos podrían curarla (R13761, R13762)

Lista completa con uno y dos valores de cualquiera de los 128 campos neutros. Coeficientes de la tabla exacta.

| Campo nuevo | Masa que abre | Número | D = 0 | 12 fuerzas | Ecuaciones con un producto | ¿Cura? |
|---|---|---|---|---|---|---|
| **104.0** (clase 2) | 50.0 · 30.1 | **−0,891** | sí, hasta 0,61 | sí | ninguna hasta nueve campos; dos grupos a diez, con quien los absorba; **una a doce, sin nadie** | **sí** |
| 44.0 (clase 1) | 46.0 · 22.0 con 119.0; 46.0 · 30.1 con 80.0 | **0 y 0** | – | – | – | **no** |
| 6.0 (clase 1) | 46.0 · 30.1 con 112.0 | −1,405 | – | – | – | no: unos 5 · 10¹² GeV |
| 7.0 (clase 1) | 46.0 · 30.1 con 111.0 | +1,405 | – | – | – | no: 111.0 vale 2 · 10⁻⁴ |
| 79.0 o 44.0, tres valores | 50.0 · 102.0 | no cero por regla, sin calcular | – | – | – | no: menor que lo que ya hay |

- **44.0 era la única puerta de `core-m1sheet`. Está cerrada:** los dos números son cero en la tabla exacta, y para el primero la regla de ceros dice lo mismo.
- Las cuentas de 6.0, 7.0 y 79.0 son *a mano*, con el campo nuevo a 0,05. No miré su D = 0 porque ya no curan.
- **El Higgs sigue ligero con un solo ajuste.** 104.0 deja iguales las clases de toda la materia y añade 3.0 · 104.0 a una pareja de dobletes. El número por ajustar pasa a 3 · 10¹³ – 3 · 10¹⁴ GeV en P1 (antes 6 a 26 · 10¹⁴).

**Tamaño de la masa.** La pareja contiene 30.1 en la proporción 119.0 / (0,79 · 80.0), que en P1 es un quinto. A mano:

        0,89 × 0,05 × 0,2 × 1,36 · 10¹⁸ GeV ≈ 1,2 · 10¹⁶ GeV

## 5. Los puntos resueltos (R13763, R13764, R13765)

104.0 no entra en ninguna ecuación F hasta ocho campos. Solo cambia D. Resuelvo F a ocho campos y D otra vez, partiendo de P1 y P2, con 60 cifras.

| Punto | Valores se mueven | Suelo del protón, GeV | Error de fuerzas sin margen | Margen mínimo | Empujón de doce campos (*) |
|---|---|---|---|---|---|
| P1 (control) | – | 8,3 a 8,7 · 10⁹ | 1,2 a 1,6 | 2,1 a 2,4 | 0 |
| **P1, 104 = 0,05** | 0,99 a 1,02 | **1,2 a 1,3 · 10⁸** | 1,4 a 1,5 | 1,8 a 2,0 | 8 · 10⁻⁶ |
| P1, 104 = 0,2 | 0,88 a 1,28 | 6,2 a 6,8 · 10⁷ | 1,1 a 1,4 | 1,7 a 2,0 | 2 · 10⁻⁴ |
| P2, 104 = 0,05 | 0,99 a 1,02 | 1,8 · 10⁸ | sin hacer | sin hacer | 1 · 10⁻⁵ |
| P2, 104 = 0,2 | 0,85 a 1,30 | 9,0 a 9,2 · 10⁷ | 0,8 a 1,3 | 1,3 a 1,7 | 3 · 10⁻⁴ |
| **P2, 104 = 0,2, 56 = 0,01** | 0,16 a 2,3 | **9,7 a 9,9 · 10⁷** | **0,3 a 0,7** | **1,0 a 1,2** | 2 · 10⁻³ |

(*) Sobre 104.0, con un número de 0,3, sorteado. Fuerzas a m_S = 1,5 · 10⁸ GeV.

- **Control:** el mismo programa sin 104.0 da el suelo de `core-m1sheet`, 8,3 a 8,7 · 10⁹ GeV.
- **Probé diez puntos** y los diez están en el fichero. Los otros cuatro: P1 con 56 = 0,02 (suelo 1,0 a 1,1 · 10⁸; 0,4 a 1,0) y tres en los que intento frenar el empujón. Dos de estos suben el suelo a 3 · 10⁸, y no pasan.
- **Bajar 56.0 aligera la pareja Q**, como pedía R13663. En el punto de la derecha pesa de 0,4 a 1,7 · 10¹⁶ GeV.
- **Ahora la pareja d más ligera es otra,** 105.0 con 81.0, de unos 10¹⁵ GeV. No se nota en el protón.
- **Lo que manda en el suelo es la misma pareja,** ya pesada. La siguiente aporta unas cinco veces menos en k.
- **Masas ligeras:** las nueve son distintas de cero, y siguen sin parecerse a las medidas. En el punto de la derecha el segundo quark up tiene acoplo 0,4, casi un segundo top, y en P1 con 104 = 0,05 el quark b se mezcla casi del todo con la primera familia. *Aquí 104 no ayuda.*

## 6. El precio (R13766)

        W ⊃ c · (3.0 · 48.0 · 52.0 · 61.1 · 109.0 · 104.0)²

- Es el producto más corto con todos los campos encendidos que contiene 104.0. El siguiente tiene 16 campos.
- **No lleva 60.0.** Por eso rompe también la protección de `core-m1ten` y `core-small60` con 60 apagado: allí 104.0 no se puede añadir gratis.
- En la ecuación de 104.0 está solo hasta 15 campos. Encender un campo pequeño más no basta: los productos cortos de 104.0 (62.0 · 70.1 · 107.0, y otros tres) piden dos campos apagados a la vez. *No lo he probado.*
- La regla exacta de ceros no lo cubre, porque lleva más de dos campos girados.
- **Contra B**, el de diez campos: como término de W es de 20 (P1, 104 = 0,05) a 3 · 10⁵ veces mayor. Pero B se concentra en 118.0, que es muy pequeño: allí empuja 2 · 10⁻⁵ en P1. *Con 104 = 0,05 los dos empujan parecido; con 104 = 0,2 manda el nuevo.*
- A diez campos, F(33.0) y F(0.1) nacen solo con 104.0. Las absorberían 83.0 y 69.2 con valores pequeños (*por cargas, sin resolver*).

## 7. ¿Pueden los quarks ligeros esquivarla? (R13767)

La pareja toca a la materia ligera en dos sitios, con tres campos y número exacto: 50.0 con (up 36 · electrón 99) o (up 98 · electrón 38), y 22.0 con (up 42 · d 127).

1. **Por clases, no.** Las siete d del bloque ligero tienen la misma clase. Nada prohíbe el acoplo.
2. **La matriz elige** 21.0, 30.0 y 127.0 como d ligeras, casi puras. Las dos primeras no tocan la pareja con cuatro valores o menos. *La culpable es 127.0.*
3. **127.0 es ligera por el octeto.** Su masa más corta, 105.0 · 127.0, lleva 118.0, que se hizo pequeño para bajar el octeto.
4. **Aunque pesara no bastaría.** Poniéndole a mano 10¹⁷ GeV, 81.0 ocupa su sitio y toca la pareja por 74.0. El suelo baja de 8,5 · 10⁹ a 2,5 – 5,4 · 10⁹.

**Un atajo que sí suma:** 30.1 casi no toca a los quarks ligeros (cuatro valores); 22.0, sí. Cuanto mayor es 119.0 frente a 80.0, más 30.1 hay en la pareja: más masa por 104.0 y menos acoplo.

## 8. Las hermanas (R13768)

De los datos guardados de `core-proton`, no recalculado. Sus suelos más bajos no vienen de una pareja más pesada: en M61 pesa 2 a 5 · 10¹³ GeV y en M62 de 3 · 10¹² a 10¹⁵, entre lo mismo y unas 400 veces la de M1. Vienen de los acoplos. En M1 el proceso u u d e sale ya con tres campos en cada lado. En M61 y M62 es cero hasta tres valores, y con siete queda entre 25 y 10⁶ veces por debajo del de M1. En M56 no aparece hasta siete. *Lo que M1 no tiene es una prohibición de u u d e corto, no una pareja pesada.* La clase exacta que lo prohíbe allí no la he buscado.

## 9. Correcciones

- **R13664 y `core-m1sheet`, sección 5: hay que corregirlas.**
  - «44.0 es la única puerta que he visto»: su número es cero.
  - «No hay nada más corto con un solo campo nuevo»: sí, 104.0, con un valor. Aquel informe miró las columnas 22.0 y 102.0, y no 30.1.
  - La casilla 50.0 · 22.0 tiene 13 valores con los 37 campos. Los productos de 9 llevan uno de los tres campos pequeños inducidos.
- **R13665 y R13422, «en M1 no caben»:** vale para los 37 campos. Con 104.0 encendido, sí caben.
- **R13669:** a los problemas de M1 hay que añadir que curar la pareja cuesta un empujón de doce campos.

## 10. Límites

- El suelo cuelga de la vara de `core-proton` y del techo de un error, 1,5 · 10⁸ GeV. En P1 con 104 = 0,05 el margen es de solo 1,2.
- Un sorteo del equilibrio por punto; ocho de las masas. Un lazo, sin umbrales de la cuerda.
- Productos con 104.0 hasta seis valores (los de todos los campos encendidos, hasta 17). A los que lo llevan no les he pasado la regla de ceros en las masas ni en el protón: cuentan todos.
- Las listas de masas de partida llegan a nueve valores más las tres mayores de cualquier longitud (`core-m1sheet` usó una lista más larga). El control sale igual.
- Los productos más cortos de cualquier longitud salen de un programa entero con reloj; hasta nueve campos los confirma el segundo programa.
- **Ejecutado:** todas las órdenes de `core_dpair.py`, y `ruff`. Ni pytest ni Lean.

## 11. Propuestas para el registro

| ID | Title | Status |
|---|---|---|
| R13760 | In M1 the d-type mass matrix splits into a 4 x 7 block, which holds the three light d quarks, and a 4 x 4 block; the lightest extra pair is the row 50.0 with one mixture of 22.0 and 30.1, whose direct entry needs 13 values of the 37 fields and class 2 of the rule of R13280, which none of the 37 has | numerical listing by selection rules |
| R13761 | Among products of one or two values of any neutral field of M1, only 104.0 gives that pair a mass by itself (50.0 30.1 104.0, exact coefficient -0.891) | exact table of W; complete listing |
| R13762 | The products 46.0 22.0 44.0 119.0 and 46.0 30.1 44.0 80.0 of M1 have zero coefficient, so 44.0 does not cure the pair (corrects R13664) | exact table of W |
| R13763 | 104.0 enters no F equation of the 37-field points of M1 to eight fields; with it on, D = F = 0 to eight fields is solved from P1 and P2 with V below 1e-113 and 22 generators broken | numerical, one draw of the drawn coefficients |
| R13764 | With 104.0 = 0.05 at P1 the pair weighs 1.2e16 GeV and the proton floor falls from 8.5e9 to 1.2e8 - 1.3e8 GeV, under the Higgs ceiling 1.5e8; the forces pass at factor 3 and need 1.8 to 2.0 | numerical, eight draws, one loop |
| R13765 | At P2 with 104.0 = 0.2 and 56.0 = 0.01 the floor is 9.7e7 to 9.9e7 GeV and the forces miss by 0.26 to 0.71 without margin (3 of 8 draws under 0.5, least factor 1.0 to 1.2) | numerical, eight draws, one loop |
| R13766 | The price: the twelve-field product (3.0 48.0 52.0 61.1 109.0 104.0)^2 is allowed with every field on and without 60.0, and it is alone in the equation of 104.0 to 15 fields; coefficient not computed | selection rules, two programs; open |
| R13767 | The light d quarks of M1 cannot avoid the pair: no class forbids it, and a mass of 1e17 GeV put by hand on 127.0 lowers the floor only to 2.5e9 - 5.4e9 GeV | numerical, two draws |
| R13768 | The lower proton floors of M61, M62 and M56 come from the lack of short u u d e couplings, not from a heavier d pair | numerical, stored data |
| R13769 | Verdict: M1 can have forces, Higgs and proton at one point solved to eight fields, at the price of R13766 | VERDICT, provisional |

R13770 a R13779 quedan libres.

## 12. Siguiente paso

**Decidir el producto de doce campos.** Dos vías, la primera más barata:

1. Contar, con el programa entero de `core_pairtest.py`, si 62.0 y 107.0 (o las otras tres parejas de campos) pueden absorberlo sin dejar otra ecuación sola.
2. Buscar si el número se anula: el producto es un cuadrado perfecto, y quizá una simetría lo ataca.

**Mapa.** M1: *candidata, primera; con el campo 104 encendido el protón y el Higgs caben y las fuerzas necesitan solo un factor 1,2; pendiente un empujón nuevo de doce campos, además del de diez*.

— opus-5.5-high (Opus 5.6)
