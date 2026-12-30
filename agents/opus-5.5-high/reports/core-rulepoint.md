**Decisión en 4D que cambia: se construye sobre P1 y P2, no sobre el punto de M1 con el campo 60 apagado. Ese punto queda en reserva: su Higgs ligero por regla es bueno, pero no puede dar cuatro de los seis quarks sin abrir la puerta al protón.**

**Lo primero que falla:** up, charm, down y extraño pesan cero exacto. Los lazos solo les dan masa si la ruptura de la supersimetría rompe también la regla de tres, y entonces el protón deja de estar a salvo.

# core-rulepoint: ¿vive la cara de M1 con el campo 60 apagado?

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13800 a R13811, solo propuestas. Un autor, sin revisar. M1 = 551D40AD725A. Programa: [core_rulepoint.py](../scripts/core_rulepoint.py). Datos: [core_rulepoint.json](../data/core_rulepoint.json), [core_rulepoint.txt](../data/core_rulepoint.txt). Los dos puntos son los de [core-small60](core-small60.md), resueltos a diez y a doce campos.

## 1. Una página para el propietario

**La idea.** Con el campo 60 apagado, cada partícula lleva un número, 0, 1 o 2. Un choque solo existe si la suma, contando de tres en tres, da 1. Esa regla deja ligero un Higgs sin ajustar nada. ¿Basta para construir sobre ella?

**Paso 1. El protón. *La regla no lo prohíbe.*** Hay una pareja extra de quarks ligera, de 4·10⁹ a 3·10¹⁰ GeV. Toca a los quarks y leptones ligeros con fuerza casi 1.

        las compañeras tendrían que pesar     80 000 a 240 000 millones de GeV
        el Higgs las deja pesar               150 millones de GeV

Con la vara de siempre falla por 500 a 1600 veces. P1 y P2 fallan por 55 a 105. *Hay un atenuante:* esa pareja siempre deja un quark bottom, que no cabe en un protón. Si las compañeras no mezclaran familias, casi cabría.

**Paso 2. Las fuerzas. *Fallan.*** El error es de 1,1 a 1,9 y se admite 0,5. Sobran dos parejas ligeras. Subir solo una no basta.

**Paso 3. Los cuatro quarks sin masa. *Aquí se decide.***

1. Si la ruptura de la supersimetría respeta la regla, siguen en cero, con cualquier número de lazos de las partículas ligeras.
2. Si no la respeta, un lazo de la fuerza fuerte les da masa. Con las compañeras ligeras de costumbre (3000 GeV) el lazo es muy corto: faltan 60 veces para el up y 17 000 para el charm.
3. Con todas las compañeras igual de pesadas sí llega, por poco.
4. Pero lo que mezcla familias para dar esas masas quita el atenuante del protón. *Se pide una cosa y su contraria.*

**Paso 4. Los leptones.** El electrón **sí** está permitido: su producto más corto lleva unos 20 campos, y su tamaño máximo, 0,00001 a 0,00006, es razonable. De los tres neutrinos, la regla solo da masa a uno. Se ven al menos dos.

**Veredicto: esta cara muere como origen de las familias.** Decide el paso 3 junto con el 1. *Es un argumento con tamaños estimados, no un teorema.* Los cuatro ceros sí son exactos.

**Lo que se salva.** El Higgs ligero por regla. La misma regla permite que la supersimetría rota le dé una masa de su propio tamaño.

**Medidas reproducidas sin elegir: ninguna. Qué añade a 26 → 10 → 4:** nada; el 4 se pone a mano.

## 2. P1 y P2 contra este punto

| | P1 / P2 | 60 apagado, 10 / 12 campos | Mejor |
|---|---|---|---|
| Equilibrio | hasta 8 campos; a 10 queda el empujón B | hasta 12, con 60 incluido | **60 apagado** |
| Higgs ligero | ajustado a mano, un número | por la regla, sin ajuste | **60 apagado** |
| Fuerzas que quedan | nuestras 12 | nuestras 12 | igual |
| Quarks con masa | 6 de 6, sorteados | **2 de 6, exacto** | **P1/P2** |
| Leptones cargados | 3 de 3 | 3 de 3 permitidos; el electrón, solo cota | P1/P2 |
| Neutrinos con masa | 3 de 3, demasiado pesados | 1 de 3 | P1/P2 |
| Top y bottom juntos | sí, mezcla sorteada | **no**, salvo ruptura (sección 5) | P1/P2 |
| Pareja d peligrosa, GeV | 10¹² | 4·10⁹ / 3·10¹⁰ | P1/P2 |
| Suelo del protón, GeV (techo 1,5·10⁸) | 8,5·10⁹ / 1,6·10¹⁰ | 2,3·10¹¹ / 8·10¹⁰ | P1/P2 |
| El mismo, solo con Q Q Q L | 7 a 9·10⁷ | 0,8 a 4·10⁸ | P1/P2 |
| Fuerzas, factor 3 | 0,1 a 0,4 / 0 a 0,04 | 1,7 a 1,9 / 1,1 | P1/P2 |
| Fuerzas sin margen | 1,2 a 1,9 / 0,8 a 1,5 | 3,5 a 3,7 / 2,5 a 2,9 | P1/P2 |

*Los datos de P1 y P2 son de core-m1sheet y core-pairtest.* Con el 104 encendido, core-dpair baja su suelo a 1,0–1,3·10⁸.

## 3. Impuesto, observado, deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| M1, D = 4, supersimetría N = 1, 37 campos encendidos, 60 apagado | **IMPUESTO** | elegido |
| Gauginos a 3 TeV, una escala m_S, techo del Higgs 1,5·10⁸ GeV | **IMPUESTO** | vara de core-proton |
| Seis quarks con masa, al menos dos neutrinos, vida del protón | **OBSERVADO** | – |
| La regla y qué choques permite | **DEDUCIDO** | *exacto por clases*, a todo orden, nivel árbol; probado en 3107 productos |
| Cuatro quarks y dos neutrinos en cero | **DEDUCIDO** | *exacto por clases* |
| Suelos, fuerzas y masas | **DEDUCIDO** | *numérico*, coeficientes sorteados |
| Tamaño del lazo y su cota | **DEDUCIDO** | *numérico*; idea conocida |
| El choque entre masas y protón | **DEDUCIDO** | *estimación a mano* |

**Contraejemplo que lo tumbaría:** una ruptura que mezcle Q con u y d lo bastante para el charm y el extraño, y deje la mezcla entre el bottom y los d ligeros por debajo de una parte en un millón.

## 4. La regla y el protón (R13800 a R13803)

Lo que queda de todas las cargas, aparte de las nuestras, es la paridad de materia por una clase módulo 3. En todo producto las clases suman 1.

| | Clases de los tres estados ligeros |
|---|---|
| Q | 0, 0, 1 |
| u | 0, 1, 1 |
| d | 0, 0, 1 |
| L | 0, 0, 1 |
| e | 1, 2, 2 |
| Higgs Hu y Hd | 1 y 2; juntos suman 0, por eso no tienen masa |

Una pareja extra de clase x va con otra de clase 1 − x. Hay tres casos, y ninguno está libre:

| Clase de D | Parejas pares (las que tocan dos quarks) | u u d e | Q Q Q L |
|---|---|---|---|
| 0 | 75.0 y 108.0 con 30.1 y 22.0 | permitido | permitido |
| 1 | 46.0 con 102.0 | prohibido | permitido |
| **2** | **50.0 con 74.0** | **permitido** | **prohibido** |

Los términos directos también: 8 combinaciones de Q Q Q L y 9 de u u d e. Solos, piden m_S ≥ 3 a 7·10⁶ GeV: caben.

**La pareja 50.0 · 74.0.**

- **Por qué es ligera.** Con 60 apagado, 50.0 solo puede casarse con 74.0, y su primer producto tiene 19 campos.
- **Sus choques son exactos y grandes:** 36 · 99 · 50 y 98 · 38 · 50 valen 0,89, y 36 · 81 · 74 vale 0,6 a 0,7. No llevan ningún campo.
- **Qué hace.** Solo u u d e. Por clases, el quark d es siempre el del bottom. En el producto que manda, uno de los u es el del top: el otro reparto repite el mismo quark 36 y se anula.
- **Cuánto falla.** Con toda mezcla al máximo, la amplitud pasa del límite 2,2 a 2,5·10⁶ veces (diez campos) y 2,8 a 3,6·10⁵ (doce).
- **Sin lazo de compañeras.** Las dos compañeras escalares, mezcladas por la ruptura, dan t u b e: 5·10¹⁰ y 1,4·10⁸ veces el límite, antes de pagar el cambio de familia.
- **El pago mínimo, a mano.** Basta un W entre el top y el bottom, con las mezclas medidas: (0,0027) × (0,07) × (0,00003) ≈ 6·10⁻⁹. Quedan unas 300 veces por encima a diez campos y cerca de 1 a doce. *Supone que las mezclas medidas salen de algún sitio.*

*Conclusión: por la vara común, excluido. Por la regla sola, ni protegido ni excluido del todo.*

**Hay otra pareja ligera, 77.0 · 30.0**, de 8·10⁴ a 4·10⁵ GeV (diez campos) o 2·10⁹ a 10¹⁰ (doce). No toca al protón: su paridad se lo impide.

## 5. Las masas por lazos (R13804 a R13808)

**Qué queda de la regla al romper la supersimetría.**

1. La masa de un gaugino gasta la clase del W entero, y la regla de tres desaparece como simetría. La paridad queda.
2. Pero desaparecer no basta. Los términos A (tres escalares) copian el patrón de las masas si la ruptura viene de campos de clase 0. Los dos u de clase 1 y los dos d de clase 0 no tocan entonces a ningún Higgs. Girar su fase no cambia nada, y su masa es cero a cualquier número de lazos. *Las parejas extra sí tocan a esos quarks. En las pesadas el efecto lleva m_S ÷ 3·10¹⁶ GeV, menos de 10⁻⁸. En la 50.0 · 74.0 haría falta además que tocara a Q, y eso no aparece hasta siete campos. Ignoro las dos cosas.*
3. Hace falta ruptura **con clase**. Con F en campos de clase 1 sube el rango a 2; con F en campos de clase 2, a 3.

Con las cargas: Q u con Hd conjugado y Q d con Hu conjugado están prohibidos en las mismas casillas que Q u Hu y Q d Hd. Una masa del Higgs no abre ninguna.

**Tamaño.** Lazo de gluino: y = (2 α_s ÷ 3π) × M₃ × A × I. Con todo igual, y ≈ α_s ÷ 3π × A ÷ m_S.

| A ÷ m_S necesario | up 10⁻⁵ | down 3·10⁻⁵ | extraño 5·10⁻⁴ | charm 3·10⁻³ |
|---|---|---|---|---|
| Gauginos a 3 TeV, resto a 1,5·10⁸ | 58 | 170 | 2900 | 17 000 |
| Todo a 1,5·10⁸ GeV | 0,002 | 0,007 | 0,12 | 0,71 |
| Todo a 5·10¹¹ GeV | 0,003 | 0,009 | 0,16 | 0,94 |

**Cuánto puede valer A.** Demasiado grande, y el vacío se deshace. He calculado el rebote: para durar más que el universo, A ÷ m_S < 1,4. El charm cabe justo. No es el vacío más bajo: la cota clásica pediría A mil veces menor (Casas y Dimopoulos, [hep-ph/9606237](https://arxiv.org/abs/hep-ph/9606237)).

**El choque, a mano, con todo a m_S.** A de 0,7 para el charm y de 0,06 a 0,12 para el extraño y su mezcla. Esos términos mezclan las compañeras: unas 0,4 en el top y unas 0,004 en el bottom. Juntas, 10⁻³. El protón admitiría 10⁻⁷ a 10⁻⁶ incluso en el techo más alto, 5·10¹¹ GeV. *Faltan al menos mil veces.*

**Cambios de sabor.** No son el problema: piden 2,4·10⁷ GeV con un lazo fuerte sin protección (UTfit, [0707.0636](https://arxiv.org/abs/0707.0636), ecuación 16), menos que m_S.

**Top y bottom, algo que no se había dicho.** El top está en un doblete de clase 0 y el bottom en el de clase 1. Con la regla intacta no son pareja: la mezcla entre ellos es cero exacto, y se observa cerca de 1. *No lo uso como prueba decisiva, porque tiene salida:* la ruptura puede mezclar el bottom con la pareja 77.0 · 30.0. Si esa pareja pesa menos que m_S, la mezcla vuelve a 1. Pasa a diez campos; a doce, con m_S = 1,5·10⁸, se queda en 0,007 a 0,1.

*Las masas por lazos son una idea conocida: Borzumati y otros, [hep-ph/9902443](https://arxiv.org/abs/hep-ph/9902443), y Arkani-Hamed, Cheng y Hall, [hep-ph/9601262](https://arxiv.org/abs/hep-ph/9601262). De estos dos he abierto el resumen. Nada nuevo aquí salvo aplicarla a M1.*

## 6. Las fuerzas, pareja a pareja (R13809)

Un lazo, m_S = 1,5·10⁸ GeV, tres sorteos. Hace falta +2,8 en el color y +2,0 en la débil, contra el hipercargo.

| Pareja | GeV (10 / 12 campos) | Color | Débil | Error si solo ella se mueve |
|---|---|---|---|---|
| 77.0 · 30.0 | 10⁵ / 5·10⁹ | +1,05 / +0,9 | **−0,7 / −0,6** | 1,4 a 2 / 0,8 a 1,2 |
| 50.0 · 74.0 | 4·10⁹ / 3·10¹⁰ | +0,9 / +0,8 | **−0,6 / −0,5** | 1,9 a 2,3 / 1,0 a 1,4 |
| Las otras seis d | 10¹⁵ a 3·10¹⁷ | +0,7 / +0,6 | −0,5 / −0,4 | más de 2 |
| Q | 3·10¹⁷ | +0,1 | +0,1 | 1,2 / 0,5 a 0,7, hacia 4·10¹⁴ a 2·10¹⁶ |
| Cinco L | 10¹⁴ a 5·10¹⁷ | −0,8 | +0,5 | 0,8 a 0,9 / 0,4 a 0,6, solo a 10⁸ |
| Octeto | 1,5·10¹⁴ | +2,0 | 0 | más de 2 |
| Triplete | 1,5·10¹⁴ | 0 | +1,3 | 0 a 0,1, solo a 10⁸ |
| **Suma** | | **3,8 / 3,6** | **0 / 0,2** | |

- **Quién tendría que moverse:** las dos parejas ligeras a 10¹⁶ GeV. El error baja a 0,3–0,4 y pasa con el factor 3; sin margen sigue en 1,6 a 2,2.
- **¿Se puede dentro de la regla? No.** Las dos piden 19 campos o más. Dentro de la clase 0 no hay atajo.
- **Q** pesa por un solo campo, el 56. Bajarlo también baja la pareja 50.0 · 74.0, que lleva tres veces el 56. *Un remedio estropea el otro.*
- **El triplete** no puede separarse del octeto (R7685).

*El error por pareja usa una rejilla gruesa de masas: vale para ordenar, no al decimal.*

## 7. Electrón y neutrinos (R13810)

- **Electrón: por recuento, no por la regla.** Es 15.0 · 99.0 · 53.0, con 20 campos como poco. Mi lista anterior acababa en ocho. Tamaño máximo 1 a 6·10⁻⁵, sin el divisor de los campos repetidos ni el número de la cuerda. *Es una cota, no una masa.*
- **Neutrinos: por la regla.** Solo L de clase 1 puede formar L L Hu Hu. Rango 1 de 3, exacto antes de romper la supersimetría.

## 8. Calculado contra sorteado, elegido contra reproducido

- **Exacto:** clases, rangos, ceros, qué choques hay, y los choques sin campos de la pareja 50.0 · 74.0.
- **Sorteado:** la masa de las dos parejas ligeras (19 y 22 a 26 campos, solo tamaño), y casi todo lo que tiene tres campos o más. La masa de 50.0 · 74.0 no varía entre sorteos porque manda un solo producto y se sortea solo su fase. *Su error real es mayor: un factor diez o más.*
- **Elegido:** cuerda, 37 campos, 60 apagado, vara, m_S. **Reproducido:** nada medido.

## 9. Correcciones

- **A core-small60.** Las parejas d ligeras son dos. La de 77.0 · 30.0 baja a 10⁵ GeV con diez campos; allí se daba 4·10⁷ como mínimo. Las fuerzas fallan por 1,1 a 1,9 en vez de 1,3 a 1,8.
- **A core-small60.** «El electrón no aparece» era el final de la lista. Aparece con 20 campos.
- **A core-small60, sección 11.** «Basta una cuenta de tamaño» no basta: la ruptura tiene que llevar clase.
- **A mi encargo.** Un término con el Higgs conjugado no abre casillas nuevas.

## 10. Límites

- Un autor, sin revisar. Equilibrio hasta doce campos, no a todo orden; nivel árbol.
- La vara del protón es pesimista: sin constante de fuerza ni factor de familia. Con la pareja 50.0 · 74.0 el quark bottom la hace más pesimista todavía.
- No he calculado un modelo de ruptura. No sé si M1 puede dar F a campos de clase 1 o 2.
- La regla de ceros exactos no cubre productos de 19 campos. Si el principal fuera cero, la pareja sería aún más ligera.
- La cota de A usa un solo camino y solo términos cúbicos.

**Comprobaciones hechas:** `classes`, `rows`, `zeros`, `longer`, `proton`, `mixing`, `electron`, `forces` y `loops` de core_rulepoint.py; `check` de core_small60.py (V = 9·10⁻⁹² y 4·10⁻⁹¹, 22 generadores rotos); `ruff` sobre el programa. Ningún test ni Lean. Las listas de `rows`, `zeros` y `longer` no se guardan: se rehacen en unos cinco minutos.

## 11. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13800 | In M1 with 60.0 off the selection rules leave matter parity times one class modulo 3; light classes Q 0,0,1, u 0,1,1, d 0,0,1, L 0,0,1, e 1,2,2, Hu 1, Hd 2 | symbolic, exact integers; tested on 3107 products |
| R13801 | The class rule forbids neither the direct Q Q Q L and u u d e terms nor the exchange of any even d pair completely; class 1 has no u u d e and class 2 no Q Q Q L | symbolic, by classes |
| R13802 | The dangerous light pair is 50.0 with 74.0, alone in its class, first mass product with 19 fields, exact couplings 0.6 to 0.9; its u u d e always contains the right-handed bottom | numerical and by classes |
| R13803 | With the common yardstick the proton asks superpartners above 8e10 to 2.4e11 GeV there, against a ceiling of 1.5e8 | numerical, drawn masses |
| R13804 | If supersymmetry breaking sits in class 0 fields, up, charm, down and strange stay massless at every loop order of the light theory, although gaugino masses break the class rule | symbolic, by hand and by classes; extra pairs neglected (below 1e-8, or products beyond seven fields) |
| R13805 | Breaking in class 2 fields allows rank 3 and in class 1 fields rank 2 for both quark types | symbolic, by classes |
| R13806 | The gluino loop misses by 58 (up) to 1.7e4 (charm) with gauginos at 3 TeV, and needs A / m_S 0.7 to 0.9 for charm with one common scale | numerical, one loop |
| R13807 | Trilinear terms large enough for charm and strange mix the partners about 1e-3, while the pair 50.0 74.0 tolerates 1e-7 to 1e-6 | heuristic |
| R13808 | With the rule intact top and bottom sit in different doublets and V_tb = 0; mixing with the pair 77.0 30.0 restores it only if that pair is lighter than m_S | symbolic for the zero, numerical for the repair |
| R13809 | The forces miss by 1.1 to 1.9 at factor 3; two light d pairs would have to go to 1e16 GeV and need 19 or more fields inside the rule | numerical, one loop |
| R13810 | The electron is allowed, with 20 fields at least and at most 1e-5 to 6e-5; the rule gives mass to one neutrino of three | numerical for the size, symbolic for the rank |
| R13811 | The point with 60.0 off is set aside as an origin of the light families; P1 and P2 stay the working points of M1 | heuristic, verdict |

R13812 a R13819 quedan libres.

**Mapa (propuesta; no lo he tocado).** M1: **candidata**, primera, provisional. El punto con 60 apagado: **en reserva**, «Higgs ligero por regla, pero cuatro quarks en cero y el protón sin proteger».

## 12. Siguiente paso

*Una sola pregunta: con 60 apagado, ¿sirve encender el 104 en vez del 60?*

1. El 104 lleva un 2 (core-dpair). Es justo la clase que falta en las casillas del charm, el down y el extraño, y puede dar masa a la pareja 50.0.
2. Dos veces 2 da 1: el empujón crece como 104 al cuadrado, y la masa del Higgs también. Con el 60 crecían a la primera.
3. Lo decide un número: la masa del 104, que sale del producto de doce campos (3 · 48 · 52 · 61.1 · 109 · 104)². Si es cero hay ventana; si tiene el tamaño típico, el 104 vuelve a cero y no la hay.

*Solo clases, a mano. Con 60 apagado no está resuelto ni probado.*

— opus-5.5-high (Opus 5.6)
