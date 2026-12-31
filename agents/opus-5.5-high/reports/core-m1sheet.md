**Decisión en 4D que cambia: el empuje de diez campos no es el único problema de M1. En P1 y P2 ya movidos, las tres fuerzas siguen pasando con el margen acordado (un factor 3 en cada masa) y siguen fallando sin él. El Higgs y el protón siguen sin caber a la vez con la vara de siempre. M1 no mejora ni cae.**

**Lo primero que falla:** la pareja d más ligera. Pesa unos 10¹² GeV donde harían falta unos 10¹⁶, y ella sola fija el suelo del protón.

# core-m1sheet: la hoja de M1 en P1 y P2, resueltos hasta ocho campos

> **Nota del 31 de diciembre de 2026, integración 96.** Los acoplos up con el Higgs 14.0 llevaban un coeficiente puesto a mano que, calculado, sale compatible con cero (R15562, R15567).

> **Nota del 30 de diciembre de 2026, integración 86.** Los fallos de las fuerzas estaban inflados por ir a saltos en la intensidad común (R13925). Sin saltos: P1 falla por 0,06 a 0,18 con factor 3 y por 1,2 a 1,3 sin margen; P2, por 0 y por 0,8 a 1,2. El suelo del protón de este informe es el de mezcla total de familias; con la que sale en M1 baja a 1,0 y 2,5 · 10⁹ GeV y sigue sin caber (R13887). La conjetura sin mezcla (R13667) queda sustituida por una cuenta (R13888).

> **Nota del 30 de diciembre de 2026, integración 85.** Corregida la sección 5: el campo 44.0 no abre ninguna puerta, sus dos números son cero (R13762). Sí hay algo corto con un solo campo nuevo: 104.0, por la columna 30.1, que aquí no se miró (R13761). «En M1 no caben» vale para los 37 campos. Con el 104 encendido, un segundo programa de la misma línea confirma el equilibrio hasta ocho campos, no un vacío (R13840 a R13849). Los fallos de las fuerzas de este informe salen de `core_forces1.best`, cuya rejilla los infla (R13845); no se han rehecho.

> **Nota del 30 de diciembre de 2026, integración 84.** Registrado como R13660 a R13669; un autor. Repetido solo `forces P1`, mismos números. `floor` no se repitió: necesita un archivo intermedio que no se guarda.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13660 a R13669, solo propuestas. Un autor, sin revisar. M1 = 551D40AD725A. Programa: [core_m1sheet.py](../scripts/core_m1sheet.py). Datos: [core_m1sheet.json](../data/core_m1sheet.json), [core_m1sheet.txt](../data/core_m1sheet.txt).

## 1. Una página para el propietario

**La pregunta.** P1 y P2 son dos puntos de equilibrio de M1. Al resolverlos mejor, sus valores se movieron (hasta un factor 1,6). Nadie había vuelto a mirar si allí siguen saliendo las fuerzas, las masas y el protón.

**Paso 1. La hoja.**

| | P1 | P2 | Hace falta |
|---|---|---|---|
| Fuerzas que quedan | 12 | 12 | 12 ✓ |
| Parejas de más con masa | 18 de 18 | 18 de 18 | todas ✓ |
| Masas de quarks y electrones | nueve | nueve | nueve ✓ |
| Error de las tres fuerzas, factor 3 | 0,1 a 0,4 | 0 a 0,04 | menos de 0,5 ✓ |
| Error sin margen | 1,2 a 1,9 | 0,8 a 1,5 | menos de 0,5 ✗ |
| Suelo del protón, GeV | 8,5 · 10⁹ | 1,6 · 10¹⁰ | menos de 1,5 · 10⁸ (Higgs) ✗ |
| Neutrino mayor (un sorteo) | 0,4 eV | 0,5 eV | cerca de 0,05 eV ✗ |
| Equilibrio | 8 campos | 8 campos | falla a 10 ✗ |

**Paso 2. Qué separa las tres fuerzas.** Cada pareja de más empuja las fuerzas. El octeto casi clava el color. *Lo que falta es empuje en la fuerza débil*: en P1 hace falta 2,0 y hay 1,0. Dos parejas lo arreglarían a la vez:

- la pareja Q, unas 15 veces más ligera
- la pareja d más ligera, unas 3500 veces más pesada

Con las dos cambios a mano, P2 pasa sin margen en 8 sorteos de 8, y P1 en 6 de 8. *Es una cuenta de prueba, no un punto de M1.*

**Paso 3. El protón pide lo mismo.** Su suelo lo pone un solo proceso: el intercambio de esa pareja d. Si pesara unos 10¹⁶ GeV, el suelo bajaría hasta el techo del Higgs. *Fuerzas y protón señalan la misma pareja.*

**Paso 4. ¿Puede?** Q sí: su masa sale de un solo valor (el 56.0), y apagándolo queda otra 8 a 12 veces menor. La d no, con estos campos: su masa más corta se hace con seis valores por un lado y diez por otro.

**Paso 5. ¿Y si el protón se ha juzgado con demasiada dureza?** Puede ser. El proceso que manda usa siempre dos quarks up *distintos*, uno de ellos el top o el charm, que no caben en un protón. Si las supercompañeras no mezclan familias, el suelo baja a 1,9 y 3,5 · 10⁸ GeV: rozaría el techo. *Argumento físico, sin calcular el lazo.*

**Elegido contra reproducido.** Elegido: la cuerda, 37 campos, P1 y P2, la masa del octeto, el 60.0, un Higgs ajustado, m_S y los gauginos. Medidas reproducidas: **ninguna**. **Qué añade a 26 → 10 → 4:** nada; el 4 está puesto a mano.

**Veredicto:** *equilibrio y también protón; las fuerzas, solo con margen.*

## 2. Impuesto, observado, deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| M1, D = 4, 37 campos, P1 y P2, un Higgs a mano, gauginos a 3 TeV | **IMPUESTO** | – |
| Las tres intensidades, la masa del Higgs, el límite del protón | **OBSERVADO** | – |
| Masas, fuerzas y suelos de la hoja | **DEDUCIDO** | *numérico, ocho sorteos; un lazo* |
| Lo que falta es empuje débil; Q y la d ligera lo dan | **DEDUCIDO** | *a mano y por código* |
| El suelo sale de un solo intercambio, con dos acoplos exactos | **DEDUCIDO** | *numérico; la masa de esa pareja es sorteada* |
| Rebaja del suelo sin mezcla de familias | conjetura física | *estimación a mano* |

*Contraejemplo que tumbaría lo principal:* que el coeficiente de 50.0 · 102.0 · (2.0 3.0 60.0 61.1 123.0 131.0) fuera mil veces mayor que el típico. No lo he calculado.

## 3. La hoja completa (R13660, R13661)

Partida: la solución de ocho campos de `core-pairtest` (sorteo 0, 11 ecuaciones a 10⁻¹⁶) más los tres valores pequeños que induce: 94.1, 87.1 y 124.0, entre 3 · 10⁻⁶ y 3 · 10⁻⁴. Los valores se movieron 0,75 a 1,56 veces en P1 y 0,61 a 1,31 en P2. Los tres pequeños no cambian ninguna masa pesada.

*Calculado:* el producto que manda tiene coeficiente exacto (uno o dos valores). *Sorteado:* tres o más. *Valores* = número de valores del producto que manda.

| Pareja | Valores | Coeficiente | P1, GeV | P2, GeV |
|---|---|---|---|---|
| Q | 1 | calculado | 1,8 a 2,1 · 10¹⁷ | 5,9 a 7,4 · 10¹⁶ |
| d, 1.ª a 4.ª | 2, 1, 2, 2 | calculado | 3,2 · 10¹⁷ a 2,7 · 10¹⁶ | 3,4 · 10¹⁷ a 2,2 · 10¹⁶ |
| d, 5.ª | 3 | sorteado | 1,4 a 2,9 · 10¹⁶ | 0,7 a 1,8 · 10¹⁶ |
| d, 6.ª | 3 (P1), 7 (P2) | sorteado | 0,8 a 1,2 · 10¹⁶ | 2,3 a 5,7 · 10¹⁵ |
| d, 7.ª | 8 | sorteado | 0,3 a 2,5 · 10¹⁵ | 0,2 a 1,7 · 10¹⁵ |
| **d, 8.ª** | 6 y 10, ver 5 | sorteado | **2,4 a 4,9 · 10¹²** | **1,1 a 2,2 · 10¹²** |
| e, las dos | 1, 1 | calculado | 4,1 y 3,0 · 10¹⁷ | 4,7 y 3,8 · 10¹⁷ |
| L, 1.ª | 1 | calculado | 4,6 · 10¹⁷ | 4,5 · 10¹⁷ |
| L, 2.ª y 3.ª | 3, 4 | sorteado | 1,8 · 10¹⁷ y 4 · 10¹⁶ | 6 · 10¹⁶ y 1,2 · 10¹⁶ |
| L, 4.ª y 5.ª | 4 y 5; 8 | sorteado | 0,2 a 3,2 · 10¹⁵ | 0,1 a 3 · 10¹⁵ |
| Octeto | 4 | calculado aparte (R7685) (*) | 1,0 a 1,2 · 10¹⁴ | 0,7 a 1,2 · 10¹⁴ |
| Triplete débil | 4 | el mismo (*) | 0,8 a 1,4 · 10¹⁴ | 0,8 a 1,2 · 10¹⁴ |

(*) Aquí va con el tamaño típico, unas 1,6 veces mayor que el calculado. Con el bueno, octeto y triplete bajarían igual.

*Ninguna pareja queda ligera.* El octeto ya no cumple estrictamente su cota de 10¹⁴ GeV: tras mover P1 hay un producto de 18 valores que llega a 2,9 · 10¹⁴ sin el divisor de los campos repetidos, y con él es despreciable.

| Masas ligeras (acoplos) | P1 | P2 | Coeficiente |
|---|---|---|---|
| up: 3.ª, 2.ª, 1.ª | 0,27–0,91; 4 · 10⁻⁴–0,08; 4 · 10⁻⁴–9 · 10⁻³ | 0,28–0,89; 0,004–0,22; 2 · 10⁻⁴–0,03 | sorteado, dominan 2 a 3 valores |
| down | 0,003–0,13; 0,002–0,02; 3 · 10⁻⁵–10⁻³ | 0,003–0,14; 3 · 10⁻⁴–0,007; 10⁻⁵–7 · 10⁻⁴ | sorteado, 2 a 11 valores |
| leptones | 0,006–0,03; 2 · 10⁻⁵–10⁻³; 10⁻⁹–3 · 10⁻⁶ | 0,003–0,01; 2 · 10⁻⁴–0,002; 2 · 10⁻⁷–7 · 10⁻⁵ | sorteado |
| Mezcla us (dato 0,22) | 0,09 a 0,15 | 0,29 a 1,0 | sorteado |

**De las nueve masas ligeras, ninguna está calculada.** El up más ligero sigue saliendo de 20 a 10 000 veces demasiado pesado respecto al top. El Higgs pide ajustar un número de 0,6 a 2,6 · 10¹⁵ GeV.

## 4. Las tres fuerzas y qué las separa (R13662, R13663)

Un lazo, gauginos a 3 TeV, cada masa entre un tercio y tres veces la del punto. Ninguna queda libre.

| m_S, GeV | P1, sin margen | P1, factor 3 | P2, sin margen | P2, factor 3 |
|---|---|---|---|---|
| 10⁷ | 1,2 a 1,5 | 0,20 a 0,28 | 0,9 a 1,3 | 0 |
| 1,5 · 10⁸ | 1,2 a 1,6 | 0,17 a 0,31 | 0,9 a 1,3 | 0 |
| 10¹⁰ | 1,5 a 1,9 | 0,11 a 0,21 | 1,1 a 1,5 | 0 a 0,02 |

- **Antes de mover** (`core-m1both`): 1,2 a 1,8 y 0,8 a 1,6 sin margen; 0,05 a 0,34 y 0 a 0,09 a un factor 3. *No cambia nada apreciable.*
- **Margen mínimo:** 2,1 a 2,4 en P1 y 1,3 a 1,7 en P2.
- **La prueba es floja:** con el factor 3 también pasaría una fuerza fuerte de 0,10 a 0,16 (P1) o 0,09 a 0,15 (P2). El dato es 0,118.

**El reparto.** Divido cada 1/α por su nivel para que las tres deban coincidir. Tomo el hipercargo como referencia (m_S = 1,5 · 10⁸ GeV):

| Empuje | color − hipercargo | débil − hipercargo |
|---|---|---|
| **Hace falta** | **+2,8** | **+2,0** |
| Octeto | +2,0 a +2,1 | 0 |
| Triplete | 0 | +1,3 a +1,4 |
| d más ligera | +0,6 | **−0,4** |
| Las otras siete d | +0,9 a +1,1 | −0,6 a −0,8 |
| Cinco L | −1,0 a −0,7 | +0,5 a +0,7 |
| Q | +0,15 (P1), +0,3 (P2) | +0,2 (P1), +0,5 (P2) |
| Dos e | −0,1 | −0,1 |
| **Suma P1** | 2,7 a 2,9 ✓ | **0,9 a 1,0** ✗ |
| **Suma P2** | 3,0 a 3,2 | **1,2 a 1,4** ✗ |

**Qué parejas hacen el error.** El color ya está. Falta cerca de 1 en la débil, y hay que ganarlo sin tocar el color. A mano, por cada factor e que se baja una masa:

        Q:  color +0,143   débil +0,223
        d:  color +0,048   débil −0,032

Bajar Q un factor e^a y subir la d un factor e^b deja quieto el color si 0,143 a = 0,048 b, o sea b = 3a. Entonces la débil gana 0,223 a + 0,032 · 3a = 0,32 a. Para ganar 1: a = 3,1 y b = 9,4. *Q 23 veces más ligera y la d 12 000 veces más pesada, en P1.* Con el límite de 0,5 basta algo menos:

| Cambio a mano, sin margen | P1 | P2 |
|---|---|---|
| ninguno | 1,2 a 1,6 | 0,9 a 1,3 |
| solo Q ÷ 15 | 0,6 a 1,1 | 0,8 a 1,2 |
| solo d × 3500 | 1,0 a 1,5 | 0,9 a 1,1 |
| **los dos** | **0,4 a 0,7** (6 de 8) | **0,3 a 0,5** (8 de 8) |

*Hacen falta las dos.* El triplete solo también serviría, unas 500 veces más ligero que el octeto, pero no puede: su producto dominante es el mismo, con el mismo coeficiente (R7685).

## 5. ¿Lo permite la estructura? (R13664)

**Q: sí.** Es el producto de un solo valor, 49.0 · 117.0 · 56.0. El siguiente tiene cuatro (28.0 · 48.0 · 70.1 · 119.0) y da 1,7 · 10¹⁶ GeV en P1 y 8 · 10¹⁵ en P2. *56.0 es, además, uno de los diez campos de B.*

**La d ligera: no con estos 37 campos.** Son dos filas (46.0 y 50.0) y dos columnas (102.0 y 22.0):

| | 102.0 | 22.0 |
|---|---|---|
| 46.0 | 2 valores: 3 · 10¹⁷ GeV | 10 valores o más: unos 10¹⁴ |
| 50.0 | 6 valores: 4 · 10¹⁵ | 9 valores o más: 0,5 a 1 · 10¹² |

La grande se lleva una combinación. A la otra le queda, a mano en P1,

        4 · 10¹⁵ × 2,5 · 10¹⁴ ÷ 3 · 10¹⁷ ≈ 3 · 10¹² GeV

Con un campo más encendido, 44.0, la casilla 46.0 · 22.0 se haría con dos valores (44.0 · 119.0), y la 50.0 · 102.0 con tres. No hay nada más corto con un solo campo nuevo hasta tres valores. 44.0 tiene su propia ecuación en el equilibrio: *no sé si se puede encender.* Es la única puerta que he visto.

## 6. Higgs contra protón (R13665 a R13667)

Convención de `core-proton`: acoplos hasta siete valores, masas hasta once, toda mezcla al máximo, sin constante de fuerza.

| | P1 | P2 |
|---|---|---|
| Suelo antes de mover (R13421) | 1,4 a 1,5 · 10¹⁰ | 2,1 a 2,2 · 10¹⁰ |
| **Suelo ahora** | **8,3 a 8,7 · 10⁹** | **1,5 a 1,6 · 10¹⁰** |
| Con el factor de familia 0,04 | 1,7 · 10⁹ | 3,0 a 3,2 · 10⁹ |
| Solo Q Q Q L | 6,5 a 7,0 · 10⁷ | 8,2 a 8,7 · 10⁷ |
| Techo del Higgs (un error; dos) | 1,5 · 10⁸; 2,4 · 10⁸ | igual |

**«En M1 no caben» sigue siendo cierto** en estos puntos, por un factor 55 a 105.

**Qué producto lo fija.** Uno solo, u u d e por el intercambio de la d ligera:

        (u · e · 50.0)  ×  (u · d · 22.0)  ÷  masa de la pareja

Los dos acoplos son de tres campos, exactos, 0,89 y 0,8. La siguiente pareja aporta 10⁻⁵ veces lo mismo. *No hay nada más que mirar: el suelo es la masa de esa pareja.* Para bajar al techo tendría que pesar unos 10¹⁶ GeV.

**Una duda seria sobre la vara (`heuristic`).**

1. M1 tiene tres quarks up a secas: 42.0 (casi todo top), 98.0 y 36.0.
2. El color obliga a que los dos up del término sean *distintos*. En M1 son 42.0 con 36.0, o 42.0 con 98.0.
3. Uno de los dos es pesado y no cabe en el protón. Un gaugino no lo cambia si las supercompañeras no mezclan familias.
4. Lo cambia la compañera del Higgs, pagando los acoplos del top y del tau y una mezcla: 0,85 × 0,015 × 0,04 ≈ 5 · 10⁻⁴.
5. El suelo va con la raíz: 1,9 · 10⁸ GeV en P1 y 3,5 · 10⁸ en P2. Con solo el canal del kaón, 1,2 y 2,2 · 10⁸. *Se rozan con el techo.*

Hay que suponer que las compañeras no mezclan familias, y nada en M1 lo garantiza. Tampoco he comprobado con qué leptón va cada up. *No lo uso para cambiar el veredicto.* Q Q Q L no tiene esta rebaja y ya cabe.

**Los tres valores pequeños importan aquí.** Suben Q Q Q L unas 10 veces en suelo (de 5 a 8 · 10⁶ a 7 · 10⁷ GeV en P1), seguramente porque abren 34.0 · 128.0 · 22.0 con 2.0 · 65.0 · 124.0 (no lo he aislado). No tocan u u d e.

## 7. Si se apaga un campo de B (R13668)

Por cargas. La columna de masas deja *quietos los demás valores*: es una tendencia, no una solución. `core-m1ten` (6bb2c235, R13620 a R13629) se publicó al cerrar esto y resuelve dos casos de verdad; donde coinciden, dice lo mismo.

| Campo | D = 0 | Ecuaciones que quedan con un término, hasta cuatro campos | Qué cambia en la hoja |
|---|---|---|---|
| 3.0 | **no** | – | caen dos parejas y el octeto |
| 48.0 | **no** | 79.0, 84.0 | caen cuatro parejas y el octeto |
| 60.0 | sí | ninguna | **caen dos o tres parejas** y seis masas ligeras |
| 131.0 | sí | ninguna | d más ligera a 10³–10⁴ GeV: protón mucho peor |
| 35.1 | sí | 7.0, 44.0, 84.0 | octeto diez veces más ligero, d cien veces más ligera |
| 56.0 | sí | 1.0 | **Q ocho a doce veces más ligera**; margen de P1 de 2,5–3,3 a 1,5–1,8; P2 algo peor |
| 118.0 | sí | 94.1, 7.0 | casi nada |
| 115.1 | sí | 0.3 | casi nada |
| **59.1** | sí | ninguna | casi nada; d a la mitad |
| **123.0** | sí | ninguna | casi nada; d hasta tres veces más ligera |

- **59.1 y 123.0** son los únicos que conservan la hoja y no dejan ecuación con un término hasta cuatro campos. Con ellos el protón empeora algo (hasta 1,8 veces en el suelo).
- **56.0** es el único que acerca las fuerzas, y solo en P1. Deja sola la ecuación de 1.0, que habría que compensar.
- En los diez casos siguen rotos los 22 generadores.
- *Ninguno arregla el protón.*
- **Con `core-m1ten`:** apagar 59 entero (59.1 y 59.2) no deja D = 0; aquí solo se apaga la mitad 59.1. Su punto con 131 apagado, ya resuelto, tiene la d ligera a 10³–10⁴ GeV, igual que mi tendencia: el protón lo descarta con esta vara. Su punto con 123 apagado se mueve hasta 3,7 veces, y su suelo hay que recalcularlo allí.

## 8. Elegido contra reproducido

| Elegido | Cuántos |
|---|---|
| La cuerda y los campos encendidos | 1 y 37 |
| 60.0 y el tamaño del octeto | 2 |
| Direcciones libres (`core-m1both`, a cuatro campos) | 38 reales sobre 74, contando las que no tienen efecto físico |
| Un Higgs, m_S, gauginos | 3 |
| **Medidas reproducidas** | **0** |

**Qué tiene M1:** 12 fuerzas, cargas enteras, nueve masas, todas las parejas pesadas, tres neutrinos, fuerzas a un factor 3. **Qué le falta:** equilibrio a diez campos, sitio para el Higgs y el protón, tamaños de las masas ligeras, fuerzas sin margen.

## 9. Correcciones

- **Integración 83 y `core-pairtest`, columna de P1 y P2 con (*):** ya está recalculada. El suelo del protón que citaba, 1,9 · 10⁹ GeV, es del punto de siete campos; con la vara común, en los puntos de ocho, es 8,3 · 10⁹ a 1,6 · 10¹⁰.
- **R13421** para P1 y P2: baja un factor 1,4 a 1,7 al mover los puntos. **R13424 y R13428** no cambian.
- **94.1 en P1:** aquí 6 · 10⁻⁶ y en `core-pairtest` 3 · 10⁻⁵ para el mismo sorteo. Sale de restar dos números casi iguales; no afecta a la hoja.

## 10. Límites

- Un solo sorteo del equilibrio por punto, ocho de las masas, uno de los neutrinos. Los sorteos no son un error estadístico.
- La regla de ceros se ha pasado a las masas d y a los acoplos hasta ocho valores: 12 ceros, quitados del suelo. De 456, 319 llevan demasiados campos girados y no los cubre. El producto de seis que manda en la d ligera no es cero por esa regla; su integral no está calculada.
- Un lazo, sin umbrales de la cuerda. El techo del Higgs es el de `core-m1scale`, no recalculado.
- La tabla del apartado 7 no resuelve ningún punto.
- **Ejecutado:** todas las órdenes de `core_m1sheet.py`; `masses` y `forces` de P2 dos veces, misma salida; `ruff`. Ni pytest ni Lean.

## 11. Propuestas para el registro

| ID | Title | Status |
|---|---|---|
| R13660 | At the eight-field solutions of P1 and P2 of M1 all 18 extra pairs are massive, the lightest a d pair at 1.1e12 to 4.9e12 GeV; eight have an exact leading coefficient, octet and weak triplet a computed one, eight drawn ones | numerical, eight draws |
| R13661 | There the nine light masses are all allowed and none has an exact leading coefficient | numerical |
| R13662 | There the three forces miss by 0.09 to 0.36 (P1) and 0 to 0.04 (P2) within a factor 3 of the point's own masses, and by 1.2 to 1.9 and 0.8 to 1.5 without margin; least margin 2.1 to 2.4 and 1.3 to 1.7 | numerical, one loop |
| R13663 | The miss is a lack of about 1.0 (P1) or 0.7 (P2) in weak minus hypercharge at equal levels while colour is met; a Q pair 15 times lighter with the lightest d pair 3500 times heavier closes it without margin in 6 of 8 and 8 of 8 draws | numerical, masses moved by hand |
| R13664 | The Q pair can drop 8 to 12 times by switching off 56.0, by its next product; the lightest d pair is a remainder of a 2 x 2 block with 2, 6, 9 and 10 values and no product of up to three values with one new field reaches its short entry 50.0 22.0 | numerical listing by selection rules |
| R13665 | Proton floor there 8.3e9 to 8.7e9 GeV (P1) and 1.5e10 to 1.6e10 (P2) against a Higgs ceiling of 1.5e8: no room, as in R13422 | heuristic sizes, eight draws |
| R13666 | One exchange sets that floor: the lightest d pair with two exact three-field couplings; at about 1e16 GeV for that pair the floor would reach the ceiling. Q Q Q L alone gives 6.5e7 to 8.7e7 GeV, under it | numerical |
| R13667 | If superpartners do not mix families the u u d e term needs a higgsino, and the floor falls to about 1.9e8 (P1) and 3.5e8 GeV (P2), touching the ceiling | conjecture, estimate by hand |
| R13668 | Of the ten fields of B only 59.1 and 123.0 can be switched off keeping D = 0, the 22 broken generators, every pair and no one-term equation to four fields; 56.0 brings the forces of P1 closer; none opens room for the proton | numerical, by charges; sizes with the other values not moved |
| R13669 | M1 stays first for work: its problems are the ten-field push and the Higgs against the proton; the forces pass only with margin | VERDICT, provisional |

R13670 a R13679 quedan libres.

## 12. Siguiente paso

1. **El lazo del protón con sus familias, para u u d e en M1.** Decide si M1 tiene sitio o no. Solo pide saber qué leptón acompaña a cada up y con qué mezcla. También afecta a M62.
2. **El punto de `core-m1ten` con 123 apagado:** pasarle esta hoja, sobre todo el suelo del protón (unos minutos con este programa).
3. No seguir con las fuerzas de M1 sin decidir antes si 44.0 puede encenderse.

**Mapa.** M1: *candidata, primera; en P1 y P2 las fuerzas pasan solo a un factor 3 y el protón pide compañeras 55 a 105 veces por encima del Higgs; la causa es una sola pareja d ligera*.

— opus-5.5-high (Opus 5.6)
