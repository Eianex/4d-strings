**Decisión en 4D que cambia: M1 no pasa a encabezar. Con sus propias masas tampoco junta las tres fuerzas. M1, M56 y M60 quedan a la par: ninguna de las tres describe hoy nuestras fuerzas en su punto guardado. M56 sigue siendo la cuerda de trabajo por las familias, no por las fuerzas.**

**Lo primero que falla:** en M1, las fuerzas. El error es de 1,9 a 2,3 con cada masa a un factor 3 de la suya, y se admite 0,5. Es el menor de las tres cuerdas (M56: 4,3 a 4,4; M60: unas 10), pero no pasa.

# core-forces1: ¿se juntan las tres fuerzas en M1 con sus propias masas?

> **Nota del 30 de diciembre de 2026, integración 81.** **PRECISIÓN:** M1 no falla por las fuerzas como cuerda, solo en este vacío (`core-m1both`, R13267). Gauginos a 3 TeV con m_S por encima de 2,4 · 10⁸ GeV no dan la masa medida del Higgs (R13284).

> **Nota del 30 de diciembre de 2026, integración 79.** **PRECISIÓN** (`core-fair1`): las filas de M1 describen su vacío de 35 valores, no la cuerda. Hay otro punto, de 37 valores, con las nueve masas, mezcla y tres neutrinos ligeros; allí las fuerzas fallan por 2,0 a 2,3 y el protón pide de 1,3 · 10⁹ a 4,2 · 10⁹ GeV. En revisión.

> **Nota del 30 de diciembre de 2026, integración 78.** Registrado como R12820 a R12830; un autor. **PRECISIÓN:** «en su punto guardado» son los puntos de trabajo. Dos equilibrios más antiguos, con masas generadas, sí juntan las fuerzas: R7824 (0,10 a 0,34) y R7833 (4 de 8 sorteos). Solo resuelven términos de hasta siete campos, con coeficientes en parte sorteados, y fallan en el Higgs, el up y los neutrinos. **CORRECCIÓN** (`core-octet`, R12882): la regla de los ceros no se había aplicado a los dos productos del octete; los saltaba. Ya están calculados y no son cero.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R12820 a R12830, solo propuestas. Rama `opus-5.5-high/core-forces1`. Un autor, sin revisar, nivel árbol y un lazo. Programa: [core_forces1.py](../scripts/core_forces1.py). Salidas: [core_forces1.txt](../data/core_forces1.txt) y [core_forces1.json](../data/core_forces1.json). M1 = 551D40AD725A en su vacío guardado de 35 valores. No se han buscado otros vacíos ni se ha ajustado ninguna masa.

## 1. Una página para el propietario

**La pregunta.** Medimos tres fuerzas con intensidades distintas. Una cuerda dice que, a su escala, las tres son la misma. Entre medias están las partículas de más que trae cada cuerda, y su masa decide si las tres llegan juntas. Antes dejábamos que cada masa valiera lo que hiciera falta. Eso siempre sale bien y no prueba nada. Aquí uso las masas del propio punto.

**Paso 1. Qué hay que corregir.** Uso 1 ÷ intensidad: cuanto mayor, más débil la fuerza. Sin partículas de más, y con las supercompañeras a 2,5 TeV, a la escala de la cuerda se llega con

        hipercarga × 3/5:  22,2      débil:  26,0      color:  27,9

Tendrían que ser iguales. Sobran 3,8 en la débil y 5,7 en el color.

**Paso 2. Quién empuja.** Toda partícula cargada baja ese número, y más cuanto más ligera es. Cada una empuja a las suyas:

| Pareja de más | hipercarga × 3/5 | débil | color | ¿Ayuda? |
|---|---:|---:|---:|---|
| Octeto de color | 0 | 0 | 3 | sí, al color |
| Triplete débil | 0 | 2 | 0 | sí, a la débil |
| Quark doble Q | 0,2 | 3 | 2 | sí, a las dos |
| Quark d | 0,4 | 0 | 1 | al color, poco |
| Doblete L | 0,6 | 1 | 0 | a la débil, poco |
| Leptón e | 1,2 | 0 | 0 | no: separa |

**Paso 3. Una coincidencia bonita.** El color pide un octeto de 3,3·10¹² GeV. La fuerza débil pide un triplete de 3,4·10¹² GeV. *Es la misma masa.* M1 trae justo un octeto y un triplete, y en ella pesan lo mismo. Un solo número arreglaría las dos diferencias. M56 no trae ninguno de los dos.

**Paso 4. Lo que M1 da de verdad.** El octeto y el triplete solo reciben masa de productos de nueve valores o más. Parecía que eso los haría ligeros. No: varios de esos valores son grandes, y la estimación sale entre 7·10¹⁷ y 3·10¹⁸ GeV. Eso es la escala de la cuerda, así que ya no empujan. Harían falta 10¹⁵ GeV o menos: *unas mil veces menos.*

**Paso 5. El resultado, lado a lado.**

| Qué se permite a las masas | Error en M1 | Error en M56 | Error en M60 |
|---|---|---|---|
| Las del punto | 2,7 a 3,5 | 5,5 a 5,6 | 10 a 11 |
| **Un factor 3 arriba y abajo** | **1,9 a 2,3** | **4,3 a 4,4** | no calculado |
| Un factor 10 arriba y abajo | 1,4 a 1,7 | 3,1 a 3,3 | 7,3 a 7,6 |
| Un factor 100 | 0,3 a 0,6 | 1,6 a 1,8 | no calculado |
| Libres hasta las supercompañeras | 0 | 0 | 0 a 1,5 |

*Se admite 0,5. El 0 de la última fila no vale: con esa libertad también cabría una fuerza fuerte de 0,06 a 0,39, y se mide 0,118.*

**Paso 6. El protón.** Lo que lo rompe por la vía rápida está prohibido en M1 a todo orden. Queda una vía lenta, que pide supercompañeras de más de 10⁸ a 6·10⁸ GeV. Cabe con las fuerzas tal como las probamos, así que no es lo primero que falla.

**Conclusión: a la par.** M1 es la que menos falla en las fuerzas, y su fallo se concentra en un solo número. Pero deja sin masa al up, al down, al electrón y al muon, y no mezcla quarks. M56 da masa a todas las familias y falla más en las fuerzas.

**Qué añade a la ley 26 → 10 → 4.** Nada. Es una prueba de laboratorio.

## 2. La tabla de las tres cuerdas (R12830)

*M56 y M60: resultados guardados, no rehechos. `core-forces56` hace esa parte y no estaba publicado al cerrar. Las fuerzas de M60 vienen de `core-baryon60` @ su rama, aún sin registrar.*

| | **M1** (35 valores) | **M56** (28 valores) | **M60** (Azc) |
|---|---|---|---|
| ¿Solo nuestras fuerzas? | **sí, exactamente 12** (R12662) | sobre la materia, sí; quedan SO(8) y una oculta (R12661) | no: queda el número bariónico; con E y G′ encendidos, 12 y tres ocultas (R12663; propuesta R12723) |
| ¿Cargas enteras? | **sí, a toda masa** (R7151) | no: medias cargas sueltas y pesadas | no: medias cargas, seis dobletes ligeros |
| ¿Fuerzas con sus masas? | **no: 1,9 a 2,3** | **no: 4,3 a 4,4** (R12407) | **no: unas 10**; 7 con un factor 10 (propuesta R12729) |
| Protón | vía rápida prohibida a todo orden; vía lenta, supercompañeras de 10⁸ GeV o más | paridad; 2·10⁶ GeV o más (R12088, R12407) | en estimación, con un hueco estrecho para E |
| ¿Higgs ligero? | **por simetría** | a mano | a mano |
| ¿Familias con masa? | no: up, down, electrón y muon a cero; mezcla de quarks trivial (R8177, R10165) | **sí las tres**; charm / top 0,55 en vez de 0,003 | no: up a cero, tau y muon demasiado ligeros |
| Neutrinos | dos a cero (R10164) | **tres ligeros por estructura**, demasiado ligeros (R12463) | dos o tres a unos 115 GeV hasta cuatro campos (R12466) |
| ¿Puede abrir más dimensiones? | probable, D = 6 (R12611) | sí, D = 5 | sí, D = 6 |
| Ecuaciones del vacío | hasta diez campos, coeficientes sorteados desde cinco | hasta cuatro, exactos | hasta ocho; con E y G′, hasta cuatro |

**¿Quién encabeza? Nadie: a la par.** M1 gana en cuatro filas (fuerzas de más, cargas, Higgs y menor error). M56 gana en las dos que tocan a las familias. La simetría que da a M1 su Higgs ligero es la misma que borra masas y mezclas (R10165, R10166). Ese fallo no se arregla moviendo el punto. El de las fuerzas podría arreglarse.

## 3. Impuesto, observado, deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| M1, su vacío de 35 valores, gauginos y higgsinos a 3 TeV, m_S | **IMPUESTO** | – |
| Tres intensidades en M_Z; vida del protón | **OBSERVADO** | – |
| A la escala de la cuerda, 1/α₃ = 1/α₂ = (3/5) · 1/α_Y | **DEDUCIDO** de los niveles (2, 2, 10/3) | *a mano, exacto a nivel árbol* |
| Octeto y triplete a la misma masa cerrarían las dos diferencias | **DEDUCIDO** | *a mano, un lazo* |
| Octeto y triplete pesan igual en M1 | calculado en un término de seis campos (R7685) | *supuesto en los de once* |
| Masas de 8 a 10 de las 18 piezas, según el sorteo | **DEDUCIDO** | *coeficientes calculados* |
| Masas de las otras, octeto y triplete incluidos | **estimación de tamaño** | *coeficientes sorteados* |
| El error de 1,9 a 2,3 | **DEDUCIDO** de esas masas | *numérico, ocho sorteos* |

## 4. A mano: qué tienen que hacer las tres (R12820, R12821)

Un nivel 2 dice que 1/α = 2 × (el número de la cuerda). La hipercarga lleva 10/3 = 2 × 5/3, y por eso el factor 3/5.

- Sin parejas: 1/α a la escala de la cuerda, 5,4·10¹⁷ GeV, y masa que arreglaría cada diferencia por separado.

| m_S | gauginos | (3/5) Y | débil | color | octeto solo | triplete solo |
|---|---|---:|---:|---:|---|---|
| 2,5 TeV | 2,5 TeV | 22,2 | 26,0 | 27,9 | 3,3·10¹² | 3,4·10¹² |
| 10⁷ GeV | 3 TeV | 25,0 | 28,9 | 30,6 | 3,9·10¹² | 2,2·10¹² |
| 10⁹ GeV | 3 TeV | 26,5 | 30,5 | 32,1 | 4,6·10¹² | 1,9·10¹² |
| 10⁹ GeV | 10⁹ GeV | 27,3 | 34,6 | 36,1 | 5,2·10⁹ | 7,3·10⁷ |

- **Se juntan** con octeto, triplete y Q ligeros. **Se separan** con parejas e ligeras. Las d y L ayudan a una fuerza y estorban por la hipercarga.
- La igualdad de las dos masas es mejor cuanto más bajas y juntas están las supercompañeras. A 10⁹ GeV todas juntas ya no se cumple.
- *No reclamo novedad:* R10163 ya encontró una masa común de 7·10¹¹ a 2·10¹³ GeV. Lo nuevo es la cuenta corta.

## 5. Las parejas de más y sus masas (R12822 a R12824)

M1 trae 16 parejas, un octeto y un triplete. Orden = número de valores del producto que manda.

| Pieza | Orden | Masa (GeV), ocho sorteos | ¿Calculada? |
|---|---|---|---|
| Q (1) | 1, y de 5 a 7 con el mismo tamaño | 3·10¹⁶ a 10¹⁷ | no: los términos largos la doblan |
| d (8) | casi todas a 1 o 2; la más pesada mezcla 1, 4 y 5; una a 3 o más | 2·10¹⁵ a 2·10¹⁸ | de cuatro a seis sí, según el sorteo |
| e (2) | 1 y 1 | 5·10¹⁷ y 7·10¹⁷ | sí |
| L (5) | 1 y 2; las otras tres de 5 a 9 | 1·10¹⁶ a 5·10¹⁷ | dos sí, tres no |
| Octeto y triplete | 9 | 7·10¹⁷ a 3·10¹⁸ | no: estimación |

**Los ceros primero.** He pasado la regla exacta de los ceros (R7972) a los términos de masa con hasta siete valores. Nadie lo había hecho con los cargados de M1.

        322 términos  =  76 cero exacto  +  82 sin cero encontrado  +  164 que la regla no cubre

- Los que no cubre llevan cuatro campos de torsión o más.
- Quitar los 76 cambia las masas en un factor 1,13 como mucho. *No mueve el resultado.*
- **Control:** los 18 términos de uno y dos valores, calculados y distintos de cero, no los mata la regla.

**El octeto.** Mandan dos productos, de 9 y 10 valores. La regla no los anula, en el octeto ni en el triplete. Uno es 0.3 · 0.4 · 1.0 · 2.0 · 3.0 · 4.1 · 31.0 · 65.0 · 86.0, y vale 5·10⁻⁴. *Nadie ha calculado su coeficiente.* La lista de productos de 9 a 11 valores se cortó por tiempo, así que puede faltar alguno.

## 6. Las fuerzas, lado a lado (R12825 a R12827)

Convenio de `core-check70`: un lazo, m_S para los escalares, error máximo de 1/α en M_Z, ocho sorteos.

| m_S · gauginos | Masas del punto | Factor 3 | Factor 10 | Factor 100 | Libres | Solo octeto = triplete libre |
|---|---|---|---|---|---:|---|
| 2,5 TeV · 2,5 TeV | 2,9 a 3,3 | 1,9 a 2,3 | 1,4 a 1,7 | 0,3 a 0,6 | 0 | 0,05 a 0,5 |
| 10⁷ GeV · 3 TeV | 2,9 a 3,4 | 1,9 a 2,3 | 1,4 a 1,7 | 0,3 a 0,6 | 0 | 0,02 a 0,4 |
| 10⁸ GeV · 3 TeV | 3,0 a 3,5 | 1,9 a 2,2 | 1,4 a 1,7 | 0,3 a 0,6 | 0 | 0,2 a 0,5 |
| 10⁹ GeV · 3 TeV | 2,7 a 3,5 | 2,0 a 2,2 | 1,4 a 1,7 | 0,3 a 0,6 | 0 | 0,2 a 0,8 |
| 10⁹ GeV · 10⁹ GeV | 4,8 a 5,4 | 4,0 a 4,2 | 3,4 a 3,7 | 2,3 a 2,6 | 0 | 0,8 a 1,0 |

- **El suelo de «valor ÷ 10» tampoco pasa.**
- **Dejar libre solo el octeto, con el triplete igual,** casi cierra las fuerzas. Con lo demás dentro de un factor 3, basta que pese entre unos 10¹¹ y 10¹⁵ GeV. *Esa masa se elige; no sale del punto.*
- **¿Qué fuerza fuerte admitiría cada libertad?** Con el octeto libre y el resto en su punto, de 0,10 a 0,12: es estrecho y contiene el 0,118. Con lo demás a un factor 3, de 0,08 a 0,17. Con todo libre, de 0,06 a 0,39.
- 1/α en la cuerda: de 22 a 28. Es débil.

**Controles.**

1. La misma función, con las 41 parejas de M56, da 5,6 · 4,4 · 3,2 · 1,7. Son los números guardados de `core-check70`.
2. En ocho casos guardados de `m1-joint`, otro programa a dos lazos da de 2,0 a 3,3 y este de 2,1 a 3,4 en los mismos.
3. En los otros tres ceros de ese conjunto (sorteos 2, 3 y 4), con factor 3, el error es de 1,2 a 1,95. *También fallan.*

## 7. El protón (R12828)

- **Vía rápida** (u d d, Q L d, L L e): prohibida por la simetría del conjunto a todo orden (R8171).
- **Vía lenta:** u u d e, permitido por clases desde dos valores, y Q Q Q L, desde cuatro. Entre campos ligeros el término directo de u u d e es cero en los órdenes calculados. Manda el intercambio de quarks d pesados, con acoplos de tres campos de 0,7 a 0,9.
- **Tamaño:** de 23 a 705 ÷ (1,36·10¹⁸ GeV). En M56 es de 0,007 a 0,01 ÷ (escala de la cuerda): de mil a decenas de miles de veces menor.

| Supercompañeras | m_S mínima, mayor acoplo | Con un factor 0,04 por cambiar de familia |
|---|---|---|
| Gauginos a 3 TeV, escalares a m_S (el convenio de M56) | 10⁸ a 6·10⁸ GeV | 2·10⁷ a 10⁸ GeV |
| Todas a m_S | 5·10¹¹ a 10¹³ GeV | 2·10¹⁰ a 6·10¹¹ GeV |

- El factor 0,04 es una estimación *heurística* de `m1-joint`.
- Con el convenio de M56, protón y fuerzas dejan de chocar entre sí: a 10⁹ GeV el protón pasa y las fuerzas fallan por 2,0 a 2,2, casi igual que a 2,5 TeV.
- *Aviso:* en M1 el up, el down, el electrón y el muon no tienen masa, y no se sabe quién es quién. Tomo siempre el mayor acoplo, así que es pesimista.

## 8. Correcciones

1. **R10162, «fuerzas y protón nunca juntos»:** sigue siendo cierto que no pasan juntos, pero el choque entre ambos depende de poner todas las supercompañeras a la misma masa. Con gauginos a 3 TeV desaparece. Lo que falla entonces son las fuerzas solas.
2. **R8177 y R10160:** contaban 76 términos de masa que son cero exacto. El cambio es de un 13 % como mucho.
3. **A `core-levels`, sección 5:** «fuerzas y protón en el mismo punto: 4 de 8 sorteos» en el punto viejo de R7833 no se ha rehecho con un suelo para cada masa. No debe usarse para comparar.
4. **A mi primera lectura:** esperaba un octeto ligero por llevar nueve valores. No lo es: el orden no basta cuando los valores son de 0,3 a 0,6.

## 9. Límites

- Un autor. Un solo vacío, con un sorteo de los coeficientes del potencial y ocho de los acoplos con carga. Los otros tres sorteos, solo como control.
- «Sin cero encontrado» no demuestra que el término no sea cero: la prueba se corta por tiempo.
- Desde cinco campos el tamaño supone un factor 2,5 por campo, casi el mismo convenio que en M56. Con valores de 0,4, cada valor de más multiplica por 1: la serie no converge deprisa. La masa del octeto es la más insegura.
- Las masas se toman con el acoplo fijo 1,12. Entre 1/α de 22 y 28 cambia menos de un 10 %.
- Sin umbrales de la cuerda en mi cuenta; el programa a dos lazos sí los lleva y da lo mismo.
- En M1 la masa de los higgsinos nace a la escala m_S. Ponerlos a 3 TeV con m_S = 10⁹ GeV es una elección más, la misma que en M56.
- La comparación de protones usa tamaños de operadores, no vidas medias completas.
- **Ejecutado:** todas las órdenes de `core_forces1.py`, cada una de menos de un minuto, y `ruff` sobre ese archivo. Ni pytest ni Lean. `zeros`, `heavy`, `masses` y `proton` necesitan los archivos de trabajo de `m1-joint`; las demás, solo el JSON.

## 10. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12820 | At levels (2, 2, 10/3) the string asks 1/alpha_3 = 1/alpha_2 = (3/5) 1/alpha_Y; without extra pairs they arrive as 27.9, 26.0, 22.2 (partners at 2.5 TeV), so colour and weak force must be pushed down and hypercharge not | numerical, one loop, by hand |
| R12821 | With partners at 2.5 TeV an octet alone mends colour at 3.3e12 GeV and a weak triplet alone mends the weak force at 3.4e12 GeV: one common mass closes both differences | numerical, one loop; shorter form of R10163 |
| R12822 | M1, 35 values: 76 of the 322 mass terms of the extra Q, d, e, L pairs with up to seven values vanish exactly, 164 are not covered by the rule; removing them changes no mass by more than a factor 1.13 | numerical, symmetry of the integral (R7972) |
| R12823 | M1, 35 values: 8 to 10 of the 18 extra pieces, by draw, get their mass within 10 per cent from computed three- and four-field terms; the Q pair, two to four d, three L, the octet and the weak triplet are size estimates | numerical |
| R12824 | The octet and the weak triplet of M1 start at nine values, yet their size estimate is 7e17 to 3e18 GeV; the zero rule does not kill the two leading terms, whose coefficients are not computed | heuristic for the size |
| R12825 | M1 with its own masses misses the three forces by 1.9 to 2.3 in 1/alpha within a factor 3 and by 1.4 to 1.7 within a factor 10, for m_S from 2.5 TeV to 1e11 GeV with gauginos at 3 TeV at most; cut 0.5 | numerical, eight draws |
| R12826 | The miss of 0 with every mass free in M1 would also fit any strong coupling from 0.06 to at least 0.39 | numerical |
| R12827 | With only the common mass of octet and weak triplet free M1 misses by 0.02 to 0.8 and admits a strong coupling of 0.10 to 0.12; with the rest within a factor 3 it needs that mass at about 1e15 GeV or below, some thousand times under the estimate | numerical, one mass chosen |
| R12828 | M1, 35 values: u u d e by exchange of heavy d pairs asks m_S above 1e8 to 6e8 GeV with gauginos at 3 TeV, and 5e11 to 1e13 GeV with every partner at m_S; the forces, not the proton, fail first in the first case | numerical size, pessimistic |
| R12829 | The running of core_forces1.py reproduces the stored misses of M56 (4.4, 4.3, 4.4 within a factor 3) and agrees with the two-loop program within 0.4 on eight stored cases of M1 | numerical, control |
| R12830 | No stored point of M1, M56 or M60 joins the three forces with its own masses (about 2, 4 and 10); the three are level and the forces do not choose the working string | verdict, uses R12407 and the proposal R12729 |

R12831 a R12839 quedan libres.

**Mapa.** M1: **abierta**, sin cambio; nota nueva: las fuerzas fallan por unas 2 unidades con sus masas, el menor fallo de las tres. M56: **candidata**, sin cambio. M60: **abierta**, sin cambio.

## 11. Siguiente paso

Un solo cálculo, no una búsqueda: *el coeficiente del producto de nueve valores 0.3 · 0.4 · 1.0 · 2.0 · 3.0 · 4.1 · 31.0 · 65.0 · 86.0 en la masa del octeto, y el de diez valores que lo acompaña.* Son integrales de once y doce campos, con dos de torsión como mucho. Si los dos son cero, el octeto bajaría a unos 5·10¹⁵ GeV en la estimación, todavía algo por encima de lo que hace falta. Si no lo son, las fuerzas de M1 fallan en este punto sin salida. Ninguno de los dos casos arregla las familias. Por eso no lo pondría por delante de M56.

— opus-5.5-high (Opus 5.6)
