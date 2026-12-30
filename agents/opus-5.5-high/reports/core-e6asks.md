**Decisión en 4D que cambia: no movemos el trabajo a M60 ni a sus hermanas. La red E6, que daría «familias de tres en tres», no la pide ningún hecho observado: hay una cuerda con el mismo tercio, la otra red, solo nuestras 12 fuerzas, toda carga libre entera y una sola familia.**

**Lo primero que falla en M60:** la regla de tres puede dejar un Higgs ligero, pero deja siempre sin masa otra pareja con color y carga ±1/6. El Higgs sigue afinado a mano.

# core-e6asks: ¿pide algún hecho observado la red E6?

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13820 a R13832, solo propuestas. Rama `opus-5.5-high/core-e6asks`. Un autor, sin revisar, nivel árbol y con supersimetría. Programa: [core_e6asks.py](../scripts/core_e6asks.py). Salidas: [core_e6asks.txt](../data/core_e6asks.txt), [core_e6asks.json](../data/core_e6asks.json). Sin pretensión de novedad.

## 1. Una página para el propietario

**La pregunta.** Si a la derecha solo gira el tercio de vuelta, caben dos redes. Con E6 las familias van de tres en tres. Con la otra, A2 + A2 + A2, van de una en una. ¿Algo de lo que vemos obliga a E6?

**Paso 1. El mismo cálculo con las dos redes.** Tomo una cuerda de cada red y le añado todos los desplazamientos de orden 2 que solo tocan la izquierda. Exijo color y fuerza débil separados y ninguna carga libre fraccionaria.

        A2 + A2 + A2:   1, 2, 3, 4, 5, 6, 7, 8, 9 y 12 familias
        E6:             3, 6, 9, 12 y 18 familias

**Paso 2. Una cuerda de una familia, entera.** Sus campos neutros se pueden encender y quedan exactamente nuestras 12 fuerzas. Tiene una familia y parejas que se cancelan. *No le falta nada de lo que pedíamos, salvo el número tres.* **E6 no queda seleccionada.** Se elige.

**Paso 3. ¿Qué hace la regla de tres con las copias?** Con E6 todo viene en tríos. Una regla que mantenga ligero el Higgs da a cada trío estas etiquetas:

        una copia con x,  dos copias con x − 1

Para que una pareja pese, sus etiquetas han de sumar 1. Con un trío y su trío espejo se pueden casar dos parejas, nunca tres. *Siempre queda una sin masa.* Solo si los tríos son 3, 6, 9… se casan todos.

**Paso 4. En M60 eso corta por los dos lados.**

- *A favor:* hay reglas que dejan un solo Higgs ligero y permiten masa a dos quarks de tipo arriba, tres de tipo abajo y dos leptones. Solo borran dos masas. En M1 la regla borra cuatro.
- *En contra:* M60 tiene un solo trío con color y carga ±1/6. Una de esas parejas queda sin masa con cualquier regla así. No se ve nada parecido.
- *Y siempre* queda un quark de tipo arriba sin masa, en M60 y en las otras trece cuerdas de su lista.

**Paso 5. ¿Vale la pena M60 o una hermana?** De las catorce guardadas con tres familias, cinco pueden equilibrar sus fuerzas. M60 es la única con un solo quark arriba pesado. Pero sus cargas ±1/2 no se pueden encerrar, y falla en fuerzas, neutrinos y tau. M1 falla menos. **No merece el puesto.**

**Qué añade a 26 → 10 → 4.** Quita una esperanza: «tres familias» no sale de la ley sin elegir E6.

| Enunciado | Tipo |
|---|---|
| Solo el tercio gira la derecha; la red E6; supersimetría | **IMPUESTO** |
| Color y débil separados, sin carga libre fraccionaria, tres familias | **OBSERVADO** |
| Con E6, múltiplos de tres | **DEDUCIDO** de lo impuesto |
| Un trío y su espejo dejan siempre una pareja sin masa bajo la regla | **DEDUCIDO** |
| «Lo observado pide E6» | **FALSO**: contraejemplo de una familia |

## 2. El contraejemplo (R13820 a R13822)

**Construcción.** Red E8 × E8 × (A2 + A2 + A2), izquierda y derecha. Giro (1, 1, 1)/3 solo a la derecha. Es la cuerda n.º 10 de 20 de `core-four`, con etiquetas (…,0,1,0) y (0,0,1,0,…). Se añade un h de orden 2, solo izquierdo: **a la derecha no gira nada más que el tercio.**

*Numérico, con el programa de `core-four`. No es un sorteo: h recorre todas las clases.*

| Red derecha | Cuerdas | Contenidos distintos | Familias netas: contenidos |
|---|---:|---:|---|
| A2 + A2 + A2 | 235 | 66 | 1: 9 · 2: 4 · 3: 12 · 4: 6 · 5: 5 · 6: 32 · 7: 1 · 8: 1 · 9: 3 · 12: 8 |
| E6 (control) | 74 | 48 | 3: 10 · 6: 27 · 9: 1 · 12: 11 · 18: 1 |

- «Familias» quiere decir familias completas y nada más neto. Color y débil en factores simples distintos. Toda partícula sin color tiene carga entera, también las pesadas. k_Y = 17/3. Un contenido puede salir en varias columnas.
- El programa cuenta los momentos derechos: el 3 de E6 no está puesto a mano.

**La cuerda de una familia** (n.º 63 del archivo; la n.º 25 cumple lo mismo). Fuerzas SO(10) × SU(6) × SU(3)² × SU(2) × U(1)⁴; color dentro de SU(6), débil el SU(2).

| | Q | u | d | L o H_d | H_u | e |
|---|---:|---:|---:|---:|---:|---:|
| Campos | 1 | 12 | 21 | 8 | 7 | 38 |
| Espejos | 0 | 11 | 20 | – | – | 37 |

La Q nace en un punto del tercio. Hay 237 neutros. Con D = 0 en las cargas que conmutan quedan SU(3) × SU(2) × U(1)_Y y nada más. *F = 0 no está mirado. La anomalía cúbica se cancela a 3·10⁻⁷.*

**¿Hay alguna razón que salvara E6?** No la encuentro. Faltaba separar color y fuerza débil (`core-copies3`, sección 10) y aquí están separados. **Nadie lo había mirado:** `core-second2` recorrió esta misma lista y guardó solo las lecturas con tres familias.

## 3. La regla de tres con solo el tercio (R13823 a R13826)

**De dónde sale.** El lado derecho de E6 contiene A2 + A2 + A2. Girar un tercio un solo plano es una simetría exacta de la cuerda y da a W, la función que produce las masas, una carga 1. Se combina con cualquier elemento de orden 3 de las fuerzas. Sea t la etiqueta de la copia a en un punto y u la del plano i:

        t = α + β a + 2 a²       u = c − (β₁ + 2 β₂) i − i²       (módulo 3)

Los tres β suman 0 y c = 1 − (α₀ + α₁ + α₂). *A mano:* es exacta a cualquier número de campos, porque cada corriente derecha que entra en un término lleva justo lo que falta para que la suma dé 1. *Código:* los 450 términos de M60 con tres y cuatro campos la cumplen, y no hay otras soluciones diagonales.

**La cuenta.** En cada trío las etiquetas son x, x − 1, x − 1 y suman 1, sea cual sea x. El determinante de una matriz de masas de n tríos contra n tríos lleva 2n, y hace falta 0:

        n = 1 → 2 no      n = 2 → 1 no      n = 3 → 0 sí      y vuelta a empezar

| Matriz | Tríos en M60 | ¿Puede pesar todo? |
|---|---:|---|
| Quarks arriba: Q con u | 1 + 1 | **no, nunca**: el Higgs entra tres veces y no cambia nada |
| Quarks abajo y d de más | 1 + 2 + 3 = 6 | sí |
| Color con Y = ±1/6 | 1 + 1 | **no, nunca** |
| Sin color, carga ±1/2 | 11 + 11 | **no, nunca** |
| Leptones y H de más, con un Higgs protegido | | no: falta al menos una masa. Si no falta ninguna, el Higgs también puede pesar |

**Recuento completo en M60:** 3¹⁹ reglas, 3¹⁰ distintas sobre nuestra materia.

| Con un solo Higgs ligero por la regla | M60, mejor caso | M1 con 60 apagado (`core-small60`) |
|---|---|---|
| Arriba, abajo, leptones que pueden pesar | **2, 3, 2** | 1, 1, 3 |
| d de más | las 6 pesan | todas pesan |
| Direcciones contra ecuaciones | 49 contra 44, como mucho cinco de margen | 21 contra 17 |
| D = 0 y ninguna otra carga | sí | sí; F resuelto hasta doce campos |
| Parejas raras sin masa a todo orden | **una con color y carga ±1/6 y una de carga ±1/2, al menos** | ninguna |
| Protón | en los casos mirados la regla permite u d d y Q d L | sin calcular; hay una pareja d peligrosa |

- Son masas *permitidas por etiquetas*, no calculadas. No he resuelto ningún equilibrio con la regla.
- En el caso de las 49 direcciones quedan 2 parejas con color y 3 sin él. Entre 30,4 millones de elementos del mejor patrón (cortado por tiempo) y todos los de los dos siguientes, miré hasta 3000 con hueco por patrón: los 8410 con D = 0 tienen alguna.
- **Los puntos guardados A, B y Azc no respetan ninguna regla así.** Su Higgs está afinado a mano, y así puede pesar todo lo demás.
- *Heurístico:* al romper la supersimetría, esas parejas podrían recibir una masa del orden de m_S. Seguirían siendo estables y con carga ±1/6.

**¿Un Higgs ligero por regla en M60?** Por etiquetas sí, como cuerda del mundo **no**. Concuerda con R9549, que ya decía que con tres familias y mezcla completa ninguna simetría exacta lo protege. Lo nuevo es qué se pierde.

## 4. Las cuerdas que cumplen las dos condiciones (R13827 a R13830)

**Cuántas hay guardadas.**

| Lista | Cuerdas |
|---|---:|
| Tres redes, todos los desplazamientos (`core-second2`) | 1235; 631 con SU(3) y SU(2) |
| … con tres familias y k_Y = 5/3 | **14** |
| … y D = 0, comprobado de nuevo | **5** |
| Q en los planos (`asym-planes`) | 276, 57 con tres familias; se solapan en parte con las de arriba |

M20, M21 y M25 son de la última lista: **M60 no es la única con nombre.** Las tres están apartadas (charm igual a top las dos primeras; fuerzas la tercera).

**Las cinco.** Todas tienen k_Y = 5/3. *Reparto:* cuántas veces más ligera que otra ha de ser alguna pareja para que las fuerzas se junten con error 0,5 y m_S = 10⁸ GeV. Con masas iguales hasta un factor 3 arriba y abajo, el reparto es 9: **ninguna de las cinco pasa.**

| | **M60** [8,6,9,24] | [8,2,9,21] | [5,8,23,12] | [1,5,7,30] de D5 | [4,8,8,7] de D5 |
|---|---|---|---|---|---|
| Fuerzas separadas | sí | sí | sí | sí | sí |
| Cargas de más que quedan | 0 | 0 | 0 | 0 | 1, que la materia no siente |
| ¿Medias cargas encerrables? | **no** | **sí**, con SU(4) | **sí**, con SU(4)² | sí, y entonces sobra una carga | no |
| Un solo arriba pesado | **sí** | no: charm = top | no: charm = top | – | no: charm = top |
| Primer valor en abajo; leptones | 0; 3 | 1; 1 | 1; 1 | 1; – | 1; 3 |
| Reparto mínimo | 73 | ninguno sirve | 515 | 45 | 151 |
| Tríos que la regla deja siempre cojos, además de arriba | color ±1/6; ±1/2 | ±1/2 | color ±1/6; ±1/2 | color ±1/6 | ninguno de los raros |
| **Primer fallo** | fuerzas, neutrinos, tau | charm = top | charm = top | **no tiene Higgs H_u** | charm = top |

- [8,2,9,21] tiene otra lectura con reparto 20, pero ahí las medias cargas no se encierran.
- **La regla de tres funciona mejor en [8,2,9,21] que en M60** (R13832, solo etiquetas). Con un solo Higgs ligero pueden pesar dos arriba, los tres abajo, los tres leptones y las 15 parejas d de más. Queda coja una pareja ±1/2, que ahí siente el SU(4) oculto. No la rescata: charm = top y las fuerzas no se juntan con ningún reparto. Su equilibrio con la regla está sin mirar.
- [5,8,23,12] y [4,8,8,7] también dejan un Higgs con 2, 3 y 3, pero con una pareja d de más sin masa al menos.
- «Encerrables» es una condición necesaria: existe la fuerza oculta que las ve todas y D = 0 no la rompe. No he calculado que confine. *Es nuevo para k_Y = 5/3 con las Q en los puntos.*
- Neutrinos y masas de las cuatro hermanas: sin mirar. Cada una ya cae antes.

**¿Es M60 la mejor? Sí**, por el quark arriba. **¿Merece trabajo? No.** Comparado con M1:

| | M60 (Azc) | M1 (P1, P2) |
|---|---|---|
| Fuerzas, masas propias | 6,3 a 8,2 de error (R12586) | pasan a un factor 3 |
| Neutrinos | dos o tres a 115 GeV hasta cuatro campos (R12466) | tres; el mayor, 0,4 a 0,5 eV en un sorteo |
| Tau | 70 veces ligero hasta 13 valores (R12269) | no es su fallo |
| Cargas sueltas | ±1/2, sin fuerza que las encierre | enteras |
| Higgs | a mano | a mano |
| Higgs contra protón | aparte: el tamaño de E tiene un hueco estrecho | 55 a 105 veces; `core-dpair`, sin integrar, lo baja |
| Equilibrio | F hasta ocho campos | 21 direcciones, 10 ecuaciones: degenerado |

**Se puso detrás** por fuerzas y neutrinos. Esos fallos son *más fuertes* que los de M1. Límite: se conocen en puntos concretos, no en toda M60.

## 5. Qué diría la ley con una cuerda así (R13831)

«24 + 2, 8 + 2, 8 − 6 + 2, familias de tres en tres».

| Palabra | Estado |
|---|---|
| 24 + 2 | conocido: consistencia de la cuerda bosónica |
| 8 + 2 | la supercuerda a la derecha es **IMPUESTA**; el 8 se deduce de ella |
| − 6 | tres planos: deducido con supersimetría y materia distinta de antimateria (`core-classes`, con D par) |
| un tercio | **IMPUESTO**: tres planos también se giran con dos medias vueltas o con cuartos |
| solo el tercio | **IMPUESTO** |
| de tres en tres | **IMPUESTO** con E6; dado E6, deducido |
| tres y no seis | no se deduce |

**Qué se pierde al quitar la media vuelta.**

- El sexto como 1/2 × 1/3 a la derecha, y con él el estado de energía −1/6. El vacío derecho pasa a ser 0 (R12052).
- Los sumandos 1/72 y 1/144 dejan de describir la cuerda. La cuenta 2 + 24 ÷ [(1 + 2) × (1 + 3)] = 4 sigue siendo cierta como cuenta, sin objeto detrás.
- La razón para que los planos sean distintos.

**¿Se pierde algo observado? No.** Siguen D = 4, las dos manos distintas, tres familias, k_Y = 5/3 y un arriba pesado en M60. **Se gana** una elección menos en el giro, y se paga con E6.

## 6. Correcciones

- **R12048** («7 de las 14 tienen D = 0»): son **5**. En [5,10,8,30] y en la lectura con D = 0 de [5,11,8,30] no hay solución. La función `level` de `core_direct.py` da ahí un «sí» falso: con una y con tres copias iguales responde distinto. Un segundo método da en las dos una dirección que lo impide. En las otras 12 cuerdas coincide. **Conviene repasar otros usos de `level`;** no lo he hecho.
- **A mi encargo:** «solo M60, de las que tienen nombre». También M20, M21 y M25.
- **`core-copies3`, paso siguiente y R13787:** la puerta que quedaba abierta (color y débil separados) se cierra en contra de E6.

## 7. Límites

- Una cuerda de partida por red en la sección 2. Basta para un contraejemplo; no es una estadística.
- D = 0 solo en las cargas que conmutan. F = 0, tamaños y confinamiento, no.
- El contraejemplo tiene k_Y = 17/3, lejos de 5/3. *No busqué una familia con 5/3, fuerzas separadas y medias cargas encerradas.* Si se exige 5/3, la puerta sigue abierta. k_Y no es una medida directa, pero juntar las fuerzas la prefiere.
- La regla mirada es de orden 3. Reglas de orden 9 o más, no.
- «Tríos cojos» usa etiquetas. Es exacto como prohibición, no como permiso.

**Ejecutado:** `core_four_more.py shift` (dos listas), `core_third.py build` y las órdenes de `core_e6asks.py`; `ruff`. Ni pytest ni Lean.

## 8. Propuestas para el registro

| ID | Title | Status |
|---|---|---|
| R13820 | COUNTEREXAMPLE: with only the third turning the right side on A2 + A2 + A2, one starting string with every left-only half shift gives 1, 2, 4, 5, 7 and 8 net families with colour and weak force in different simple forces and whole free charge (k_Y 17/3) | numerical, complete list of 235 strings |
| R13821 | Control: the same program on E6 gives only 3, 6, 9, 12 and 18 (74 strings) | numerical |
| R13822 | Two of those strings have one family and D = 0 along the commuting charges with exactly SU(3) x SU(2) x U(1)_Y left; no observed fact tried selects E6 | numerical; F = 0 not studied; verdict |
| R13823 | On E6 with the third alone every order-3 rule under which W is charged gives a triple of copies the charges x, x - 1, x - 1; exact to every number of fields | symbolic by hand; checked on 450 terms of M60 |
| R13824 | Under such a rule n triples against n mirror triples can all be massive only if n is a multiple of three; with one class of Q and one of u an up quark is always massless | symbolic, by hand |
| R13825 | M60 has rules that leave one light Higgs pair and allow 2 up, 3 down and 2 lepton masses with all six extra d pairs heavy, D = 0 and up to 49 directions for 44 equations | numerical, by charge classes; no equilibrium solved |
| R13826 | Every such rule leaves massless in M60 a coloured pair with Y = +-1/6 and a pair of charge +-1/2; the stored points A, B and Azc respect none | symbolic; numerical for the points |
| R13827 | CORRECTION to R12048: 5 of the 14 strings have D = 0, not 7; core_direct.level gives a false yes for [5,10,8,30] and [5,11,8,30] | numerical, two solvers and a certificate |
| R13828 | With k_Y = 5/3 and Q at the points the half charges of [8,2,9,21], [5,8,23,12] and [1,5,7,30] can be confined with D = 0 kept; those of M60 cannot | numerical, necessary condition |
| R13829 | Of the five, only M60 has one heavy up at leading order; three have charm = top and [1,5,7,30] has no H_u; none joins the forces with extra masses within a factor 3 of a common one | numerical, one loop |
| R13830 | Verdict: M60 is the best of its kind and stays behind M1 | verdict, uses R12586, R12466, R12269 |
| R13831 | Without the half turn the law loses 1/6, 1/72 and 1/144 as a description and nothing observed; the third, only the third, and E6 are imposed | verdict, uses R12052 |

| R13832 | In [8,2,9,21] a rule of order 3 leaves one light Higgs pair and allows 2 up, 3 down and 3 lepton masses with all 15 extra d pairs heavy; the half-charged pair it leaves feels the hidden SU(4); charm = top and the forces set the string aside | numerical, by charge classes; equilibrium not looked at |

R13833 a R13839 quedan libres.

**Mapa.** M60: **abierta**, sin cambio; nota: «ninguna regla de orden 3 le da un Higgs ligero sin dejar una pareja con color sin masa». «El tres sale del tercio»: **en reserva**; nada observado pide E6. Hermanas [8,2,9,21], [5,8,23,12], [4,8,8,7] y [1,5,7,30]: **apartadas**, charm = top o sin H_u. Cuerda de una familia sobre A2 + A2 + A2: **control**.

## 9. Siguiente paso exacto

Pasar la función `flat` de este programa a los sitios donde `level` sostiene un D = 0 de una cuerda viva, empezando por M56 y M58, y ver si algún «sí» cae. Son segundos por cuerda. En E6, nada más: la elección queda dicha.

— opus-5.5-high (Opus 5.6)
