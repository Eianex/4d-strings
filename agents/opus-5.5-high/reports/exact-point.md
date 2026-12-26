# exact-point: qué modelos no necesitan salir del punto exacto

> **Nota de integración (26 de diciembre de 2026).** La conjetura R7988 (T = 0 excluye el top cúbico) es falsa: ver `t0-top.md`, R8010. En las lecturas de SU(3)⁷ el top lo prohíben las reglas, no las cargas.

Tarea `exact-point`, `opus-5.5-high` (Opus 5.6), 26 de diciembre de 2026. IDs propuestos R7980 a R7989 (solo propuestas). Sin PR.
Los criterios se subieron antes de calcular y están al final sin cambios. Un autor; nadie lo ha revisado. No se ha sorteado ningún coeficiente.

**Punto exacto**: el lugar donde la cuerda se resuelve con teoría conforme libre (orbifold asimétrico). **T**: suma de los vectores de carga de todos los fermiones izquierdos sin masa.
Si T no es cero hay un U(1) anómalo, aparece un término de Fayet-Iliopoulos y el punto exacto no es un vacío: algún campo tiene que encenderse.

## 1. Resultado

Primero lo que falla:

1. **Ningún modelo guardado puede ser nuestro universo quedándose en el punto exacto.** Todos los que tienen T = 0 y tres familias llevan ahí parejas extra sin masa,
   grupo de más, y ninguno de los 18 que he mirado tiene un acoplo cúbico para el top.
2. **T = 0 es raro, y casi siempre se paga.** Quitar el U(1) anómalo quita también lo que rompe el grupo sobrante: de los 13 modelos T = 0 con contenido completo a mano, **9 no pueden llegar al
   grupo del Modelo Estándar** encendiendo neutros con D = 0. Los modelos M1 a M4 sí pueden, y los cuatro tienen T distinto de cero.
3. **Los tres modelos sin supersimetría tienen T distinto de cero** (T² = 576, 1440 y 1440). El punto exacto tampoco es un vacío para ellos.
4. **La forma 1² 2² 3² 6² no sale favorecida** (sección 6).

Lo que se sostiene:

5. **Teorema: una simetría de la red decide si puede haber U(1) anómalo**, y da condiciones suficientes sencillas (sección 5). El caso más limpio es un grupo semisimple de rango completo.
6. **El mejor de la lista es SU(3)⁷.** Es el único donde salir del punto exacto no cuesta ningún coeficiente desconocido: tiene un vacío exacto a todo orden de perturbación con el grupo del Modelo Estándar
   (R7963, informe `su3-7-vacuum`) y 4 direcciones planas de ruptura, más la del adjunto oculto. Pero allí los extra y el top no tienen masa.
7. **Corrección a un dato guardado.** Tres contenidos de `a2cubed_wide.json` (EE876EACA315, AFC8B5BBFA11, 0BD94F2B2C3F) figuran como capaces de romper a [4,8]. **No pueden**: seis neutros no se
   encienden nunca con D = 0, y sobreviven un U(1) y cuatro raíces de más. Hay certificado entero (sección 3).

La idea de partida queda así: es cierto que en el punto exacto no hay serie infinita, y T = 0 quita el desplazamiento *obligado*. Pero el segundo motivo, romper el grupo sobrante y dar masa a los extra, sigue en todos.

## 2. ¿Qué modelos no tienen U(1) anómalo? (numerical, índices exactos)

| clase | T = 0 / mirados | cuáles |
|---|---|---|
| A2³, Z6-I × Z3 (listas de 78, 400, 70, 39 y 181 contenidos) | **5 / 768** | los cinco en la lista de 400: 04A4BC50408C, 8B43F05E4615, EE876EACA315, AFC8B5BBFA11, 0BD94F2B2C3F |
| det 192, Z6-I, rango 22 | **3 modelos** (6 de 284 entradas) | 25:392, 25:394, 33:1054 |
| Z2 × Z6-II | 0 / 9 | \|T\| entre 15,5 y 34,6 |
| Z3 × Z6-I (3 torsiones, 3 levantamientos) | 0 / 16 desplazamientos | \|T\| ≥ 12 |
| Z6-II, censo de transposiciones, tres familias | **4 / 71** | (0,0), (4,6), (2,7), (12,0); los dos últimos son del tipo del modelo S |
| Z6-II rígidos, rango 22, tres familias | **107 / 1592** | dato guardado (R073), no rehecho |
| redes de `dot` | 1 / 3 | golay (2, 1, 13/3); las otras dos, T² = 960 y 3840 |
| 2.3.6 sobre A2¹¹ y E6³ A2² | **los de grupo semisimple** | SU(3)⁷; también SU(3)₂ × SU(3)₃ × SU(3)₆ |
| sin supersimetría (610, 607, 42) | 0 / 3 | T² = 576, 1440, 1440 |
| M1, M2, M3, M4 | 0 / 4 | componente mayor 12; 28; 19,3; 38,7 |

En toda la clase A2³ he comprobado de paso la relación universal Σ n (p·x)³ = (T·x) x²/4 con error menor que 10⁻⁹. Eso valida las listas de campos.

En los 71 de transposiciones, los 34 sin simetría exterior (grupo exterior trivial) tienen todos T distinto de cero.

## 3. Direcciones planas y estados de más

Cuento las direcciones que quedan con D = 0 al encender todos los neutros posibles en un punto genérico. Es una cota superior: F = 0 quita más. Módulos del toro = campos sin ninguna carga.

| modelo (T = 0) | grupo que queda con D = 0 | neutros | módulos del toro | **direcciones D-planas** | parejas extra |
|---|---|---:|---:|---:|---|
| **SU(3)⁷**, lectura CNcNNW | Modelo Estándar × SU(3) oculto | 64 | 0 | 44, y **4 en el vacío exacto** | 3 d, 3 e, 8 L, 2 octetes, 1 triplete (punto genérico) |
| SU(3)⁷, otras seis lecturas | igual | 46 a 119 | 0 | 25 a 95 | varía |
| **A5⁴D4 #23** (rígido) | ME × SU(3)_h × SU(6)², **y SU(3)_h toca los quarks** | 45 | 0 | 33 | 3 u, 12 d, 15 L, 8 e |
| **S** (tipo (2,7), (12,0)) | **queda un U(1)′** | 57 (60) | 8 complejos | 42 (45) | 3 d, 4 L, 2 e, 2 octetes, 2 tripletes |
| **A3⁸ #9** (rígido) | ME × SU(2)² sin materia encendida | 117 | 0 | 65 | 3 u, 12 d, 12 L, 18 e |
| (0,0) y (4,6) | ME | 92 | sí | 76 | 10 d, 10 L, 1 Q, 1 u, 1 e |
| **04A4BC50408C** | **ME exacto** | 105 | 0 | 95 | 7 d, 6 L, 4 e |
| EE876EACA315 | queda un U(1) y 4 raíces | 149 | 0 | 100 | 5 d, 2 L, 6 e, 2 exóticos |
| golay (2, 1, 13/3) | queda un U(1) y 2 raíces | 126 | 0 | 102 | no contadas aquí |
| A5⁴D4 #24 | quedan 9 generadores | 177 | 0 | 111 | muchos fraccionarios |
| AFC8B5BBFA11 | queda un U(1) y 4 raíces | 187 | 0 | 138 | 3 d, 4 L, 6 e |
| 8B43F05E4615 | ME exacto | 187 | 0 | 147 | 2 Q, 2 u, 6 d, 5 L, 8 e |
| 0BD94F2B2C3F | queda un U(1) y 4 raíces | 223 | 0 | 174 | 3 Q, 6 d, 4 L, 6 e |
| *M1 a M4, para comparar (T ≠ 0)* | *ME exacto* | *92 a 128* | *0* | *66 a 106* | |

Los tres de det 192 dejan 28, 28 y 36 generadores en vez de 12.
ME = Modelo Estándar a nivel de los generadores de Cartan y las raíces.

**Los que no llegan al Modelo Estándar** en la cuenta de 13: los tres de det 192, EE876EACA315, AFC8B5BBFA11, 0BD94F2B2C3F, golay, y el tipo S con sus dos puntos (2,7) y (12,0).
**Los que llegan**: 04A4BC50408C, 8B43F05E4615, (0,0) y (4,6). Fuera de la cuenta están los rígidos y SU(3)⁷, que sí llegan (con oculto).

**Por qué pasa (symbolic).** Sea u una combinación de cargas con u·q ≥ 0 en todos los neutros. Con T = 0, D = 0 obliga a Σ (u·q)|φ|² = 0, así que todo neutro con u·q > 0 se queda apagado. Con T ≠ 0 el
término de Fayet-Iliopoulos aporta el signo que falta y puede encenderlos. El U(1) anómalo no es solo un estorbo: es lo que rompe.
Para los tres contenidos corregidos u se ha comprobado con enteros: vale 0 en 143, 181 y 217 neutros y es positivo en los 6 restantes (`exact_point.json`).

## 4. Los cinco mejores, solo con datos exactos

| | SU(3)⁷ (CNcNNW) | A5⁴D4 #23 | S | A3⁸ #9 | 04A4BC50408C |
|---|---|---|---|---|---|
| niveles; k_Y/k₂ | 2, 2; 5/3 | 1, 1; 7/3 | k_Y/k₂ = 5/3 | 1, 1; 11/3 | 2, 2; 5/3 |
| cargas fraccionarias | no | no | no | no | no comprobado aquí |
| **top a orden cúbico** | **no** | **no** | **no** (pide un neutro) | **no** | **no** |
| Q dᶜ L a orden cúbico | no (grado 5) | permitido | según el vacío | permitido | permitido |
| uᶜ dᶜ dᶜ a orden cúbico | no | **permitido** | según el vacío | **permitido** | **permitido** |
| L L eᶜ a orden cúbico | permitido (B1 B2 B3) | permitido | según el vacío | por carga sí, por reglas no | permitido |
| QQQL | grado 7 permitido; prohibido en el vacío exacto con las familias gauge | **prohibido a todo orden** | según el vacío | no mirado | no mirado |
| masa de los extra | cero en el vacío exacto | pide neutros | 3 D–dᶜ y 3 dobletes **sin masa a todo orden** | pide neutros | cúbica para d, L y e |
| obstáculo | extra y top sin masa a todo orden | SU(3)_h iguala m_u = m_c = m_t (R076) | U(1)′ | protón y top | 95 direcciones; protón |

* **En el punto exacto mismo, toda pareja listada tiene masa cero**: la masa pide un neutro encendido.
* Q dᶜ L y uᶜ dᶜ dᶜ juntos a orden cúbico permiten desintegración del protón de dimensión 4 si los campos ligeros son esos. No está decidido cuáles son ligeros.
* Lo de SU(3)⁷, S y el candado de A5⁴D4 #23 viene de informes guardados (`su3-7-vacuum`, `su3-7-breaking`, `model-s`, `rigid-a5d4-23`). Las cuentas cúbicas de #23, #24, #9 y los cinco anchos son nuevas.

**Sobre el top: 18 modelos con T = 0 y ninguno tiene acoplo cúbico Q uᶜ H.**

| modelos T = 0 | por qué no hay top cúbico | con T ≠ 0, para comparar |
|---|---|---|
| 5 anchos A2³ | cargas y sectores | lo tienen 186 de 395 |
| 25:392, 25:394, 33:1054 (det 192) | cargas y sectores (dato guardado) | lo tienen 58 de 136 modelos |
| (0,0), (4,6) | las cargas lo permiten 72 veces, siempre en sectores 1·1·1 o 3·3·3, que la regla de orden 6 prohíbe | no contado |
| (2,7), (12,0) y S (mismo tipo) | cargas | no contado |
| golay | cargas y sectores lo permiten (2·2·2), pero el valor es cero (R6438) | no contado |
| SU(3)⁷, #23, #24, A3⁸ #9 | cargas | no contado |

Por azar, los 5 anchos darían esto 1 vez de cada 24 y los 3 de det 192 una de cada 5. Juntos, algo menos de 1 en 100. Es una regla **empírica** (*conjecture*): no sé demostrarla, y golay enseña que no es siempre la misma causa.

**Elegidos contra reproducidos.** Aquí no se ajusta ninguna masa. SU(3)⁷: 0 números ajustados y 4 direcciones planas complejas (más P_Z y el dilatón), contra 3 comprobaciones de 13 (recuento de R7969). En los otros no hay recuento hecho.

## 5. Qué propiedad general da T = 0

**Teorema 1 (symbolic; comprobado en el censo de la sección 5.3).** Z6-II sin medio período. I = red par de vectores fijos del giro izquierdo, h = desplazamiento módulo I*. El espectro neto depende solo de (I, h).
Sea Stab(h) = {g en O(I): g h ≡ h mod I*}. *Entonces g T = T para todo g de Stab(h).*
Demostración: g permuta los campos sin masa conservando sector y quiralidad, luego fija la suma de sus cargas.

Consecuencias inmediatas:

* **Grupo semisimple de rango completo ⇒ T = 0.** Stab(h) contiene el grupo de Weyl del grupo gauge, que no fija ningún vector. Es el caso de SU(3)⁷. Vale para cualquier giro, también sin supersimetría.
* T es ortogonal a todas las raíces del grupo que queda.
* Si 2h está en I*, −1 está en Stab(h): T = 0, pero todo sale en parejas y no hay familias.
* f = dimensión del espacio fijo es la cota del número de U(1) que podrían ser anómalos. **f = 0 basta para T = 0, no hace falta.**

**5.1. La torsión, el nivel y el determinante no deciden solos.** Las tres torsiones de Z3 × Z6-I dan todas T ≠ 0. Hay T = 0 con det I = 48, 192, 768 y 3072, y también T ≠ 0 en la misma red. Lo que decide es la pareja (red, h).

**5.2. Módulos del toro (symbolic).** Un campo sin carga por cada valor propio que coincide a derecha e izquierda. Sean m₋₁, m₃ y m₆ las multiplicidades de −1, e^{2πi/3} y e^{2πi/6} en el giro izquierdo:

* Z6-I: N₀ = 2 m₆ + m₃. **Es cero si y solo si el giro izquierdo tiene orden 1 o 2** (solo intercambios, nivel 2).
* Z6-II: N₀ = m₆ + m₃ + m₋₁ = (22 − rango I + m₋₁)/2. **Es cero solo con rango 22**, un desplazamiento puro.

Coincide con lo guardado: cero en det 192 (las 284 entradas) y en los rígidos, y 10 en R317. Es la condición limpia para tener pocas direcciones de red. No limita las direcciones de campos cargados, que son la mayoría.

**5.3. Censo de Z6-II (numerical).** Completo: 2157 parejas (I, h), 16 redes. **T cae en el espacio fijo en todas.** 54 no son quirales. Las 2103 quirales:

| f (dimensión fija) | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| T = 0 | **30** | 103 | 152 | 51 | 33 | 20 | 7 | 0 |
| T ≠ 0 | **0** | 73 | 439 | 478 | 351 | 223 | 130 | 13 |

Con f = 0 no hay excepciones: 30 de 30. En total hay T = 0 en 396 (19 %), así que la simetría explica solo 30 de ellas y el resto son cancelaciones sin explicar.
De las 30, 12 tienen grupo semisimple. Cuantos menos U(1) puede haber, más fácil es T = 0. Con tres familias baja a 4 de 71 (6 %).
Los generadores de Stab(h) se toman al azar dentro del grupo: el f calculado solo puede salir de más, nunca de menos, así que f = 0 es exacto.

## 6. Qué dice sobre D = 4 y sobre 1² 2² 3² 6²

* **D = 4 (heuristic).** La traza de una carga con quiralidad es una forma modular de peso 1 − (D − 2)/2. En D = 4 el peso es 0 y la forma es una constante: esa constante es T. Las de otras dimensiones tienen otro peso.
  O sea, el término de Fayet-Iliopoulos es una marca propia de D = 4. Pero la invariancia modular **permite cualquier constante**: no obliga a T = 0 ni elige D = 4.
* **La forma 1² 2² 3² 6² (symbolic).** Multiplicidades 1:8, −1:4, e^{2πi/3}:4, e^{2πi/6}:2. Da N₀ = 10 con Z6-II y 8 con Z6-I. **Nunca se congela.** El modelo Z6-II genérico sin desplazamiento tiene T = 0, pero porque es
  igual a su espejo y tiene cero familias (R317).
* Lo que congela el toro es la forma 1ᵃ 2ᵇ con Z6-I, o el desplazamiento puro con Z6-II. Este criterio no apoya la forma de orden 6 en la parte izquierda.

## 7. Calculado y supuesto

**Calculado aquí:** T en todas las filas de la tabla 2 salvo los 1592 rígidos; las direcciones D-planas; los certificados enteros; los acoplos cúbicos de doce modelos; el teorema 1 y el recuento de módulos; el censo.
**Leído de datos guardados:** los contenidos, las lecturas de hipercarga, los 1592 rígidos, el top cúbico de det 192 y golay, los vacíos de SU(3)⁷, S y #23.
**Supuesto:** que la lista guardada de cada clase es correcta; prescripción habitual de fases en los sectores torcidos.

**Límites**

* «Direcciones D-planas» es una cota: no resuelve F = 0 salvo en SU(3)⁷. El orden de la tabla 3 podría cambiar con F = 0.
* «Permitido» cuenta tripletes de componentes, no valores. Un acoplo permitido puede ser cero.
* En (0,0), (4,6), (2,7) y (12,0) el punto es genérico en el tercer plano; en el punto especial hay más grupo.
* La regla del top y la de «T = 0 no rompe» son estadísticas de pocos casos, sin demostrar.
* En los 107 rígidos con T = 0 solo he mirado los que ya tenían hipercarga guardada; no están todos ordenados por direcciones planas.
* No incluye efectos no perturbativos.

## 8. Títulos propuestos para el registro (R7980 a R7989)

* **R7980** (numerical): Anomalous U(1) scan of stored contents: T = 0 in 5 of 768 A2^3 contents, 3 det-192 models, 4 of 71 Z6-II transposition models, 0 of 9 Z2 x Z6-II, 0 of 16 Z3 x Z6-I (all torsions), 0 of 3 without supersymmetry, 0 of M1-M4.
* **R7981** (symbolic): Symmetry theorem: the FI vector T is fixed by the stabiliser of the shift in O(I); a semisimple gauge group of full rank implies T = 0; T is orthogonal to all unbroken roots.
* **R7982** (numerical): Census of the symmetry criterion on all 2157 Z6-II classes: f = 0 gives T = 0 in 30 of 30 chiral classes; T = 0 in 396 of 2103, so the converse is false.
* **R7983** (symbolic): Torus moduli count: Z6-I freezes all of them iff the left twist has order at most 2; Z6-II iff the invariant lattice has rank 22; the shape 1^2 2^2 3^2 6^2 keeps 10 (Z6-II) or 8 (Z6-I).
* **R7984** (symbolic): With T = 0 a charge combination non-negative on all neutral fields can never be broken by those with positive charge; the FI term is what lifts this obstruction.
* **R7985** (numerical, exact certificates): Correction: EE876EACA315, AFC8B5BBFA11 and 0BD94F2B2C3F cannot break to [4,8] with D = 0; six neutral fields are never on and an extra U(1) and four roots survive.
* **R7986** (numerical): D-flat dimensions of the T = 0 models, from 25 (one SU(3)^7 reading) to 174; 9 of 13 non-rigid, non-semisimple models cannot reach the Standard Model group.
* **R7987** (numerical): No cubic top Yukawa in any of the 18 T = 0 models examined; A5^4D4 #23, #24, A3^8 #9 and 04A4BC50408C allow QdL and udd at cubic order.
* **R7988** (conjecture): T = 0 with three net families excludes a cubic top Yukawa (18 of 18 models; 186 of 395 and 58 of 136 with T nonzero have one).
* **R7989** (heuristic): In D = 4 the charge-weighted chiral trace has modular weight 0 and equals T; modular invariance does not force T = 0.

## 9. Siguiente paso exacto

1. **Corregir la bandera D-plana de los tres contenidos** en `a2cubed_wide.json` y revisar qué registros la citan. `Study.flat` supone que con T = 0 todo neutro puede encenderse.
2. **Buscar en la clase 2.3.6 (A2¹¹, E6³ A2²) otros puntos con grupo semisimple de rango completo.** El teorema da T = 0 sin calcular nada; el filtro siguiente, finito, es si tienen un vacío exacto como el de SU(3)⁷ y si su top cúbico no es cero.
3. Buscar la causa común de la regla del top, o un contraejemplo entre los 107 rígidos con T = 0: es la lista más larga y ya está guardada.

Reproducir: `exact_point.py` (`a2`, `det`, `flat`, `others`), `exact_point_siblings.py`, `exact_point_yukawas.py` (`rigid`, `wide`), `exact_point_census.py`. Datos: `data/exact_point.json`.

## Criterios, fijados antes de calcular (26 de diciembre)

1. **Sin sorteos.** Solo se usan contenidos guardados (cargas y sectores exactos) y reglas de selección.
2. **U(1) anómalo** = vector t^i = suma sobre fermiones quirales sin masa de Q^i. Hay desplazamiento forzado si y solo si t no es cero. Se calcula con t.t en la métrica de la red; «cero» exige 1e-9 y que la lista de campos cumpla la anomalía universal (Tr Q^3, mixtas).
3. **Grupo del punto exacto**: se cuenta el rango y las raíces que hay que romper para llegar a SU(3) x SU(2) x U(1)_Y x oculto. Un U(1) extra con materia visible cargada cuenta como sobrante; un factor oculto bajo el que nada visible está cargado, no.
4. **Direcciones planas**: módulos del punto exacto = campos sin carga (planos de la red) + variedad D-plana y F-plana cúbica. Donde solo se conozca el valor cúbico se dice.
5. **Orden**: número de cantidades indeterminadas (direcciones planas + coeficientes que el modelo necesita y no se conocen), de menos a más. Un modelo sin familias quirales no entra.
6. **Criterio general**: se acepta solo como teorema con demostración, o como regla empírica con el número de casos y los contraejemplos. Se incluye lo que falla.
7. Un resultado negativo («ningún modelo guardado puede quedarse en el punto exacto») cuenta como resultado.
