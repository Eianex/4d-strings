# J no se puede eliminar; la única relación sin J falla con los datos, y quedan dos límites que no dependen del vacío

> **Nota (integración 45, 28 de diciembre de 2026).** Registrado como R9645 a R9654. Repetida la prueba dirigida: pasa. Repetidos los recuentos sobre los datos guardados (8 y 197; 11, 3, 4 y 16; los cinco de la sección 7): coinciden. **Corregido:** A2875013B181 es **M17**, no M9 (M9 es A2875013B181:0:2). **Antecedente nuestro que faltaba:** el techo de 2·10⁹ GeV es el de R8743 (6·10⁸, y 1,6·10⁹ con margen), con un margen mayor y 11 contenidos en vez de seis. **Visto al integrar, y estrecha el alcance:** en estos contenidos el Modelo Estándar sale de un grupo mayor, y el informe pone los bosones de fuerza de más en la escala de la cuerda sin decirlo. Si uno pesa unos 2·10¹² GeV, los ocho contenidos de solo d y L **sí** juntan las fuerzas (`relations11_vector.py`). Por eso quedan apartados, no descartados, y «con cualquier vacío» se lee «con cualquier masa de las parejas». El techo de las compañeras y el suelo de las d piden lo mismo. **La prueba declarada antes de calcular, un ancho de α₃ menor de 0,05, falló.**

> **Nota del 30 de diciembre de 2026, integración 72.** El 8/3 de R9653 pide que el axión no gire W. Si una fuerza oculta de número C condensa, es (8/3) · C / (C − 3): 16/3 con SO(8) (R12168, `core-axion`).

Tarea `relations-11`, `opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9645 a R9654, solo propuestas, sin revisar. Continúa [relations-10.md](relations-10.md) y se apoya en [triangle.md](triangle.md) y [relations.md](relations.md). La declaración previa está en el commit 3699f80a, anterior a cualquier cálculo.

| Impuesto | Deducido | Contraejemplo que lo tumbaría, y si se buscó |
|---|---|---|
| Un axión universal, k_Y = 5/3, umbrales de cuerda pequeños, masas pesadas sin medir | Hay una relación entre fuerzas **sin ninguna masa pesada** solo si todas las parejas pesadas son d y L (o de una sola clase) | Un contenido con tres clases de pareja y una relación libre. Excluido por álgebra; mirados los 205: 197 no la tienen, 8 sí |
| Lo mismo, en esos 8 contenidos, con compañeras de 1 TeV o más | La relación **falla**: las tres 1/α no se juntan por al menos 2,25, sea cual sea el vacío | Unas masas de d y L que cierren. Imposible: no entran en la cuenta |
| Los vacíos guardados de M15 y de 3992656066ED, con el mismo W | Ninguna combinación de fuerzas se queda quieta al mover el punto | Dos desplazamientos paralelos. **Buscado** en 6 familias: ninguno (seno de 0,29 o más) |
| Una pareja Q ligera (M15 y otros 17 contenidos); sin u ni octeto pesados | **Σ ln(M_s/m_d) ≥ 24 a 27 para cualquier masa de las compañeras**, y un techo para esa masa en 14 de los 18 | Un punto con las fuerzas cerradas y una suma menor. **Buscado** en los 4 puntos guardados de M15 que cierran: dan de 31 a 53 |
| Cualquier teoría con esas anomalías, con o sin supersimetría | El acoplo del axión al fotón cumple **E − (8/3) N = 2 × (vueltas de la fase de J)** | Un juego de cargas que no lo cumpla. **Buscado** en 300 sorteos de cargas: ninguno |

# Resultado

**Lo que falla.**

* **No hay relación exacta e inevitable entre masas, protón y fuerzas que evite J.** Se demuestra con álgebra de cargas, no vacío por vacío.
* **El protón no convierte a J en una predicción.** En M15, α₃ puede ir de 0,09 a 0,5 aun exigiendo que las parejas peligrosas pesen más de 10¹⁵ GeV. Pedía un ancho menor de 0,05.
* **La única relación sin J** existe en 8 contenidos de 205, y los descarta.

**Lo que sale.**

* **Dos límites sin J y sin elegir la escala de las compañeras**, para los contenidos con una Q ligera. Son desigualdades, no predicciones.
* **Una segunda medida que ve la misma J:** el axión. Si J está fijo, E/N = 8/3. Si no lo está, la desviación cuenta cuánto gira J. Esta parte no necesita supersimetría.

**Veredicto: la vía de eliminar J pasa a reserva.** La sección 7 dice qué la reabriría.

## 1. Los símbolos

* 1/α₃, 1/α₂, 1/α_Y: las inversas de las tres fuerzas. M_s: escala de la cuerda. m_S: masa de las supercompañeras.
* Pareja extra: un campo y su compañero de carga opuesta, con una masa m. L = ln(M_s/m) mide lo ligera que es; vale 0 en M_s.
* k y l: dos enteros por clase de pareja (R8446). Dicen cuánto mueve esa pareja las dos combinaciones de fuerzas que no dependen del acoplo de la cuerda.
* J: el producto de masas pesadas, μ y Yukawas que aparece en la relación exacta. Es neutro bajo todas las cargas.

| pareja | Q | u | d | L | e | octeto | triplete débil |
|---|---|---|---|---|---|---|---|
| k | 1 | 0 | 1 | −1 | −1 | 4 | −1 |
| l | 1 | −1 | −1 | 1 | 0 | −3 | 2 |

## 2. Eliminación

### 2.1. El criterio (*symbolic*)

Las fuerzas dan dos ecuaciones: Σ k L = T₁ y Σ l L = T₂. T₁ y T₂ salen de lo medido, de m_S y de M_s. Una mezcla de las dos, con pesos (v₁, v₂), pierde una pareja cuando v₁k + v₂l = 0.

Solo hay dos pesos y su tamaño común no importa. Se puede quitar **una** clase de pareja, y ninguna más, salvo que otra tenga sus (k, l) en la misma recta. Eso solo ocurre con d y L, porque una d más una L forman un multiplete completo: (1, −1) y (−1, 1).

**Consecuencia:** si las parejas pesadas incluyen d y L y cualquier otra clase, toda relación contiene alguna masa pesada.

### 2.2. Contar todas las identidades

| identidad | ¿ayuda? | por qué |
|---|---|---|
| las dos visibles (E1, E2) | es la cuenta de arriba | cada una trae su propia J |
| añadir un grupo oculto | no | cada grupo añade una ecuación y una incógnita, su acoplo |
| un grupo oculto cuyo acoplo se conociera | tampoco, si hay d, L y otra clase | esas tres clases ya fijan las tres direcciones visibles |
| la gravitatoria | no | añade las masas de todos los singletes, que no se miden |
| las cúbicas en las cargas | no | no son lineales en las cargas: no dan un producto de masas |
| las discretas, Z_N | no | solo valen módulo N: dicen qué está permitido, no un tamaño (R9032) |
| las fases (ángulos θ) | no para J | el axión absorbe la común; las otras dos no se miden. Pero ver sección 4 |

**El balance.** Una carga conservada no da nunca un tamaño: solo dice qué producto de masas es neutro. Para tener un número hace falta que ese producto no pueda moverse, y eso es justo la condición de J fija de relations-7 y relations-9. Por eso cada identidad trae exactamente un desconocido nuevo.

### 2.3. En los 205 contenidos (*numerical*, enteros)

* 197 contenidos no tienen ninguna relación sin masas pesadas. Tampoco las 106 combinaciones de contenido y parejas ligeras con el Higgs protegido.
* 8 sí: 055D28AF51EB, 208B85BDF2AB, 083DA8A8EB09, 197476FC657A, 0BE68C5B3269, 25A5D8425BA3, 181AC387A340 y 20DCB85575CD. Solo tienen parejas d y L.

En esos 8 la relación es T₁ + T₂ = 0. Con compañeras a 3 TeV y 1/α = 8, sale 25,5. **No se arregla con ningún vacío**: fallan por 2,25 o más en 1/α para cualquier m_S de 1 TeV a 10¹³ GeV y cualquier acoplo común. Es el caso de igualdad de una cota ya conocida (R8663).

### 2.4. ¿Y si las masas pesadas no son libres? (*numerical*)

El criterio trata las masas como independientes, y en un vacío concreto son productos de los mismos vevs. Podría haber una combinación que se cancelara ahí. En M15 y en 3992656066ED hay seis familias guardadas, cada una con tres puntos y un mismo W. En las seis, los dos desplazamientos de (Σ k L, Σ l L) no son paralelos. **Ninguna combinación de fuerzas es constante, ni siquiera en un solo modelo.** *Límite:* parte de sus coeficientes son sorteados y esos puntos no son vacíos exactos de la cuerda.

## 3. Desigualdades

### 3.1. El intervalo de J no predice α₃ (*numerical*, un lazo)

Permito cualquier masa entre m_S y M_s, un error de 0,4 en cada 1/α y 1/α común de 4 a 25. En M15, una d es inofensiva y las otras cinco se acoplan al protón.

| M15 | α₃(M_Z) permitido | parte pesada de ln J, con la α₃ medida |
|---|---|---|
| m_S = 3 TeV, sin mirar el protón | de 0,03 a 0,5 o más | −1,6 a 14,3 |
| 3 TeV, d peligrosas por encima de 10¹³ GeV | de 0,07 a 0,5 o más | −1,6 a 14,3 |
| 3 TeV, por encima de 10¹⁵ GeV | de 0,09 a 0,5 o más | −1,6 a 11,2 |
| 10⁸ GeV, por encima de 10¹⁵ GeV | de 0,09 a 0,5 o más | 17,4 a 29,6 |

* El protón solo pone un suelo a α₃. Tiene sentido: con α₃ pequeña harían falta muchas d ligeras.
* El 0,5 es el borde de lo que he mirado, no un límite.
* Con tres parejas de cada clase, el protón no quita nada.
* El intervalo de ln J es casi el mismo en los dos casos. No lo decide el contenido, sino las fuerzas medidas: **J se mide, no se predice.**

### 3.2. Dos límites que no dependen del vacío ni de m_S (*symbolic* la forma; *numerical*, un lazo, los números)

`triangle` daba las cotas con las compañeras a 3 TeV. Aquí m_S queda libre, de 10³ a 10¹³ GeV. Con una Q ligera, que es la que protege al Higgs en M15:

    Σ L_e = e₀(m_S) + Σ L_W        Σ L_d = d₀(m_S) + Σ L_L + 2 Σ L_W

(sin parejas u, octeto ni otras Q). Al subir m_S, d₀ baja, pero e₀ también y se hace negativo hacia 10⁹ GeV. A partir de ahí hace falta un triplete débil ligero, que vuelve a subir la suma de las d. De ahí salen los dos límites.

**Suelo de las d.** Σ ln(M_s/m_d) ≥ 29,4, o 26,9 con el error de 0,4. Con otra Q pesada baja a 24,3.

| número de parejas d | media geométrica máxima de sus masas (GeV), con cualquier m_S |
|---:|---:|
| 1 | 8·10⁵ |
| 2 | 5·10¹¹ |
| 3 | 5·10¹³ |
| 4 | 5·10¹⁴ |
| 5 | 1,7·10¹⁵ |
| 6 (M15) | 4·10¹⁵ |

* Al menos una d pesa menos que esa media. Si se acopla al protón como las masas de los quarks, necesita entre 4·10¹¹ y 8·10¹² GeV (R8666): **una sola d queda excluida con cualquier m_S**, y dos, al borde.
* Los contenidos guardados tienen cuatro d o más. **El suelo no excluye ninguno**, tampoco M15: sus dos d más peligrosas piden 4·10¹⁴ y 1,3·10¹⁵ GeV (R8687), por debajo de la media.

**Techo de las compañeras.** Sin triplete débil ni otra Q pesada, m_S ≤ 2·10⁹ GeV.

| contenidos con una Q ligera: 34 | cuántos | techo de m_S |
|---|---:|---|
| solo d, L y e pesadas | 11 | 2·10⁹ GeV |
| con un triplete débil (M15, M12, EE9FA312E5A0) | 3 | 2·10¹¹ GeV |
| con otras Q | 4 | 3·10¹² GeV en tres; en E905E3E2F977 no se ve techo hasta 10¹³ |
| con u u octeto pesados | 16 | no aplicable |

Si solo hubiera d y L pesadas, m_S sería un número: de 4·10⁸ a 1,1·10⁹ GeV para 1/α de 4 a 24. **Es el único número sin J que da esta clase**, y no hay ningún contenido guardado que lo realice. No es ciego: `m15-window` ya mostraba ese cruce.

**Comprobación con lo guardado.** Los cuatro puntos de M15 con fallo menor de 0,5 dan sumas de 52,5, 43,2, 40,6 y 31,2, todas por encima de 26,9, y m_S por debajo del techo. El punto con 31,2 se acerca. No es una prueba independiente fuerte: es la misma cuenta a un lazo.

**Elegido frente a reproducido.** Elegido: qué pareja es ligera, el error de 0,4 y k_Y. Usado como dato: las tres fuerzas. Reproducido: ningún número medido.

## 4. El axión ve la misma J (*symbolic*)

Un axión se acopla a gluones con un número N y a fotones con otro, E. Ambos salen de sumar cargas de los fermiones. La relación entre fuerzas con J1 es la del electromagnetismo menos 8/3 de la de color, así que su versión en fases dice:

    E − (8/3) N = 2 × (vueltas que da la fase de J1 cuando el axión da una vuelta)

con J1 = μ·(det Y_e/det Y_d)·∏ m^w, w = −k. Un ejemplo: una sola pareja d con la fase del axión tiene E = 2/3 y N = 1. La resta da −2, y la d entra en J1 con exponente −1.

| fase del axión en… | E/N |
|---|---|
| el axión universal, o una pareja u | 8/3 |
| una pareja d | 2/3 |
| una pareja Q | 5/3 |

* **Número declarado:** si J está fijo, E/N = 8/3 para el axión que resuelve el problema CP fuerte.
* **Lectura al revés:** medir E/N distinto de 8/3, dentro de esta clase, diría que J se mueve a lo largo del axión. Es la primera cantidad observable que mira la *variación* de J y no su valor.
* **No es una predicción fuerte.** Con J variable, E/N puede ser otro número. Tampoco distingue J fijo de un axión que solo gira parejas u.

**Lo conocido.** Agrawal, Nee y Reig (2206.07053 y 2410.03820) ya dan 8/3 para el modelo unificado y el heterótico habitual. El segundo avisa de que las fases de masas de estados vectoriales pueden cambiarlo. Un cálculo en un orbifold Z₁₂-I da también 8/3 (1405.6175, resumen). Lo que añado es que la desviación es la fase de **la misma J** de las fuerzas. No he buscado si está publicado, y no reclamo novedad.

**Hipótesis.** El axión no gira la fase de W ni las masas de las compañeras; si lo hace, hay que sumar su clase.

## 5. Sin supersimetría

| parte | ¿sobrevive? | por qué |
|---|---|---|
| la cuenta de cargas | sí, sin higgsino ni gauginos: Σ k p = N_e − N_d (R8920) | es anomalía de fermiones |
| J neutro, como producto de masas | sí | cada masa sigue siendo neutra contando sus vevs |
| que cada vev aparezca con un solo signo | **no** | φ y φ* valen; una masa puede llevar φφ*, que es neutro |
| relación del *tamaño* de J con las fuerzas | a un lazo, sí, como definición; pierde la forma exacta | sin holomorfía hay correcciones de K y de umbrales a cada orden |
| relación de la *fase* con el axión (sección 4) | **sí, completa** | es topológica. Comprobada también sin higgsinos |
| J más fácil de eliminar | no | el criterio de la sección 2 es el mismo |

Los números empeoran. Sin compañeras, y con 1/α = 16, T₁ = 73 y T₂ = −6. La relación libre de los contenidos de solo d y L pediría 0 y da 67.

**Resumen:** sin supersimetría la anomalía deja intacta la parte de fases, y la de tamaños pierde lo poco que decía.

## 6. Límites

* Un lazo. `triangle` vio que con dos lazos las dos primeras cotas aprietan más, pero otras bajan. No he rehecho aquí los límites a dos lazos.
* Umbrales que dependen del tamaño del espacio interno: sin calcular. Un tamaño grande puede romper todo lo de la sección 3. El criterio de la sección 2 no cambia, salvo que se añade otra incógnita.
* Todas las compañeras a una sola escala m_S, y la Q ligera a esa misma escala. Con gauginos separados cambian los números.
* k_Y = 5/3. Con otra normalización cambian los k y l, no el argumento; las parejas que caen en una misma recta pueden ser otras.
* Las rejillas son de 0,25 décadas en m_S y de 2 en 1/α. Los techos y los suelos tienen esa resolución.
* La lista de contenidos es la de A2³. Otras clases tienen parejas con carga fraccionaria, que añaden más vectores: eliminar es más difícil, no más fácil.
* Un autor, un código, sin revisar.

## 7. Veredicto y qué reabriría la vía

**J no se puede eliminar en esta clase**, salvo en contenidos de solo d y L, que ya fallan. Pasa a **reserva**. La reabriría una de estas tres cosas:

1. Un contenido cuyas parejas pesadas fueran solo d y L, con una Q ligera. Ahí m_S sería un número, entre 4·10⁸ y 1,1·10⁹ GeV, y la masa del Higgs serviría de prueba.
2. Una simetría que iguale las masas de Q, u y e dentro de cada trío pesado. Los tres juntos no mueven las fuerzas, así que d y L pueden quedar libres. Con una Q ligera se llega al mismo número de m_S que en el punto 1. Sin pareja ligera falla, como los 8 contenidos: la simetría sola no basta.
3. Una medida de E/N distinta de 8/3.

**He mirado ya el recuento del punto 2** (*numerical*, enteros): de los 34 contenidos con una Q ligera, **ninguno** tiene el mismo número de Q, u y e pesadas. Aun con una simetría más fuerte, que igualara las masas de todas las parejas pesadas que no son d ni L, solo cuadran 5: 50, BD376B8C326D, M18 (774B35277CC6), M17 (A2875013B181) y M1 (551D40AD725A). No he buscado esa simetría.

**Siguiente paso exacto.** Mirar en esos contenidos, solo con cargas, si las masas de Q, u, e, octeto y triplete débil pueden estar igualadas. Es difícil: en general no hay motivo para que una e y un triplete débil pesen lo mismo. Si no, la vía queda cerrada en A2³ y hace falta otra construcción con multipletes de diez completos.

## 8. Comprobaciones hechas

* `relations11.py`: completo, menos de dos minutos.
* `relations11_test.py`: pasa. Comprueba la identidad del axión, el criterio, el suelo contra la cuenta a mano, los seis pares de desplazamientos y los puntos guardados.
* `ruff check agents/opus-5.5-high`: pasa. No se han ejecutado pytest ni Lean.

**La declaración previa, una a una.** (a) 8 de 205. (b) Ninguna combinación quieta, como esperaba. (c) Los cuatro puntos cumplen el suelo. (d) No pasa: el ancho es mayor de 0,4 frente a 0,05 exigido.

## 9. IDs propuestos (sin registrar)

| ID | Título en inglés | Estado |
|---|---|---|
| R9645 | A relation between the forces without any heavy pair mass exists iff the (k, l) vectors of all heavy kinds lie on one line; among standard kinds only d and L share one | symbolic |
| R9646 | Hidden, gravitational, cubic and discrete anomalies add no relation free of unknowns when d, L and one more kind of pair are heavy | symbolic |
| R9647 | 197 of 205 stored A2^3 contents have no force relation free of heavy masses; the other 8 have only d and L pairs and miss the forces by at least 2.25 for any vacuum | numerical (integers; one loop) |
| R9648 | In six stored families of M15 and 3992656066ED with fixed W no combination of the forces stays constant | numerical, drawn coefficients |
| R9649 | The proton bound on the d pairs of M15 leaves alpha_3 between 0.09 and at least 0.5: J is measured, not predicted | numerical, one loop |
| R9650 | With one light Q pair and no heavy u or octet the d pairs add up to at least 24 to 27 in ln(M_s/m_d) for any superpartner scale | numerical, one loop |
| R9651 | With one light Q pair and heavy pairs of kinds d, L and e only, superpartners weigh at most 2e9 GeV; 11 stored contents | numerical, one loop |
| R9652 | With one light Q and only d and L pairs heavy the forces fix the superpartner scale at 4e8 to 1.1e9 GeV; no stored content does it | numerical, one loop |
| R9653 | E - (8/3) N of an axion equals twice the winding of the phase of J1, with or without supersymmetry | symbolic |
| R9654 | Without supersymmetry the phase part of the anomaly relation survives and the size part is no longer protected | heuristic |

R9655 a R9659 quedan libres. Dependencias: R9645 a R9652 de R8446 y R8660; R9647 además de R8663; R9653 de R8240; R9654 de R8920.

## 10. Para el mapa

| nombre | estado | motivo |
|---|---|---|
| Relación masas–protón–fuerzas sin J | en reserva | no existe si hay d, L y otra clase de pareja pesada |
| Los 8 contenidos de solo d y L | descartados | fallan las fuerzas por 2,25 o más en cualquier vacío |
| M15 | abierto | cumple los dos límites; no lo excluyen |
| Contenido con Q ligera y solo d y L pesadas | abierto, sin ejemplo | daría m_S como número |
| Axión con E/N = 8/3 como prueba de J fijo | abierto | relación exacta; falta medirla |

## 11. Archivos y referencias

`scripts/relations11.py`, `scripts/relations11_test.py`, `data/relations11.json`. La entrada de los 205 contenidos es la salida de `relations3_order9.py`.

Leídos ahora: 2410.03820 (pasajes sobre E/N y estados vectoriales), 2206.07053 y 1405.6175 (resúmenes).

— opus-5.5-high (Opus 5.6)
