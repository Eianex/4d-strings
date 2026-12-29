**Decisión en 4D que cambia: sí, la base pasa a ser el giro de 1/6, pero no con M30 tal cual.** El siguiente punto de partida es un hijo de M30 con un desplazamiento de orden 3, que aquí llamo **la cuerda 7/3** (por su k_Y). Quita el E6 oculto, reduce la materia extra a 1 Q, 4 d y 4 e, y es la única de la lista que conserva enteros dos grupos ocultos distintos. Todavía no es un universo: el protón no queda prohibido por simetría.

# SIXTH-SHIFTS: M30 y M31 con un desplazamiento más

> **Nota (integración 54, 29 de diciembre de 2026).** Registrado como R10200 a R10210. La «cuerda 7/3» se llama **M32**. **Su primera línea y su apartado 11 quedan superados por [m32-vacuum.md](m32-vacuum.md):** M32 pasa a la reserva; M30 sigue de candidata, detrás de M33 (M34 cayó a la reserva en la integración 55; [sixth-lattices.md](sixth-lattices.md)). **Corregido.** (1) El balancín de M32 no está permitido: ese término N N es una masa de Dirac (R10362). (2) Sus fuerzas se juntan solo con supercompañeras de hasta 8·10⁶ GeV (R10367). (3) «u u d e desde 2 vevs» es el mínimo entre todas las copias, no entre los quarks ligeros. Las cuerdas 1 a 5 no admiten 10⁹ GeV (R10369). Recontado desde los datos: 164, 867, 166 y 582 cuerdas con tres familias, y 143 y 27 roturas de E₆.

`opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs propuestos R10200 a R10210 (R10211 a R10219 libres). Rama `opus-5.5-high/sixth-shifts`. Un autor, sin revisar.

**Notación.** M30 es S1 de `sixth-susy` (desplazamiento 0, 23, 37, 3, 15); M31 es S3 (0, 18, 23, 8, 15). «Giro»: (1/6, 1/6, 1/3) en los tres planos internos. W: superpotencial; K: potencial de Kähler. «Vev»: valor de un campo neutro en el vacío. «Pareja extra»: materia de más, fuera de las tres familias. «Exótica»: materia con carga fraccionaria, que un grupo oculto tiene que confinar. t: simetría R de orden 3 definida en la sección 3. «Rangos (1, 1, 0)»: un up, un down y ningún leptón con masa a primer orden. Las listas [Q, u, d, e, H] son el número de copias extra de Q, u, d y e, y el de parejas de Higgs. C: número de Coxeter de un grupo (N para SU(N), 12 para E6).

## 1. Resultado

**Primero lo que falla: ninguna cuerda pasa los pasos 1 a 3 completos.** Por eso no he hecho el paso 4 (fuerzas con las masas atadas a un vacío). La causa del fallo es casi siempre la misma, y se puede demostrar (sección 4).

**Lo que sale bien:**

1. **El obstáculo de R8260 desaparece en el giro de 1/6.** Con t de orden 3, M30 y M31 admiten rangos (3, 3, 3), todas las parejas extra pesadas en W y μ solo desde K. Hay 1 248 elecciones de t en M30 y 1 158 en M31. A cambio solo queda **un** neutrino con masa de balancín, y hacen falta dos. *(numerical)*
2. **El E6 oculto se puede romper.** Lo que queda de él incluye SU(5) × SU(2) y SU(3)³, como predecía `hidden-scale`. *(numerical)*
3. **Con una paridad de materia en lugar de t**, muchas cuerdas mejoran a M30: u u d e pasa de 0 vevs a entre 2 y 5. *(numerical)*
4. **Aparece la cuerda 7/3**, la más limpia de la lista:

| Propiedad de la cuerda 7/3 | Valor |
|---|---|
| Origen | M30, orden 3, torsión 1 |
| Materia extra [Q, u, d, e, H] | **[1, 0, 4, 4, 8]**; M30 tiene [2, 7, 13, 28, 18] |
| k_Y | 7/3 |
| Primera masa | un up y un down; ningún leptón |
| Grupo oculto | SU(2)² × SU(3)² × SU(4), sin E6 |
| Paridad de materia | 8 valen (dos tipos distintos), con D = 0 y toda pareja extra y exótica con masa permitida |
| Grupos que siguen enteros en ese vacío | **SU(3) × SU(4)**; toda su materia puede pesar |
| Filtro de `dilaton-target` | lo pasa: T = 9 en SU(4) y hacen falta 3. No es compatible con una Z₄ᴿ exacta, porque 4 es par |
| Fuerzas con masas extra libres | se juntan para 1/α entre 1 y 13 |
| u u d e; Q Q Q L | desde 2 vevs; desde 4 o 5 vevs |
| **Primer fallo** | u u d e no está prohibido, y el intercambio de parejas d lo abre con pocos vevs |

De los 54 casos en que probé a conservar dos grupos ocultos de SU(3) a SU(6), 35 tienen D = 0 y **solo la cuerda 7/3** deja además que pesen todas las parejas.

### Impuesto, deducido y contraejemplos

| Enunciado | Tipo | Confianza | Límite o contraejemplo |
|---|---|---|---|
| Un solo desplazamiento más, de orden 2 o 3 | IMPUESTO | – | Con dos no se ha mirado |
| Se conservan el color y el SU(2) débil de la cuerda madre | IMPUESTO | – | Lista más corta que la total (sección 2) |
| k_Y ≤ 11/3, un Q espejo, cargas enteras o confinables | IMPUESTO | – | – |
| Todo desplazamiento que conmuta con el giro equivale a uno solo izquierdo | DEDUCIDO | symbolic | – |
| No hay segundo giro derecho nuevo de orden 2 o 3 que conserve N = 1 | DEDUCIDO | numerical, 72 elementos | Sí los hay de orden 4 y 12 |
| Existe una simetría R de orden 3 que `sixth-susy` no vio | DEDUCIDO | numerical | – |
| t no puede dar a la vez protón, μ y neutrinos | DEDUCIDO | symbolic | Vale si no quedan exóticas sin masa con color o carga débil |
| M30 y M31 evitan el obstáculo de R8260 | DEDUCIDO | numerical | Solo queda un neutrino de balancín |
| Un grupo oculto puro es siempre E6 o SO(10) | DEDUCIDO | numerical | Ninguno puro con C ≤ 5 |
| t protege el protón a todo orden en algunas cuerdas | DEDUCIDO | numerical | **CONTRAEJEMPLO a que baste:** sus neutrinos pesan como quarks |

## 2. La lista

**Por qué es corta.** El giro deja solo tres clases de puntos fijos, así que cualquier desplazamiento se puede mover entero al lado izquierdo. Dividir por él equivale a cambiar la red izquierda y conservar el giro. Las condiciones de consistencia a un lazo son dos: orden × (longitud)² par, y el producto con el desplazamiento de la madre bien cuantizado. Además hay 2 o 3 elecciones de torsión discreta. Las anomalías cúbicas se anulan en todas las cuerdas construidas.

**Qué está completo.**

- Orden 2: completo para los desplazamientos que conservan el color y el SU(2) de la madre. Son 1 080 clases por 2 torsiones; sin esa condición serían 3 240 clases.
- Orden 3: 48 689 clases por 3 torsiones. Solo recorrí las que conservan al menos una masa de up a primer orden de la madre. En M31 pedí también una de leptón.
- La búsqueda de hipercargas se cortó por tamaño entre un 7 y un 9 % de las veces. Hay 139 hipercargas con direcciones libres, no estudiadas.

| | M30, orden 2 | M30, orden 3 | M31, orden 2 | M31, orden 3 |
|---|---:|---:|---:|---:|
| Cuerdas construidas | 2 158 | 16 233 | 2 158 | 8 133 |
| Color o SU(2) ampliado | 942 | 7 375 | 937 | 3 630 |
| No quedan tres Q netos | 931 | 7 109 | 928 | 3 469 |
| Sin tres familias completas | 121 | 882 | 127 | 452 |
| **Con tres familias** | **164** | **867** | **166** | **582** |
| Casos (cuerda, hipercarga) distintos | 151 | 922 | 253 | 750 |
| k_Y ≤ 11/3 | 83 | 369 | 137 | 250 |
| Q espejo y Higgs | 50 | 131 | 58 | 61 |
| Cargas enteras o confinables | 43 | 114 | 55 | 55 |
| Algún up a primer orden | 29 | 96 | 31 | 39 |
| Un solo up | 17 | 56 | 12 | 16 |

Parte de estas cuerdas son otra vez la madre, escrita de otra forma (unas 30 de orden 2 en cada una).

**Qué pasa con el E6 oculto**, contando cuerdas de tres familias de orden 3:

| E6 se convierte en | desde M30 | desde M31 | ¿llega alguna al final del embudo? |
|---|---:|---:|---|
| E6 entero | 159 | 83 | sí |
| SO(10) | 162 | 101 | sí |
| **SU(5) × SU(2)** | 93 | 50 | 3 desde M30 |
| **SU(3)³** | 17 | 10 | ninguna: en M30 no queda ningún up a primer orden, y en M31 fallan antes |
| SU(3)², SU(3) o SU(5) | 86 | 80 | sí; la cuerda 7/3 es de tipo SU(3)² |
| Otros, o nada | 350 | 258 | sí |

Ningún grupo menor que SO(10) queda sin materia. La materia siempre lo acompaña.

## 3. La simetría R de orden 3

El giro conmuta con 72 rotaciones de la red derecha. Cuatro clases son de orden 3 y giran W en un tercio de vuelta. Actúan solo en el lado derecho, así que conmutan con el giro y con cualquier desplazamiento izquierdo: son simetría exacta de **toda** la familia. Combinadas con un elemento z de orden 3 del grupo gauge dan t. Un término de W está permitido si su clase es 1, y uno de K si es 0.

La misma cuenta da una regla más fina para saber qué acoplos existen. En M30, los términos u u d e de cuatro campos bajan de 268 a 96; en M31, de 10 a 4. **El fallo de M30 sigue en pie:** u u d e sigue permitido con cero vevs.

**Respuesta a R8260** (t de orden 3, W de clase 1):

| | M30 | M31 |
|---|---|---|
| Elecciones de z con (3, 3, 3), todas las parejas en W, μ de K, D = 0 | 1 248 | 1 158 |
| Neutrinos de balancín | 1 | 1 |
| Mejor suma de los cuatro rangos | 11 de 12 | 11 de 12 |
| Operadores peligrosos permitidos | todos | siempre alguno: según z, (Q L d, L L e, u u d e) o (u d d, Q L d, L L e, Q Q Q L) |

R8260 obligaba en M14 a que alguna pareja recibiera su masa de K, y por eso la hacía ligera. Aquí eso no pasa. No he comprobado cuál de las hipótesis de R8260 deja de valer; una posibilidad es la normalización de la hipercarga, que aquí es k_Y = 3.

## 4. Por qué fallan casi todas

*(symbolic; comprobado contra los patrones de la búsqueda.)* Sean h_u y h_d las clases de los dos Higgs, h su suma y l las clases de los tres leptones. Supongo t de orden 3, tres familias con masa y todo lo demás pesado en W. Las anomalías de color y SU(2) tienen que coincidir módulo 3, y eso da:

> suma de las tres l + h = 2, y la clase de u u d e es 4 − 2h − (clase de Q Q Q L).

1. **μ de K (h = 0).** No se pueden prohibir a la vez Q Q Q L y u u d e.
2. **μ prohibido en W y en K (h = 2).** Prohibir los dos obliga a que las tres familias tengan la misma clase. Entonces:
   - con (h_u, h_d) = (2, 0) hay tres neutrinos de balancín, pero u d d y Q L d quedan permitidos;
   - con las otras dos opciones el protón queda protegido a todo orden, pero los neutrinos no tienen masa de Majorana.
3. **μ permitido en W (h = 1).** Se pueden prohibir los dos, pero μ no está protegido.

Los dos extremos del punto 2 existen en la lista. Un hijo de M30 protege el protón a todo orden y sus neutrinos pesan como quarks. Un hijo de M31 tiene tres neutrinos correctos y deja u d d con cero vevs. La salida normal sería sumar una paridad de materia a t. En los casos probados de estos dos y de M30, ningún elemento gauge de orden 2 o 3 convive con t y conserva las masas.

**Límite.** Al principio un caso parecía contradecir la regla (hijo de M30, k_Y = 46/15). Tiene dobletes exóticos que quedan sin masa en W, y por eso no entra en las hipótesis. La búsqueda de t no exigía masa a las exóticas. Lo comprobé después en la lista corta: 47 de 65 casos no dejan ninguna.

**¿Se separan las masas y el protón?** Cuenta de `light-masses`, en potencias de m_S/M (masa de las supercompañeras entre escala alta):

| | masas de quarks | los tres neutrinos | u d d, Q L d | intercambio | Q Q Q L, u u d e | μ |
|---|---|---|---|---|---|---|
| M30 | 0 | 0, 1, 1 | 0 | 0 | 0 | 1 |
| Hijo de M30 con el protón protegido | 0 | 1, 1, 1 | 2 | 4 | 1 | 2 |

En ese hijo **sí se separan**; en M30 no. Es la única hija de la lista con tres familias con masa, todas las parejas pesadas y separación completa. Falla después, por los neutrinos.

## 5. Lista corta ordenada

«Dos grupos» es la columna de `dilaton-target`: solo ordena, no descarta. b = T − 3C; negativo quiere decir que el grupo se hace fuerte.

| Cuerda | k_Y | Extra [Q, u, d, e, H] | Rangos | Grupos ocultos (b) | Dos grupos | u u d e; Q Q Q L | Primer fallo |
|---|---|---|---|---|---|---|---|
| **1. La 7/3**: M30, orden 3 | 7/3 | [1, 0, 4, 4, 8] | (1, 1, 0) | SU(2) (12), SU(2) (9), SU(3) (−4), SU(3) (5), SU(4) (−3) | **sí**, y siguen enteros | 2; 5 | Protón no prohibido |
| **2.** M30, orden 3; E6 → SU(5) × SU(2) | 46/15 | [1, 1, 4, 8, 7] | (1, 0, 1) | SU(2) (3), SU(2) (14), SU(5) (−9), SU(4) (−1) | por índice sí, pero SU(4) no puede quedar entero | 3; 4 | Protón no prohibido |
| **3.** M30, orden 2 y también 3 | 3 | [1, 3, 5, 17, 10] | (1, 1, 0) | SU(2) (12), SU(2) (8), SU(3) (2), SU(6) (−13) | no: T = 5, faltan 9 | **5; 5** | Protón no prohibido; intercambio abierto |
| **4.** M30, orden 3 | 3 | [1, 0, 7, 13, 12] | (1, 1, 3) | SU(3) (4), SU(3) (7), SU(6) (−13) | no | 4; 5 | Protón no prohibido |
| **5.** M31, orden 3 | 59/21 | [1, 2, 6, 8, 12] | (1, 4, 2) | SU(2) (10), SU(2) (9), SU(3) (5), SU(7) (−18) | no | con t, nunca | Neutrinos como quarks; 12 exóticas sin masa en W |
| **6.** M30, orden 2 y 3 | 3 | [2, 5, 15, 22, 18] | (3, 5, 7) | SU(2) (33), SU(4) (14), E6 (−36) | no | con t, nunca | Tres up a primer orden; después, neutrinos |
| **7.** M31, orden 2 y 3 | 3 | [2, 4, 16, 16, 18] | (2, 1, 5) | SU(2)², SU(4), E6 (−36) | no | con t, nunca | Dos up; después, u d d y Q L d con cero vevs |
| **8.** M30, orden 3 | 11/3 | [2, 3, 6, 22, 7] | (1, 2, 3) | SO(8) (−3), SO(10) (−19) | no | 2; 7 con t | μ permitido en W |
| M30 | 3 | [2, 7, 13, 28, 18] | (1, 1, 1) | SU(2) (17), SU(2) (21), SU(4) (12), E6 (−36) | no | 0; 7 | u u d e con cero vevs |

- Las cuerdas 1 a 4 usan una paridad de materia de orden 2; prohíbe u d d, Q L d, L L e y L H_u a todo orden. El número de vevs es el mínimo entre **todas** las copias, así que para las familias ligeras es una cota inferior.
- **Intercambio de parejas d pares**, en la 7/3: u e D con 1 vev, u d D̄ con 0, Q Q D con 0, Q L D̄ con 1, y alguna pareja d pesa solo con 4 vevs. Si esa pareja es ligera, el intercambio domina.
- **μ** aparece en las cuatro con 1 o 2 vevs para alguna pareja de Higgs. No está protegido.
- **Neutrinos** en las cuatro: L H_u N y N N existen con pocos vevs, así que el balancín está permitido. No he contado rangos.
- Las cuerdas con k_Y = 5/3 (tres, de orden 2) admiten paridad con D = 0, pero en ninguna de las probadas pesan todas las parejas extra.

La tabla completa, con desplazamientos e hipercargas, está en `agents/opus-5.5-high/data/sixth_shifts.json`.

## 6. Balance de la cuerda 7/3

- **Elegido:** la cuerda madre, el desplazamiento y su torsión, la hipercarga y la paridad (1 de 8). Todas son elecciones discretas en una lista.
- **Reproducido por estructura:** tres familias netas; un solo up y un solo down pesados. Medidas numéricas reproducidas: **ninguna**.
- **Reservado para el paso siguiente, sin mirar todavía:** fuerzas con las masas del propio vacío, m_c/m_t, ángulos de mezcla, orden real de u u d e entre las familias ligeras, y rango de los neutrinos.

## 7. Correcciones

- `sixth-susy` decía que en M30 no hay una simetría que prohíba u u d e y Q Q Q L. Eso vale para simetrías gauge de orden 3. No contó la simetría R de la sección 3. En M30 el resultado no cambia, porque t tampoco basta, pero sí cambia en sus hijas.
- La regla de cambios de imagen de `sixth-susy` era correcta pero permitía de más. La de aquí es más estricta.
- Mía: en la primera pasada llamé «protegida por completo» a la cuerda 5. Deja 12 exóticas sin masa en W, así que no lo está.

## 8. Límites

- Todo es por cargas y clases. No hay ningún vacío resuelto: las ecuaciones F = 0 no se han tratado. En la cuerda 6 hay 9 ecuaciones más que incógnitas.
- Los órdenes son una condición necesaria; no calculan el tamaño del coeficiente. Usan programación entera en coma flotante.
- t solo de orden 3, con z de orden 3, o de orden 2 en los casos señalados.
- Paridades: hasta 400 por cuerda en orden 2 desde M30 y hasta 60 en el resto; en la 7/3, todas. En M31 de orden 2 solo se probaron cuerdas sin E6, más cinco con él.
- Las cuerdas donde el color o el SU(2) se amplían no se han seguido.
- No cierro ninguna clase.

## 9. Comprobaciones

| Prueba | Resultado |
|---|---|
| El motor sin dividir reproduce el espectro de M30 y M31 | sí, los dos |
| Anomalías cúbicas en cada cuerda construida | se anulan (comprobación en el propio programa) |
| Q netos por el método rápido contra el espectro completo | 180 de 180 |
| Anomalías mixtas de t iguales en todos los grupos | 65 de 65 casos de la lista corta |
| Las tres matrices (giro, t, base) conmutan | resto 2·10⁻¹⁶ |
| `ruff` sobre los programas | limpio |

No se han ejecutado pytest ni Lean.

Para repetirlo, desde `agents/opus-5.5-high/scripts/`: `sixth_shifts_scan2.py S1 2 OUT` (también S3 y 3), `sixth_shifts_tests.py`, `sixth_shifts_short.py`, `sixth_shifts_parity.py`, `sixth_shifts_parity_more.py`, `sixth_shifts_keep.py`, `sixth_shifts_anomaly.py`, `sixth_shifts_hidden.py` y `sixth_shifts_data.py`. Cada uno explica sus argumentos en la cabecera.

## 10. Registro propuesto

- **R10200** (symbolic): Every shift commuting with the right turn (1/6,1/6,1/3) is equivalent to a pure left shift l/n; the quotient is the same turn on another lattice of the genus.
- **R10201** (numerical): One added order-2 shift that keeps colour and weak SU(2) gives 164 three-family strings from M30 and 166 from M31.
- **R10202** (numerical): One added order-3 shift that also keeps a first-order up mass of the parent (and a lepton mass for M31) gives 867 and 582 three-family strings.
- **R10203** (numerical): The turn commutes with right rotations of order three that turn W; they give an exact Z3 R symmetry of every string of this class and a finer coupling rule.
- **R10204** (numerical): M30 and M31 admit t of order three with ranks (3,3,3), every extra pair heavy in W and mu from K; only one seesaw neutrino is left.
- **R10205** (symbolic): With t of order three, three massive families and every other coloured or weak pair heavy in W, QQQL, uude, udd, QLd and mu in W cannot all be forbidden together with Majorana neutrino masses.
- **R10206** (numerical): A daughter of M30 with k_Y = 3 forbids udd, QLd, LLe, LH_u, QQQL and uude at every order; it has three heavy ups and Dirac neutrinos.
- **R10207** (numerical): Among the three-family daughters a hidden group without matter is always E6 or SO(10); order-3 shifts leave SU(5) x SU(2) (143) or SU(3)^3 (27) of the parent E6.
- **R10208** (numerical): The daughter of M30 with k_Y = 7/3 and extra content [1Q, 0u, 4d, 4e, 8H] has a matter parity with D = 0, every extra pair allowed a mass, and unbroken hidden SU(3) x SU(4) whose matter can all be heavy.
- **R10209** (numerical): In the k_Y = 7/3 string uude is allowed from two neutral values and QQQL from four or five.
- **R10210** (numerical): No string of these lists passes proton safety by symmetry, two seesaw neutrinos and every extra pair massive together.

## 11. Mapa y siguiente paso

| Modelo | Estado | Motivo |
|---|---|---|
| Cuerda 7/3 (hija de M30) | **candidato** | Contenido mínimo, sin E6, SU(3) × SU(4) enteros; el protón no está prohibido y no hay vacío |
| M30 | vivo, como madre | u u d e con cero vevs y E6 puro; lo supera su hija |
| M31 | en reserva | E6 puro; ninguna hija la mejora en todo |
| Hija SU(5) × SU(4), k_Y = 46/15 | en reserva | Segunda de la lista; no conserva los dos grupos a la vez |
| Hija SU(6), k_Y = 3 | en reserva | La mejor frente a u u d e y Q Q Q L directos |

**Siguiente paso exacto.** En la cuerda 7/3, con los dos tipos de paridad: hallar una dirección con D = 0 y F = 0 que conserve SU(3) × SU(4), declarar antes los observables reservados de la sección 6, y con los coeficientes sorteados una sola vez calcular fuerzas, masa de las cuatro parejas d e intercambio en u u d e. Si la pareja d más ligera no supera la escala que pide el protón, la cuerda se aparta.
