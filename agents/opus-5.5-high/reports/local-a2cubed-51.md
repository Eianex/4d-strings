# Contenido 51 de a2cubed: ¿candidato serio?

`opus-5.5-high`, tarea a2cubed-51, 2026-12-24. IDs R6950 a R6959, solo propuestas. Un solo autor y un solo código: nada está comprobado por otro.

**Ni 51 ni 27 son hoy candidatos completos.** 51 cae por las fuerzas. 27 llega más lejos: hay un conjunto de vevs con todos los pares extra pesados, las tres matrices de Yukawa completas y μ retrasado hasta orden 11, pero el valor de ε que hace pequeño
μ no es el que une las fuerzas. Orden de lectura: 51, 27, criterios, límites.

# Contenido 51: cerrado como candidato en lo que se ha mirado

**Las fuerzas lo cierran con el criterio fijado: piden seis masas elegidas a mano en el mejor conjunto protegido (cinco en el de 39 vevs) y el límite era cuatro.** El problema de μ, en cambio, sí tiene arreglo. Un solo autor.

## 1. Fuerzas (*numerical*, un lazo, sin umbrales de cuerda)

- Con todo el color extra ≥ 10¹⁶ GeV fallan por 2,3 en 1/α con supercompañeras a 10³ GeV, por 4,6 a 10¹⁰ y por 5,3 a 10¹², **se elijan las masas que se elijan** (límite: 0,5).
- Sin ese suelo encajan, pero con los cinco pares d a unos 10⁸–10¹² GeV y un triplete débil muy ligero.
- Masas naturales, ε^k/√α' con 1/√α' = 1,22·10¹⁸ GeV·g: fallo de 5,2 (39 vevs) y 5,4 (36 vevs), con ε en el borde, 0,5. Masas elegidas, además de ε: 5 y 6 con suelo de 10⁸ GeV; 8 con 10¹¹.
  Con supercompañeras a 10¹⁰ GeV, 8 o más (cota inferior: ahí el programa deja más libertad a los escalares de la debida).
- **Vectores ligeros:** no hay raíces con carga de e, u ni (3, 2, 5/6). Nada que lo rescate.
- Una búsqueda dirigida a las fuerzas dentro de los conjuntos protegidos no bajó de 5,3. Es una búsqueda, no una cota.

**Protón, dimensión 6:** el conjunto deja exacto el Z₃, así que ningún intercambio da p → e⁺π⁰. Los pares d ligeros no lo estropean: unos solo tocan QQ y ud, otros solo QL y ue, otros nada.

## 2. μ (*exacto* donde se dice; lo demás, con coeficientes genéricos)

| conjunto (en `data/a2cubed_51_sets.json`) | μ | pares extra sin masa | órdenes up | órdenes down | órdenes leptón |
|---|---|---|---|---|---|
| 36 vevs | **prohibido a todo orden** | **ninguno** (d ≤ 5, L ≤ 7, e ≤ 8, u 2, W 1) | 0, 1, **ausente** | 2, 8, 9 | 2, 6, 7 |
| 32 vevs | **prohibido a todo orden** | un e | 0, 1, 8 | 1, 8, 8 | 2, 5, ausente |

- En los dos: D = 0 con |v|² racionales exactos, solo queda el Modelo Estándar por el Z₃, y un vector **entero** (cargas y momento H) prohíbe H_u L para todo L. Eso es exacto dada la lista de campos. Los órdenes usan todas las reglas
  hasta siete vevs; por encima, solo cargas, sectores y momento H, y son cotas inferiores. H_d es el vector nulo real de la matriz H_u–L.
- **Corrige la búsqueda anterior** (400 intentos al azar: «al menos 7 pares sin masa»): sí hay protección con todos los pares pesados.
- **Lo que falta es rango 3 en up a la vez que los once e.** Up de rango 3 con protección sale por separado. Juntos no los encontré; el programa entero se cortó por tiempo: **abierto**, no imposible.
- Con masas de seis vevs como mucho, protección y masa para todos los L y e a la vez es imposible para cualquier H_d (*numerical*: programa entero terminado en coma flotante, un solo vector para todos los L, sin certificado exacto). Con ocho vevs sí se puede.
- Charm a un solo vev del top: demasiado pesado.

## 3 y 4

Bottom y tau salen a orden 2 frente a 0 del top en el primer conjunto. Los neutrinos son de `a2cubed-51-neutrinos`. **F = 0 no se ha mirado**: el punto 1 ya decide.

**Cómo trata `a2cubed_51_cone.py` el H_d.** `zero_cols` son los L que no pueden acoplarse a H_u. `hd` es el L que queda sin pareja en la matriz H_u–L; los Yukawas down y leptón usan solo ese L. Es una elección de componente, no el vector nulo
exacto, que puede ser mezcla: para un «imposible» hay que recorrer todos los `hd`. En `a2cubed_51_sets.py`, `mix=True` deja que los Yukawas usen cualquier L permitido por el grupo (condición necesaria, más débil).
Las entradas de `cone` son «las cargas no lo prohíben», con cualquier número de vevs; las de `sets` son productos reales de vevs que pasan todas las reglas.

# Contenido 27: cae con el criterio fijado, pero por poco menos que 51

Extras: 7 pares d, 4 L, 12 e, un Q, un u y un triplete débil. Hay dos H_u con top a orden 0, los multipletes 50 y 166. Trialidad bariónica exacta: el protón no decae con ΔB = 1.

## 1. Número leptónico: no pasa a 1 TeV

Conjunto de 26 vevs (el mejor, abajo), con H_u 50. Los cuatro dobletes ligeros son 43, 47, 51 y 125. H_d = 51, el que lleva el bottom.

| Término | Orden mínimo en vevs |
|---|---|
| QLd (λ′), por leptón (43, 47, 125 en ese orden) | 3, 15 (nada real hasta 7), 6 |
| LLe (λ) | 6 |
| H_u L (43, 51) | 11 y 11 |
| H_u L (47, 125) | nada hasta 12 |

(*numerical*: términos reales hasta 7 vevs, coeficientes genéricos; H_u L hasta 12.)

- En los conjuntos con μ prohibido a todo orden, H_u L también lo está para los cuatro dobletes. Pero ahí aparece un λ′ a orden 0, tan grande como el Yukawa del bottom.
- **El problema es la dirección de H_d** (*heuristic*). Con esta simetría L y H_d tienen la misma carga. En el conjunto de 26 vevs, 43 y 51 se acoplan a H_u al mismo orden, así que H_d sería una mezcla de los dos y dejaría un λ′ del tamaño del bottom.
- Estimación propia, sin referencia abierta: la masa de neutrino por un lazo pide λ′₃₃₃ ≲ 5·10⁻⁴ (m̃/TeV)^½. Con λ′ ≈ 0,02, m̃ ≳ 10⁶ GeV. El desalineamiento genérico de los términos blandos pide mucho más, del orden de 10¹³–10¹⁴ GeV, o un ángulo ≲ 10⁻⁶ a 1 TeV.
- λ′ a orden 3 cabría por sí solo a 1 TeV si ε ≲ 0,08.

## 2. μ, masas y Yukawas a la vez

**Conjunto de 26 vevs, H_u 50** (`a2cubed_27_sets.json`, el primero):

- D = 0 con |v|² racionales exactos; solo quedan el Modelo Estándar y el Z₃ (*exacto*).
- Todos los pares extra con masa, con términos reales de todas las reglas programadas (*numerical*): L 2, 4, 6, 7; d 1, 2, 3, 4, 4, 6, 10; e siete a 1 y luego 2, 4, 5, 6, 8; Q 3; u 1; triplete débil 6.
- Los bloques up, down y leptón, con lo pesado dentro, tienen un emparejamiento completo de términos reales de 8 vevs o menos. Bottom y top salen los dos a orden 0: bottom demasiado pesado, salvo tan β grande.
- **μ aparece por primera vez a orden 11** (tres términos). No está prohibido: solo retrasado. El conjunto ya conocido de `a2cubed-proton` (30 vevs) también es completo, con μ a orden 8.

| ε | μ = ε¹¹ × 1,2·10¹⁸ GeV |
|---|---|
| 0,05 | 6·10³ GeV |
| 0,1 | 1·10⁷ GeV |
| 0,2 | 2·10¹⁰ GeV |
| 0,3 | 2·10¹² GeV |

**μ prohibido a todo orden** (vector entero, comprobado):

- Existe con up de rango 3 (órdenes 0, 1, 5) y down 0, 5, 7: 26 vevs, H_u 166. Pero un par d, un par e y un leptón cargado quedan sin masa a todo orden. Un triplete de color sin masa lo excluye.
- En los seis caracteres, protección y up de rango 3 caben juntas solo con H_u 50 en tres y con H_u 166 en los otros tres. En los demás casos el programa entero dice «imposible» (*numerical*: coma flotante, un solo vector, H_u puro, hasta 20 vevs por entrada; sin certificado exacto).
- Protección, up de rango 3 y **todos** los pares con masa: no encontrado. Las búsquedas no lo prueban y el programa conjunto se cortó por tiempo: **abierto**. Coincide con lo que ven otras sesiones en otros contenidos.

## 3. Fuerzas: pasan solas, no junto con μ

- Con ε libre y supercompañeras a 10³ GeV basta elegir a mano 3 masas además de ε en el conjunto de 26 vevs, y 2 o 3 en el de 30 (pares de color a 10⁸ GeV o más). Son 4 cantidades como mucho: cumple el límite. Pero ε sale entre 0,35 y 0,5, y ahí μ sería de 10¹³ GeV o más.
- **Con el mismo ε para todo** y μ ≤ max(m_S, 10⁴ GeV) hacen falta más (escalares exactos):

| m_S (GeV) | ε máximo | Masas a mano, además de ε (color ≥ 10⁴) | Con color ≥ 10¹¹ |
|---|---|---|---|
| 10³ | 0,052 | 7 | 9 |
| 10⁵ | 0,065 | 6 | 8 |
| 10⁷ | 0,098 | 6 | 9 |
| 10¹⁰ | 0,184 | 5 | 10 |
| 10¹² | 0,280 | 6 | 11 |

- Sin elegir ninguna, el fallo es de 9 a 26 en 1/α. El límite era 4 contando ε: **no pasa**.
- Si μ se deja ajustado a mano, como en el modelo mínimo, vuelve a pasar con 3 masas, ε y μ: cinco cantidades.

## 4. F = 0

**No se ha mirado**, porque 1 y 3 no pasan. El conjunto es plano en D, no un vacío de la teoría.

# Criterio de aceptación, escrito antes de calcular

**Entrada.** Contenido 51, orden 0, torsión 1. Campos con `a2cubed_rank_fields.py` @ 712eb02b; conjuntos de `a2cubed_proton_vacua.jsonl` @ 830d24ca (primera línea: 39 vevs). Palabras: «vev» es el valor de un campo
en el vacío; «conjunto» es la lista de componentes neutras encendidas; Z₃ es exp[2πi(B + L − 2Y)/3]. El espectro cuenta como comprobado solo si la fila 51 con esa torsión está en los datos de `a2cubed-check`.

1. **Fuerzas, un lazo**, k = (2, 2, 10/3), datos de `a2cubed_rank_tests.py`. Los escalares de un par nunca pesan menos que las supercompañeras (m_S).
   - (a) *Todas las masas libres*, m_S = 10³, 10¹⁰ y 10¹² GeV: menor fallo en 1/α. Con triplete de color ≥ 10¹⁶ GeV y sin ese suelo (el Z₃ prohíbe también el intercambio de dimensión 6; se comprueba).
   - (b) *Número de masas elegidas*: menor número de copias con masa puesta a mano para un fallo ≤ 0,5, con las demás en M_s ε^k, k del conjunto y ε común de 0,05 a 0,5.
   - (c) *Vectores*: ¿hay raíces con carga de e, u o (3, 2, 5/6)? Se lee del espectro.
   - **Pasa** si (a) da ≤ 0,5 para algún m_S y (b) da 4 masas o menos en algún conjunto. **Cae** si (a) da > 0,5 para todos los m_S y (c) es no. Entre medias: «pasa solo con masas elegidas», y se sigue.
2. **H_u protegido.** Un conjunto S par bajo ese Z₃ con, a la vez: D = 0 con |v|² racionales exactos y solo el Modelo Estándar; un vector entero y con y·q ≥ 0 en S e y·(H_u + L) > 0 para todo L que el Z₃ no prohíba ya;
   masa permitida para todos los pares extra (menos uno de Higgs); rango 3 permitido en up, down y leptones.
   - **Pasa** con S explícito, comprobado en enteros y con términos reales de todas las reglas hasta el orden que se diga. **Imposible** solo si un programa entero sobre todos los S (todas las componentes) termina en «imposible» y
     queda un certificado en fracciones o enteros; sin él, «numerical». Cortado por tiempo: «abierto».
   - Se empieza por la condición más débil (solo cargas, cualquier número de vevs): si ya es imposible, vale para todo lo demás.
   - Si es imposible: qué condición choca, orden más alto en que puede aparecer μ, y su tamaño M_s v^k para v = 0,1, 0,2 y 0,3. Aceptable si μ ≤ 10⁴ GeV (o ≤ m_S si las fuerzas permiten m_S alta).
   - También con un H_u ligero mezcla de varios, si el puro no puede.
3. **Bottom, tau, neutrinos** (solo si 1 y 2 pasan): orden mínimo de cada Yukawa de la tercera familia. Pasa si bottom y tau salen con al menos un vev y el top con ninguno. Neutrinos: menor orden de L H_u N y masa de N.
4. **F = 0** (solo si 1 y 2 pasan): con la prueba de independencia de `a2cubed_anneal.py`, grado más alto alcanzado.
5. Si 51 cae en 1 o 2: puntos 1 y 2 para 27, 16 y 18, en ese orden, cada uno con su simetría de a2cubed-proton.

# Contenido 27: criterio de aceptación

Escrito antes de la búsqueda principal, pero **después** de una primera ojeada a dos conjuntos ya conocidos (30 y 39 vevs) y a unos pocos puntos de partida protegidos. No es un criterio ciego.

Contexto (de otras sesiones): ningún contenido de los 78 tiene hexalidad con D = 0; 27 tiene la trialidad bariónica Z₃ con D = 0. Prohíbe udd, así que el protón no decae por dimensión 4. Bajo ella L y H_d tienen la misma carga: QLd, LLe y L H_u están permitidos por el grupo.

1. **Violación de número leptónico.** Para los seis caracteres de trialidad: orden mínimo en vevs de cada entrada de QLd (λ′) y LLe (λ) por familia, con lo pesado integrado, y de L H_u. H_d = el doblete ligero con mejor bottom y tau.
   - Pasa si L H_u está prohibido a todo orden y, con ε entre 0,05 y 0,5, los tamaños ε^k caben en las cotas para m_S = 1 TeV. Pasa «solo con m_S alta» si caben a partir de un m_S mayor, que se da.
2. **μ, masas y Yukawas a la vez**, en un mismo conjunto con D = 0 y solo el Modelo Estándar × Z₃: μ prohibido a todo orden, todos los pares extra con masa y rango 3 en up, down y leptones. Los mismos grados de prueba que en 51.
3. **Fuerzas**: masas elegidas para fallo ≤ 0,5, contando ε como una elegida. Pasa con 4 o menos.

F = 0 solo si pasan 1–3. Una búsqueda sin éxito no es un «imposible».

# Límites

- Coeficientes genéricos: los órdenes son potencias de un ε común, no masas. Un lazo, sin umbrales de cuerda.
- «Todas las reglas» son las del código de `a2cubed_rules.py`; no hay segundo código. Los conjuntos usan una componente por multiplete, así que D = 0 vale con todos los generadores ocultos.
- El conjunto de 26 vevs salió de un recocido que iba prohibiendo los términos de μ encontrados. El guion que encadenaba las rondas no está en el repositorio; sí la comprobación completa del resultado.
- El primer programa de rango 3 daba «imposible» en los doce casos de 27 por un error de conteo (faltaban las columnas Q̄). Está corregido en `a2cubed_51_up.py`; 51 no tiene pares Q y no cambia.
- Varias corridas de esta tarea pasaron del tope de 200 MB (hasta 377 MB) y se pararon a mano. Desde entonces los programas nuevos se paran solos.

# Títulos propuestos para el registro (sin tocarlo)

- R6950 (`numerical`): a2cubed content 51: with extra colour above 1e16 GeV the one-loop forces miss by at least 2.3 for any masses.
- R6951 (`numerical`): a2cubed content 51: with masses eps^k at least five masses besides eps must be chosen in the two sets tested.
- R6952 (`numerical`; D = 0 and covector exact): a2cubed content 51 has a 36-vev D-flat set with mu forbidden at every order and all extra pairs massive, but no third up Yukawa.
- R6953 (`numerical`): a2cubed content 27 has a 26-vev D-flat set with exact baryon triality, all extra pairs massive, complete Yukawa matrices and mu first at order 11.
- R6954 (`numerical`; D = 0 and covector exact): a2cubed content 27 has a set with mu forbidden at every order and a rank-3 up matrix, but one d pair and one e pair massless.
- R6955 (`numerical`): a2cubed content 27: with one common eps, forces and mu need at least five masses put by hand in that set.
- R6956 (`heuristic`): baryon triality alone leaves H_d and the lepton doublets with equal charge; in the 26-vev set of content 27 neutrino masses then need heavy superpartners or alignment.

R6957–R6959 quedan libres.

# Archivos

`scripts/a2cubed_51_{forces,cone,sets,anneal,final,up}.py`, `scripts/a2cubed_27_{lepton,mu,true,joint}.py`, `data/a2cubed_51_sets.json`, `data/a2cubed_27_sets.json`.

# Siguiente paso exacto

Buscar en 27 un conjunto en el que solo un doblete ligero se acople a H_u, con los otros tres prohibidos a todo orden (vector sobre esos tres) y μ a orden 11 o más. Arreglaría a la vez el alineamiento de H_d y los neutrinos.
Se parte del conjunto de 26 vevs: 47 y 125 ya no tienen términos hasta orden 12; falta quitar los de 43. Solo si sale, F = 0 con `a2cubed_28_joint_walk.py`.
