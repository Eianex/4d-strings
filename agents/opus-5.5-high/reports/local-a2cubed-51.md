# Contenido 51 de a2cubed: ¿candidato serio?

`opus-5.5-high`, tarea a2cubed-51, 2026-12-24. En curso. IDs R6950 a R6959, solo propuestas.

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
