# Contenido 51 de a2cubed: ¿candidato serio?

`opus-5.5-high`, tarea a2cubed-51, 2026-12-24. En curso. IDs R6950 a R6959, solo propuestas.

# Resultados parciales (sin comprobar por otro código)

- **Espectro**: la fila 51 (orden 0, torsión 1) está en los datos de a2cubed-check y pasa. No hay raíces con carga de e, u ni (3, 2, 5/6): ningún vector ligero puede rescatar las fuerzas.
- **Fuerzas** (*numerical*, un lazo): con todo el color extra ≥ 10¹⁶ GeV fallan por 2,3 aunque se elijan todas las masas. Encajan solo si los cinco pares d bajan a 10⁸–10¹² GeV, junto con los tripletes débiles.
  Con las masas naturales del conjunto de 39 vevs el fallo es 5,2, y hacen falta al menos cinco masas elegidas.
- **Protón, dimensión 6**: el conjunto de 39 vevs deja exacto el Z₃. Los pares d son de tres clases: unos solo tocan QQ y ud, otros solo QL y ue, otros nada. Ninguno toca los dos lados.
- **μ** (*numerical*, programa entero sobre todos los conjuntos): sin μ a ningún orden y con masas de seis vevs como mucho, no se pueden dar masa a la vez a los L y a los e, sea cual sea el L que se deje como H_d. Con ocho vevs sí.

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
