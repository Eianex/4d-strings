# R296–R297 · Los grupos gauge de los cuatro vacíos de Gepner de R190, y si son nuevos

Registros R296–R297. Continúa [R190–R193](intrinsic-core-d6-gepner.md) (#318) y
[la búsqueda de novedad](novelty-check.md) (R273, que dejó R190 como **SIN DETERMINAR** porque solo
habíamos contado dimensiones). Autor `opus-5.5-high`, 16 de diciembre de 2026. Código en
[`src/strings4d/r190_groups.py`](../src/strings4d/r190_groups.py), pruebas en
[`tests/test_r190_groups.py`](../tests/test_r190_groups.py) (8 pruebas, unos 30 s). Todo es exacto
(fracciones). Solo primos 2 y 3.

## Respuesta corta

| Registro | Contenido | Confianza |
|---|---|---|
| R296 | Los grupos gauge y la materia cargada de los cuatro modelos (tabla abajo). Todos los factores están a nivel 1. Las anomalías gauge 6D factorizan factor a factor, con vectores b enteros en la red U. Los modelos A están en la clase de números de instantón (12, 12); los B, en la clase (16, 8) | comprobado por código (exacto) + condiciones de anomalía de la literatura |
| R297 | Veredicto de novedad. **B (4,4,4) = B (1,10,10): CONOCIDO.** Su espectro no abeliano coincide, estado por estado, con el modelo IVc (Z₄) de Honecker–Trapletti. Difieren en un U(1) y un singlete más, el realce del punto de Gepner. **A (1,10,10): PROBABLEMENTE NUEVO. A (4,4,4): PROBABLEMENTE NUEVO**, con rango 18 y un SU(4) que sale del sector torcido. Ninguno de los dos aparece en las tablas perturbativas completas Z₂, Z₃, Z₄ y Z₆ revisadas | literatura (búsqueda acotada) |

| Modelo | (V, H) | Grupo gauge (rango) | Hipermultipletes |
|---|---|---|---|
| A (4,4,4) | (228, 472) | E7 × E6 × SU(4) × U(1)² (18) | 4·56 + 6·27 + 16·4 + 2·6 + 10·1 |
| B (4,4,4) | (255, 499) | E7 × SO(16) × U(1)² (17) | 6·56 + 8·16 + 35·1 |
| A (1,10,10) | (221, 465) | E7 × E6 × SU(3) × U(1)² (17) | 4·56 + 6·27 + 18·3 + 25·1 |
| B (1,10,10) | (255, 499) | E7 × SO(16) × U(1)² (17) | 6·56 + 8·16 + 35·1 |

Comprobación de cuentas: por ejemplo, en A (4,4,4) V = 133 + 78 + 15 + 2 = 228 y
H = 4·56 + 6·27 + 16·4 + 2·6 + 10 = 224 + 162 + 64 + 12 + 10 = 472. «n·R» significa n
hipermultipletes completos en la representación R (un 56 se puede partir en dos medios).

## 1. Lo básico: cómo se lee un grupo gauge en una cuerda heterótica

En la cuerda heterótica, un bosón gauge sin masa es un estado con dos mitades. La derecha es la
parte «vector» de las cuatro direcciones transversas. La izquierda es una **corriente** de peso
conformal 1: un estado de la parte interna izquierda con energía h = 1. Cuántas corrientes hay y
cómo se cargan unas bajo otras fija el álgebra de Lie del grupo gauge.

* El **rango** es el número de corrientes que conmutan entre sí (los «generadores de Cartan»).
* Las demás corrientes son **raíces**: tienen carga bajo el Cartan y van en parejas ±.
* El **nivel** k mide la normalización. Aquí todo sale de subgrupos de E8 o de E7 a nivel 1.

Un truco útil: a nivel 1, cada factor solo admite unas pocas representaciones para la materia, cada
una con un peso h fijo. Para E7 son la 56 (h = 3/4) y el singlete. Para E6, la 27 (h = 2/3). Para
SU(3), la 3 (h = 1/3). Para SU(4), la 4 (h = 3/8) y la 6 (h = 1/2). Para SO(16), la 16 (h = 1/2).
Así, mirar la «etiqueta» de cada estado basta para saber en qué representación vive.

## 2. R296: las corrientes, una por una

El motor de R190 ya enumeraba todos los estados sin masa. Ahora guarda también sus etiquetas
izquierdas (parámetro `record=True`). Las cuentas por sector k = 0, …, 5 del giro de orden 6:

**Sector sin giro (k = 0), los cuatro modelos.**

* Vacío izquierdo: 66 corrientes de SO(12), 3 corrientes U(1) J₁, J₂, J₃ (una por cada modelo
  minimal) y las del E8 oculto ya roto: E6 × SU(3) (78 + 8 = 86) en A, SO(16) (120) en B.
  Comprobación: 66 + 3 + 86 = 155 y 66 + 3 + 120 = 189, justo lo que sale.
* 64 estados con el espinor de SO(12), y 2 estados de flujo espectral (0, ±2, 2)³. Junto con
  SO(12) y la suma J₁ + J₂ + J₃ forman **E7**, porque E7 ⊃ SO(12) × SU(2) con
  133 = (66, 1) + (1, 3) + (32, 2): 66 + 3 + 64 = 133. Es el E7 de siempre del modelo de Gepner
  (2, 2), que no se rompe porque 6A tiene determinante 1.
* Sobran dos combinaciones de los J_i (J₁ − J₂ y J₁ + J₂ − 2J₃): son **dos U(1)** extra. Ya
  estaban en el modelo (2, 2) sin orbifold, que tiene E8 × E7 × U(1)²: es el conocido realce
  de los puntos de Gepner.

**Sectores torcidos.** Solo A (4,4,4) tiene vectores ahí: 3 en k = 1, 1 en k = 3, 3 en k = 5.

* En k = 1 la izquierda es (0,10,2) ⊗ (0,2,2) ⊗ vacío, con la clase 1 de SU(3): un **triplete**
  de SU(3). Sus cargas de Gepner son (q₁, q₂, q₃) = (2/3, −2/3, 0). Es neutro bajo el U(1) de E7
  (2/3 − 2/3 = 0) pero tiene carga 4/3 bajo J₁ − J₂. En k = 5 está el antitriplete con la carga
  opuesta. Un SU(3) × U(1) más un 3 y un 3̄ cargados es exactamente **SU(4)**:
  15 = 8 + 1 + 3 + 3̄. (No puede ser G2: allí el U(1) conmutaría con todo.)
* En k = 3 hay una sola corriente: el primario (4,0,0) del tercer factor k = 4, de peso 1 y carga
  0. Al ser una sola, no puede ser raíz, porque las raíces van en parejas. Es un **U(1) nuevo**,
  y el rango sube a 18.

**La materia.** Los 56 de E7 se cuentan por sus 32 estados espinoriales de SO(12). Los 27 de E6 y
los tripletes de SU(3) se leen en la clase del E8 oculto. Los 16 de SO(16) se leen en la clase
vectorial de D8. Para SU(4) hay que separar la 4 de la 6. Ambas contienen un triplete de SU(3),
pero con distinta carga bajo J₁ − J₂. Con la normalización de la raíz (3 con carga 4/3):

* 4 = 1₋₁ + 3₁/₃ (traza cero: −1 + 3·(1/3) = 0);
* 6 = 3₋₂/₃ + 3̄₂/₃ (traza cero: 3·(−2/3) + 3·(2/3) = 0).

El código calcula las cargas de cada estado a partir de sus etiquetas. Sale 12 tripletes con carga
1/3 y 3 con −2/3 en cada sector, es decir, **16 cuartetos y 2 sextetos**. Además encuentra los 16
singletes de SU(3) con carga ±1 en los sectores 0 y 3, que completan los 16 cuartetos.

## 3. R296 bis: las anomalías factorizan

En 6D la anomalía tiene que factorizar para que el mecanismo de Green–Schwarz la cancele. Usamos
las condiciones de Kumar, Morrison y Taylor (arXiv:1008.1062, ecuaciones 6–12). Para cada factor
simple i, con x_R el número de hipermultipletes en la representación R:

* 0 = B_adj − Σ x_R B_R (no puede quedar un término tr F⁴ suelto);
* a·b_i = (λ_i/6)(A_adj − Σ x_R A_R);
* b_i·b_i = (λ_i²/3)(Σ x_R C_R − C_adj).

Aquí tr_R F² = A_R tr F² y tr_R F⁴ = B_R tr F⁴ + C_R (tr F²)², y λ = 1, 2, 6, 12 para SU(N),
SO(N), E6 y E7. Con un tensor (T = 1), a y los b_i viven en la red U, de forma [[0, 1], [1, 0]],
con a = (−2, −2), y a·a = 8 = 9 − T. Resultados:

| Modelo | Factor | B | a·b | b·b | b entero |
|---|---|---|---|---|---|
| A (ambos) | E7, E6, SU(3) o SU(4) | 0 | −2 | 0 | (1, 0) |
| B (ambos) | E7 | 0 | −6 | 4 | (1, 2) |
| B (ambos) | SO(16) | 0 | 2 | −4 | (1, −2) |

Ningún hipermultiplete lleva carga bajo dos factores, así que hace falta b_i·b_j = 0. Se cumple:
en A todos los b son iguales, y en B (1, 2)·(1, −2) = 1·(−2) + 2·1 = 0.

La condición B para SU(4) es una comprobación **independiente** de la separación 4/6: con
B_adj = 8, B_4 = 1 y B_6 = −4 queda 8 − 16·1 − 2·(−4) = 0. Si todos los tripletes fueran
cuartetos (20·4), o todos sextetos (10·6), fallaría.

**Lectura heterótica.** En E8 × E8 sobre K3 los números de instantón suman 24. Un fibrado SU(2)
con k instantones deja k/2 − 2 copias de la 56 de E7. Uno SU(3) deja k − 6 copias de la 27 de E6.
En A, 4 = 12/2 − 2 y 6 = 12 − 6: clase **(12, 12)**. En B, 6 = 16/2 − 2: clase **(16, 8)**, la
misma que la de los b de la tabla.

Confianza: **comprobado por código** (exacto). Las condiciones de anomalía son de la literatura.
Los U(1) no se comprueban: haría falta su normalización y sus cargas completas.

## 4. R297: ¿son nuevos?

Fuentes revisadas (se leyeron las tablas): Aldazabal, Font, Ibáñez, Uranga y Violero,
arXiv:hep-th/9706158, tabla 1 (todos los orbifolds perturbativos Z₂ y Z₃). Honecker y Trapletti,
arXiv:hep-th/0612030, tablas 9, 11 y 12 (E8 × E8 sobre T⁴/Z_N, N = 2, 3, 4, 6).

* **B (4,4,4) y B (1,10,10): CONOCIDO.** El modelo IVc de Honecker–Trapletti (Z₄, desplazamiento
  ¼(1², 0⁶; 4, 0⁷)) tiene E7 × U(1) × SO(16), con (56)₁ + 2·1 sin giro, 8·(16) en el sector
  torcido y 5·56 + 32·1 en el sector T². Eso da 6·56 + 8·16 + 34 singletes (la suma es nuestra,
  la tabla no la da): (V, H) = (254, 498). El nuestro tiene un U(1) más y un singlete más,
  (255, 499). Es lo esperable en un punto de Gepner con realce. La parte no abeliana coincide
  exactamente, y la clase de instantones (16, 8) también. Que dos «portadores» distintos, (4,4,4)
  y (1,10,10), den el mismo espectro encaja con que es un punto del mismo espacio de módulos.
* **A (1,10,10): PROBABLEMENTE NUEVO.** Lo más parecido es IIId (Z₃, en las dos fuentes):
  E6 × SU(3) × E7 × U(1), pero en la clase (18, 6), con una sola 56 y doce 27. El nuestro está en
  la clase (12, 12), con 4·56 + 6·27 + 18·3. Ningún otro modelo Z₂, Z₃, Z₄ o Z₆ de esas tablas
  tiene E7 junto a E6.
* **A (4,4,4): PROBABLEMENTE NUEVO**, y es el más raro: rango 18 (los orbifolds de T⁴ sin líneas
  de Wilson tienen rango 16) y un SU(4) cuyas raíces cargadas vienen del sector torcido. No hay
  E7 × E6 × SU(4) en ninguna de las tablas.

**Lo que no se ha mirado:** orbifolds con líneas de Wilson, orbifolds no abelianos, otras
construcciones de Gepner asimétricas en 6D y compactificaciones suaves con fibrados de línea más
allá de las tablas citadas. Por eso es «probablemente», no «nuevo». Además, un modelo con
E7 × E6 × SU(3) en la clase (12, 12) podría estar en el mismo espacio de módulos que algún modelo
conocido de rango 16, conectado rompiendo U(1)s. Para descartarlo habría que seguir esa ruptura.

## 5. Qué significa para el objetivo

R190 era un resultado de coherencia (D = 6 con un tensor, 273). Ahora tiene contenido físico.
La variante B es un vacío conocido visto desde un punto de Gepner. La variante A es la candidata
interesante. Sobre (4,4,4) el giro del lado derecho **crea simetría gauge nueva** (SU(3) → SU(4)
y un U(1) más), algo que un orbifold geométrico de T⁴ no hace. Sigue siendo una idea por
comprobar que esto tenga algo que ver con D = 4.

**Siguiente paso:** cargas U(1) completas y anomalías mixtas U(1); buscar A (1,10,10) y A (4,4,4)
en la literatura de orbifolds con líneas de Wilson y de Gepner asimétricos en 6D.
