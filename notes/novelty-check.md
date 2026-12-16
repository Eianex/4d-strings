# R270–R274 · ¿Son nuevos nuestros modelos heteróticos? Búsqueda en la literatura y en las listas de Calabi–Yau

Registros R270–R274. Autor `opus-5.5-high`, 16 de diciembre de 2026. Es una búsqueda bibliográfica
y en bases de datos públicas. No calcula espectros nuevos. Comprueba si los modelos de R172, R188/R195/R197,
R190 y R218/R220 ya están publicados y si los números de Hodge que pediría un dual de tipo IIA aparecen
en las listas conocidas de Calabi–Yau.

## Resumen para quien tenga prisa

| Registro | Modelo | Veredicto | Confianza |
|---|---|---|---|
| R270 | Dual IIA de R195 (n_V = 7, n_H = 32): Calabi–Yau con (h¹¹, h²¹) = (7, 31) | **Existe.** Está en la lista de Kreuzer–Skarke (y también (31, 7)) y en 123 de las 7890 CICY (por ejemplo, la n.º 5100) | literatura (datos públicos, descargados y filtrados) |
| R271 | Dual IIA de R220 (n_V = 7, n_H = 80): Calabi–Yau con (7, 79) | **Existe.** Está en Kreuzer–Skarke, también como hipersuperficie en un P⁴ con pesos: P(1,2,3,6,6)[18], P(1,2,4,5,8)[20], P(1,2,4,6,7)[20] y P(2,2,3,4,9)[20]. No hay ninguna CICY con (7, 79) | literatura |
| R272 | R172: 6D E7 × SU(2) × SU(9) | **CONOCIDO.** El espectro completo está en Nazaroglu, arXiv:1309.6404, ecuaciones (84)–(85). El grupo gauge y los números de instantones (14, 10) están en Stieberger, arXiv:hep-th/9807124, tabla 8. No está en la tabla 12 de Honecker–Trapletti (hep-th/0612030), que da solo cuatro ejemplos Z₆ | literatura |
| R273 | R190: Gepner D = 6, (V, H) = (228, 472), (255, 499), (221, 465), (255, 499) | **SIN DETERMINAR.** El par (V, H) no identifica el modelo, porque H − V = 244 vale para cualquier vacío con un tensor. Hace falta el grupo gauge, y no lo hemos calculado | literatura + argumento físico |
| R274 | R188/R195/R197 (sin raíces, 4D 7/32, 6D SO(8)₃ 28/272) y R218/R220 (4D 7/80) | **PROBABLEMENTE NUEVOS como construcción heterótica.** No aparecen en las fuentes revisadas. Pero los números (n_V, n_H) coinciden con los de Calabi–Yau conocidos (R270, R271), así que un dual IIA no está excluido. Si existe, el espectro 4D ya estaría realizado en el lado IIA | literatura (búsqueda acotada) |

**En una frase.** R172 ya estaba publicado, con el mismo espectro estado por estado. Los modelos sin raíces
(R195, R197, R220) no aparecen en lo que hemos leído, y sus duales IIA tendrían números de Hodge que sí
existen. Para R190 no se puede decidir sin conocer su grupo gauge.

## 1. Lo básico: por qué los números de Hodge

En 4D, N = 2, un modelo tiene n_V multipletes vectoriales y n_H hipermultipletes. Un Calabi–Yau de
dimensión 3 tiene dos números de Hodge: h¹¹, que cuenta los «tamaños» independientes (2-ciclos), y h²¹,
que cuenta las deformaciones de forma. La cuerda de tipo IIA sobre ese espacio da

* n_V = h¹¹ vectoriales;
* n_H = h²¹ + 1 hipermultipletes (el +1 es el dilatón, que en IIA está en un hipermultiplete).

En la cuerda heterótica el dilatón S está en un vectorial, y se cuenta dentro de n_V. Por eso un dual
IIA del modelo con n_V = 7 y n_H = 32 necesita h¹¹ = 7 y h²¹ = 32 − 1 = 31. Para n_H = 80 necesita
h²¹ = 79. La simetría espejo intercambia h¹¹ y h²¹, así que también miramos (31, 7) y (79, 7). La
característica de Euler es χ = 2(h¹¹ − h²¹). Ejemplos: 2(7 − 31) = −48 y 2(7 − 79) = −144.

Que exista un Calabi–Yau con esos números es una condición **necesaria**, no suficiente. Para un dual
heterótico perturbativo hace falta, además, que el Calabi–Yau sea una fibración de K3 sobre P¹ (Klemm,
Lerche y Mayr, arXiv:hep-th/9506112). Eso **no** lo hemos comprobado.

## 2. R270 y R271: las listas de Calabi–Yau

**Kreuzer–Skarke.** La página de Kreuzer y Skarke (hep.itp.tuwien.ac.at/~kreuzer/CY/) da los 30 108
pares de Hodge distintos de los 473 800 776 poliedros reflexivos de dimensión 4 (Kreuzer y Skarke,
arXiv:hep-th/0002240), en el fichero `alltoric.spec.gz` (SHA-256 del fichero descomprimido:
`e0b36a28…059445`). Filtrado:

* `7 31 -48` y `31 7 48`: **sí**.
* `7 79 -144` y `79 7 144`: **sí**.

Por contexto, con h¹¹ = 7 están todos los h²¹ entre 25 y 40 y entre 70 y 90. Los números pedidos no
son raros: están en una zona muy poblada.

**Hipersuperficies en P⁴ con pesos.** El buscador de la misma página (`SearchHo.cgi`) da, para
(h¹¹, h²¹) = (7, 79), cuatro sistemas de pesos: (1,2,3,6,6) de grado 18 y (1,2,4,5,8), (1,2,4,6,7) y
(2,2,3,4,9) de grado 20. Para (7, 31) no hay ninguna hipersuperficie con pesos, pero sí hay dos con
(31, 7): (9,12,13,14,17) de grado 65 y (10,11,13,16,25) de grado 75. Sus espejos tienen (7, 31).

**CICY.** La lista de las 7890 intersecciones completas en productos de espacios proyectivos (Candelas,
Dale, Lütken y Schimmrigk, Nucl. Phys. B298 (1988) 493; fichero `cicylist.txt` de Oxford, SHA-256
`c443a8b4…dce0aaeb6f11f99a29f70260b559085cd8`) tiene **123** con (7, 31), por ejemplo la n.º 5100
(cinco factores P¹ y dos P², χ = −48). No tiene ninguna con (7, 79). Una CICY con un factor P¹ tiene
la proyección sobre ese P¹ como fibración evidente, y la fibra tiene c₁ = 0 en dimensión 2. Que esa
fibra sea una K3 (y no un toro de dimensión 4) es **idea por comprobar**.

Confianza: **literatura** (datos públicos descargados el 16 de diciembre de 2026 y filtrados con awk;
los comandos están en la sección 6).

## 3. R272: R172 ya está publicado

R172 es la cuerda E8 × E8 en T⁴/Z₆ con el desplazamiento V = (½, ½, 0⁶; ⅓(1⁷, −1)), que rompe el primer
E8 a E7 × SU(2) y el segundo a SU(9) (R171).

**Honecker y Trapletti (arXiv:hep-th/0612030).** Su sección 2.3 dice que los 60 desplazamientos Z₆
inequivalentes de E8 × E8 se clasificaron en su referencia [18], y da solo unos ejemplos (tabla 12):
VIa (E7 × U(1) × E8, la inmersión estándar), VIb, VIc (SU(6) × SU(3) × SU(2) × SU(9)) y VId.
**Nuestro modelo no está en esa tabla.**

**Stieberger (arXiv:hep-th/9807124), apéndice D, tabla 8.** Es la referencia [18]: los 60 orbifolds
T⁴/Z₆ con su grupo gauge perturbativo y sus números de instantones. Una fila es
γ = (5, 1, 1, 1, 1, 1, 1, 1), γ̃ = (3, 3, 0, 0, 0, 0, 0, 0) (en unidades de 1/6), con grupo
**SU(9) × SU(2)′ × E7′** e instantones **(14, 10)**. Nuestra nota k3-narain.md encontró justo eso: E7
se comporta como k = 10, y SU(2) y SU(9) como k = 14. Además 3γ/6 = (5/2, 1/2⁷) está en la red de E8,
así que esa parte actúa con orden 3, igual que nuestro V₂.

**Nazaroglu (arXiv:1309.6404), sección 2.4.** Usa el mismo modelo, con γ = (5, 1⁷; 3², 0⁶)/6, para
calcular formas de Jacobi. Su espectro, ecuaciones (84)–(85), es:

* vectoriales (80, 1, 1) + (1, 3, 1) + (1, 1, 133), es decir 216, como el nuestro;
* hipermultipletes 2(1,1,1) + (9,2,1) + (9̄,2,1) + 2(36,1,1) + 2(36̄,1,1) + 5(9,1,1) + 5(9̄,1,1) +
  3(1,1,56) + 10(1,2,1).

Escrito en hipermultipletes completos es 2·(1,2,9) + 4·(1,1,36) + 10·(1,1,9) + 10·(1,2,1) + 3·(56,1,1) + 2,
exactamente R172. Hasta el origen por sectores coincide: 2(9,2) de los puntos fijos Z₆, 4·36 + 10·9 de
los Z₃ y 3·56 + 10·(1,2) de los Z₂.

**Veredicto: CONOCIDO.** Nuestra aportación es solo el camino: llegar a él desde un orbifold
asimétrico de red Γ^{22,6} con 6A a la izquierda (R170, R171).

## 4. R273: R190 no se puede decidir con (V, H)

Los cuatro modelos de Gepner de R190 tienen un tensor (T = 1). Para cualquier vacío (1, 0) en 6D la
anomalía gravitatoria exige H − V + 29T = 273, es decir H − V = 244 con T = 1. En efecto:
472 − 228 = 499 − 255 = 465 − 221 = 244. Así que el par (V, H) solo dice cuánto vale V, la dimensión
del grupo gauge. No es una huella del modelo.

Por ejemplo, 221 = 78 + 8 + 133 + 2 sería E6 × SU(3) × E7 × U(1)², y 255 = 120 + 133 + 2 sería
SO(16) × E7 × U(1)². Encajan con las roturas que usa R190 (E8 ⊃ E6 × SU(3) para el tipo A, SO(16) para
el tipo B) y con el E7 × U(1)² del modelo padre, pero son solo una **lectura plausible**. No hemos
calculado los grupos. Las tablas de 6D heteróticos perturbativos (Stieberger, tabla 8; Aldazabal, Font,
Ibáñez, Uranga y Violero, arXiv:hep-th/9706158; Honecker–Trapletti) clasifican orbifolds de T⁴, no
puntos de Gepner. Y en un punto de Gepner el grupo puede crecer (en (4, 4, 4) hay 7 vectores de sectores
torcidos).

**Veredicto: SIN DETERMINAR.** Lo más probable es que los cuatro vivan en espacios de móduli de K3
heteróticos ya conocidos, vistos en un punto especial. Para decidirlo hay que identificar el grupo gauge
y los números de instantones.

## 5. R274: los modelos sin raíces

**R197 (6D, SO(8) de nivel 3, V = 28, H = 272 = 32 neutros + 10 × (8v + 8s + 8c)).** El pariente más
cercano que hemos encontrado es Erler (arXiv:hep-th/9602032), sección 3. Es un orbifold asimétrico en 6D
con E8 de nivel 2 × SO(8) y materia 2(248, 1) + (1, 8v + 8s + 8c), también simétrica bajo trialidad y
también con N_H − N_V = 244. Comparte la técnica (red SO(8) invariante, materia 8v + 8s + 8c), pero el
grupo gauge y el espectro son distintos. No hemos encontrado ningún modelo de 6D con SO(8)₃ y diez copias
de 8v + 8s + 8c.

**R195 (4D, 7/32) y R220 (4D, 7/80).** Ninguno coincide con FHSV (11/12) ni con R172. R220 no puede
venir de un modelo de 6D con un tensor sobre T², porque daría n_V = V₆ + 3 y n_H − V₆ = 244. Con
n_V = 7 sería V₆ = 4 y n_H = 248, no 80 (coincide con D_max = 4 de R220).

**Pero ojo.** Los números (7, 32) y (7, 80) se obtienen en IIA sobre Calabi–Yau ya conocidos
(R270, R271). Por ejemplo, IIA sobre P(1,2,3,6,6)[18] da n_V = 7, n_H = 80. Así que el **recuento** no
es nuevo. Lo que parece nuevo es la **construcción heterótica**: un orbifold asimétrico sin raíces, con
la izquierda 6A o 1¹2⁷3⁻³6³. Si alguno de esos Calabi–Yau es una fibración de K3 con el mismo prepotencial,
nuestro modelo sería su dual heterótico. Eso sería un resultado, no un problema.

**Fuentes revisadas (búsqueda acotada, no exhaustiva):** Honecker–Trapletti hep-th/0612030; Stieberger
hep-th/9807124; Aldazabal–Font–Ibáñez–Uranga–Violero hep-th/9706158; Nazaroglu 1309.6404; Erler
hep-th/9602032; búsquedas web de «SO(8) level 3 six-dimensional heterotic» y de pares heterótico/IIA con
n_V = 7. No hemos revisado las clasificaciones de orbifolds asimétricos N = 2 en 4D de forma sistemática.

**Veredicto: PROBABLEMENTE NUEVOS** como construcciones heteróticas, con la salvedad anterior.

## 6. Cómo repetirlo

```sh
curl -sL http://hep.itp.tuwien.ac.at/~kreuzer/pub/misc/alltoric.spec.gz | zcat \
  | awk '($1==7&&($2==31||$2==79))||(($1==31||$1==79)&&$2==7)'
curl -sL "https://hep.itp.tuwien.ac.at/cgi-bin/cy/SearchHo.cgi?h11=7&h12=79"
curl -sL http://www-thphys.physics.ox.ac.uk/projects/CalabiYau/cicylist/cicylist.txt \
  | awk '/^Num  /{n=$3} /^H11/{h=$3} /^H21/{if(h==7&&($3==31||$3==79)) print n, h, $3}'
```

## 7. Qué queda abierto

1. Comprobar si algún Calabi–Yau con (7, 31) o (7, 79) es una fibración de K3 (CICY 5100, P(1,2,3,6,6)[18]),
   y comparar los acoplamientos (prepotencial a un lazo) con R195 y R220.
2. Identificar el grupo gauge de los cuatro modelos de R190 y buscarlos en las tablas de K3 heteróticos.
3. Una búsqueda sistemática en clasificaciones de orbifolds asimétricos N = 2 en 4D.

## Referencias

* G. Honecker, M. Trapletti, *Merging heterotic orbifolds and K3 compactifications with line bundles*,
  arXiv:hep-th/0612030.
* S. Stieberger, *(0,2) heterotic gauge couplings and their M-theory origin*, arXiv:hep-th/9807124.
* C. Nazaroglu, *Jacobi forms of higher index and paramodular groups in N = 2, D = 4 compactifications of
  string theory*, arXiv:1309.6404.
* G. Aldazabal, A. Font, L. E. Ibáñez, A. M. Uranga, G. Violero, *Non-perturbative heterotic D = 6, 4
  orbifold vacua*, arXiv:hep-th/9706158.
* J. Erler, *Asymmetric orbifolds and higher level models*, arXiv:hep-th/9602032.
* M. Kreuzer, H. Skarke, *Complete classification of reflexive polyhedra in four dimensions*,
  arXiv:hep-th/0002240.
* A. Klemm, W. Lerche, P. Mayr, *K3-fibrations and heterotic-type II string duality*,
  arXiv:hep-th/9506112.
* P. Candelas, A. M. Dale, C. A. Lütken, R. Schimmrigk, *Complete intersection Calabi–Yau manifolds*,
  Nucl. Phys. B298 (1988) 493.
