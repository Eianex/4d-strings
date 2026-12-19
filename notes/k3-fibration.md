# R288–R289 · ¿Son fibraciones de K3 los Calabi–Yau candidatos a duales IIA de R195 y R220?

Registros R288–R289. Autor `opus-5.5-high`, 16 de diciembre de 2026. Continúa R270–R274
([novelty-check.md](novelty-check.md)), que encontró Calabi–Yau con los números de Hodge adecuados
pero dejó abierta la pregunta clave: ¿son fibraciones de K3 sobre P¹? El código está en
[`src/strings4d/k3_fibration.py`](../src/strings4d/k3_fibration.py) y las pruebas en
[`tests/test_k3_fibration.py`](../tests/test_k3_fibration.py) (6 pruebas, unos 5 s).

## Resumen para quien tenga prisa

| Registro | Pregunta | Veredicto | Confianza |
|---|---|---|---|
| R288 | ¿Hay entre los candidatos (7, 31) un dual IIA de R195 (n_V = 7, n_H = 32)? | **Ninguno de los comprobados lo es.** Las 123 CICY tienen alguna fibración de K3 «evidente» (483 en total), pero ninguna da la red de la fibra que haría falta, U ⊕ D4(−3) (determinante −324). Los espejos de las dos hipersuperficies (31, 7) también son fibraciones de K3. Una de ellas tiene justo la forma buscada (fibra de rango 6, sin fibras reducibles), pero su red tiene determinante −45 (o −5), no −324. Siguen sin comprobar los demás politopos (7, 31) de Kreuzer–Skarke y la red completa de las 72 CICY no favorables | comprobado por código (redes exactas); el diccionario heterótico ↔ IIA, literatura |
| R289 | ¿Puede R220 (n_V = 7, n_H = 80) tener un dual IIA en una fibración de K3? | **No en la forma estándar, sea cual sea el Calabi–Yau.** Su red invariante D4 ⊕ U(2)² no se puede escribir como U ⊕ M, y la dualidad con una fibración de K3 lo exige. Además, el candidato concreto P(1,2,3,6,6)[18] **sí** es una fibración de K3 (fibra P(1,1,2,2)[6]), pero su red invariante tiene rango 4, no 6, y una fibra reducible aporta los otros 2 vectoriales | red y fibración: comprobado por código; la imposibilidad de U ⊕ M, argumento de Nikulin (literatura); el uso del diccionario, argumento físico |

**En una frase.** Los números (7, 32) y (7, 80) existen en el lado IIA, pero ninguno de los Calabi–Yau
que hemos mirado reproduce la estructura de red de nuestros modelos. Para R220 no la reproducirá
ninguno: si tiene un dual de tipo II, no es una fibración de K3 corriente.

## 1. Lo básico: qué es una fibración de K3 y por qué importa

**K3.** Es la única superficie compacta (dimensión compleja 2) con curvatura de Ricci nula y simplemente
conexa. Su cohomología H²(K3, Z) es una red par y autodual de signatura (3, 19). Las clases de curvas
algebraicas forman una subred, la **red de Picard**, de signatura (1, ρ − 1). ρ es el número de Picard.

**Fibración de K3 sobre P¹.** Un Calabi–Yau X de dimensión 3 es una fibración de K3 si hay una
aplicación X → P¹ (P¹ es la esfera de Riemann) cuya fibra genérica es una K3. Ejemplo clásico:
P(1,1,2,2,6)[12], la hipersuperficie de grado 12 en el espacio proyectivo con pesos (1,1,2,2,6). La
razón x₁/x₂ da el punto de P¹, y en cada fibra queda una superficie de grado 6 en P(1,1,1,3): una K3.

**Por qué importa (Klemm–Lerche–Mayr, arXiv:hep-th/9506112; Aspinwall–Louis, arXiv:hep-th/9510234).**
La cuerda heterótica en K3 × T² y la cuerda IIA en una fibración de K3 son la misma teoría. El
diccionario es:

* el dilatón heterótico S ↔ el tamaño de la base P¹;
* los demás vectoriales (T, U y las líneas de Wilson) ↔ las clases de la red de Picard de la fibra
  que son invariantes bajo la monodromía (al dar la vuelta alrededor de las fibras singulares);
* la red invariante heterótica Γ_inv, de signatura (2, n_V − 1), es **U ⊕ M**. Aquí U es el plano
  hiperbólico (la red de rango 2 con forma [[0,1],[1,0]]) y M es esa red de Picard invariante.

Así que un dual de R195 o de R220 necesita, además de los números de Hodge correctos:

1. que X sea una fibración de K3;
2. que la red M tenga rango n_V − 1 = 6, sin fibras reducibles. Cada componente extra de una fibra
   reducible aporta una clase en h¹¹ que no viene de la fibra genérica. En el lado heterótico es un
   vectorial no perturbativo. Los nuestros son todos perturbativos (U(1)⁶ izquierdo + S);
3. que U ⊕ M sea la red invariante del modelo.

**Lo que piden nuestros modelos.**

* R195/R196: Γ_inv = G1 = U ⊕ U ⊕ D4(3). Por tanto **M = U ⊕ D4(−3)**: rango 6, signatura (1, 5),
  determinante −1 · 3⁴ · 4 = −324, grupo discriminante (Z/2)² × (Z/3)⁴. D4(−3) es la red de raíces
  D4 con la forma multiplicada por −3 (el signo es el de la red de Picard).
* R220: Γ_inv = P1 = D4 ⊕ U(2)², de rango 8 (core-h4.md, §6).

## 2. Hipersuperficies con pesos: el criterio de las dos coordenadas

Para X_d ⊂ P(w₁, …, w₅) con d = w₁ + … + w₅ (la condición de Calabi–Yau), tomamos dos pesos wᵢ, wⱼ con
g = mcd(wᵢ, wⱼ). La aplicación [xᵢ^{wⱼ/g} : xⱼ^{wᵢ/g}] va a P¹. En la fibra, el par (xᵢ, xⱼ) se
sustituye por una sola coordenada de peso g, así que la fibra es una superficie de grado d en
P(g, w_k, w_l, w_m). Si k divide a w_k, w_l, w_m y d, ese espacio es el mismo que P(g, w_k/k, w_l/k,
w_m/k) con grado d/k. La fibra es una K3 cuando los pesos suman el grado: g + (w_k + w_l + w_m)/k = d/k.
Restando, la condición queda **wᵢ + wⱼ = k · g**.

Ejemplo: P(1,1,2,2,6)[12]. Con wᵢ = wⱼ = 1 es g = 1 y k = mcd(2, 2, 6, 12) = 2. Como 1 + 1 = 2 · 1, hay
fibración, y la fibra es P(1,1,1,3)[6].

**Resultados** (`weighted_k3_fibres`, prueba `test_weighted_criterion`):

| Calabi–Yau | (h¹¹, h²¹) | Pares que cumplen | Fibra |
|---|---|---|---|
| P(1,2,3,6,6)[18] | (7, 79) | (1, 2): g = 1, k = 3, 1 + 2 = 3 · 1 | **P(1,1,2,2)[6]** |
| P(1,2,4,5,8)[20] | (7, 79) | ninguno | — |
| P(1,2,4,6,7)[20] | (7, 79) | ninguno | — |
| P(2,2,3,4,9)[20] | (7, 79) | ninguno | — |
| P(9,12,13,14,17)[65] | (31, 7) | ninguno | — |
| P(10,11,13,16,25)[75] | (31, 7) | ninguno | — |

El criterio solo ve las fibraciones «por dos coordenadas». Por eso lo completamos con el criterio
tórico.

## 3. El criterio tórico (Avram, Kreuzer, Mandelberg y Skarke)

Un Calabi–Yau tórico se describe con un politopo reflexivo de dimensión 4: sus puntos enteros son
los divisores. Es una fibración de K3 cuando un hiperplano que pasa por el origen corta el politopo en
un politopo reflexivo de dimensión 3, que describe la fibra (arXiv:hep-th/9610154). Los puntos fuera
del hiperplano dicen cómo son las fibras especiales. Si a un lado hay un solo punto, con valor ±1,
esa fibra es irreducible. Si hay varios, la fibra tiene varias componentes.

Para la fibra usamos la fórmula de Batyrev (arXiv:alg-geom/9310003) del número de Picard de la K3
genérica: ρ = l(Q) − 4 − Σ_caras l*(F) + Σ_aristas l*(e) l*(e*). Aquí l(Q) cuenta los puntos enteros,
l* los puntos interiores, y e* es la arista dual. La red concreta se obtiene intersecando los
divisores tóricos en la K3 (triangulación de cada cara; `k3_toric_gram`). Hay dos controles:
P(1,1,2,2,6)[12] da ρ = 1 y la red ⟨2⟩ (la K3 de grado 2), y P(1,1,2,8,12)[24] da ρ = 2, como en la
literatura.

### 3a. R289: P(1,2,3,6,6)[18] es una fibración de K3, pero con la forma equivocada

El politopo de los rayos tiene 10 puntos (con el origen). Hay **un solo** hiperplano que da una fibra
reflexiva, el mismo de la §2. La fibra es P(1,1,2,2)[6]. Su K3 genérica tiene ρ = 4: la clase del
hiperplano, la del divisor que resuelve los 3 puntos A₁ y 2 clases no tóricas, porque ese divisor se
parte en 3 curvas. Fuera del hiperplano hay 4 puntos, con valores −2, −1, −1 y +1. La fibra sobre el
punto «−» es reducible: 2·D₁ + D_a + D_b, tres componentes. Los dos divisores que resuelven la curva de
singularidades Z₃ (x₁ = x₂ = 0) acaban dentro de esa fibra. Cuenta: h¹¹ = 7 = 4 (fibra) + 1 (base) + 2
(fibra reducible). (`test_p12366_fibration_rank4_with_reducible_fibre`.)

Así que, como dual heterótico, P(1,2,3,6,6)[18] tendría 4 + 1 = 5 vectoriales perturbativos (S
incluido) y 2 no perturbativos. R220 tiene los 7 perturbativos. **No es su dual.**

### 3b. R288: los espejos de las hipersuperficies (31, 7)

Los Calabi–Yau (7, 31) espejos de P(9,12,13,14,17)[65] y P(10,11,13,16,25)[75] se construyen con el
politopo de Newton de la ecuación original. Cada uno tiene 12 monomios, es decir, 11 rayos, y
h¹¹ = 11 − 4 = 7, todo tórico. Las fibraciones (`toric_k3_fibrations`):

| espejo de | hiperplano | ρ de la K3 genérica | puntos fuera | ρ invariante | red invariante |
|---|---|---|---|---|---|
| (9,12,13,14,17)[65] | A: (1, −4, −17, −21) | 8 | −1, +1 | **6** | rango 6, signatura (1, 5), **det −45**, Smith (1,1,1,1,3,15) |
| (9,12,13,14,17)[65] | B: (1, −3, −13, −16) | 6 | −1, +1, +1, +1 | 4 | rango 4, det −16 |
| (10,11,13,16,25)[75] | (1, 1, 1, 2) | 6 | −1, +1, +1, +1 | 4 | rango 4, det −27 |
| (10,11,13,16,25)[75] | otros dos | 4 y 1 | varios | < 4 | — |

**La fibración A es justo del tipo que buscábamos:** fibra con red invariante de rango 6 y ninguna
fibra reducible. En el lado heterótico serían 6 vectoriales perturbativos más S, como en R195. Las 2
clases de más de la K3 genérica (ρ = 8) son no tóricas, y la monodromía las intercambia. Pero la red
invariante no es U ⊕ D4(−3). La red generada por los divisores tóricos tiene determinante −45. La red
invariante de verdad es esa o una sobrerred de índice n, con determinante −45/n² (−45 o −5). Nunca
−324. Ni siquiera la parte 3: U ⊕ D4(−3) tiene (Z/3)⁴, y aquí hay como mucho un Z/3.
(`test_mirror_9_12_13_14_17_rank6_fibration_is_not_u_d4_minus3`.)

### 3c. R288: las 123 CICY (7, 31)

Una CICY es una intersección completa en un producto de espacios proyectivos. Si uno de los factores
es P¹, proyectar sobre él da una fibración. La fibra es la intersección completa de las mismas
ecuaciones en los demás factores: una superficie con c₁ = 0 que es intersección completa, y por tanto
simplemente conexa. Es una K3. La red de la fibra generada por los hiperplanos J_a de los otros
factores es J_a · J_b |_fibra = J_base · J_a · J_b en X. Calcularla es solo extraer el coeficiente de
∏ J_c^{n_c} en un producto de polinomios (`cicy_fibre_lattice`).

Resultados (lista de Oxford, `cicylist.txt`, SHA-256 `c443a8b4…dce0aaeb6f11f99a29f70260b559085cd8`):

* Las 123 CICY con (7, 31) tienen algún factor P¹: **483 fibraciones de K3 evidentes**.
* 51 tienen 7 factores (h¹¹ = 7 viene entero del ambiente; las suponemos favorables). En 43 de ellas
  hay 78 fibraciones con red de rango 6, es decir, sin fibras reducibles. Sus determinantes van de
  −80 a −192. **Ninguno es −324** ni un múltiplo −324·n², así que ninguna red invariante puede ser
  U ⊕ D4(−3). Las otras 8 solo tienen fibraciones de rango < 6, con fibras reducibles.
* Ejemplo, la n.º 5100. Proyectando sobre el P¹ que va solo en la quinta fila (grado 2 en la última
  ecuación) sale rango 6 y det −112. Sobre los otros cuatro P¹ sale rango 5.
  (`test_cicy_5100_fibres`.)
* Las 72 CICY con menos de 7 factores no son favorables: parte de h¹¹ no viene del ambiente. Para
  ellas la red completa queda **por comprobar**. La parte del ambiente tiene rango ≤ 5.

**Veredicto R288.** Ninguno de los candidatos (7, 31) comprobados es un dual de R195 con la misma red.
Quedan sin mirar los demás politopos de Kreuzer–Skarke con (7, 31), que son muchos, y la red completa
de las 72 CICY no favorables.

## 4. R289: R220 no puede tener un dual en una fibración de K3 corriente

El diccionario de §1 pide Γ_inv = U ⊕ M. Para R220, Γ_inv = D4 ⊕ U(2)². Su grupo discriminante es
(Z/2)⁶ (D4 da (Z/2)² y cada U(2) da otro (Z/2)²), y la forma cuadrática discriminante toma valores
enteros en todos sus elementos. Es una red 2-elemental «par» (δ = 0 en la notación de Nikulin).

Si fuera U ⊕ M, M tendría rango 6 y el mismo grupo (Z/2)⁶, de longitud igual a su rango. Eso fuerza
M = N(2), con N unimodular. Que la forma discriminante tome valores enteros obliga a que N sea par. Pero
una red par y unimodular tiene signatura ≡ 0 (mód 8), y la de N sería (1, 5), con diferencia −4.
**Contradicción.** Así que D4 ⊕ U(2)² no contiene ningún U como sumando directo. Es lo mismo que
core-h4.md encontró por otro camino: R220 no tiene ningún plano U invariante y su dimensión máxima es 4.

**Qué significa.** Un dual IIA de R220 en una fibración de K3 corriente (tipo Kachru–Vafa) tendría un
límite de base grande. En el lado heterótico ese límite deja U ⊕ M en la red invariante, y R220 no
lo tiene. Por eso no es una cuestión de buscar mejor en las listas: **ningún** Calabi–Yau (7, 79)
fibrado en K3 tiene la red de R220. Si R220 tiene un dual de tipo II, será otra cosa: un orbifold
asimétrico o con acción libre, una compactificación no geométrica, o un dual sin régimen heterótico
débil. Que R220 no tenga descompactificación (D_max = 4) encaja con eso. Confianza: el álgebra de
redes es literatura (Nikulin, *Integral symmetric bilinear forms and some of their applications*,
Math. USSR Izv. 14 (1980) 103) aplicada a un caso concreto. Que el dual tenga que ser de la forma
U ⊕ M es un argumento físico (el diccionario de Aspinwall–Louis).

Para R195 no hay obstrucción de este tipo, porque G1 = U ⊕ U ⊕ D4(3) sí contiene U. Lo que falta es
encontrar el Calabi–Yau.

## 5. Qué significa para el objetivo

* La novedad de R274 sale **reforzada**. Para R220 no hay dual de tipo «K3 fibrado» posible. Para R195,
  los candidatos naturales (CICY, hipersuperficies con pesos) no tienen la red correcta.
* La fibración A del espejo de P(9,12,13,14,17)[65] es un caso instructivo: la estructura es la buena
  (6 + 1 vectoriales, ninguna fibra reducible) y la red no. El número (n_V, n_H) no basta. El dato que
  decide es la red, y en nuestros modelos esa red viene de la simetría 6A.
* **Idea por comprobar:** U ⊕ D4(−3) tiene un discriminante (Z/3)⁴ muy «3-ádico». Es el tipo de red de
  Picard que aparece en K3 con un automorfismo de orden 3. Un dual de R195 podría ser un cociente
  (K3 × T²)/Z₃ o /Z₆ de tipo FHSV, más que una hipersuperficie tórica.

## 6. Cómo repetirlo

```sh
curl -sL http://www-thphys.physics.ox.ac.uk/projects/CalabiYau/cicylist/cicylist.txt > cicylist.txt
python - <<'EOF'
from strings4d.k3_fibration import *
L = parse_cicylist(open("cicylist.txt").read())
for c in L:
    if (c["h11"], c["h21"]) == (7, 31):
        for b in p1_rows(tuple(c["rows"])):
            print(c["num"], b, lattice_invariants(cicy_fibre_lattice(tuple(c["rows"]), b)))
print(toric_k3_fibrations(dual_points_w1((1, 2, 3, 6, 6))))
print(toric_k3_fibrations(newton_points((9, 12, 13, 14, 17))))
EOF
pytest -q tests/test_k3_fibration.py
```

## 7. Qué queda abierto

1. Recorrer todos los politopos de Kreuzer–Skarke con (h¹¹, h²¹) = (7, 31), buscar sus fibraciones de
   K3 y quedarse con las de red invariante de rango 6 y determinante −324·n².
2. La red completa (no solo la parte del ambiente) de las 72 CICY no favorables.
3. Probar la idea de §5: una K3 con red de Picard U ⊕ D4(−3) y un cociente de tipo FHSV con
   (n_V, n_H) = (7, 32).
4. Si aparece un candidato, comparar el prepotencial a un lazo (las clases de Gromov–Witten de la fibra
   frente a los umbrales heteróticos de R195).

## Referencias

* A. Klemm, W. Lerche, P. Mayr, *K3-fibrations and heterotic-type II string duality*,
  arXiv:hep-th/9506112.
* P. S. Aspinwall, J. Louis, *On the ubiquity of K3 fibrations in string duality*, arXiv:hep-th/9510234.
* S. Hosono, B. H. Lian, S.-T. Yau, *Calabi–Yau varieties and pencils of K3 surfaces*,
  arXiv:alg-geom/9603020.
* A. C. Avram, M. Kreuzer, M. Mandelberg, H. Skarke, *Searching for K3 fibrations*, arXiv:hep-th/9610154.
* V. V. Batyrev, *Dual polyhedra and mirror symmetry for Calabi–Yau hypersurfaces in toric varieties*,
  arXiv:alg-geom/9310003.
* V. V. Nikulin, *Integral symmetric bilinear forms and some of their applications*, Math. USSR Izv. 14
  (1980) 103.
* P. Candelas, A. M. Dale, C. A. Lütken, R. Schimmrigk, *Complete intersection Calabi–Yau manifolds*,
  Nucl. Phys. B298 (1988) 493.
