# R810–R815 · SU(5) de nivel 2 en Z6-II: sí, pero en Spin(32)/Z2, no en E8 × E8

Registros R810–R815 (tarea #130). Autor `opus-5.5-high`, 17 de diciembre de 2026. Continúa
[core-44.md](core-44.md) (R790–R793). Código:
[`src/strings4d/core_fortysix.py`](../src/strings4d/core_fortysix.py); pruebas rápidas (≈ 4 s):
[`tests/test_core_fortysix.py`](../tests/test_core_fortysix.py). Solo aparecen los primos 2 y 3.

## Respuesta corta

1. **La literatura ya conocía nuestro no-go** (R810, *literatura*). Aldazabal, Font, Ibáñez y
   Uranga (AFIU, hep-th/9410206, sección 5, ec. (p10)) demuestran exactamente R790: con un
   desplazamiento simétrico V = (d/N) ⊗ (d/N) que intercambia E8 ↔ E8', la invariancia modular
   pide 2Σd² − (a² + b² + c²) ≡ 0 (mód 2N). El primer término es ≡ 0 (mód 4) y el segundo ≡ 2
   (mód 4), así que nunca se cumple para N par. Su frase es «the permutation modding mechanism in
   E8 × E8 through symmetric orbifolds cannot possibly work». core-44 lo redescubrió y lo extendió
   a líneas de Wilson (R791).
2. **Cómo consiguen el nivel 2 los modelos conocidos** (R810). Ninguno usa E8 × E8 simétrico.
   Todos parten de la cuerda heterótica **Spin(32)/Z2**, de dos formas:
   * permutando bloques SO(10) dentro de SO(32), puestos como línea de Wilson cuantizada
     (θ, e₁ | Π, W) en Z4 o Z2 × Z2 (hep-th/9410206 §5; hep-th/9508033 §2–3);
   * con una **dirección plana** que rompe dos factores de nivel 1 a su diagonal.
     El ejemplo es un modelo **Z6-II** (su «Z6′»): v = (1, 2, −3)/6 sobre la red SU(3)³, con
     V = (1/6)(1⁶, −2⁵, 3⁴, 0) y sin líneas de Wilson (hep-th/9508033 §5.2).

   Dienes y March-Russell (hep-th/9604112 §7) dicen que el SU(5) de nivel 2 solo se obtiene por
   inmersión diagonal. Kakushadze y Tye (hep-th/9512155, una charla) usan orbifolds asimétricos no
   abelianos.
3. **Hemos reproducido el modelo Z6-II de AFIU con código propio** (R811, *comprobado por código*).
   Sale el grupo SU(6) × SU(5) × SO(8) × U(1)³ y coincide cada entrada de su tabla: sectores,
   multiplicidades y cargas. Las anomalías no abelianas se anulan y hay un único U(1) anómalo.
4. **SU(5) de nivel 2 con un adjunto** (R812, *comprobado por código*; la planitud es un
   *argumento físico*). Unos valores esperados en el tercer plano rompen SU(6) × SU(5) a la
   diagonal SU(5)₂. Los datos son:
   * k_Y = 10/3 y k_Y/k₂ = 5/3, así que sin²θ_W = 3/8;
   * 3 familias netas, más una «familia exótica» 15̄ + 9 × 5;
   * un **24 adjunto** sobrevive;
   * la dirección es D-plana, incluido el término FI, y F-plana.
5. **SU(5)₂ → Modelo Estándar por la misma dirección plana** (R814, *argumento físico*). Basta con
   dar valores distintos a las componentes de color y de isospín.
6. **En E8 × E8 con Z6-II es imposible** (R813, *demostración simbólica con comprobación por
   código*). No se puede ni por el orbifold ni por valores esperados, con cualquier línea de
   Wilson, abeliana o no.
7. **Veredicto** (R815). El SU(5) de nivel 2 sí se alcanza con los primos 2 y 3 y en Z6-II, pero
   en la cuerda Spin(32)/Z2. La ruta no es ninguna de las tres de R793, sino (d): **cambiar de red
   gauge y romper a la diagonal con una dirección plana**. En E8 × E8, el mismo mecanismo necesita
   un sector con torsión (0, 1/4, −1/4) o (0, 1/6, −1/6), es decir Z2 × Z6, Z3 × Z6, Z6 × Z6,
   Z12-II, … (todos con los primos 2 y 3).

## 1. Qué es «nivel 2» y por qué lo queremos

Un grupo gauge que sale de la cuerda tiene un **nivel** k, un entero que mide «cuántas veces» cabe
dentro de la red de 16 dimensiones de la cuerda heterótica. Con k = 1, los únicos escalares que
pueden ser ligeros tienen un peso conforme h < 1. El adjunto de SU(5) tiene h = 5/(5 + 1) = 5/6 a
nivel 1, pero no aparece como estado sin masa junto con fermiones quirales; es un resultado
estándar, citado también por Kakushadze y Tye. Sin un 24 no se puede romper SU(5), y eso es lo que
nos bloqueaba en R622, R710–R715 y R750.

Con k = 2 la cuenta cambia: h(24) = 5/(5 + 2) = 5/7, y el 24 puede ser ligero. La forma estándar
de conseguir k = 2 es la **diagonal**. Si tenemos dos SU(5) de nivel 1, SU(5)_a × SU(5)_b, y
rompemos a los elementos (g, g), la diagonal tiene nivel 1 + 1 = 2. En el código se ve en que las
raíces simples de la diagonal, α_i + α'_i, tienen productos escalares 2·C_A4, el doble de la matriz
de Cartan (`DIAG_SIMPLE`).

## 2. El modelo AFIU en Z6-II (R811)

**Datos.**

* Cuerda heterótica Spin(32)/Z2: la red D16⁺, formada por vectores enteros o semienteros de 16
  componentes cuya suma es par.
* Torsión v = (0, 1/6, 1/3, −1/2), con la helicidad primero.
* Red del toro SU(3)³.
* Desplazamiento V = (1/6)(1,1,1,1,1,1, −2,−2,−2,−2,−2, 3,3,3,3, 0).

Cumple el *level matching*:

* V² = (6·1 + 5·4 + 4·9)/36 = 62/36;
* v² = (1 + 4 + 9)/36 = 14/36;
* 6(V² − v²) = 6·48/36 = 8, que es par.

**Grupo gauge.** Las raíces P (P² = 2) con P·V entero dan 74 raíces:

* 30 de SU(6), en las coordenadas 1–6;
* 20 de SU(5), en las coordenadas 7–11;
* 24 de SO(8), en las coordenadas 12–15;
* más U(1)³, con Q₁ = Σ_{1..6} P_i, Q₂ = Σ_{7..11} P_i y Q₃ = P₁₆.

**Espectro.** Para cada sector θ^k se procede así:

1. Se buscan los momentos izquierdos p = P + kV con p²/2 + N = 1 − E₀(k), donde
   E₀(k) = ½ Σ η_i(1 − η_i) y η_i = frac(k v_i).
2. Se buscan los momentos derechos q + kv con (q + kv)² = 1 − 2E₀.
3. Se proyecta con la fase
   Φ = p·V − (q + kv)·v + (N − N̄)·v − (k/2)(V² − v²).

Φ tiene que compensar la fase geométrica de la combinación de puntos fijos. En la red SU(3)³ hay:

* en θ, 12 puntos fijos, todos invariantes;
* en θ², 9, de los que 3 son invariantes y 3 forman pares, lo que da multiplicidades 6 (Φ = 0) y
  3 (Φ = 1/2);
* en θ³, 16, de los que 4 son invariantes y 4 forman órbitas de 3, lo que da 8 (Φ = 0) y 4 y 4
  (Φ = 1/3 y 2/3).

**Resultado.** La tabla de AFIU se reproduce entera; la prueba compara entrada por entrada. Su
fila «θ²» es la suma de nuestros sectores T2 y T4: el sector θ² tiene un toro fijo, como en N = 2,
y da ambas quiralidades. Además:

* las anomalías cúbicas de SU(6) y de SU(5) valen 0;
* con el signo contrario en la fase de vacío, la de SU(6) vale 203364 ≠ 0, lo que fija el
  convenio sin ambigüedad;
* las trazas valen Tr(Q₁, Q₂, Q₃) = (−144, 120, −72), así que hay un único U(1) anómalo, en la
  dirección T = −24·(1⁶, −1⁵, 0⁴, 3);
* control: la inmersión estándar en E8 × E8 da E6 × E8 con la anomalía de E6 nula.

## 3. La ruptura a SU(5)₂ (R812, R814)

**Los campos y la dirección plana.** En el tercer plano no torcido U3 (torsión de orden 2) están
(6, 5̄) y (6̄, 5). La dirección es

  ⟨(6^i, 5̄^a)⟩ = ⟨(6̄^i, 5^a)⟩ = ν δ^{ia},  i, a = 1…5.

Esta dirección:

* **Es D-plana.** Los pesos e_i − e_{6+i} y su opuesto van por pares, así que se cancelan todos
  los términos D de Cartan de SU(6), SU(5) y los U(1).
* **Deja invariante la diagonal.** Sus etiquetas de Dynkin bajo SU(5)_diag son 0.
* **Rompe a SU(5)₂ × U(1)³ × SO(8).**

**Recuentos bajo SU(5)₂** (fermiones izquierdos, *comprobado por código*):

| representación | 10 | 1̄0 | 15̄ | 5 | 5̄ | 24 |
|---|---|---|---|---|---|---|
| número | 6 | 9 | 1 | 37 | 25 | 2 |

* **Neto.** Quedan 3 × (1̄0 + 5) + 15̄ + 9 × 5, con anomalía de SU(5) igual a
  3·(−1 + 1) − 9 + 9 = 0. Coincide con lo que dice AFIU: «three chiral generations» más una
  «exotic family» 15̄ + 9 × 5.
* **El adjunto.** Los dos 24 del espectro están en U3. La ruptura de SU(6) × SU(5) × U(1) a SU(5)
  come 24 + 5 + 5̄ + 1, y en U3 hay exactamente un 5 y un 5̄. Por tanto **queda un 24**.

**El término FI.** El U(1) anómalo genera un término de Fayet–Iliopoulos que hay que compensar sin
romper SU(5)₂. Un programa lineal (`fi_cancellation`) encuentra una solución con coeficientes no
negativos. Solo usa:

* el 8_v de SO(8) en U3, con Q₃ = +1 y los dos pesos e₁₆ ± e₁₂, que rompe el SO(8) oculto;
* la sexta componente del 6 de U1, con Q₃ = +1, que es un singlete de SU(5)₂;
* un desequilibrio del par de U3 que compensa el término D de SU(6).

**La planitud F** (*argumento físico*):

* El único acoplamiento cúbico U1·U3·U2 que toca estos campos es 6 · (6̄, 5) · (1, 5̄). Contrae la
  sexta componente con las cinco primeras, así que vale 0.
* Los monomios hechos solo de U1 y U3 están prohibidos por la regla del momento H del plano 2.

**Al Modelo Estándar** (R814, *argumento físico*). Con valores distintos,
⟨(6, 5̄)⟩ = ⟨(6̄, 5)⟩ = diag(ν, ν, ν, μ, μ), cada par sigue equilibrado, así que la dirección sigue
siendo D-plana y F-plana. El grupo cae directamente a SU(3)₂ × SU(2)₂ × U(1)_Y con
Y = (y, 0, y, 0⁵) e y = (−1/3, −1/3, −1/3, 1/2, 1/2). Entonces |Y|² = 2 · 5/6 = 5/3 y
**k_Y = 2|Y|² = 10/3**, con k₃ = k₂ = 2 y sin²θ_W = 3/8 en la escala de cuerdas. La ruptura de la
GUT es un módulo del plano U3: su escala no queda fijada en teoría de perturbaciones.

**Costes de este punto** (*literatura*, AFIU; no recalculado aquí). Con la actitud abierta del
propietario, son preguntas abiertas, no defectos:

* el 15̄ contiene un sextete de color (6, 1, −2/3);
* hay 9 quíntuples de más;
* los 1̄0 físicos están en θ³ y no tienen el acoplamiento 1̄0 · 1̄0 · 5, así que no hay Yukawa del
  top a nivel árbol;
* la separación doblete-triplete no está resuelta.

## 4. Por qué no en E8 × E8 con Z6-II (R813)

Según Dienes y March-Russell, SU(5)₂ solo puede ser la diagonal de dos SU(5) de nivel 1, SU(5)_a y
SU(5)_b. Cualquier SU(5) de nivel 1 dentro de E8 × E8 es regular. Hay dos maneras de llegar a la
diagonal, y las dos fallan.

**(i) Como grupo no roto del orbifold.**

* Si las dos copias están en E8 distintos, hace falta el intercambio, que R790 y R791 excluyen.
* Si están en el mismo E8, forman el A4 + A4 regular, cuyo pegamento es el código
  {(c, 2c) mód 5}. El código (`e8_a4a4_glue`) da {(0,0), (1,2), (2,4), (3,1), (4,3)}.
* Los únicos intercambios de los dos A4 que respetan ese pegamento son (x, y) ↦ (y, x̄) y
  (ȳ, x), comprobado por enumeración. Ninguno fija punto a punto la diagonal {(g, g)} ni la
  antidiagonal {(g, ḡ)}: su grupo fijo es SO(5).
* Como el centralizador de la diagonal no puede mezclar los dos 24, ningún automorfismo, interno o
  no, deja como álgebra fija exactamente la diagonal.

**(ii) Por valores esperados.** Hace falta un campo sin masa con una componente (R, R̄) bajo
SU(5)_a × SU(5)_b con R no trivial; si no, no hay ningún singlete de la diagonal que no lo sea
también del producto.

* **Sector no torcido.** Los estados son raíces de un solo E8. Ningún vector de E8 está en una
  clase (c, −c) con c ≠ 0, porque −1 ≢ ±2 (mód 5). En la clase (0, 0), tener las dos
  proyecciones distintas de cero cuesta norma ≥ 4 > 2.
* **Sector torcido.** La norma mínima de un peso de A4 en la clase c es c(5 − c)/5, así que
  p²/2 ≥ (4/5 + 4/5)/2 = 4/5. Pero en Z6-II, 1 − E₀ vale 25/36, 7/9 y 3/4 en θ, θ² y θ³, con
  máximo 7/9 < 4/5.

Esto vale para cualquier línea de Wilson, porque E₀ solo depende de la rotación, y también para
líneas no conmutativas. Por eso **la ruta (a) de R793 tampoco da SU(5)₂ en E8 × E8 con Z6-II**.

**Dónde sí cabría en E8 × E8** (R815, tabla `bifundamental_table`). Hace falta 1 − E₀ ≥ 4/5, es
decir un sector con torsión (0, 1/4, −1/4), donde 1 − E₀ = 13/16, o (0, 1/6, −1/6), donde
1 − E₀ = 31/36. Con los primos 2 y 3, esto ocurre en Z8-II, Z12-I, Z12-II, Z2 × Z4, Z2 × Z6,
Z3 × Z6, Z4 × Z4 y Z6 × Z6. No ocurre en Z3, Z4, Z6-I, Z6-II, Z2 × Z6′ ni Z3 × Z3. AFIU llegan a
la misma conclusión (hep-th/9508033: «twists with E₀ ≤ 1/5 are precisely the Z4 and Z6 twists»).
Es una condición necesaria: no hemos construido ningún modelo E8 × E8 así.

## 5. Veredicto y siguiente paso

* **¿Es alcanzable el SU(5) de nivel 2 con los primos 2 y 3 y en Z6-II?** **Sí, en la cuerda
  heterótica Spin(32)/Z2.** Lo hace el modelo AFIU, que hemos reproducido, con un 24 adjunto,
  3 familias netas, k_Y = 10/3 y una dirección plana que lleva hasta el Modelo Estándar.
* **¿Y en E8 × E8 con Z6-II?** **No, de ninguna manera** (R790, R791, R813).
* Las rutas (a), (b) y (c) de R793:
  * la (a) queda cerrada para SU(5)₂ en E8 × E8 con Z6-II (R813);
  * la (b), lo asimétrico, escapa a R813(ii) porque E₀ cambia; sigue abierta, sin construir;
  * la (c) aparece como «salir a Z2 × Z6, Z3 × Z6 o Z6 × Z6» para los bifundamentales torcidos.

**Siguiente paso concreto.** Llevar el punto AFIU por nuestra maquinaria de fenomenología:

1. auditoría de cargas físicas (R641);
2. umbrales y acoplamientos con k₃ = k₂ = 2 y k_Y = 10/3;
3. el Yukawa del top con momento H o en el orden siguiente;
4. el sextete de color.

En paralelo, buscar en Spin(32)/Z2 con Z6-II, con líneas de Wilson de orden 3 en los planos SU(3),
variantes sin la familia exótica. Una alternativa es el bifundamental torcido en E8 × E8 con
Z3 × Z6.

## Referencias (leídas en esta sesión)

* G. Aldazabal, A. Font, L. E. Ibáñez, A. M. Uranga, *String GUTs*, hep-th/9410206,
  Nucl. Phys. B452 (1995) 3. Fuente TeX: §5, ecs. (p9)–(p10).
* G. Aldazabal, A. Font, L. E. Ibáñez, A. M. Uranga, *Building GUTs from strings*,
  hep-th/9508033, Nucl. Phys. B465 (1996) 34. Fuente TeX: §5.2, la tabla del modelo
  SU(6) × SU(5), y el comentario sobre E₀ ≤ 1/5.
* K. R. Dienes, J. March-Russell, hep-th/9604112, Nucl. Phys. B479 (1996) 113. Leído en parte
  (HTML): §7, SU(5) de nivel 2 solo diagonal.
* Z. Kakushadze, S.-H. H. Tye, *Some remarks on superstring phenomenology*, hep-th/9512155 (una
  charla). Remite a orbifolds asimétricos no abelianos. El artículo de construcción (CLNS-95/1380)
  no se ha leído.
* **No leídos**: Lewellen, Nucl. Phys. B337 (1990) 61; Font–Ibáñez–Quevedo, Nucl. Phys. B345
  (1990) 389.
