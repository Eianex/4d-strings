# R770–R775 · Color y su(2)_L de nivel > 1: la escalera de la hipercarga y los puntos del censo

Registros R770–R775 (tarea #130). Autor `opus-5.5-high`, 17 de diciembre de 2026. Continúa
[core-37.md](core-37.md) (R720), [core-38.md](core-38.md) (R730–R736) y
[core-32.md](core-32.md) (R620–R625). Solo usamos los primos 2 y 3. Código:
[`src/strings4d/core_fortytwo.py`](../src/strings4d/core_fortytwo.py); pruebas rápidas (unos
segundos, con datos guardados): [`tests/test_core_fortytwo.py`](../tests/test_core_fortytwo.py);
Lean: [`lean/FourDStrings/HyperchargeGlueLevel.lean`](../lean/FourDStrings/HyperchargeGlueLevel.lean)
(sin `sorry`; no lo compilamos en local, lo compila la CI). Datos:
[`tests/data/core42_levels.json`](../tests/data/core42_levels.json).

## Respuesta corta

1. **La escalera a nivel (k₃, k₂)** (R770). Si el color es un su(3) de nivel k₃ y su(2)_L un su(2)
   de nivel k₂, y todas las cargas están cuantizadas, entonces

   **h_J = k₃/3 + k₂/4 + k_Y/4 es entero**, es decir k_Y = k_min(k₃, k₂) + 4m.

   Con k₃ = k₂ = 1 es la escalera de R720 (5/3, 17/3, …). Con un grupo oculto que confina, se suma
   el peso h_c de su corriente simple, como en R730. La tabla de k_min para k ∈ {1, 2, 3, 4, 6}
   está abajo (Lean: `table`).
2. **La ventana** (R771). En la ventana literal 1,26 ≤ k_Y ≤ 1,7 solo caben los pares (1, 1) y
   (4, 1) con 5/3, y (2, 4) con 4/3 (Lean: `raw_window`). Pero a nivel alto lo que fija el ángulo
   de mezcla es el cociente r = k_Y/k₂ (sin²θ_W = 1/(1 + r) en la escala de cuerdas), y para que
   α₃ = α₂ hace falta k₃ = k₂. **Con niveles iguales k ≤ 9 la única r de la ventana es 5/3**
   (Lean: `equal_level`), el valor de SU(5). Las otras r de la ventana exigen niveles distintos:
   4/3 en (2, 4) y 13/9 en (1, 6) y (4, 6).
3. **Inventario** (R772). Recorrimos **todos los puntos congelados del censo Z6-II** que hay en
   el repositorio (77 clases, construidas por core-32 y core-39) y los cuatro puntos equilibrados
   (D4 + E7 + E8, A2 + D4 + E6 + E8, A2² + D4 + E6 + E8, D4 + E8²), con todas las inmersiones de
   nivel alto y las dos lecturas: color en un su(3)₂ o en el su(3) de raíces cortas de sp(6)₁
   (nivel 2), su(2)_L en un su(2)₂ o su(2)₃, en las raíces cortas de sp(4), sp(6), so(7) (nivel 2)
   o en el su(2)₄. Resultado:
   * **color de nivel 2: nunca hay tres familias** (254 casos). En las clases del censo ningún
     su(3)₂ (ni el de sp(6)) tiene un solo doblete de quarks (3, 2). Es estructural: falta la
     materia.
   * su(2)_L de nivel 2: nunca tres familias (estructural en todos los casos calculados).
   * su(2)_L de nivel 3 (color de nivel 1 en un su(4)₁ o su(6)₁): **sí hay tres familias**, en
     c57, c61, c76, c84, c104 y c108 (k_Y = 5/3), c75 y c84 conjugado (13/6), y nada por
     debajo del tope en las demás.
4. **Los seis puntos de la ventana** (R773). En **c57, c61, c76, c84, c104 y c108**, con el
   color en su(4)₁ y
   su(2)_L = su(2)₃, el suelo exacto es **k_Y = 5/3 con índice 4, 4, 4, 4, 4** (cuatro familias
   completas). La hipercarga **no es de tipo SU(5)**: es la de Pati–Salam,
   Y = T₃ de un su(2)₁ (k = 1, el «SU(2)_R») + (B − L)/2 dentro del su(4)₁ (k = 2/3). Como
   5/3 no está en la escalera de (1, 3) (h_J = 3/2), hacen falta cargas fraccionarias confinadas,
   y la auditoría encuentra **exactamente un** elemento del centro oculto de peso 1/2 que las tapa
   en los seis puntos (h_J = 2, como pide R730). Además, a diferencia de c52/c33/c48/c49 (R593),
   los singletes con B − L tienen los dos signos: la ruptura Pati–Salam → Modelo Estándar no está
   prohibida por la prueba de Kempf–Ness.
5. **Pero el su(2)_L de nivel 3 estropea los acoplamientos** (R774). En la escala de cuerdas
   sin²θ_W = k₂/(k₂ + k_Y) = 3/(3 + 5/3) = 9/14 ≈ 0,64 y α₃/α₂ = 3. A un lazo, sin umbrales, sale
   sin²θ_W(M_Z) = 0,34 (MSSM) o 0,40 (sin supersimetría), frente al 0,231 medido, y α_s no
   perturbativo. En la variable que importa, r = 5/9, fuera de la ventana.

**Veredicto llano** (R775). Subir el nivel del color o de su(2)_L no abre la puerta. Con cargas
cuantizadas y niveles iguales, la ventana solo admite 5/3 (el valor de SU(5)). En los puntos del
repositorio el color de nivel 2 nunca da tres familias (en las clases del censo no tiene ni un
doblete de quarks), aunque sí tiene escalares adjuntos (por ejemplo, tres octetes del su(3)₂ en
c48): el Higgs adjunto existe justo donde no hay quarks. El único hallazgo nuevo son seis puntos
tipo Pati–Salam con su(2)_L de nivel 3 y k_Y = 5/3. Están en la ventana literal, sin hipercarga de
tipo SU(5) y con el grupo rompible (sin obstrucción de B − L), pero tienen sin²θ_W = 9/14 en la
escala de cuerdas, lo que los acoplamientos medidos excluyen salvo umbrales enormes.

| Registro | Contenido | Confianza |
|---|---|---|
| R770 | Escalera a nivel (k₃, k₂): h_J = k₃/3 + k₂/4 + h_c + k_Y/4 ∈ ℤ; tabla para k ∈ {1, 2, 3, 4, 6}; el vector que satura es raíz solo en (1, 1), (1, 2), (2, 1) | demostrado (prueba abajo); aritmética en Lean; tabla comprobada por código |
| R771 | Ventanas: literal solo (1, 1), (4, 1) [5/3] y (2, 4) [4/3]; normalizada con niveles iguales k ≤ 9 solo 5/3; registros previos (R461, R591, R612) caen fuera de la escalera, como indicaban sus cargas fraccionarias | demostrado (Lean: `raw_window`, `equal_level`) + comprobado por código |
| R772 | Inventario: 77 puntos del censo + 4 equilibrados, 602 casos de nivel alto: color de nivel 2 y su(2)_L de nivel 2 nunca dan tres familias; tres familias solo con color de nivel 1 y su(2)_L = su(2)₃ | comprobado por código (búsqueda exacta; topes en la nota; 1 caso cortado) |
| R773 | c57, c61, c76, c84, c104, c108: k_Y = 5/3 exacto con índice 4⁵, Y de Pati–Salam (2/3 + 1), pegamento oculto único de peso 1/2 (h_J = 2), B − L con los dos signos | comprobado por código (exacto) |
| R774 | Acoplamientos con (k_Y, k₂, k₃) = (5/3, 3, 1): sin²θ_W(M_s) = 9/14; a un lazo 0,34–0,40 y α_s no perturbativo | comprobado por código (un lazo, sin umbrales) |
| R775 | Veredicto: nivel alto no da una hipercarga de tres familias compatible con los acoplamientos medidos en los puntos del repositorio; la ventana normalizada solo admite 5/3 | comprobado por código en lo calculado + demostrado (escalera) |

## 1. Lo básico

**Qué es el nivel.** Cada factor del grupo gauge de una cuerda heterótica es un álgebra de
Kac–Moody con un «nivel» k, un entero positivo. Fija dos cosas. Primero, el acoplamiento en la
escala de cuerdas: 1/α_a = k_a/α_cuerda. Segundo, qué representaciones pueden salir sin masa: a
nivel 1 solo las «mínimas» (para su(3), el 3, el 3̄ y el singlete; nunca el octete como escalar),
a nivel k más (para su(3)₂ también el 6 y el 8). Por eso la literatura de GUT en cuerdas pide
nivel ≥ 2 para tener un Higgs adjunto que rompa la GUT (Lewellen, Nucl. Phys. B337 (1990) 61;
Font, Ibáñez y Quevedo, Nucl. Phys. B345 (1990) 389; Aldazabal, Font, Ibáñez y Uranga,
hep-th/9410206; no los hemos releído para esta nota).

**El nivel en la red.** En nuestra normalización las raíces de nivel 1 tienen longitud² 2. Un
factor de nivel k tiene raíces de longitud² 2/k en esa misma forma (`core_thirtytwo._factor_levels`).
Ejemplos: en D4 + E7 + E8 el factor su(2) con raíz de norma 2/3 es su(2)₃; las raíces cortas de
sp(6)₁ (norma 1) forman un su(3)₂.

**La hipercarga y k_Y.** Como en core-37, Y es una dirección del Cartan y k_Y = 2|Y|². Para la
hipercarga de SU(5) a nivel 1, k_Y = 5/3. En la escala de cuerdas

  sin²θ_W = (1/k_Y) / (1/k₂ + 1/k_Y) = k₂ / (k₂ + k_Y).

Con k₂ = 1 y k_Y = 5/3: 1/(1 + 5/3) = 3/8, el valor de la unificación. Con k₂ = 3 y k_Y = 5/3:
3/(3 + 5/3) = 9/14. Por eso, a nivel alto, el número que hay que comparar con la ventana
[1,26; 1,7] es r = k_Y/k₂, no k_Y.

**La corriente simple.** A cada clase del centro de un grupo a nivel k le corresponde un campo de
peso conforme h. Para su(n)_k, clase a: h = k·a(n − a)/(2n). Así, el 3̄ de su(3)_k tiene
h = k·1·2/6 = k/3, y el doblete de su(2)_k, h = k·1·1/4 = k/4 (Di Francesco, Mathieu y Sénéchal,
*Conformal Field Theory*, cap. 17).

## 2. R770: la escalera a nivel (k₃, k₂)

**Enunciado.** Γ par y autodual (euclídeo o lorentziano). El color es un su(3) de nivel k₃ y
su(2)_L un su(2) de nivel k₂, cuyas co-raíces h_α están en Γ (son combinaciones enteras de las
raíces del álgebra de nivel 1 que los contiene) con |h_α|² = 2k. Y es levógiro y conmuta con
ambos. Si todo x de Γ cumple Y · x + t(x)/3 + d(x)/2 ∈ ℤ, entonces

  k₃/3 + k₂/4 + k_Y/4 ∈ ℤ.

**Prueba.**

1. *Pesos.* Las etiquetas de Dynkin de x son x · h_α, enteras. El peso estándar (raíces de norma
   2) es λ = √k₃ · π_c(x), donde π_c proyecta sobre el plano del color; igual para su(2) con k₂.
2. *El carácter.* Por el lema de R720 (Lean: `glue_class_unique`), t/3 + d/2 ≡ ⟨s, λ⟩ (mód. 1)
   con s de la clase (3̄, 2): s₃ un peso del 3̄ (norma 2/3) y s₂ un peso del doblete (norma 1/2).
   En la red: t/3 + d/2 ≡ w · x con w = √k₃ s₃ + √k₂ s₂.
3. *Autodualidad.* (Y + w) · x ∈ ℤ para todo x ∈ Γ, así que v = Y + w ∈ Γ. Cambiar s₃ o s₂ por
   otro peso de la misma clase cambia w por un vector de Γ: da otros v de Γ.
4. *Paridad.* |v|² = |Y|² + k₃ · 2/3 + k₂ · 1/2 es par. Dividiendo por 2:
   k_Y/4 + k₃/3 + k₂/4 ∈ ℤ.

Con pegamento oculto (R730) se añade el término h_c. Es exactamente la condición de la corriente
simple J = (3̄ de su(3)_k₃) × (2 de su(2)_k₂) × e^{iY·φ}: h_J = k₃/3 + k₂/4 + k_Y/4 ∈ ℤ. Las dos
versiones (red y teoría conforme, R736) coinciden.

**Comprobaciones aritméticas.** k₃ = k₂ = 1: 1/3 + 1/4 + 5/12 = 1, la escalera de R720. En
core-38 el su(2)₃ oculto de D4 + E7 + E8 ya entraba con h = 3/4 (R736); ahora lo usamos como
su(2)_L.

**Tabla de k_min (Lean: `table`).** En unidades K = 6k_Y la condición es 8k₃ + 6k₂ + K ≡ 0
(mód. 24).

| k₃ \ k₂ | 1 | 2 | 3 | 4 | 6 |
|---|---|---|---|---|---|
| 1 | **5/3** (raíz) | 2/3 (raíz) | 11/3 | 8/3 | 2/3 |
| 2 | 1/3 (raíz) | 10/3 | 7/3 | **4/3** | 10/3 |
| 3 | 3 | 2 | 1 | 4 | 2 |
| 4 | **5/3** | 2/3 | 11/3 | 8/3 | 2/3 |
| 6 | 3 | 2 | 1 | 4 | 2 |

Ejemplo de la fila 2, columna 2: 8 · 2 + 6 · 2 = 28 ≡ 4 (mód. 24), así que K ≡ 20, k_Y = 20/6 =
10/3 = (5/3) · 2, el valor de SU(5)₂.

**¿Raíz o no?** El vector v que satura la cota tiene |v|² = 2k₃/3 + k₂/2 + |Y|². Es una raíz
(un bosón gauge que junta color, su(2)_L e Y: tipo GUT) solo si 2k₃/3 + k₂/2 < 2, es decir en
(1, 1), (1, 2) y (2, 1) (Lean: `no_root`). En los demás la cota la alcanza un vector masivo.

## 3. R771: las ventanas

**Literal** (1,26 ≤ k_Y ≤ 1,7; Lean: `raw_window`, `raw_window_rung`). Como los peldaños están
separados por 4, solo cabe k_min, y solo tres pares lo tienen en la ventana: (1, 1) y (4, 1) con
5/3, y (2, 4) con 4/3.

**Normalizada** (1,26 ≤ k_Y/k₂ ≤ 1,7). Con k₃ = k₂ = k la condición es 14k + K ≡ 0 (mód. 24),
es decir K ≡ 10k (mód. 24), y por tanto r = k_Y/k = K/(6k) ∈ 5/3 + (4/k)ℤ. Para k ≤ 9 el paso 4/k es mayor que el ancho de la
ventana, así que **solo cabe 5/3** (Lean: `equal_level`). Con niveles distintos aparecen 4/3 en
(2, 4) y 13/9 en (1, 6) y (4, 6); pero entonces α₃/α₂ = k₂/k₃ ≠ 1 en la escala de cuerdas.

**Registros anteriores, ahora explicados** (comprobado por código, `test_r771_earlier_records_on_the_ladder`):

* core-23 (R461): su(3)_B de nivel 2 con su(2) de nivel 1 y k_Y = 7/3. Por la escalera
  h_J = 2/3 + 1/4 + 7/12 = 3/2: hace falta pegamento de peso 1/2, o hay cargas libres. R462
  encontró 56 singletes de color con carga semientera. ✓
* core-29 (R591): su(2)_L diagonal de nivel 2 en c48 con k_Y = 5/3: h_J = 1/3 + 1/2 + 5/12 = 5/4,
  pide peso 3/4. R591 anotó cargas fraccionarias. ✓
* core-31 (R612): la diagonal de tres factores, nivel 4, k_Y = 5/3: pide peso 1/4.
* core-36 (R713): los pares su(3) + su(2) de nivel 3 de una deformación: (3, 3) da k_Y ∈ {1, 5, 9,
  …}; r = 5/3 pide k_Y = 5. No es un modelo consistente (no se comprobó el ajuste de nivel), así
  que no lo calculamos.

## 4. R772: el inventario

**Qué recorrimos.** Todos los puntos congelados del censo Z6-II que hay en `local/` (77 clases:
las de core-32 y las que core-39 ha construido hasta ahora; solo los leemos) y los puntos equilibrados de R520
(D4 + E7 + E8, guardado en `tests/data`; A2 + D4 + E6 + E8, A2² + D4 + E6 + E8 y D4 + E8²,
reconstruidos por core-38). En cada uno:

* color = dos raíces simples contiguas de igual longitud de un factor (una por factor y longitud;
  todas son conjugadas por Weyl): su(3)₁ de su(4), su(6), so(7)…; su(3)₂ de un factor su(3)₂; el
  su(3)₂ de raíces cortas de sp(6)₁;
* su(2)_L = cualquier raíz que conmute con el color (todas las del factor del color; una por factor
  y longitud en los demás), de cualquier nivel;
* nos quedamos con (k₃, k₂) ≠ (1, 1) (el caso de nivel 1 lo hizo core-32), y miramos las dos
  lecturas (directa y conjugada).

Para cada caso: el número máximo posible de multipletes de cada tipo del Modelo Estándar (si es
< 3 para algún tipo, tres familias son imposibles: «estructural»), el precio de tres u^c y el
suelo exacto de tres familias de core-30 (`core_thirty.floor`, ramificación y poda completa) por
debajo de un tope: 8 en las 59 clases de la primera pasada; en los equilibrados, c83, c85, c90,
c96 y las 18 clases que core-39 construyó después, 1,7 si k₃ ≠ k₂ (la ventana literal) y
1,7 · k₂ si k₃ = k₂ (la normalizada).

**Resultado** (`test_r772_scan_summary`):

Cada fila cuenta casos (inmersión × lectura). «Estructural»: algún tipo del Modelo Estándar tiene
menos de tres multipletes candidatos, así que tres familias son imposibles con cualquier Y.

| (k₃, k₂) | casos | estructural | sin suelo ≤ tope | suelo de tres familias |
|---|---|---|---|---|
| (2, 1) | 162 | 162 | — | — |
| (2, 2) | 66 | 66 | — | — |
| (2, 3) | 24 | 24 | — | — |
| (2, 4) | 2 | 2 | — | — |
| (1, 2) | 216 | 216 | — | — |
| (1, 3) | 128 | 95 | 25 | **5/3**: c57, c61, c76, c84, c104, c108; 13/6: c75, c84 (conjugada) |
| (1, 4) | 4 | 3 | 1 cortado | — |

Total: 602 casos en 62 puntos con alguna inmersión de nivel alto (otros 19 puntos solo tienen
factores de nivel 1). Los topes: 8 en los puntos del censo; 1,7 (k₃ ≠ k₂) o 1,7 · k₂ (k₃ = k₂) en
los equilibrados y en c83. En 9 de los 25 casos (1, 3) sin suelo la cota es más fuerte: un solo
tipo (por ejemplo, tres Q) ya cuesta más que el tope. El caso cortado es A2 + D4 + E6 + E8 con
color su(3)₁ y su(2)_L = su(2)₄ (11 Q posibles; la búsqueda completa no terminó con el tope de
nodos). Con su(2)_L de nivel 4, sin²θ_W(M_s) = 4/(4 + k_Y) ≥ 0,70 para k_Y ≤ 1,7, así que no
cambia el veredicto.

**Color de nivel 2.** En los 254 casos con color de nivel 2 nunca hay tres familias. En los puntos
del censo no hay **ni un** doblete de quarks (3, 2). En los equilibrados hay como mucho 2, salvo
una lectura de A2 + D4 + E6 + E8 con (2, 4) que tiene 6 Q posibles pero solo 2 antitripletes
(u^c o d^c): justo el par (2, 4) de la ventana literal en 4/3, que muere por falta de materia.

**su(2)_L de nivel 2.** En los 216 casos (raíces cortas de sp(4), sp(6), so(7), factores su(2)₂ y
el su(2) de un su(3)₂) nunca hay tres familias.

**Por qué el color de nivel 2 no sirve (detalle).** En los 11 puntos con un factor su(3)₂ (c35,
c36, c38, c39, c41, c43, c44, c48, c49, c76, c77) y en los 12 con sp(6)₁ (su su(3)₂ de raíces
cortas), con cualquier su(2)_L y en las dos lecturas, **no hay ni un multiplete (3, 2)**: ningún
doblete de quarks. Además el su(3)₂ solo tiene 2 antitripletes singletes (posibles u^c o d^c).
En c48, por ejemplo, la materia coloreada del su(3)₂ es 2 (3) + 2 (3̄) + 3 (8), todo singlete de
su(2)_L. No es cuestión de elegir bien Y: falta la materia.

## 5. R773: c57, c61, c76, c84, c104 y c108

**El suelo** (`test_r773_hits_exact`, exacto en racionales a partir de los problemas guardados).
En los seis puntos el color está en un su(4)₁ (el de Pati–Salam) y su(2)_L es el su(2)₃. El
mínimo de k_Y con los cinco índices ≥ 3 es **5/3 exacto, y se alcanza con índice 4, 4, 4, 4, 4**:
cuatro Q, cuatro u^c, cuatro d^c, cuatro L y cuatro e^c netos, y nada más del Modelo Estándar con
esas cargas.

| punto | lectura | color | su(2)_L | k_Y | índice | reparto de k_Y | pegamento (peso) |
|---|---|---|---|---|---|---|---|
| c57 | conjugada | su(4)₁ | su(2)₃ | 5/3 | 4⁵ | su(4): 2/3, su(2)₁: 1 | doblete de su(2)₂ (2 · 1/4 = 1/2) |
| c61 | directa | su(4)₁ | su(2)₃ | 5/3 | 4⁵ | su(4): 2/3, su(2)₁: 1 | dobletes de dos su(2)₁ (1/4 + 1/4) |
| c84 | directa | su(4)₁ | su(2)₃ | 5/3 | 4⁵ | su(4): 2/3, su(2)₁: 1 | clase 2 (el 6) de un su(4)₁ (1/2) |
| c76 | conjugada | su(4)₁ | su(2)₃ | 5/3 | 4⁵ | su(4): 2/3, su(2)₁: 1 | clase no trivial de sp(4)₁ (2/4 = 1/2) |
| c104 | conjugada | su(4)₁ | su(2)₃ | 5/3 | 4⁵ | su(4): 2/3, su(2)₁: 1 | clase 2 (el 6) de un su(4)₁ (1/2) |
| c108 | conjugada | su(4)₁ | su(2)₃ | 5/3 | 4⁵ | su(4): 2/3, su(2)₁: 1 | clase no trivial de so(8)₁ (1/2) |

**La hipercarga.** Proyectando Y sobre cada factor (con la forma invariante) sale k_Y =
2/3 + 1 + 0: 2/3 en el su(4)₁ del color y 1 en un su(2)₁ distinto de su(2)_L, sin parte en los
u(1). Es Y = T₃(su(2)_R) + (B − L)/2, la de Pati–Salam. Cuenta a mano: sobre el 4 de SU(4),
(B − L)/2 vale (1/6, 1/6, 1/6, −1/2), así que k = 2 · (3 · 1/36 + 1/4) = 2 · 1/3 = 2/3; sobre el
doblete de su(2)_R, T₃ vale ±1/2, así que k = 2 · (1/4 + 1/4) = 1. Total 5/3. **No hay un SU(5) que contenga color, su(2)_L e
Y**: su(2)_L está en otro factor, y además de nivel distinto.

**Las cargas.** 5/3 no está en la escalera de (1, 3): h_J = 1/3 + 3/4 + 5/12 = 3/2. Por R770,
algún estado tiene carga fraccionaria, y por R730 solo puede estar confinada si un grupo oculto
pone una clase de peso 1/2. La auditoría (`glue_audit`) calcula la parte fraccionaria
φ = Y + d/2 + t/3 (mód. 1) de todos los estados quirales sin masa: solo salen 0 y 1/2. Después
busca todos los elementos del centro de los factores ocultos (caracteres Z_N de las etiquetas de
Dynkin triviales en las raíces) que reproducen φ en todos los estados. Hay **exactamente uno** en
cada punto, y su peso es 1/2 (tabla), así que h_J = 3/2 + 1/2 = 2. Ningún singlete oculto sin masa
tiene carga fraccionaria libre. Es la segunda comprobación fuerte de R730 con factores de nivel > 1
(la primera fue el su(2)₃ de core-38).

En cambio, los dos suelos de 13/6 (c75 directo y c84 conjugado) tienen fases 1/4 y 3/4 que ningún
elemento del centro reproduce: allí hay cargas fraccionarias **libres** (16 y 20 multipletes
sin masa, singletes de todo grupo oculto, con carga eléctrica ±1/2). Están además fuera de la
ventana.

**Qué significa.** Son seis modelos tipo Pati–Salam SU(4)₁ × SU(2)_{L,3} × SU(2)_{R,1} con cuatro
familias netas. La hipercarga no está dentro de un SU(5): no hay bosón leptoquark de tipo X que
romper. Lo que hay que romper es SU(4) × SU(2)_R → SU(3) × U(1)_Y, con vevs del tipo ν^c. A
diferencia de los puntos Pati–Salam de nivel 1 (c52, c33, c48, c49: todos los singletes con
B − L del mismo signo, R593), aquí hay singletes con B − L de los dos signos (6 y 2), así que la
prueba de Kempf–Ness no prohíbe un vev D-plano. Es una condición necesaria, no una prueba de que
el vacío exista. El grupo que hay que romper es de nivel 1 (no hay adjuntos de SU(4)); se rompe,
como en el Pati–Salam de libro, con vevs del tipo ν^c, no con un adjunto. El factor de nivel alto
es el propio su(2)_L, que no hay que romper. Tampoco hemos comprobado que los grupos ocultos que
confinan las cargas fraccionarias (su(2)₂, dos su(2)₁, su(4)₁, sp(4)₁ o so(8)₁, según el punto) queden sin romper y
confinen.

## 6. R774: los acoplamientos

Con `core_thirtyone.levels_running` (un lazo, M_cuerdas de Kaplunovsky, sin umbrales):

| (k_Y, k₂, k₃) | espectro | sin²θ_W(M_Z) | α_s(M_Z) |
|---|---|---|---|
| (5/3, 1, 1) | MSSM desde 1 TeV | 0,215 | 0,21 |
| (5/3, 3, 1) | MSSM desde 1 TeV | 0,34 | no perturbativo |
| (5/3, 3, 1) | Modelo Estándar | 0,40 | no perturbativo |

Medido: 0,231 y 0,118. El su(2)_L de nivel 3 empeora todo: el ángulo de mezcla sale muy alto y el
color (nivel 1, tres veces más fuerte que su(2) en la escala de cuerdas) se hace no perturbativo
al bajar. Harían falta umbrales enormes. Confianza: comprobado por código a un lazo; con umbrales
grandes sería otra cuestión (no calculada).

## 7. Qué es conocido y qué es nuestro

**Conocido:** los niveles de Kac–Moody y la normalización de los acoplamientos (Ginsparg, Phys.
Lett. B197 (1987) 139; Dienes, hep-th/9602045); los pesos de las corrientes simples (Schellekens
y Yankielowicz, Nucl. Phys. B327 (1989) 673); la cuantización de carga ligada a corrientes simples
(Schellekens, Phys. Lett. B237 (1990) 363; no releído); los GUT de nivel alto con Higgs adjunto
(Lewellen 1990; Font, Ibáñez y Quevedo 1990; Aldazabal, Font, Ibáñez y Uranga, hep-th/9410206; no
releídos).

**Nuestro:** la escalera con (k₃, k₂) en forma de red y su tabla, el resultado «niveles iguales ⇒
solo 5/3 en la ventana» (k ≤ 9), el inventario completo de los puntos congelados del repositorio y
los seis puntos Pati–Salam con su(2)_L de nivel 3.

## 8. Siguiente paso

1. Los puntos de nivel alto del repositorio no ayudan. Lo que la escalera deja abierto con niveles
   iguales es SU(5)_k (k = 2: k_Y = 10/3, sin raíz) o r = 5/3 con k = 3, 6. Ninguna clase del
   censo Z6-II tiene un su(3) de nivel 3 ni un su(3)₂ con su(2)₂ que lleve quarks dobletes: haría
   falta otra familia de modelos (órbifolds por permutación de dos E8, que dan diagonales de
   nivel 2, o puntos tipo Gepner con su(3)_k).
2. Para la línea principal, la conclusión de core-37/38/40 se mantiene: con k_Y en la ventana y
   acoplamientos medidos, la hipercarga es la de SU(5) a nivel 1, y la salida sigue siendo romper
   ese SU(5) por geometría (core-41) o cambiar de punto (core-39).
