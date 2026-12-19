# Frente A-19 · Por qué la pared de k_Y: la hipercarga vive en el plano sin raíces

Registros R1860–R1866 (issue #605). Autor `opus-5.5-high`, 18 de diciembre de 2026. Solo los primos
2 y 3. Código: [`src/strings4d/front_a19.py`](../src/strings4d/front_a19.py); pruebas:
[`tests/test_front_a19.py`](../tests/test_front_a19.py) (las rápidas, menos de un minuto con una
CPU; `STRINGS4D_SLOW=1` añade D₁₀E₇²(a), el motor exacto y la tabla completa de umbrales, unos
diez minutos). Sin Lean. Continúa [front-a-17.md](front-a-17.md) (R1784) y
[front-a-16.md](front-a-16.md) (R1552, R1555, R1556), y usa [front-a-15.md](front-a-15.md)
(las familias de SU(6), R1542) desde la rama `opus-5.5-high/front-a-15`.

## Resumen en siete frases

1. **La hipercarga se parte en dos piezas.** En las lecturas «producto» (color y SU(2) en dos SU(3)
   del mismo bloque girado por 3A₂), el doblete de quarks Q es un trifundamental sin torcer cuyo peso
   agota la norma 2 con tres trozos de ⅔. Su hipercarga 1/6 sale toda del SU(3) débil W, y eso fija
   esa pieza: **k_Y = ⅓ + (parte en el plano sin raíces)**. *(Demostración en papel + código: R1860.)*
2. **Todos los demás campos del Modelo Estándar** (u^c, d^c, L, e^c) reciben su hipercarga desde el
   plano sin raíces, donde los estados del sector ⅙ de E₈³(a) son **cortos**: norma 2 − ⅔ − ⅔ = ⅔. Solo u^c
   ya obliga a **k_Y ≥ ⅓ + 2·(⅔)²/(⅔) = 5/3**: en este tipo de lectura el valor de SU(5) es un
   **suelo**, no un valor típico. *(Cauchy–Schwarz + código: R1861.)*
3. **Las tres copias de familia están desalineadas.** Las proyecciones sin raíces de los tripletes
   del sector ⅙ de E₈³(a) forman una matriz de Gram **circulante ℤ₃** (norma ⅔, distancia 5/3 entre
   copias). Con ella sale una fórmula cerrada que da **exactamente las nueve hipercargas** de la
   búsqueda exhaustiva: 11/3, 17/3 y 35/3, según la distancia (mód 3) entre la copia de u^c y la
   de e^c. **11/3 es el mínimo** porque es la colocación «más opuesta» disponible.
   *(Código: R1862.)*
4. **La salida tipo GUT existe y da 5/3.** Con color y SU(2) dentro del SU(6) de E₈³(a) (12
   lecturas) o de E₈³(b) (24), hay exactamente 3 familias netas, una sola hipercarga sin anomalía,
   **k_Y = 5/3**, Y entera dentro de SU(6) y cargas en la red del Modelo Estándar.
   *(Código: R1863.)*
5. **Pero en nivel uno ese SU(6) no se puede romper al Modelo Estándar.** Toda dirección de las
   representaciones de nivel uno (Λᵏ6) que sea singlete de SU(3) × SU(2) con Y = 0 es invariante bajo
   SU(5): ningún vev rompe SU(5). Y ningún levantamiento lo rompe (R1554). Hace falta un segundo
   generador (una línea de Wilson): un modelo nuevo. *(Demostración + código: R1864.)*
6. **Comparación honesta con los acoplamientos.** k_Y = 11/3 pone sin²θ_W = 3/14 ≈ 0,214 ya en la
   escala de la cuerda, por debajo del 0,231 medido, y la evolución normal lo baja más. Con el
   espectro propio (estos modelos tienen N = 1, así que los supercompañeros son suyos, más sus pares
   D, L, E; **no tienen ningún doblete de quarks vectorial**) hacen falta umbrales |δ| ≈ 6 en α⁻¹.
   Pero **no está excluido en general**: un solo par vectorial Q + Q̄ (más dos pares D y uno L)
   bastaría con |δ| ≤ 1. 17/3 pide dos pares Q. *(Código, un lazo: R1865.)*
7. **El cuadro grande:** o la hipercarga vive en las raíces de un factor simple (GUT, 5/3, pero el
   factor no se rompe en nivel uno sin línea de Wilson), o vive en el plano sin raíces (lecturas
   producto, se rompe bien pero k_Y ≥ 5/3 y en la práctica 11/3). Las dos obstrucciones son
   complementarias. *(Argumento físico: R1866.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1860 | k_Y = ⅓ + 2|y_U|² + 2|y_H|²: la parte débil ⅓ la fija Q (trifundamental sin proyección sin raíces) | demostración en papel + código (E₈³(a); D₁₀E₇²(a) en la prueba lenta) |
| R1861 | Cotas de Cauchy–Schwarz: u^c del sector ⅙ (norma sin raíces ⅔) ⇒ k_Y ≥ 5/3; tres copias a distancia Δ ⇒ k_Y ≥ ⅓ + 8/(3Δ) = 29/15 | demostración en papel + código |
| R1862 | Gram circulante ℤ₃ de las copias de E₈³(a); fórmula cerrada = las 9 hipercargas {11/3, 17/3, 35/3}; mínimo 11/3 | comprobado con código |
| R1863 | Lecturas SU(5) ⊂ SU(6) en E₈³(a) y (b): 3 familias, k_Y = 5/3, Y = Y₅, cargas limpias | comprobado con código |
| R1864 | Nivel uno: singletes de SU(3) × SU(2) con Y = 0 en Λᵏ6 son invariantes de SU(5) ⇒ SU(6) no se rompe al MS por vevs | demostración + código |
| R1865 | sin²θ_W(M_s) = 1/(1+k_Y); umbrales necesarios para 11/3; sin Q vectoriales en los modelos; un par Q bastaría | comprobado con código (un lazo) |
| R1866 | Dicotomía: Y en raíces (GUT, sin ruptura en nivel uno) o Y sin raíces (pared de k_Y) | argumento físico |

## 1. Lo básico

* **Hipercarga como vector.** En estos modelos cada estado tiene un vector de momento p en una red de
  22 dimensiones, y cada carga U(1) es un producto escalar: Y = y·p. La **normalización** es
  k_Y = 2|y|². Ejemplo: el SU(2) débil de una raíz b de norma 2 tiene T₃ = (b/2)·p, así que
  2|b/2|² = 2·(2/4) = 1: k₂ = 1. En SU(5), k_Y = 5/3.
* **Por qué importa.** En la escala de la cuerda, k_Y·α_Y = α₂ = α₃. Como sin²θ_W = α_Y/(α_Y + α₂) y
  α_Y = α₂/k_Y, en esa escala vale **1/(1 + k_Y)**: con 5/3, 1/(1 + 5/3) = 3/8 (el valor de SU(5)); con 11/3,
  1/(1 + 11/3) = 3/14 ≈ 0,214.
* **Raíces y plano sin raíces.** El grupo gauge no abeliano lo generan las raíces que sobreviven
  (vectores de norma 2). Su envolvente lineal tiene dimensión 16 en E₈³(a); lo que queda (8
  dimensiones) es el **plano sin raíces**: los U(1) sueltos. Una hipercarga que conmute con un
  factor no abeliano no puede tener componente en él, así que y vive en: la parte de W que conmuta
  con SU(2), el plano sin raíces, y (si rompe otros factores) algo más.
* **Normas de pesos.** El peso de un triplete de SU(3) tiene norma ⅔ (por ejemplo (2, −1, −1)/3:
  (4 + 1 + 1)/9 = ⅔). Un estado sin masa tiene |p|² = 2 en este marco. Si es triplete de dos SU(3)
  (un «bifundamental»), a su proyección sin raíces le queda 2 − ⅔ − ⅔ = ⅔. Si es triplete de tres,
  2 − 3·⅔ = 0.

## 2. R1860: la pieza débil está fijada

**Enunciado.** En una lectura producto con Q = (3, 3̄, 3_F) sin torcer (E₈³(a), D₁₀E₇²(a)), toda
hipercarga cumple 2|y_W|² = ⅓ y k_Y = ⅓ + 2|y_U|² + 2|y_H|².

**Demostración.**

1. El peso de Q es suma de tres pesos de triplete (color, W, F): 3·⅔ = 2 = |p|². Así que su
   proyección sin raíces es 0 y la de cualquier otro factor también.
2. Por tanto Y(Q) = y_W·p_W = 1/6. Dentro del plano de Cartan de W, y_W es ortogonal a la raíz b del
   SU(2), así que es un múltiplo λ de una dirección t (la de T = diag(1, 1, −2)).
3. La componente t del peso de un doblete del triplete tiene norma 1/6 (`forced_weak_part`: con
   w = (2, −1, −1)/3 y t = (1, 1, −2)/√6, w·t = (2 − 1 + 2)/(3√6) = 1/√6, y (1/√6)² = 1/6). Así que λ²/6 = (1/6)², λ² = 1/6,
   2|y_W|² = ⅓. ∎

Comprobado en las 9 hipercargas de 3 familias de E₈³(a) para tres lecturas (`ky_split`: parte W
= ⅓, parte H = 0) y, en la prueba lenta, en todas las de D₁₀E₇²(a) (allí algunas tienen además
½ en factores A₁, que solo suma).

## 3. R1861: cotas de Cauchy–Schwarz

Para cualquier campo con hipercarga Y y pieza débil Y_W, la parte sin raíces c_U = Y − Y_W debe
salir de y_U·p_U. Por Cauchy–Schwarz, |y_U|² ≥ c_U²/|p_U|², así que

  **k_Y ≥ ⅓ + 2 c_U² / |p_U|².**

Tabla de E₈³(a) (lectura con k_Y = 11/3; `field_norms`):

| campo | sector | |p_U|² | c_U | cota |
|---|---|---|---|---|
| Q (3, 2, 1/6) | sin torcer | 0 | 0 | — |
| u^c (3̄, 1, −⅔) | ⅙ | ⅔ | −⅔ | **5/3** |
| d^c (3̄, 1, ⅓) | ⅙ | ⅔ | ⅓ | ⅔ |
| L (1, 2, −½) | ⅙ | ⅔ | −⅓ | ⅔ |
| e^c (1, 1, 1) | ⅙ | ⅔ | ⅔ | 5/3 |

Cuenta del u^c: 2·(⅔)²/(⅔) = 2·(4/9)·(3/2) = 4/3, y ⅓ + 4/3 = 5/3.

**Tres copias.** Si las tres copias de un tipo (por ejemplo los tres antitripletes de color) tienen
norma n y distancia Δ = |q_i − q_j|² entre sí, y las cargas son (−⅔, ⅓, ⅓) (suma 0), la solución de
norma mínima da |y_U|² ≥ |c|²/(n − m) = (6/9)/(Δ/2) = 4/(3Δ), con m = q_i·q_j. Así que

  **k_Y ≥ ⅓ + 8/(3Δ).**

En E₈³(a), Δ = 5/3 (R1556): k_Y ≥ ⅓ + 8/5 = 29/15 ≈ 1,93, ya por encima de 5/3 **solo con los
quarks**. Solo con Δ = 2 (copias separadas por un vector de norma 2) se llegaría a 5/3.

## 4. R1862: la Gram circulante y la fórmula de los nueve valores

`family_gram` toma las proyecciones sin raíces de los estados del sector ⅙: tres tipos (q: los que
llevan color, l: los tripletes de W, f: los tripletes del SU(3)_F) por tres copias. Resultado:

* todas tienen norma n = ⅔;
* dos copias del mismo tipo: producto m = −1/6 (distancia 5/3);
* dentro de una «copia», q_i, l_i y f_i son ortogonales;
* entre tipos, **q_i·l_{i+d} solo depende de d mód 3**: g = (0, ½, −1/6). La matriz es circulante:
  las tres copias se permutan cíclicamente (la cuenta lo ve; el origen de la simetría de orden 3 no
  está demostrado);
* Σ q_i = Σ l_i (rango 5): el modo «todas iguales» no lleva carga.

**La asignación de cargas.** Los q reciben (u^c, d^c, d^c): c = −⅔ en la copia i₀ y ⅓ en las otras.
Los l reciben c = −⅓ (doblete L con Y = −⅓ − 1/6 = −½ y singlete ν^c con −⅓ + ⅓ = 0) o c = ⅔
(doblete con +½ y singlete e^c con ⅔ + ⅓ = 1), con exactamente una copia j₀ de ⅔ para tener 3 L
y 3 e^c netos. `ky_from_gram` resuelve la norma mínima con solo estos 6 vectores y da **las mismas
nueve hipercargas** que la búsqueda exhaustiva de front-a-14/16: {11/3, 17/3, 35/3}, tres de cada.

**Fórmula cerrada** (modos de Fourier ℤ₃ k = 1, 2; ω = e^{2πi/3}): con λ = n − m = Δ/2 = 5/6 y
μ = g₀ + g₁ω + g₂ω² (|μ|² = 13/36, λ² − |μ|² = ⅓),

  **k_Y = ⅓ + (8/3)·(λ + Re(μ ω^{−d})) / (λ² − |μ|²),  d = j₀ − i₀ mód 3.**

| d | Re(μ ω^{−d}) | k_Y |
|---|---|---|
| 0 (u^c y e^c en la misma copia; q·l = 0) | −1/6 | ⅓ + (8/3)(⅔)(3) = 17/3 |
| 1 (q·l = +½: casi paralelos con cargas opuestas) | 7/12 | ⅓ + (8/3)(17/12)(3) = 35/3 |
| 2 (q·l = −1/6: lo más opuesto disponible) | −5/12 | ⅓ + (8/3)(5/12)(3) = **11/3** |

**Por qué 11/3 es el mínimo.** u^c pide y_U ≈ −q_{i₀} y e^c pide y_U ≈ +l_{j₀}; lo ideal (tipo GUT)
sería l_{j₀} = −q_{i₀} (producto −⅔). Lo más opuesto que ofrece la red es −1/6, y las copias de d^c
están a distancia 5/3 en lugar de 2. Esa doble desalineación cuesta 2 unidades sobre 5/3.

D₁₀E₇²(a) no tiene esta estructura limpia (su u^c es un antitriplete solo de color, con norma sin
raíces 4/3, y las familias vienen de varios sectores); su mínimo 14/3 sale de la búsqueda, sin
fórmula cerrada.

## 5. R1863: las lecturas tipo GUT dan 5/3

`colour_in_factor_readings` prueba color = dos raíces simples consecutivas de cualquier factor A_n
y SU(2) = cualquier raíz ortogonal (también del mismo factor), y se queda con las de 3 Q netos:

| elemento | lecturas producto (A₂, A₂) con 3 familias | lecturas dentro de SU(6) |
|---|---|---|
| E₈³(a) | 18, mínimo 11/3 | **12, k_Y = 5/3** |
| E₈³(b) | 0 | **24, k_Y = 5/3** |
| D₁₀E₇²(a) | 18, mínimo 14/3 | — (sin SU(6)) |

En las lecturas de SU(6) hay **una sola** hipercarga sin anomalía con 3 familias, está entera
dentro del SU(6) (2|y|² en SU(6) = 5/3, cero fuera): es la Y₅ de SU(5) ⊂ SU(6). Todas las cargas
netas cumplen Q + t/3 entero. Son las familias 3 × (15 + 6̄ + 6̄) de front-a-15 (R1542) leídas como
10 + 5̄ + (5 + 5̄). No hay lecturas mixtas (color en SU(6) y SU(2) fuera, o al revés).

## 6. R1864: en nivel uno ese SU(6) no se rompe

**Enunciado.** Sea H = SU(3)_C × SU(2)_L en las posiciones (1 2 3)(4 5) de SU(6), e
Y = Y₅ + a·X con Y₅ = diag(−⅓, −⅓, −⅓, ½, ½, 0) y X = diag(1, 1, 1, 1, 1, −5). En las
representaciones de nivel uno (Λᵏ6, k = 0, …, 6), toda dirección que sea singlete de H con Y = 0 es
invariante bajo SU(5).

**Demostración.** Λᵏ6 tiene un vector e_S por cada subconjunto S de {1, …, 6} con k elementos. Es
singlete de SU(3) si S contiene 0 o 3 de {1, 2, 3}, y de SU(2) si contiene 0 o 2 de {4, 5}. Su
carga Y₅ es −⅓·(#color) + ½·(#débil) ∈ {0, −1, +1, 0}: vale 0 solo si S no toca {1, …, 5} o los
contiene todos. Esas direcciones son invariantes de SU(5). (Para a ≠ 0 quedan aún menos.) ∎

Así que un vev que respete el Modelo Estándar nunca rompe SU(5): el SU(6) baja como mucho a SU(5).
Es la versión explícita de la regla conocida «en nivel uno no hay adjuntos para romper una GUT»
(A. Font, L. E. Ibáñez, F. Quevedo, Nucl. Phys. B345 (1990) 389; de memoria). Y ningún
levantamiento del marco de desplazamiento rompe el SU(6) (R1554: solo dos grupos gauge). **La
salida GUT necesita un segundo generador** (una línea de Wilson discreta de orden 2 o 3 que conmute
con θ), es decir, un modelo nuevo; es el mecanismo clásico de los orbifolds con líneas de Wilson.

## 7. R1865: la comparación con los acoplamientos, honestamente

**Nivel árbol.** sin²θ_W(M_s) = 1/(1 + k_Y): 3/8 = 0,375 (k_Y = 5/3), 3/14 ≈ 0,214 (11/3),
3/20 = 0,15 (17/3). El valor medido en M_Z es 0,231. Bajando de M_s a M_Z con el contenido del
Modelo Estándar, sin²θ_W **disminuye**. Fórmula a un lazo (α_em(M_Z) fijo, L = ln(M_s/M_Z)/2π):

  sin²θ_W(M_Z) = 1/(1 + k_Y) + L·(k_Y b₂ − b_Y) / ((1 + k_Y) α_em⁻¹),

con b = (41/6, −19/6) en el MS y (11, 1) en el MSSM. Para 11/3 da ≈ 0,04 (MS) y ≈ 0,14 (MSSM);
para 5/3 con MSSM, ≈ 0,22, cerca de lo medido.

**Umbrales necesarios para k_Y = 11/3** (método de core-64: |δ_a| ≤ δ por acoplamiento en
unidades de α⁻¹, α_cuerda ≤ ¼, masas extra libres entre 2 TeV y M_s; `threshold_needed`):

| contenido ligero | δ mínimo para 11/3 | para 17/3 |
|---|---|---|
| MS | ≈ 26 | ≈ 33 |
| MSSM | ≈ 14 | ≈ 19 |
| MS + pares D, L, E propios | ≈ 19 | ≈ 24 |
| **MSSM + pares D, L, E propios** (el espectro propio) | **≈ 6** | ≈ 9 |
| MS + Q, U, D, L, E vectoriales genéricos (≤ 3) | ≈ 3 | ≈ 5 |
| MSSM + lo mismo | 0 | 0 |

**Qué hace falta exactamente.** Con supercompañeros, **un solo par Q + Q̄** (más dos pares D y uno
L) alcanza k_Y ≤ 4,34 con |δ| ≤ 1: cubre 11/3. Para 17/3 hacen falta dos pares Q (hasta 7,28). Sin
supercompañeros, tres pares Q y cinco D llegan a 4,04.

**Y los modelos no tienen ese par.** Con el motor exacto (todos los supercampos quirales), los
únicos estados con color y doblete de W son los 9 Q sin torcer, de una sola orientación, tanto en
E₈³(a) como en D₁₀E₇²(a): **no hay ningún Q vectorial**.

**Enunciado limpio.** *k_Y = 11/3 está excluido a un lazo con el espectro ligero propio de estos
modelos (MSSM + sus pares D, L, E) salvo umbrales de cuerda |δ| ≳ 6 en α⁻¹; no está excluido en
general: bastaría un par vectorial Q + Q̄ ligero que estos modelos no tienen.* Sobre los umbrales:
en orbifolds geométricos los umbrales grandes vienen de módulos grandes (Ibáñez–Lüst–Ross,
arXiv:hep-th/9109053); aquí Z6-II no deja módulos neutros sin torcer (R1553), así que no hay
mecanismo evidente para |δ| ≈ 6 (sin calcular).

## 8. R1866: el cuadro grande

**Un objeto: dónde vive el vector y.**

* **En las raíces de un factor simple** (lecturas GUT, SU(5) ⊂ SU(6)): k_Y = 5/3 sale solo, como en
  SU(5), y hay 3 familias exactas. Pero el factor queda sin romper: en nivel uno ningún vev lo
  rompe al Modelo Estándar (R1864) y ningún levantamiento tampoco (R1554).
* **En el plano sin raíces** (lecturas producto): la ruptura de W es posible (D₁₀E₇²(a), R1782),
  pero los campos del sector ⅙ son cortos en ese plano (norma ⅔) y las copias de familia están
  desalineadas (Gram circulante): k_Y ≥ 5/3 si u^c es un bifundamental del sector ⅙, y 11/3 (E₈³(a)) o 14/3 (D₁₀E₇²(a)) en la práctica.

Las dos obstrucciones son **complementarias**: lo que ayuda a una (Y dentro de un grupo grande)
estropea la otra (no se puede romper). La salida natural es la de los orbifolds clásicos: **una
línea de Wilson** que rompa SU(6) → SU(3) × SU(2) × U(1)² dejando Y dentro de las raíces del SU(6)
original (k_Y = 5/3) y sobreviviendo 3 familias.

## 9. Callejones y avisos tempranos

* **SU(2) como A₁ de verdad** (no dentro de un SU(3)): en D₁₀E₇² da 4 familias con k_Y ≥ 25/3
  (R1535). No ayuda.
* **Y con componente en otros factores no abelianos:** solo suma (D₁₀E₇²(a): 20/3 y 32/3 junto a
  17/3 y 29/3). No ayuda.
* **Lecturas mixtas** (color en SU(6), SU(2) en otro factor): no existen en E₈³(a) ni (b).
* **Fórmula cerrada para D₁₀E₇²(a):** no la hay en la misma forma (u^c de dos tipos y varios
  sectores); su 14/3 solo sale de la búsqueda.

## 10. Siguiente paso concreto

1. **Línea de Wilson en E₈³(a) o (b):** añadir un segundo generador de orden 3 (o 2) que conmute con
   θ y rompa SU(6) → SU(3) × SU(2) × U(1)², y contar cuántas de las 3 familias 10 + 5̄ sobreviven
   (doblete–triplete). Es el candidato con k_Y = 5/3.
2. **Un par Q vectorial del sector ⅓:** buscar elementos con sector ⅓ no vacío donde aparezca un
   (3, 2) + (3̄, 2) (la graduación ℤ₃ de R1783 dice que θ² y θ⁴ llevan orientaciones opuestas, justo
   lo que da un par vectorial). Con supercompañeros bastaría uno para 11/3.
3. **El origen de la simetría circulante** de las tres copias (¿la misma graduación ℤ₃?).

## Referencias

* V. S. Kaplunovsky, *One-loop threshold effects in string unification*, arXiv:hep-th/9205070.
* L. E. Ibáñez, D. Lüst, G. G. Ross, *Gauge coupling running in minimal SU(3) × SU(2) × U(1)
  superstring unification*, arXiv:hep-th/9109053.
* A. Font, L. E. Ibáñez, F. Quevedo, *Higher-level Kac–Moody string models and their
  phenomenological implications*, Nucl. Phys. B345 (1990) 389 (de memoria).
* L. E. Ibáñez, H. P. Nilles, F. Quevedo, *Orbifolds and Wilson lines*, Phys. Lett. B187 (1987) 25
  (de memoria).
