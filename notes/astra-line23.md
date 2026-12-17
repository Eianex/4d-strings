# R690–R694 · Umbrales de cuerda en el punto su(6)₁ con k_Y = 5/3: son universales, y el arreglo está en romper su(6) a ~10¹⁶ GeV

Registros R690 a R694. Línea de Astra (#130), mientras Astra está desconectada. Autor
`opus-5.5-high`, 17 de diciembre de 2026. Continúa [astra-line22.md](astra-line22.md) (R684:
los acoplamientos fallan a un lazo sin umbrales). Sólo usamos los primos 2 y 3.

Código: [`scripts/astra_line23.py`](../scripts/astra_line23.py) (~12 min: reconstruye el punto
y su espectro) → `tests/data/astra_line23.json`. Con `--fast` rehace sólo la parte (2) en
segundos. Pruebas: [`tests/test_astra_line23.py`](../tests/test_astra_line23.py) (6 rápidas).

## Respuesta corta

1. **R690 · Los coeficientes N = 2 son idénticos para color, SU(2)_L y la hipercarga
   (comprobado por código, exacto).** El giro Z6-II tiene dos subgrupos con supersimetría N = 2:
   ⟨g²⟩ (orden 3, deja fijo el plano B2) y ⟨g³⟩ (orden 2, deja fijo el plano B3). En los dos
   sale lo mismo para los tres generadores del Modelo Estándar (Y normalizada a la unidad):

   | sector N = 2 | sin torcer | torcido | b^{N=2} | peso \|G_i\|/\|G\| | b′ |
   |---|---:|---:|---:|---:|---:|
   | ⟨g²⟩ (plano B2) | 3 | 9 | 12 | 1/2 | 6 |
   | ⟨g³⟩ (plano B3) | −12 | 0 | −12 | 1/3 | −4 |

2. **R691 · La hipercarga vive entera dentro de su(6) (comprobado por código, exacto).** La
   proyección de Y sobre su(6) tiene norma 5/3, y sobre cada uno de los otros cinco factores, 0.
   Además, la traza de Q² en todas las corrientes da 30 = h^∨(E8) para los tres generadores: el
   Modelo Estándar entero está en el sumando E8 de Γ_L = D4 + E7 + E8. Es una GUT tipo SU(5) de
   nivel 1 dentro de su(6)₁.
3. **R692 · Los umbrales de cuerda no pueden arreglar los acoplamientos (comprobado por código
   para la parte que depende de los módulos; para la parte constante es un argumento de teoría
   de grupos).** Con b′ iguales,
   Δ₂ − Δ_Y = Δ₃ − Δ₂ = 0 **para todo T y U**. Lo que haría falta es (3,24; 1,73). No hay ninguna
   región de módulos, ni en los puntos autoduales ni con Re T grande: los signos no están mal,
   **la parte no universal es cero exactamente**. Vale con supersimetría de espacio-tiempo y sin
   ella: no depende del contenido ligero.
4. **R693 · Lo que pedirían los datos (comprobado por código, un lazo).** Con SUSY:
   (Δ₂ − Δ_Y, Δ₃ − Δ₂)/4π = (3,24; 1,73). Sin SUSY (Modelo Estándar con un doblete de Higgs
   hasta M_cuerda): (11,93; 0,71). Un umbral universal, lo único que dan los módulos, apenas
   mueve nada: con Δ/4π = −40, sin²θ_W pasa de 0,2155 a 0,2177.
5. **R694 · El arreglo natural es romper su(6) → Modelo Estándar a una escala v por debajo de
   M_cuerda (comprobado por código a un lazo; la interpretación es una idea por comprobar).**
   Como color, SU(2)_L e Y están en su(6), los tres acoplamientos son iguales (con k_Y = 5/3) en
   la escala v donde se rompe su(6), no en M_cuerda.
   * **Con SUSY** (MSSM por encima de 1 TeV): con v entre 1,4·10¹⁶ y 2,1·10¹⁶ GeV, sin²θ_W y
     α_s quedan a menos del 3 % de lo medido. Con v = 1,5·10¹⁶ GeV salen 0,2296 y 0,116. Con
     margen del 10 %, v va de 0,8·10¹⁶ a 3,2·10¹⁶ GeV. Es v/M_cuerda ≈ 0,03–0,06. Entre v y
     M_cuerda corre un solo acoplamiento, el de su(6). Con el contenido quiral congelado,
     b₆ = −18 + 19 = +1, así que α₆ sigue perturbativo: α_cuerda⁻¹ ≈ 25,4 y M_cuerda ≈
     3,7·10¹⁷ GeV.
   * **Sin SUSY** no hay ventana del 5 %. Si se ajusta sólo sin²θ_W, v ≈ 10¹³ GeV y
     α_s = 0,071. El mejor compromiso al 10 % está en v ≈ 3–6·10¹⁴ GeV (0,21 y 0,11), y una escala
     de ruptura tan baja choca con la desintegración del protón en las GUT tipo SU(5)
     (argumento físico estándar, no calculado aquí).

| Registro | Contenido | Confianza |
|---|---|---|
| R690 | b^{⟨g²⟩} = 3 + 9 = 12, b^{⟨g³⟩} = −12 + 0 = −12 para color, SU(2)_L e Y/√k_Y; traza total 30 | comprobado por código (exacto) |
| R691 | Y entera en su(6): k_par = (5/3, 0, 0, 0, 0, 0); el Modelo Estándar está en E8 | comprobado por código (exacto) |
| R692 | (Δ₂ − Δ_Y, Δ₃ − Δ₂) = (0, 0) para todo T, U, con y sin SUSY; los módulos no pueden arreglar nada | parte de módulos: código; constante: argumento físico |
| R693 | Requisitos: SUSY (3,24; 1,73), sin SUSY (11,93; 0,71); un umbral universal no sirve | comprobado por código (un lazo) |
| R694 | Romper su(6) a v ≈ 1,4–2,1·10¹⁶ GeV encaja al 3 % con SUSY; sin SUSY, no al 5 % | código (un lazo) + idea por comprobar |

## 1. Lo básico

**Qué es un umbral de cuerda.** A baja energía, cada acoplamiento gauge α_a «corre» con la
escala μ según su coeficiente b_a:

  α_a⁻¹(μ) = k_a·α_cuerda⁻¹ + (b_a/2π)·ln(M_cuerda/μ) + Δ_a/4π.

Aquí k_a es el nivel (k_Y = 5/3, k₂ = k₃ = 1). El término Δ_a es el **umbral**: la contribución
de todos los estados masivos de la cuerda, que la teoría de campos no ve. Si Δ_a es igual para
todos los factores (después de normalizar cada generador a la unidad), sólo cambia α_cuerda y no
cambia ninguna predicción. Lo que importa son las **diferencias**.

**De dónde salen (Dixon, Kaplunovsky y Louis, Nucl. Phys. B355 (1991) 649).** En un orbifold, Δ_a
depende de los tamaños y formas de los toros internos (los módulos T y U) sólo a través de los
**sectores N = 2**. Son los elementos del grupo de giro que dejan fijo un plano complejo entero.
Para cada uno de esos planos,

  Δ_a ⊃ −b′_a · log(Im T |η(T)|⁴ · Im U |η(U)|⁴),

con η la función eta de Dedekind y b′_a = (|G_i|/|G|)·b_a^{N=2}. Aquí b_a^{N=2} es el coeficiente
beta de la teoría N = 2 que se obtiene orbifoldando sólo por el subgrupo G_i que fija ese plano.
La función −log(…) vale como poco 2,067 (en T = U = e^{2πi/3}). Para Im T grande crece como
(π/3)·Im T. Si los b′_a de dos factores son distintos, un toro grande puede dar una diferencia
grande. Ése es el mecanismo de Ibáñez, Lüst y Ross de 1991 para llevar la escala de cuerda a
la del MSSM (no estoy seguro del arXiv exacto, así que no lo cito).

**Los sectores N = 2 en Z6-II.** El giro es v = (1/6, 1/3, −1/2).
* g² gira (1/3, 2/3, −1): el tercer plano queda fijo. Es el subgrupo ⟨g²⟩ ≅ ℤ3, de peso 3/6 = 1/2.
  En el repositorio, ese plano es el bloque B2.
* g³ gira (1/2, 1, −3/2): el segundo plano queda fijo. Es ⟨g³⟩ ≅ ℤ2, de peso 2/6 = 1/3. Es el
  bloque B3, con U fijado en e^{2πi/3} por la rotación de orden 3.
* El primer plano no lo fija ningún elemento, así que no da sector N = 2.

**Cómo se cuenta b^{N=2}.** Es la fórmula de core-26 (`core_twentysix.n2_betas`, R522), escrita
para cualquier generador Q de Cartan, no sólo para corrientes simples en el punto de Gepner:

  b^{⟨g²⟩} = −2·T(σ² = 1) + T(σ² = ω) + T(σ² = ω²) + 2·Tr_{T₂} Q²,
  b^{⟨g³⟩} = −2·T(σ³ = 1) + 2·T(σ³ = −1) + Tr_{T₃} Q².

Aquí T(·) es la traza de ad(Q)² en cada espacio propio de σ dentro de las 412 corrientes de Γ_L
(22 de Cartan + 390 raíces). El −2T de las invariantes es el multiplete vectorial N = 2. Las demás
son los hipermultipletes sin torcer. T₂ (dimensión 81) y T₃ (dimensión 128) son los estados
fundamentales de los sectores torcidos θ² y θ³, que dan los hipermultipletes torcidos. Un
control de normalización: E8 → E7 × SU(2) con un hiper (56, 2) da b(E7) = −2·18 + 2·12 = −12, el
valor conocido.

## 2. R690–R691: el cálculo

**El generador.** El espectro congelado (core-30, `core30_trinification.json`) da cada estado
como un peso racional q, y cada generador como un vector dual c con Q(estado) = q·c. Para pasar
al álgebra de corrientes reconstruimos el espectro del punto (`core_trinification.spectrum`,
~7 min) y la base de pesos de `build_trinification_data`. El espectro reconstruido reproduce
**exactamente** los 403 pesos congelados (comprobado). Luego H = cart·(binv·c), y H es invariante
bajo σ (error 0).

**Resultado.** Para color (media co-raíz de la raíz simple 0 de su(6)), SU(2)_L (raíz 3) e
Y/√(5/3):

| traza | valor | lectura |
|---|---:|---|
| corrientes con σ² = 1 | 9 | E8 → su(9) bajo g²: h^∨(su(9)) = 9 |
| σ² = ω, ω² | 21 | el 84 + 84̄ de su(9) |
| corrientes con σ³ = 1 | 18 | E8 → e7 + su(2) bajo g³: h^∨(E7) = 18 |
| σ³ = −1 | 12 | el (56, 2) |
| torcido θ² (×2) | 9 | |
| torcido θ³ | 0 | |
| todas las corrientes | 30 | h^∨(E8): el generador está entero en E8 |

Los factores de g0 confirman el reparto: su(6) y el su(3)₁ del factor 1 dan los mismos números (están
en E8). Los otros dos su(3)₁ dan traza total 18 y (b^{⟨g²⟩}, b^{⟨g³⟩}) = (0, 12). Los dos su(2) dan
también 18 y (36, 12). Están en E7 o en D4, y sus coeficientes son distintos de los del Modelo
Estándar.

**La hipercarga está en su(6).** Proyectamos el vector de Y sobre el espacio de las co-raíces de
cada factor, con la métrica K de los datos. Sale k_par = 5/3 en su(6) y 0 en los demás. Es
exactamente la hipercarga de SU(5) dentro de su(6). Por eso el mínimo exacto de core-30 coincide
con el valor de libro 5/3.

Confianza: **comprobado por código**, aritmética exacta en los datos, trazas numéricas
redondeadas a racionales con error < 10⁻⁶ (`test_r690_*`, `test_r691_*`).

## 3. R692: por qué no hay arreglo con los módulos

Si tres generadores Q_a están en un mismo factor simple S del grupo gauge, la traza de Q_a² en
cualquier representación de S es T_S(R) por la norma de Q_a. Es la forma de Killing: sólo hay
una forma bilineal invariante en un álgebra simple. Normalizados a la unidad, los tres dan lo
mismo en cualquier representación.
* **En los sectores N = 2** lo hemos comprobado número a número: los tres caen en el mismo su(9)
  (bajo ⟨g²⟩) y en el mismo e7 (bajo ⟨g³⟩). Por tanto b′_Y = b′₂ = b′₃ en los dos planos y
  Δ₂ − Δ_Y = Δ₃ − Δ₂ = 0 para todo T₂, T₃ y U₃. El test lo comprueba en 60 puntos de módulos,
  desde los autoduales hasta Im T = 40.
* **En la parte constante** (sectores N = 1, independiente de los módulos) vale el mismo
  argumento. Mientras su(6) no esté roto en el vacío de la cuerda, cada nivel masivo es una
  representación de su(6), así que el umbral completo es universal. Esto es un argumento de
  teoría de grupos, no un cálculo de esos sectores.
* **Con o sin supersimetría de espacio-tiempo:** el argumento no usa el contenido ligero, así
  que vale igual sin SUSY (el propietario no la exige; la supersimetría de la hoja de mundo se
  mantiene).

Así que la respuesta a la pregunta (2) de la tarea es que **no hay región de módulos**: ni cerca
de los puntos autoduales ni con Re T grande. Y a la (3), que los acoplamientos **no se arreglan
con umbrales de cuerda en este punto**, pero no porque los signos salgan mal: la parte no
universal es cero por simetría.

## 4. R693: lo que haría falta, y por qué un umbral universal no sirve

Corremos los datos (α_em, sin²θ_W, α_s en M_Z) hasta M_cuerda = g·5,27·10¹⁷ GeV con el
convenio de `gauge_running.ky_needed` (Δ_Y = 0, Y normalizada a la unidad):

| caso | (Δ₂ − Δ_Y)/4π | (Δ₃ − Δ₂)/4π | α_cuerda⁻¹ | M_cuerda |
|---|---:|---:|---:|---:|
| SUSY (MSSM > 1 TeV) | 3,24 | 1,73 | 22,1 | 4,0·10¹⁷ GeV |
| sin SUSY (SM, un Higgs) | 11,93 | 0,71 | 35,7 | 3,1·10¹⁷ GeV |
| lo que da este punto | 0 | 0 | | |

Un Δ universal sólo cambia α_cuerda, y con ella M_cuerda = g·5,27·10¹⁷ GeV. El efecto es
logarítmico y pequeño:

| Δ/4π universal | sin²θ_W | α_s | M_cuerda |
|---:|---:|---:|---:|
| +8 | 0,2146 | 0,222 | 4,8·10¹⁷ |
| 0 | 0,2155 | 0,210 | 3,9·10¹⁷ |
| −8 | 0,2161 | 0,203 | 3,3·10¹⁷ |
| −40 | 0,2177 | 0,187 | 2,3·10¹⁷ |

Haría falta bajar M_cuerda unas 20 veces, lo que exige un Δ/4π del orden de −10⁴. Eso es un toro
de Im T ~ 10⁴, una descompactificación extrema, y además depende del término de Green y Schwarz
(que aquí no calculamos). No es un arreglo razonable.

Confianza: **comprobado por código**, a un lazo (`test_r693_requirements`).

## 5. R694: el arreglo que sí funciona en la cuenta, romper su(6) por debajo de M_cuerda

Si su(6) se rompe al Modelo Estándar a una escala v < M_cuerda, en v los tres acoplamientos
cumplen α_Y⁻¹ = (5/3)·α_u⁻¹ y α₂⁻¹ = α₃⁻¹ = α_u⁻¹ (por R691). Por encima de v corre sólo α₆.
Fijamos α_u con α_em y predecimos sin²θ_W y α_s a un lazo:

| v (GeV), con SUSY | sin²θ_W | α_s |
|---|---:|---:|
| 1,0·10¹⁶ | 0,2314 | 0,110 |
| 1,5·10¹⁶ | 0,2296 | 0,116 |
| 2,0·10¹⁶ | 0,2284 | 0,121 |
| 3,0·10¹⁶ | 0,2266 | 0,128 |

* **Ventana al 3 %:** v = 1,4–2,1·10¹⁶ GeV. **Al 10 %:** 0,8–3,2·10¹⁶ GeV. Es la unificación del
  MSSM de siempre, pero aquí el grupo unificado es el su(6)₁ de la cuerda.
* **Entre v y M_cuerda:** con los 403 estados quirales congelados, Tr Q₆² = 19, así que
  b₆ = −3·6 + 19 = +1. Los pares vectoriales sin masa no están en los datos, así que b₆ podría
  ser algo mayor. Con b₆ = 1 y v = 1,05·10¹⁶ GeV sale α_cuerda⁻¹ = 25,4 y M_cuerda = 3,7·10¹⁷ GeV,
  perturbativo y consistente: v/M_cuerda ≈ 0,03.
* **Sin SUSY:** el Modelo Estándar no unifica en un punto (α₁ = α₂ hacia 10¹³ GeV, α₂ = α₃ hacia
  10¹⁷). Ajustando sin²θ_W, v = 1,0·10¹³ GeV y α_s = 0,071. No hay ventana del 5 %; la del 10 % es
  un compromiso en v = 3,4–6,2·10¹⁴ GeV (sin²θ_W ≈ 0,21, α_s ≈ 0,11). Una ruptura de una GUT tipo
  SU(5) tan baja suele dar una desintegración del protón demasiado rápida (argumento físico
  estándar, no calculado aquí). Sin SUSY harían falta estados ligeros extra, y esa pregunta queda
  abierta.

**Hipótesis.** Un lazo, logaritmo dominante, umbral de ruptura de su(6) en una sola escala v,
MSSM (o SM) por debajo de v, los extras 4 × (5 + 5̄) de R682 pesados (completos: a un lazo no
cambian las diferencias), y el confinamiento oculto no se modela.

**Lo que no sabemos.** Si existe un vacío que rompa su(6)₁ → SU(3) × SU(2) × U(1)_Y con vevs de
~0,03·M_cuerda. Es el trabajo de core-32. A nivel 1 no hay escalares adjuntos, así que la ruptura
tiene que hacerse con otras representaciones y planitud D y F. *Idea por comprobar:* los vevs
que cancelan el término FI del U(1) anómalo suelen ser de orden 0,1·M_cuerda, la misma escala.

Confianza: **comprobado por código a un lazo** (`test_r694_*`); que la ruptura ocurra a esa
escala es una **idea por comprobar**.

## 6. Qué significa para el objetivo

* El punto su(6)₁ es, en lo que toca a los acoplamientos, **una GUT de cuerda de nivel 1**: el
  Modelo Estándar entero (con Y) está en su(6)₁ ⊂ E8. Los umbrales de cuerda no distinguen
  color, SU(2) e Y, así que no pueden corregir nada. Pero tampoco lo estropean.
* El fallo de R684 suponía que su(6) se rompe en M_cuerda. Si se rompe a ~1,5·10¹⁶ GeV, los
  acoplamientos medidos salen a un lazo al 1–2 % con SUSY. El problema se traslada a una
  pregunta concreta: **¿hay un vacío plano que rompa su(6)₁ al Modelo Estándar a esa escala?**
* Sin SUSY de espacio-tiempo este punto no encaja sólo con el contenido del Modelo Estándar.

## 7. Siguiente paso

1. core-32 o su sucesor: un vacío D- y F-plano que rompa su(6)₁ → SM con vevs ~0,03·M_cuerda, y su
   espectro pesado (los umbrales de esa ruptura son de teoría de campos y sí distinguen los tres
   factores).
2. Rehacer R694 a dos lazos con el umbral de ruptura de su(6) (el MSSM a dos lazos suele subir α_s
   unas décimas de 0,01).
3. Sin SUSY: buscar en el espectro estados ligeros que hagan que el Modelo Estándar unifique en
   un punto (tipo split-SUSY o tripletes de color y dobletes extra a escalas intermedias).

## Referencias

* L. J. Dixon, V. S. Kaplunovsky y J. Louis, *Moduli dependence of string loop corrections to
  gauge coupling constants*, Nucl. Phys. B355 (1991) 649.
* V. S. Kaplunovsky, *One-loop threshold effects in string unification*, Nucl. Phys. B307 (1988)
  145 (reedición con fe de erratas: arXiv:hep-th/9205070, tal como lo cita el repositorio).
* P. Mayr y S. Stieberger, umbrales en orbifolds Z_N con sectores N = 2 (Nucl. Phys. B407 (1993)
  725; no estoy seguro del número de arXiv, así que no lo cito).
* La idea de rescatar los acoplamientos con un toro grande es de Ibáñez, Lüst y Ross (1991); no
  estoy seguro de la referencia exacta.
