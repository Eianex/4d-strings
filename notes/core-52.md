# R870–R875 · P47 sin supercompañeros: el doblete de quarks vectorial a dos lazos y lo que dice el LHC

Registros R870–R875 (tarea #130). Autor `opus-5.5-high`, 17 de diciembre de 2026. Continúa
[core-49.md](core-49.md) (R843–R845) y [core-51.md](core-51.md) (R865). Código:
[`src/strings4d/core_fiftytwo.py`](../src/strings4d/core_fiftytwo.py); barrido:
[`scripts/core52_scan.py`](../scripts/core52_scan.py) (≈ 3 min); datos:
`tests/data/core52_unification.json`; pruebas rápidas (≈ 2 s):
[`tests/test_core_fiftytwo.py`](../tests/test_core_fiftytwo.py).

## Respuesta corta

1. **Límites experimentales** (R874, *literatura*). Un doblete vectorial de quarks (T, B) con
   hipercarga 1/6 que se mezcla sobre todo con la tercera familia está **excluido por debajo de
   unos 1,4–1,5 TeV**. Las cifras leídas, con su artículo, están en §1. El HL-LHC (3000 fb⁻¹,
   14 TeV) proyecta una exclusión hasta **≈ 1,75 TeV**, en el estudio de CMS con fracciones de
   desintegración iguales. No he leído ninguna cifra para colisionadores futuros.
2. **A dos lazos, un Q solo ya no basta** (R871, *comprobado por código*). En core-49 (un lazo),
   un Q a 1 TeV dejaba α_s y sin²θ_W a un 3,4 %. A dos lazos el mismo Q falla por un **8–12 %**
   entre 1 y 10 TeV: α_s sale 0,128–0,132 en lugar de 0,118. Para unificar exactamente hace falta
   una corrección umbral no universal δ(α₃⁻¹ − α₂⁻¹) ≈ +3,8 (Q a 1 TeV) a +2,9 (Q a 10 TeV) en
   M_X ≈ 2–5 · 10¹⁶ GeV. Es del tamaño máximo que dan los estados pesados de la escala de
   unificación cuando sus masas varían un factor 3 (R873).
3. **Con un segundo fragmento ligero sí hay unificación exacta** (R872, *comprobado por código*).
   El segundo fragmento puede ser:
   * un D = (3, 1, −1/3);
   * dos D;
   * el fermión octete G del 24;
   * el escalar octete sG del 24.

   Para **cualquier** m_Q entre 1,5 TeV y unos 300 TeV hay una masa del compañero con la que
   α_s(M_Z) y sin²θ_W(M_Z) salen exactamente los medidos (dentro de sus errores). M_X queda en
   5 · 10¹⁵ – 5 · 10¹⁶ GeV, por encima de la cota del protón, y M_string en 4,0–4,9 · 10¹⁷ GeV.
   El límite superior lo pone la desintegración del protón: m_Q ≲ 10⁵·⁵–10⁶ GeV.
4. **Veredicto llano** (R875, *argumento físico*). «P47 sin supercompañeros predice un doblete de
   quarks vectorial a X TeV» **no es una predicción**. La unificación pide un Q **más ligero que
   ~1 PeV (10⁶ GeV)**, no a 1 TeV. Su masa se compensa con la de un segundo fragmento o con los
   umbrales, y ninguna de las dos cosas está fijada.
   * **Es viable:** es compatible con todos los límites.
   * **Es comprobable solo en su extremo bajo:** el LHC y el HL-LHC cubren de 1,5 a ≈ 1,75 TeV,
     unos pocos por ciento de la ventana en escala logarítmica.
   * **Lo que el LHC sí puede hacer es descubrirlo**, no descartarlo. Un Q descubierto sería un
     acierto. No verlo no descarta P47.

## 1. Qué dice el experimento (R874)

**Qué partícula es.** Q = (3, 2, 1/6) + c.c. tiene las mismas cargas que el doblete de quarks
izquierdo del Modelo Estándar, pero con masa de Dirac propia. Lo que se busca en el LHC son sus
dos componentes:

* T, de carga +2/3;
* B, de carga −1/3.

Se producen **a pares** por la interacción fuerte. Esa producción no depende de la mezcla, así
que el límite sobre la masa es robusto. Las desintegraciones sí dependen de con qué quark del
Modelo Estándar se mezcle Q.

**El caso natural: mezcla sobre todo con el top.** La revisión de CMS
(arXiv:2405.17605, §5.2) llama a este caso «up-type doublet»:

* B(T → tZ) = B(T → tH) = 50 %;
* B(B → tW) = 100 %.

El caso «down-type», con mezcla sobre todo con el b, da B(B → bZ) = B(B → bH) = 50 % y
B(T → bW) = 100 %. La misma revisión lo llama «not natural in view of the mass hierarchy
m_t ≫ m_b».

**Límites leídos.** Todos son a 95 % CL, con datos de 13 TeV y producción a pares.

| fuente | datos | límite |
|---|---|---|
| ATLAS, combinación, arXiv:1808.02343 (PRL 121, 211801) | 36,1 fb⁻¹ | doblete (T, B) con \|V_Tb\| ≪ \|V_tB\|: **m_T, m_B > 1,37 TeV**; singletes: T > 1,31 TeV, B > 1,22 TeV |
| CMS, leptones, arXiv:2209.07327 (JHEP 07 (2023) 020) | 138 fb⁻¹ | T > 1,48–1,54 TeV y B > 1,56 TeV como máximo, según las fracciones; T > 1,48 TeV para cualquier desintegración a la tercera familia |
| CMS, revisión y combinación, arXiv:2405.17605 (Phys. Rep. 1115 (2025) 570) | hasta 138 fb⁻¹ | B > 1,49 TeV para cualquier desintegración a la tercera familia; en el doblete las cotas son más fuertes que en el singlete, porque dominan los modos tH y bH |
| revisión fenomenológica, arXiv:2412.01761 (Benbrik et al.) | resumen | «For doublet representations, pair production extends the exclusion bounds slightly higher, up to 1.49–1.52 TeV»; atribuye el 1,52 TeV del B en doblete a arXiv:2405.17605 |

**Una cifra que no se aplica aquí.** ATLAS (arXiv:2605.28538, 139 fb⁻¹) da T > 1,56 TeV «in the
SU(2) doublet representation». Pero su doblete es (X₅/₃, T), con hipercarga 7/6, no nuestro (T, B).

**Lo que no he podido leer.** Un número propio de la revisión de CMS para el doblete (T, B) en el
caso up-type; solo está en sus figuras. Tampoco he encontrado una combinación de ATLAS con todo el
Run 2 para el doblete.

**Resumen honesto:** **m_Q ≳ 1,4–1,5 TeV**, si Q se desintegra a la tercera familia (status
*literatura*).

**Proyecciones.**

* **HL-LHC** (arXiv:2405.17605, §6.5, estudio de CMS Phase-2 con 3000 fb⁻¹ a 14 TeV y
  B(bW) = B(tZ) = B(tH)): descubrimiento a 5σ hasta **1440 GeV** y exclusión a 95 % CL hasta
  **1750 GeV**. La revisión advierte que es una proyección del análisis de 2016 y que los
  análisis del Run 2 ya mejoraron. Así que el alcance real del HL-LHC será algo mayor, sin
  número publicado leído.
* **El informe del HL-LHC** (arXiv:1812.07831) solo da en su resumen una mejora genérica del
  alcance en masa del 20–50 %. Su sección de quarks vectoriales no pude leerla.
* **FCC-hh, muones:** no he leído ningún número para un doblete producido a pares. No doy cifra.

**Una salvedad que depende del modelo** (*idea por comprobar*). Si una simetría del orbifold
prohíbe que Q se mezcle con los quarks ligeros, Q es estable a escala de colisionador. Hadroniza
en hadrones pesados estables y los límites son otros: búsquedas de partículas cargadas de vida
larga y cosmología de reliquias con color. Si Q se mezcla o no en P47 lo deciden sus Yukawas con
los quarks del Modelo Estándar (Q H u^c, Q H̄ d^c y masas mixtas Q q), que no se han calculado.

## 2. Corrida a dos lazos (R870)

**Las ecuaciones.** Se usan α_i⁻¹ con U(1) normalizada como en SU(5) (α₁ = (5/3)α_Y). Con
k₃ = k₂ = 2 y k_Y = 10/3, el cociente k_Y/k₂ = 5/3 es justo el de SU(5): la condición de contorno
es α₁ = α₂ = α₃ = α_X en la escala M_X donde se rompe SU(5)₂.

La ecuación a dos lazos (Machacek–Vaughn) es

  dα_i⁻¹/d ln μ = −b_i/2π − Σ_j b_ij α_j/(8π²) + (término del top).

Las partes son:

* b_i = −(11/3) C_i + (2/3) Σ_fermiones S_i + (1/3) Σ_escalares S_i (el coeficiente de un
  lazo);
* b_ij = −(34/3) C_i² δ_ij + Σ_fermiones S_i (2 C_j + (10/3) C_i δ_ij) + Σ_escalares S_i
  (4 C_j + (2/3) C_i δ_ij);
* S_i es el índice de Dynkin del campo, multiplicado por la dimensión bajo los otros factores, y
  C_j su Casimir. «Fermión» es un espinor de Weyl; un par de Dirac R + R̄ cuenta dos.

**Comprobaciones** (en `test_r870`):

* con los campos del Modelo Estándar sale la matriz conocida
  ((199/50, 27/10, 44/5), (9/10, 35/6, 12), (11/10, 9/2, −26));
* los coeficientes de un lazo de los fragmentos coinciden con core-49;
* para Q (dos Weyl (3, 2, 1/6)): b₃₃ = 2 · 1 · (2 · 4/3 + 10/3 · 3) = 76/3 (S₃ = 1 por cada Weyl (3, 2)) y
  b₂₃ = 2 · (3/2) · (2 · 4/3) = 8.

**Cómo entran los fragmentos.** Entran a uno y dos lazos por encima de su masa (umbral de
escalón). El top Yukawa entra en el término de dos lazos y corre a un lazo. Los Yukawas de los
fragmentos vectoriales se ponen a cero: no se conocen, y solo bajarían algo las pendientes a dos
lazos.

**El ajuste.** Para cada M_X de prueba se imponen α₁ = α₂ = α₃ con α_em exacta, y eso fija sin²θ_W
y α_s. Se integra desde los valores medidos y se repite desde los ajustados. La métrica de core-49
es dev = máx(|δsin²|/sin², |δα_s|/α_s), minimizada en M_X con la cota del protón. Además:

* α_s predicha con sin² medido;
* la corrección umbral necesaria (`needed_delta`).

## 3. Un Q solo, de un lazo a dos (R871)

| m_Q | dev a un lazo | dev a dos lazos | δ(α₃⁻¹ − α₂⁻¹) necesaria, 1 / 2 lazos | M_X (2 lazos) | M_string |
|---|---|---|---|---|---|
| 1 TeV | 3,5 % | **8,1 %** | 2,6 / **3,8** | 5,4 · 10¹⁶ | 4,2–4,6 · 10¹⁷ |
| 3 TeV | 3,1 % | 9,3 % | 2,2 / 3,3 | 3,5 · 10¹⁶ | 4,2–4,7 · 10¹⁷ |
| 10 TeV | 4,8 % | 11,6 % | 1,8 / 2,9 | 2,3 · 10¹⁶ | 4,1–4,7 · 10¹⁷ |
| 100 TeV | 6,5 % | 14,1 % | 0,9 / 2,0 | 9,6 · 10¹⁵ | 4,0–4,8 · 10¹⁷ |
| 1 PeV | 9,3 % | 17,9 % | 0,1 / 1,2 | 4,1 · 10¹⁵ (en la cota del protón) | 4,0–4,8 · 10¹⁷ |

**Qué cambia a dos lazos.** Los términos de dos lazos del Modelo Estándar suben α₃⁻¹ − α₂⁻¹ en la
escala de unificación en 0,9–1,2 unidades. La razón es que α₂⁻¹ baja 0,7 en 10¹⁶ GeV. Esto empuja
α_s(M_Z) predicha hacia arriba, de 0,121 a 0,128 con Q a 1 TeV.

**Una corrección menor a core-49.** La columna «sin²θ_W» de core-49 (`predict`, en el cruce 2–3)
no es autoconsistente: el cruce se calcula con el sin² medido. Por ejemplo, para el Modelo
Estándar solo daba 0,180. El cálculo consistente da 0,208 a un lazo, el valor de libro de SU(5)
sin supersimetría, y 0,211 a dos. La métrica conjunta «dev» de core-49 no se ve afectada.

**Lo inesperado.** Con Q solo, **cuanto más pesado es Q, menor es el umbral necesario**: 3,8
unidades a 1 TeV y 1,2 a 1 PeV. Pero M_X baja con m_Q, y la desintegración del protón corta en
**m_Q ≈ 10⁶·⁰ GeV** (bisección: 10^5,99). **Un Q a 1 TeV es el caso más exigente, no el
preferido.**

## 4. Con un segundo fragmento: unificación exacta (R872)

**Dos maneras de ajustar.**

* **Con rejilla y re-optimización** (partner en pasos de 0,25 décadas, dos lazos, entre 1 y
  10 TeV): todos los patrones de core-49 ajustan a ≤ 0,5 %. Ese residuo es la resolución de la
  rejilla en M_X, no una tensión física.
* **Con la masa del compañero continua:** como es un parámetro continuo, se puede exigir
  α_s predicha = 0,1180 con sin² medido. Así **las dos observables salen exactamente las medidas**
  (`exact_partner`).

**Resultados a dos lazos**, con la masa del compañero en log₁₀ GeV y M_X en GeV:

| patrón | m_Q = 1,5 TeV | 10 TeV | 100 TeV | 1 PeV |
|---|---|---|---|---|
| Q + D | 5,62 (M_X 1,4 · 10¹⁶) | 7,47 (8,5 · 10¹⁵) | 9,75 (4,8 · 10¹⁵) | 12,05 (protón ✗) |
| Q + 2D | 10,84 (1,3 · 10¹⁶) | 11,68 (8,4 · 10¹⁵) | 12,71 (4,8 · 10¹⁵) | 13,74 (protón ✗) |
| Q + G (octete de Weyl) | 12,00 (4,6 · 10¹⁶) | 12,62 (2,3 · 10¹⁶) | 13,36 (9,6 · 10¹⁵) | 14,12 (protón ✗) |
| Q + sG (octete escalar) | 7,83 (4,6 · 10¹⁶) | 9,23 (2,3 · 10¹⁶) | 10,97 (9,6 · 10¹⁵) | 12,74 (protón ✗) |

**M_string** (k = 2, SU(5)₂ corriendo entre M_X y M_string; el rango va de sin pares
intermedios a los 20 + 3 pares): **4,0–4,9 · 10¹⁷ GeV** en todos los puntos.

**A un lazo**, con m_Q = 1,5 TeV, los compañeros salen 1–2 décadas más pesados: D a 10⁸·⁶, 2D a 10¹²·³,
G a 10¹³,¹ y sG a 10⁹,⁸. Es la incertidumbre dos lazos ↔ un lazo en la masa del compañero.

**Ventana con rejilla**, dos lazos y compañero libre (`window_two_loop`):

* dev ≤ 1 % hasta m_Q ≈ 10⁵·⁵–10⁶ GeV;
* dev ≤ 3 % hasta 10⁷–10⁸;
* a partir de 10⁸ el protón obliga a M_X demasiado alto para unificar.

## 5. Incertidumbres teóricas (R873)

1. **Dos lazos frente a uno.** Desplaza la diferencia α₃⁻¹ − α₂⁻¹ en la escala de unificación
   en 0,9–1,2 unidades. Equivale a ~8 % en α_s, o a 1–2 décadas en la masa del compañero.
   Los tres lazos serían ~10 veces menores (*argumento físico*).
2. **Umbrales en la escala de unificación** (*argumento físico*). Los estados pesados de
   SU(5)_a × SU(5)_b → Modelo Estándar contribuyen δ_i = b_i/(2π) · ln(M/M_X). Son estos:
   * los vectores octete, triplete y X′, con su Goldstone, −(7/2) T;
   * los escalares octete y triplete del 24.

   Con masas en [M_X/3, 3M_X], variando por separado, |δ(α₃⁻¹ − α₂⁻¹)| ≤ 4,0 y
   |δ(α₂⁻¹ − α₁⁻¹)| ≤ 2,6 (`gut_threshold_band`). Las 2,9–3,8 unidades que le faltan al Q solo
   entre 1 y 10 TeV caben en ese margen, pero en su borde: todos los estados pesados tendrían
   que empujar en el mismo sentido. El δ₂₁ mueve además M_X en un factor ~10, y con él el corte
   del protón en m_Q.
3. **Umbrales de cuerda** (*idea por comprobar*). Δ_a/4π con Δ_a = b′_a · O(ln |η(T)|⁴ Im T)
   de los sectores N = 2 de Z6-II. Para módulos O(1) son ~b′/4π ~ 0,1–1. Crecen con Im T, así
   que pueden aportar las unidades que faltan. Para P47 no están calculados.
4. **Los errores experimentales** son mucho menores que todo esto:
   * α_s = 0,1180 ± 0,0009, un 0,8 %;
   * sin²θ_W = 0,23121 ± 0,00004, un 0,02 %.

   «Dentro de los errores» solo tiene sentido después de fijar un parámetro continuo, y eso se
   consigue siempre (§4).

## 6. Veredicto (R875)

**¿Es viable?** Sí (*comprobado por código* a dos lazos, con las masas como parámetros). P47 sin
supersimetría espacio-temporal unifica exactamente si se cumplen tres cosas:

* un Q = (3, 2, 1/6) + c.c., uno de los 3 pares 10 + 1̄0, queda entre el límite del LHC
  (≈ 1,5 TeV) y ≈ 1 PeV;
* un segundo fragmento del propio modelo (D, 2D, octete G o sG) queda a una masa intermedia
  fijada por m_Q;
* o, sin segundo fragmento, los umbrales de la escala de unificación aportan +2 a +4 unidades
  en α₃⁻¹ − α₂⁻¹.

En todos los casos M_X ≈ 5 · 10¹⁵ – 5 · 10¹⁶ GeV, α_X⁻¹ ≈ 36–38 y M_string ≈ 4–5 · 10¹⁷ GeV.

**¿Predice una masa?** No. La unificación no fija m_Q. Solo da una cota superior por el protón:
**m_Q ≲ 10⁶ GeV con Q solo y ≲ 10⁵·⁵ con un D ligero**. Y la cota superior se mueve un factor
~10 con los umbrales. Una frase honesta para el propietario: *P47 sin supercompañeros necesita
un doblete de quarks vectorial por debajo de ~1000 TeV, y es compatible con que esté a
1,5–2 TeV, al alcance del LHC.*

**¿Es comprobable?**

* **El HL-LHC** puede descubrir T o B hasta ≈ 1,4 TeV (5σ) o excluir hasta ≈ 1,75 TeV
  (CMS Phase-2, arXiv:2405.17605). Eso es el extremo bajo de una ventana de casi tres décadas.
* **Un colisionador de ~100 TeV** llegaría más lejos (*idea por comprobar*: no he leído su alcance
  para el doblete).
* **Asimetría:** encontrar el Q sería un éxito notable del modelo; no encontrarlo no lo descarta.

**Lo que el vacío dice** (R842, R845; *argumento físico*). Los pares 10 + 1̄0 ganan masa como
pronto a orden cuártico, m ~ v₃v₂/M_s ~ 10¹³–10¹⁵ GeV. Un Q a escala TeV, o incluso a 10⁵ GeV,
exige cancelar ese término. Es un ajuste fino que la unificación no explica.

## 7. Siguiente paso

1. **Mezcla y vida media de Q en P47.** Calcular con las reglas de selección (gauge, Z6,
   momento H, grupo espacial) si están permitidos Q H u^c, Q H̄ d^c y los términos de masa mixta
   Q q de las familias. Eso decide si Q se desintegra a la tercera familia (límites de §1) o es
   estable a escala de colisionador (otros límites y un problema cosmológico).
2. **Masa de Q protegida.** Buscar una simetría (R o discreta) que deje el par 10 + 1̄0 sin masa
   hasta un orden alto. Si existe, m_Q ~ ε^n M_s y la ventana tendría una explicación.
3. **Umbrales de cuerda de P47** (sectores N = 2 de Z6-II): comprobar si dan las +2 a +4 unidades
   que harían innecesario el segundo fragmento.
