# Frente A-16 · La lectura de trinificación de N(E₈³)(a), comprobada y cerrada

Registros R1550–R1557 (issue #605). Autor `opus-5.5-high`, 18 de diciembre de 2026. Código:
[`src/strings4d/front_a16.py`](../src/strings4d/front_a16.py); pruebas:
[`tests/test_front_a16.py`](../tests/test_front_a16.py) (las rápidas tardan un minuto con una CPU;
`STRINGS4D_SLOW=1` repite todo en seis levantamientos quirales más y recorre los 15552
levantamientos, cerca de una hora). Sin Lean. Continúa [front-a-14.md](front-a-14.md) (R1534) y usa
el no-go B de [front-b-32.md](front-b-32.md). No toca N(A₅⁴D₄), la construcción ℤ₆ × ℤ₂ de
Leech, las familias en multipletes de GUT ni Z6-I frente a Z6-II.

## Resumen en siete frases

1. **El motor modular exacto confirma el espectro, sector a sector.** N(E₈³)(a) es un modelo
   quiral sin taquiones, con N = 1 supersimetría, y sus sectores ⅓ (θ² y θ⁴) no tienen **ningún**
   estado sin masa. *(Código: R1550.)*
2. **Todas las anomalías cancelan**, salvo un U(1) anómalo que cancela con el mecanismo de
   Green–Schwarz, con las razones universales que exige la teoría. *(Código: R1551.)*
3. **Las tres familias son tripletes de dos grupos gauge de familia.** Los Q son un triplete de un
   SU(3)_F (sector sin torcer) y u^c, d^c, L, e^c son tripletes de otro, SU(3)′ (sector ⅙). El «3»
   es la dimensión de esos tripletes, no los 3 puntos fijos. *(Código: R1552; lectura: R1557.)*
4. **Corrección de R1534.** Con k_Y = 11/3 y 35/3 hay 16 estados netos sin color con carga
   eléctrica ±½ (todos dobletes de los SU(2) ocultos). Solo las tres hipercargas con k_Y = 17/3
   dan las cargas del Modelo Estándar en todo el espectro. Además los dobletes de leptones vienen
   del sector ⅙, no del sector sin torcer. *(Código: R1552.)*
5. **No-go: SU(3)_L no se puede romper a SU(2) × U(1) con vevs D-planos.** Todo lo que no tiene color
   y siente SU(3)_L es triplete, nunca antitriplete, y con solo tripletes la condición D obliga a
   romper SU(3)_L entero. *(Demostración en papel + código: R1553.)*
6. **Tampoco con una línea de Wilson discreta**: los 15552 levantamientos dan solo dos grupos gauge,
   y ninguno rompe los SU(3) del bloque 3A₂. *(Código: R1554.)*
7. **Y k_Y ≥ 11/3 no cuadra con los acoplamientos medidos** a un lazo: harían falta k_Y ≤ 1,5.
   *(Código: R1555.)* Conclusión: E₈³(a) es un callejón sin salida en su forma actual. Aprendemos de
   dónde puede venir el 3 (un SU(3) gauge de familia) y que esa vía no usa ½ + ⅓ + ⅙ = 1.

| Registro | Contenido | Confianza |
|---|---|---|
| R1550 | Motor exacto = contador del marco de desplazamiento en cada sector; N = 1, sin taquiones, sectores ⅓ vacíos; espectro completo bajo SU(3)³ × SU(6) × SU(3)′ × SU(2)³ × U(1)⁶ | comprobado con código (7 levantamientos) |
| R1551 | Anomalías: todas cancelan salvo un U(1)_A con Green–Schwarz universal (razón 3/2); Y ⟂ U(1)_A | comprobado con código |
| R1552 | Y solo toca SU(3)_L; Q triplete de SU(3)_F, el resto tripletes de SU(3)′; cargas ±½ con k_Y = 11/3 y 35/3; solo 17/3 limpio | comprobado con código; corrige R1534 |
| R1553 | No hay ruptura D-plana SU(3)_L → SU(2) × U(1) | demostración en papel + código |
| R1554 | Ningún levantamiento (línea de Wilson discreta) rompe los SU(3) del bloque 3A₂; ningún SU(2) de verdad ve quarks | comprobado con código (todos los levantamientos) |
| R1555 | k_Y ≤ 1,29 (sin supercompañeros) o ≤ 1,50 (con ellos) con los estados del propio modelo: 11/3 no cabe | comprobado con código (un lazo) |
| R1556 | Las 3 copias del sector ⅙ no están relacionadas por una traslación de la red | comprobado con código |
| R1557 | Cuadro grande: qué está firme y qué no en E₈³(a) | argumento físico |

## 1. Lo básico

* **El modelo.** Una cuerda heterótica en 4 dimensiones. A la izquierda, la red de Niemeier
  N(E₈³) (tres copias de la red E₈) menos el plano F que se lleva el espacio-tiempo: quedan 22
  dimensiones, la red L. A la derecha, 6 dimensiones internas con un giro Z6-II, que gira tres
  planos con ángulos ⅙, ⅓ y −½ de vuelta (⅙ + ⅓ − ½ = 0, por eso queda una supersimetría).
* **El elemento E₈³(a).** El giro izquierdo θ, de orden 6, actúa en el primer E₈ como tres giros de
  120° (bloque «3A₂»), en el segundo como A₂ + D₄ y en el tercero como D₄. En el marco de
  desplazamiento (front-a-9) el giro es una fase exp(2πi V·p) con V = V_K + μ, y μ = a·K′/6 se
  elige entre 15552 «levantamientos» a.
* **Los sectores.** θᵏ (k = 0, …, 5): cuerdas que se cierran tras girar k veces. «Sector ⅙» es
  θ (y su conjugado θ⁵); «sector ⅓» es θ² y θ⁴; «sector ½» es θ³.
* **Índice quiral neto.** Para cada carga x contamos fermiones de helicidad +½ con carga x menos los
  de carga −x. Lo que sobrevive no puede tener masa sin romper simetrías: es la materia «quiral».
* **Hipercarga Y.** Una combinación Y = y·p de las cargas. Se mide por k_Y = 2|y|²; en SU(5) vale
  5/3. Con k_Y mayor, el acoplamiento de Y en la escala de la cuerda es más pequeño.

## 2. R1550: el espectro exacto

`exact_model` construye el mismo orbifold en el motor exacto de front-a-3 (función de partición
con los seis sectores, cierre bajo T y S < 10⁻⁶, proyección). Resultado, levantamiento
a = (4, 1, 2, 4, 5, 2):

* **N = 1** (un gaugino por bosón de Cartan), **0 taquiones**.
* **Sectores ⅓ vacíos**: θ² y θ⁴ no tienen ni un estado sin masa.
* **Grupo gauge**: SU(3)_C × SU(3)_L × SU(3)_F (bloque 3A₂) × SU(6) × SU(3)′ (bloque A₂ + D₄) ×
  SU(2)³ (bloque D₄) × U(1)⁶. 60 raíces + 22 Cartan = 82 vectores, como cuenta el motor exacto.
* **El índice neto por sector coincide exactamente** con el contador del marco de desplazamiento
  (138, 81, 0, 61 estados).

El contenido neto, multiplete a multiplete (`decompose`; los nombres de SU(3)_L y SU(3)_F son
convención):

| sector | multipletes netos |
|---|---|
| sin torcer | **(3, 3̄, 3)** (27 estados), (15, 3̄′), 20, (6̄, 3̄′), dobletes de SU(2)³, singletes |
| ⅙ | **3 copias de (3̄,1,1;3′) + (1,3,1;3′) + (1,1,3̄;3′)** = 3 × 27 = 81 estados |
| ½ | 20, (6̄, 3̄′), dobletes de SU(2)³, singletes (sin color ni SU(3)_L) |
| ⅓ | nada |

Lo mismo (multipletes idénticos, misma estructura) en seis levantamientos quirales más (prueba
lenta).

## 3. R1551: anomalías

* Las anomalías cúbicas de los ocho factores no abelianos son cero.
* Hay **un** U(1) anómalo, U(1)_A. Las razones de Green–Schwarz coinciden todas:
  Tr Q_A/24 = Tr Q_A³/(3k_A) = Tr(Q_A T²) para cada factor = Tr(Q_A Q_B²)/2 para los otros cinco
  U(1) = **3/2** (con el índice del fundamental ½ y k_A = 2|u_A|²), y no hay términos Q_A² Q_B.
  Es exactamente lo que pide el mecanismo de Green–Schwarz en 4D.
* **Las 9 hipercargas de R1534 son ortogonales a U(1)_A**: Y no es anómala.

## 4. R1552: quién es quién, y una corrección

Con color = SU(3)_C y el SU(2) débil dentro de SU(3)_L:

* **Y solo toca SU(3)_L.** Su proyección en el plano de SU(3)_L tiene |P_L y|² = 1/6: es el U(1)
  que conmuta con SU(2) dentro de SU(3)_L (el «T₈»). Con los demás factores no abelianos Y conmuta.
  Para tener el Modelo Estándar hay que romper **solo** SU(3)_L → SU(2) × U(1).
* **Las familias son tripletes gauge.** Bajo el grupo que deja Y (k_Y = 11/3):
  * Q = (3, 2; 3_F), Y = 1/6, y D = (3, 1; 3_F), Y = −1/3: el (3, 3̄, 3) del sector sin torcer.
  * u^c = (3̄, 1; 3′), Y = −2/3: una de las tres copias del sector ⅙.
  * d^c y D^c = 2 × (3̄, 1; 3′), Y = 1/3: las otras dos copias. **Y reparte las 3 copias en 1 + 2.**
  * L = (1, 2; 3′), e^c = (1, 1; 3′) y un par de dobletes vectorial, del sector ⅙.
  * 27 singletes (1, 1, 3̄_F; 3′) con Y = 0 (tipo «neutrinos derechos»).
* **Corrección 1.** R1534 decía que los 9 dobletes sin color venían del sector sin torcer. Vienen
  del **sector ⅙** (los (1, 3, 1; 3′)).
* **Corrección 2 (importante).** R1534 decía «sin exóticos fraccionarios» porque todas las Y eran
  múltiplos de 1/6. Pero un estado sin color y sin SU(2)_L con Y = ½ tiene carga eléctrica
  Q = T₃ + Y = ½. Recuento (`fractional_colourless`):

  | k_Y | estados sin color con Q no entera (netos / todos) | ¿respeta Q + t/3 ∈ ℤ? |
  |---|---|---|
  | 11/3 (3 hipercargas) | 16 / 32 | no |
  | **17/3** (3 hipercargas) | **0 / 0** | **sí** |
  | 35/3 (3 hipercargas) | 16 / 32 | no |

  Todos los de carga ±½ son dobletes de los SU(2) ocultos (bloque D₄). Si esos SU(2) confinan,
  los estados ligados de dos dobletes tienen carga entera; no está calculado. Solo k_Y = 17/3 da
  el retículo de cargas del Modelo Estándar en todo el espectro (Q + t/3 entero, con t la
  trialidad de color contada desde los quarks).

## 5. R1553: no se puede romper SU(3)_L con vevs D-planos

**La pregunta.** Para pasar de SU(3)_L a SU(2)_L × U(1) hace falta que algún campo escalar tome un
valor de vacío (vev) en una dirección sin color, singlete de SU(2)_L y con Y = 0. El modelo tiene
N = 1 supersimetría, así que el potencial contiene los términos D, D^a = Σ φ† T^a φ, y en el vacío
supersimétrico tienen que anularse.

**El lema.** Supongamos que todo campo sin color que siente SU(3)_L es un triplete (ningún
antitriplete). Sea M = Σ_i φ_i φ_i†, una matriz 3 × 3 (sumando sobre todos los campos y sus demás
índices). Entonces:

1. D^a = Tr(T^a M) = 0 para los 8 generadores T^a quiere decir que la parte sin traza de M es 0:
   **M = c · 1**.
2. Si un SU(2) dentro de SU(3)_L queda sin romper, cada vev apunta en la única dirección e que ese
   SU(2) deja fija (la «tercera componente» del triplete). Entonces M = (Σ|v_i|²) e e†, de rango 1.
3. Una matriz de rango ≤ 1 igual a c · 1 en 3 dimensiones solo puede ser 0: **todos los vevs son
   cero**. ∎

(Tres tripletes con vevs ortogonales sí son D-planos, M = v² · 1, pero rompen SU(3)_L entero,
también el SU(2) débil.)

**El dato del espectro** (`colourless_reps`, los 382 supercampos quirales de todos los sectores,
no solo los netos): los únicos multipletes sin color con SU(3)_L son los 3 (1, 3, 1; 3′) del sector
⅙. **No hay ningún antitriplete.** Con el SU(2) dentro de SU(3)_F pasa lo mismo al revés: solo
antitripletes. El U(1) anómalo no ayuda, porque su dirección u_A no tiene componente en SU(3)_L.

**Comprobación independiente** (`dflat_su3_breaking_lp`): un programa lineal con todos los pesos
sin color, singletes de SU(2)_L y con Y = 0 (265 o 247 según la hipercarga), más el término de
Fayet–Iliopoulos de U(1)_A con cualquier signo, no encuentra ninguna combinación D-plana que toque
SU(3)_L, para ninguna de las 9 hipercargas.

**Y un módulo continuo tampoco.** Con Z6-II a la derecha no queda ninguna dirección derecha fija,
así que el sector sin torcer no tiene módulos neutros: todo modulo continuo es un vev de un campo
cargado y cae en el mismo no-go.

*Lo que no cubre:* si la supersimetría se rompe a una escala M_S, los términos D dejan de ser
exactos y SU(3)_L podría romperse a una escala ligada a M_S. No está calculado.

## 6. R1554: tampoco con una línea de Wilson discreta

En el marco de desplazamiento las líneas de Wilson discretas compatibles con el giro son
justamente los levantamientos μ = a·K′/6. Los recorremos todos (`lift_groups`, 10 s):

| grupo gauge | levantamientos |
|---|---|
| SU(3)⁴ × SU(6) × SU(2)³ × U(1)⁶ | 13824 |
| SU(3)⁵ × SU(7) × U(1)⁶ | 1728 |

Ningún levantamiento rompe los SU(3) del bloque 3A₂. Y con un SU(2) que ya es un factor (los A₁
del bloque D₄), **ningún** levantamiento da dobletes de quarks (todos, prueba lenta). Una ℤ₆ × ℤ_n
con un segundo generador sería otro modelo; no está explorado aquí.

## 7. R1555: k_Y frente a los acoplamientos medidos

Método de core-64 (`ky_interval`): a un lazo, con umbrales |δ| ≤ 1 en unidades de α⁻¹ y
α_cuerda ≤ 1/4, ¿qué k_Y permiten α_em, sin²θ_W y α_s medidos?

| contenido por debajo de la escala de la cuerda | k_Y permitido |
|---|---|
| Modelo Estándar | 1,21 – 1,28 |
| MSSM | 1,36 – 1,43 |
| SM + los pares vectoriales del propio modelo (3 D, 3 L, 3 E) | ≤ 1,29 |
| MSSM + esos pares | ≤ 1,50 |
| SM + Q, U, D, L, E vectoriales arbitrarios (≤ 3 de cada) | ≤ 3,08 |
| MSSM + lo mismo | ≤ 7,28 |

Con el contenido del propio modelo, **k_Y = 11/3 no cabe** (ni 17/3 ni 35/3). Solo con materia
vectorial ajena al modelo y supercompañeros se llegaría a 11/3 o 17/3. Los dobletes ocultos con
Y = ±½ empeorarían la cuenta, porque añaden carga Y sin color ni SU(2).

## 8. R1556: las tres copias del sector ⅙

Los 81 estados del sector ⅙ forman 9 grupos de 9 con cargas U(1) distintas: 3 copias de
(3̄,1,1;3′) + (1,3,1;3′) + (1,1,3̄;3′). Las tres copias de un mismo peso no abeliano difieren en
vectores de norma 5/3, que están en L* pero no en L (ni tres veces ellos), y **no forman una
progresión ℤ₃ módulo L**. Así que no están relacionadas por una traslación de la red, que es lo que
haría una simetría ℤ₃ de familias. ¿Son los 3 puntos fijos (D₁ = 3) vistos en este marco? Para
decirlo habría que construir la acción de Heisenberg en el marco de desplazamiento; no está hecho.
En cualquier caso Y las separa (1 u^c + 2 d^c/D^c), así que no actúan como familias.

## 9. R1557: el cuadro grande

**¿De dónde sale el 3?** No de los puntos fijos. Sale de la dimensión de dos grupos gauge de
familia: SU(3)_F para los Q (el (3, 3̄, 3) son raíces de E₈ del sector sin torcer, como las
familias sin torcer de los orbifolds Z₃ estándar) y SU(3)′ para u^c, d^c, L, e^c (sector ⅙). Una
simetría SU(3) de familia gauge es una idea conocida en fenomenología (King y Ross,
arXiv:hep-ph/0108112); aquí sale sola, pero partida en dos.

**¿Cómo esquiva el no-go B de front-b-32?** El no-go B supone que todas las familias quirales salen
del sector ⅙ (las de los puntos fijos). Aquí los Q salen del sector sin torcer y los antiquarks del
⅙: la hipótesis falla, y el no-go no aplica. Es la casilla «las familias no son los puntos fijos»
de la tabla de front-b-32 §7, y confirma lo que allí se temía: se pierde la explicación del 3 por
los puntos fijos.

**Estado de cada eslabón:**

| eslabón | estado en E₈³(a) |
|---|---|
| D = 4 | firme (regla de los divisores, R001; aquí 4D por construcción) |
| quiralidad | firme: modelo quiral con N = 1 (R1550) |
| el 3 | firme como número neto, pero viene de SU(3)_F y SU(3)′ gauge, no de D₁ = 3 (R1552, R1557) |
| ½ + ⅓ + ⅙ = 1 | no se usa: los sectores ⅓ están vacíos, así que el Yukawa θ·θ²·θ³ de R1727 no existe aquí |
| contenido del Modelo Estándar | solo como índice neto; SU(3)_L no se rompe de forma D-plana (R1553) ni con líneas de Wilson (R1554) |
| k_Y | 11/3, 17/3 o 35/3; solo 17/3 tiene cargas limpias; ninguno encaja con los acoplamientos medidos (R1555) |

**Veredicto (argumento físico):** callejón sin salida en su forma actual. Es el primer modelo de la
línea limpia con el contenido quiral neto de tres familias, pero el grupo gauge que hay que romper
no se rompe, y la normalización de Y está muy lejos.

## 10. Callejones y avisos tempranos

* **«Romper SU(3)_L con un vev de un triplete leptónico»:** imposible de forma D-plana (R1553).
* **«Una línea de Wilson discreta»:** los levantamientos no cambian el grupo del bloque 3A₂ (R1554).
* **«Un módulo continuo de la bola»:** no hay módulos neutros sin torcer; los cargados caen en R1553.
* **«Sin exóticos fraccionarios» (R1534):** falso para k_Y = 11/3 y 35/3 (R1552).
* **«SU(2) de verdad del bloque D₄»:** ningún levantamiento da dobletes de quarks (R1554).

## 11. Siguiente paso concreto

1. **El grupo que hay que romper tiene que tener antitripletes sin color.** Buscar, entre los
   elementos con el 3 exacto (D₄⁶, D₈³, A₇²D₅², D₁₀E₇², E₈³(b)), lecturas con el SU(2) dentro de un
   SU(3) que tenga tripletes **y** antitripletes sin color en el espectro completo (`colourless_reps`
   ya lo dice en un minuto por modelo).
2. **Si se rompe la supersimetría** (la decisión del propietario lo permite), estimar a qué escala
   podría romperse SU(3)_L con los términos D ya no exactos; probablemente cerca de M_S, como un
   modelo 3-3-1 de baja energía.

## Referencias

* M. A. Luty, W. Taylor, *Varieties of vacua in classical supersymmetric gauge theories*,
  arXiv:hep-th/9506098 (direcciones D-planas e invariantes holomorfos).
* S. F. King, G. G. Ross, *Fermion masses and mixing angles from SU(3) family symmetry*,
  arXiv:hep-ph/0108112.
* K. S. Babu, X.-G. He, S. Pakvasa, *Neutrino masses and proton decay modes in SU(3) × SU(3) × SU(3)
  trinification*, Phys. Rev. D 33 (1986) 763 (trinificación; de memoria, sin arXiv).
* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551.
* V. S. Kaplunovsky, *One-loop threshold effects in string unification*, arXiv:hep-th/9205070
  (la escala de la cuerda usada en core-64).
