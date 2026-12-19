# R375–R379 · 6A × Z6-I en sus puntos D4: forma «red + desplazamiento», pesos torcidos y quiralidad

Registros R375–R379. Autor `opus-5.5-high`, 16 de diciembre de 2026. Continúa
[core-16.md](core-16.md) (R345–R348). Solo usamos los primos 2 y 3. Código:
[`src/strings4d/core_seventeen.py`](../src/strings4d/core_seventeen.py), que reutiliza
[`core_sixteen.py`](../src/strings4d/core_sixteen.py) y
[`core_twelve.py`](../src/strings4d/core_twelve.py); pruebas:
[`tests/test_core_seventeen.py`](../tests/test_core_seventeen.py) (2 rápidas, unos 2 min; 4 lentas
con `STRINGS4D_SLOW=1`, unos 16 min). Issues #457–#461.

## Respuesta corta

**En el punto B, 6A × Z6-I es quiral.** Es la primera vez que vemos quiralidad completa (todos los
sectores, todo el grupo gauge) en esta familia de modelos. En el punto A, en cambio, la única
quiralidad está en un U(1) anómalo.

1. **El método funciona** (R375). Escribimos el giro en los puntos A y B como
   «isometría de red Φ + desplazamiento b», en un marco donde el Cartan del grupo gauge g0 es
   exactamente el subespacio fijo de Φ. Así, el peso de cada estado torcido es la proyección de su
   momento. Tres comprobaciones independientes pasan: la traza Z(0, 1), que no depende del marco;
   el conteo directo del sector θ, que coincide con la palabra modular Z(1, 0); y la proyección
   del espectro torcido sobre las cargas U(1)⁶, que coincide estado a estado con el cálculo del
   marco antiguo (274 fermiones).
2. **Punto A** (R376), g0 = sp(6)² ⊕ u(1)², 350 quirales. El espectro completo no es
   autoconjugado, pero solo por un U(1) anómalo. Sus anomalías (cúbica, mixtas y gravitatoria) se
   cancelan exactamente por Green–Schwarz, con el coeficiente universal κ = 1/4. Si quitamos ese
   U(1) (Green–Schwarz le da masa), lo que queda es **vectorial**.
3. **Punto B** (R377), g0 = sp(4) ⊕ su(4) ⊕ sp(6) ⊕ su(2) ⊕ u(1)³, 374 quirales. **Quiral**: no es
   autoconjugado ni quitando el U(1) anómalo ni mirando solo la parte no abeliana. El contenido
   quiral neto es **dos copias** de

   > (1, 10̄, 1, 1) + (4, 4, 1, 1) + (1, 4, 1, 2) + 2 · (1, 4, 1, 1)

   bajo sp(4) × su(4) × sp(6) × su(2) (qué fundamental de su(4) llamamos 4 es una convención). La
   anomalía cúbica de su(4) se cancela (−8 + 4 + 2 + 2 = 0)
   y el U(1) anómalo vuelve a cumplir Green–Schwarz con κ = 1/4.
4. **Censo** (R378). Los 5616 planos D4 de core-16 dan exactamente **dos** sistemas de raíces de
   Γ_L: 3888 son del tipo A y 1728 del tipo B. No hay más clases.
5. **Los «3 tripletes» de θ²** (R379). No son tres familias quirales. En el punto genérico, θ²
   tiene 3 copias idénticas de 3 + 3̄ de SU(3)₂ (mismas cargas U(1)⁴). Son tres copias
   vectoriales.

| Registro | Contenido | Confianza |
|---|---|---|
| R375 (#458) | Forma red + desplazamiento de σ en los puntos A y B: Φ entera de orden 6 (red fija I₁ de rango 8 / 12, det 1296 / 2304), b de orden 6; comprobaciones Z(0, 1), Z(1, 0) y proyección U(1)⁶ (274 fermiones) | comprobado por código |
| R376 (#459) | Punto A: 76 + 32 + 122 + 120 = 350 quirales; no autoconjugado solo por un U(1) anómalo central (Tr Q_A = 64, Tr Q_A³ = 32, h_A² = 2); Green–Schwarz con κ = 1/4; vectorial sin ese U(1) | comprobado por código |
| R377 (#457) | Punto B: 100 + 32 + 122 + 120 = 374 quirales; quiral también bajo la parte semisimple; contenido neto 2·[(1,10̄,1,1) + (4,4,1,1) + (1,4,1,2) + 2(1,4,1,1)]; anomalía de su(4) nula; U(1) anómalo (Tr Q_A = 544, Tr Q_A³ = 18496, h_A² = 136) con Green–Schwarz κ = 1/4; la conjugación de carga es interior en su(4) | comprobado por código |
| R378 (#461) | Censo: 5616 planos D4(−1) (mayorante ≤ 16) → solo dos sistemas de raíces de Γ_L (A: 3888; B: 1728) | comprobado por código |
| R379 (#460) | Genérico: θ² da 3 · (3 + 3̄) idénticos (N0 = 6 = D₂ · 2, sobreviven 3); tres copias vectoriales, no tres familias quirales | comprobado por código |

## 1. Lo básico: por qué hacía falta otro marco

**El problema.** En los puntos A y B, la red izquierda Γ_L tiene raíces (vectores de norma 2) y la
simetría gauge crece. El álgebra gauge en 4D, g0, es la parte de las corrientes izquierdas que el
giro σ deja fija. Su rango es 8 (A) o 12 (B). Pero el método de core-12/core-16 solo ve las
cargas bajo el bloque B1, que es el subespacio de Γ_L que g deja fijo y tiene rango 6. El Cartan
de g0 contiene combinaciones de vectores de raíz (e^α + σe^α + …) que no son momentos de la red.
Por eso no sabíamos los pesos de los estados torcidos bajo g0 completo.

**La idea.** Cualquier automorfismo de orden finito de un álgebra de Lie se puede conjugar
(con un automorfismo interior) a uno que conserva un Cartan. Sobre ese Cartan actúa como una
isometría de red Φ, y sobre los vectores de raíz como Φ por una fase e(b·p) (Kac,
*Infinite dimensional Lie algebras*, cap. 8; para VOA de red, Bakalov–Kac, arXiv:math/0402315).
Conjugar por un elemento h del grupo generado por los modos cero de las corrientes izquierdas es
una simetría de toda la teoría de Narain. Así que σ y σ′ = h⁻¹σh dan el **mismo** orbifold.

**Los pasos** (todo en `core_seventeen.py`):

1. h0 = un Cartan de g0 que contiene a B1. H′ = el centralizador de h0 en g_L. Es un Cartan de
   g_L (rango 22) y σ lo conserva.
2. ι: H′ → H_L (el Cartan de la red) empareja las raíces de H′ con las raíces de la red,
   respetando las cargas B1 y el ideal simple de g_L. Es la identidad en B1 y en el centro.
3. Φ = ι σ ι⁻¹ a la izquierda y g a la derecha. **Sale entera** y es una isometría de orden 6 de
   Γ, y permuta las raíces igual que σ.
4. El desplazamiento b se lee de los autovalores de σ^m sobre los espacios de raíz (m es la
   longitud de la órbita), que no dependen del marco: e(m b·α) = λ / (signo del levantamiento
   estándar).

**Las ambigüedades y cómo se resuelven.**

* *Automorfismos de diagrama.* ι está fijado salvo el Weyl (inocuo) y los automorfismos de
  diagrama de los factores A_n (n ≥ 2) y E6. Hay 4 elecciones que dan Φ entera, tanto en A como en
  B. Como Φ conserva cada factor, las 4 dan la misma Φ; solo cambia el signo de b en esos
  factores.
* *Una dirección del centro.* Las raíces no ven la componente de b a lo largo del centro de g_L
  que Φ deja fija. Quedan 6 valores (un ℤ/6).
* Las dos se resuelven con la **traza Z(0, 1) = Tr σ q^{L₀}** del sector sin torcer, separada por
  cargas B1 y del centro de g_L (que son invariantes, porque h es interior y conmuta con ellas).
  Comparamos hasta q³: en cada elección de diagrama sobrevive exactamente uno de los 6 valores.
  Hace falta llegar a q³, porque los vectores que ven esa dirección tienen norma ≥ 6.
  Los 4 candidatos que quedan dan **los mismos números** (cuentas, autoconjugación, anomalías,
  contenido quiral). Difieren solo en una reetiqueta de los pesos.

**Los sectores torcidos en el marco nuevo.** Un estado del sector θ^k tiene momento
P ∈ I_k* + w_k. Aquí I_k = Γ ∩ ker(Φ^k − 1), y e(w_k·a) = χ_k(a) · e(b·(a + Φa + … + Φ^{k−1}a)),
donde χ_k es el carácter de la potencia del levantamiento estándar. El estado tiene **peso h0 igual
a π(P)**, la proyección sobre el espacio fijo de Φ. Para saber cuántos estados sobreviven a la
proyección:

* si P no es fijo por Φ, sobreviven N0/(longitud de la órbita) (exacto, como en core-12);
* si P es fijo, usamos (1/6) Σ_l Z(k, l), con Z(k, l) obtenida de Z(0, l) por palabras en S y T.
  La parte de red se transforma con la representación de Weil de M*/M, donde M ⊂ I₁ es la subred
  en la que b es entero. Tiene 11664 elementos en A y 20736 en B, y S se aplica con una FFT.

Las degeneraciones NSV salen D = (1, 3, 2, 3, 1), las mismas del marco antiguo.

Confianza: **comprobado por código** (`test_r375_r376_point_a`, `test_r375_r377_point_b_is_chiral`).
Φ es exacta. La construcción de H′ y de ι es numérica sobre un álgebra exacta (tolerancia 10⁻⁶),
y todo lo que sale de ella se comprueba exacto: Φ entera, fases de orden 6.

## 2. R375: las comprobaciones

| comprobación | A | B |
|---|---|---|
| Φ entera, isometría, orden 6; permuta las raíces como σ | sí | sí |
| I₁ = Γ^Φ (rango, det) | 8, 1296 | 12, 2304 |
| autovalores de Φ en H_L (22) | 8 × 1, 2 pares ζ₆, 3 pares ω, 4 × (−1) | 12 × 1, un par ω, 8 × (−1) |
| tamaño de M*/M (representación de Weil) | 11664 | 20736 |
| Z(0, 1) igual al marco antiguo hasta q³ (cargas B1 + centro) | 1 de 6 por diagrama | 1 de 6 por diagrama |
| θ: conteo directo = Z(1, 0) por palabra modular; θ⁵ igual | sí | sí |
| relaciones T: Z(k, l) = Z(k, l + k); cocientes enteros | sí | sí |
| espectro torcido proyectado a U(1)⁶ = marco antiguo (estado a estado) | 274 = 274 | 274 = 274 |

La última comprobación es la más fuerte: en el marco antiguo, el espectro torcido en los puntos
(trazas genéricas + momentos nuevos de θ³) se conoce de core-16. En el marco nuevo sale de un
cálculo independiente (otra red fija, otro desplazamiento y otras palabras), y su proyección
coincide carga a carga.

## 3. R376: el punto A

g0 = sp(6) ⊕ sp(6) ⊕ u(1)². Fermiones izquierdos de los multipletes quirales, sector a sector
(dimensiones bajo sp(6) × sp(6); 14 incluye los dos «14» distintos de sp(6)):

| sector | contenido | n.º |
|---|---|---|
| sin torcer | (21,1) + 2·(14,1) + 2·(1,6) + (1,14) + (1,1) | 76 |
| θ (con θ⁵) | 2·(6,1) + (14,1) + (1,6) | 32 |
| θ² ⊕ θ⁴ | (21,1) + 4·(6,1) + 3·(1,6) + 4·(14,1) + 3·(1,1) | 122 |
| θ³ | 2·(21,1) + 4·(14,1) + (1,14) + (1,6) + 2·(1,1) | 120 |

sp(6) solo tiene representaciones autoconjugadas, así que cualquier quiralidad tiene que venir de
los u(1). Y viene: el espectro completo no es autoconjugado. La traza Tr Q_a no es cero, así que
hay un **U(1) anómalo**. Su generador h_A está en el centro de g0, con Tr Q_A = 64, Tr Q_A³ = 32 y
h_A·h_A = 2.

**Green–Schwarz.** Con un solo axión, todas las anomalías (cúbicas, mixtas U(1)–no abeliano² y
U(1)–gravitatoria) deben factorizar como Tr Q_i Q_j Q_k = (κ/3)(c_i M_jk + c_j M_ik + c_k M_ij).
Aquí c_i = Tr Q_i y M es la métrica de la red (la normalización de nivel uno de las corrientes).
**Factoriza** con κ = 1/4. Es el valor esperado: la relación universal
(1/24) Tr Q_A = (1/(3k_A)) Tr Q_A³, con k_A = 2 h_A², da Tr Q_A³ = (h_A²/4) Tr Q_A (32 = 64·2/4).
Lo comprobamos sobre todo el Cartan de rango 8 a la vez. Que factorice es una comprobación fuerte
de los pesos torcidos.

**Sin el U(1) anómalo.** El mecanismo de Green–Schwarz da masa al U(1) anómalo. Bajo lo que queda,
sp(6)² × u(1), el espectro **es autoconjugado** (vectorial). El punto A no tiene familias netas.

Confianza: **comprobado por código** (`test_r375_r376_point_a`). Que κ = 1/4 sea el valor
universal es **literatura** (relación de Green–Schwarz en 4D; p. ej. Ibáñez, Rabadán y Uranga,
hep-th/9808139, sec. 2; no releído) más nuestra lectura de la normalización (k_A = 2 h_A²).

## 4. R377: el punto B es quiral

g0 = sp(4) ⊕ su(4) ⊕ sp(6) ⊕ su(2) ⊕ u(1)³. Contenido por sector (dimensiones bajo
sp(4) × su(4) × sp(6) × su(2), sin las cargas u(1). Llamamos 4 a la fundamental de su(4) que
aparece en el contenido neto, 4̄ a la otra; 10 = Sym² 4 y 10̄ su conjugada. Es una convención:
conjugar todo su(4) a la vez no cambia nada):

| sector | contenido | n.º |
|---|---|---|
| sin torcer | 3·(4,4,1,1) + (1,10̄,1,1) + (1,1,1,3) + 2·(1,1,6,1) + 2·(1,6,1,1) + (1,1,14,1) + (1,1,1,1) | 100 |
| θ (con θ⁵) | (1,4̄,1,2) + 2·(1,1,1,2) + 2·(1,4̄,1,1) + (1,6,1,1) + (1,1,6,1) | 32 |
| θ² ⊕ θ⁴ | 3·(1,4,1,2) + 2·(5,1,1,2) + (1,10̄,1,1) + (1,1,1,3) + 6·(1,4,1,1) + 4·(1,1,1,2) + 3·(1,1,6,1) + 2·(1,6,1,1) + 3·(1,1,1,1) | 122 |
| θ³ | 2·(1,4̄,1,2) + 2·(4,1,1,2) + 2·(1,1,1,3) + 2·(1,4,1,2) + (4,4̄,1,1) + (1,15,1,1) + (1,1,14,1) + (5,1,1,1) + (1,1,6,1) + (1,6,1,1) + 4·(1,1,1,1) | 120 |

**Quiral bajo todo y bajo partes.** El espectro no es autoconjugado bajo g0, ni bajo g0 sin el
U(1) anómalo, ni bajo la parte semisimple sola. Restando, para cada representación compleja R,
N(R) − N(R̄), el **contenido quiral neto** es

> 2 · [ (1, 10̄, 1, 1) + (4, 4, 1, 1) + (1, 4, 1, 2) + 2 · (1, 4, 1, 1) ]

(con la convención de la tabla). La anomalía cúbica de su(4) se cancela: A(10̄) = −8, y 4 + 2 + 2 = 8 fundamentales.
Por copia: −8 + 4 + 2 + 2 = 0.

**El U(1) anómalo**, también central: Tr Q_A = 544, Tr Q_A³ = 18496, h_A² = 136. Green–Schwarz
factoriza **todas** las anomalías del Cartan de rango 12 con κ = 1/4 (18496 = 544·136/4).

**Por qué la conjugación de carga no lo impide.** C = −1 sobre Γ conmuta con el giro y es una
simetría interna de la teoría (actúa en los planos derechos como un giro de π, sin cambiar la
helicidad). Si actuara sobre g0 como «conjugación compleja» (tipo Chevalley en cada factor y −1 en
el centro), el espectro tendría que ser autoconjugado. Lo calculamos:

* en sp(4), sp(6) y su(2), C fija (dim − rango)/2 dimensiones (4, 9 y 1): es de tipo Chevalley;
* en su(4) fija 7 dimensiones, s(u(2) ⊕ u(2)). Es una involución **interior** (una exterior
  fijaría 6 o 10);
* en el centro u(1)³ actúa como (+1, −1, +1).

Por eso C no obliga a la vectorialidad. En el punto genérico sí lo hacía: allí el Cartan de g0
está dentro de B1, donde C = −1 (R345).

**Para jugar con la idea** (idea por comprobar). Bajo su(4) × su(2), el contenido neto incluye
2·(4, 2), que recuerda a los dobletes izquierdos de Pati–Salam (SU(4)_c × SU(2)_L, con el leptón
como cuarto color), más 10 de su(4) y fundamentales extra. Hay **dos** copias, no tres. No hay
SU(2)_R, y los 10 no tienen papel en Pati–Salam. Lo anotamos como pista, sin más.

**Qué falta para que sea física de verdad.** (a) El U(1) anómalo genera un término de
Fayet–Iliopoulos. Algunos campos cargados deben tomar valores esperados (planitud D), y eso puede
romper parte de g0. No sabemos cuánta quiralidad sobrevive. (b) Lejos del punto B (en el espacio
de módulos), el grupo baja a SU(3)₂ × U(1)⁴ y el espectro es vectorial (R345). La quiralidad es
propia del punto realzado: los módulos cargados que lo deforman (sector sin torcer) emparejan los
estados quirales.

Confianza: **comprobado por código** (`test_r375_r377_point_b_is_chiral`,
`test_r377_charge_conjugation_does_not_force_vector_like`, lentas). Los 4 marcos candidatos dan
los mismos números.

## 5. R378: censo de los puntos D4

Repetimos la enumeración de core-16: vectores u del bloque B6 con u² = −2, u·ug = −1 (g gira 60°)
y mayorante ≤ 16, y pares (u, u′) que generan un retículo negativo de det 4 (es D4(−1), el único
retículo par de rango 4 y det 4). Sale el mismo número, **5616 planos**. Para cada uno calculamos
las raíces de Γ_L = Γ ∩ (D4 ⊕ A2)^⊥ (con LLL entero y enumeración de norma 2, unos 0,4 s por
plano):

| sistema de raíces de Γ_L | planos | punto |
|---|---|---|
| A4³ + E6 | 3888 | A |
| A1³ + E6 + A11 | 1728 | B |

**No hay más clases.** Matiz: el invariante del censo es el sistema de raíces de Γ_L. Que todos los
planos de la misma clase den el mismo g0 y el mismo espectro es lo esperable, pero solo lo hemos
calculado en un representante de cada clase. Tampoco sabemos si los planos con mayorante > 16
dan clases nuevas. Los subgrupos de simetría «por átomos» (potencias de g en un solo átomo de B6)
que se extienden a Γ son solo {1, −1 en D4}, así que no reducen el censo.

Confianza: **comprobado por código** (ejecución completa del censo, unos 25 min en tres procesos;
la prueba lenta `test_r378_d4_census_two_classes` repite 1 de cada 50 planos).

## 6. R379: los tres tripletes de θ²

En el punto genérico, el sector θ² tiene 3 tripletes y 3 antitripletes de SU(3)₂, todos con carga
U(1)⁴ nula. Cada peso de color tiene N0 = 6 estados antes de proyectar (D₂ = 3 puntos fijos × 2) y
sobreviven 3. Así que no son «tres familias quirales»: son **tres copias idénticas de 3 + 3̄**. La
coincidencia «3 tripletes, D₂ = 3» que anotó core-16 se reduce a esto: la degeneración de puntos
fijos replica un par vectorial. En los puntos A y B, el SU(3)₂ genérico queda dentro de g0, y allí
la quiralidad (B) la lleva su(4), no un SU(3) de color.

Confianza: **comprobado por código** (`test_r379_generic_three_triplets_are_vector_like_copies`,
lenta).

## 7. Qué es conocido y qué es nuestro

**Conocido (literatura):** la conjugación de automorfismos de orden finito a la forma
«red + desplazamiento» (Kac, cap. 8; Bakalov y Kac, arXiv:math/0402315; van Ekeren, Möller y
Scheithauer, arXiv:1507.08142, para el levantamiento estándar); la representación de Weil y las
trazas de orbifolds asimétricos (Narain, Sarmadi y Vafa, Nucl. Phys. B288 (1987) 551); el mecanismo
de Green–Schwarz en 4D y su relación universal (Dine, Seiberg y Witten, Nucl. Phys. B289 (1987)
589; Ibáñez, Rabadán y Uranga, hep-th/9808139). No releídos.

**Nuestro** (sin búsqueda en la literatura): el marco nuevo para 6A × Z6-I en los puntos D4,
los espectros con pesos completos, la quiralidad del punto B, el censo de los 5616 planos.

## 8. Lo que no está hecho

* Planitud D y F con el término FI del U(1) anómalo en el punto B: ¿qué parte de g0 y de la
  quiralidad sobrevive?
* El mismo análisis para el punto de Gepner de 6A × Z6-II (la línea core-14 lo hace).
* Comprobar que todos los planos de la clase B dan el mismo g0 y espectro, y estudiar los planos
  de mayorante > 16.
* El nivel de cada factor de g0 (con el producto de operadores de las corrientes).

## Siguiente paso

1. Vacíos D-planos en el punto B con el término FI: buscar direcciones que cancelen el FI sin
   romper su(4) × su(2), y ver qué contenido quiral neto queda.
2. Repetir el marco «red + desplazamiento» en el punto de Gepner de Z6-II y comparar: ¿también es
   quiral allí?

## Referencias

* V. G. Kac, *Infinite dimensional Lie algebras*, 3.ª ed., Cambridge 1990, cap. 8.
* B. Bakalov y V. G. Kac, arXiv:math/0402315; J. van Ekeren, S. Möller y N. Scheithauer,
  arXiv:1507.08142.
* K. S. Narain, M. H. Sarmadi y C. Vafa, Nucl. Phys. B288 (1987) 551.
* M. Dine, N. Seiberg y E. Witten, Nucl. Phys. B289 (1987) 589; L. E. Ibáñez, R. Rabadán y
  A. M. Uranga, hep-th/9808139.
* Para R345–R348: [core-16.md](core-16.md).
