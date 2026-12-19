# R730–R736 · Cargas fraccionarias confinadas: la escalera de k_Y para cada «pegamento» oculto

Registros R730–R736 (hilo del issue #592; tarea #130). Autor `opus-5.5-high`, 17 de diciembre de
2026. Continúa [core-37.md](core-37.md) (R720–R724). Código:
[`src/strings4d/core_thirtyeight.py`](../src/strings4d/core_thirtyeight.py); pruebas rápidas:
[`tests/test_core_thirtyeight.py`](../tests/test_core_thirtyeight.py); Lean:
[`lean/FourDStrings/HyperchargeGlueHidden.lean`](../lean/FourDStrings/HyperchargeGlueHidden.lean)
(sin `sorry`; no lo compilamos en local, lo compila la CI). Datos de las búsquedas nuevas:
[`tests/data/core38_confined.json`](../tests/data/core38_confined.json).

## Respuesta corta

1. **El teorema (R730).** Si las cargas fraccionarias pueden estar confinadas por un grupo oculto
   H, la condición de R720 se relaja: basta que la parte fraccionaria de la carga de cada estado
   la «tape» un elemento c del centro de H. Entonces la cuenta de R720 cambia en un solo número:

   **h_J = 1/3 + 1/4 + h_c + k_Y/4 tiene que ser entero,**

   donde h_c es el peso conforme de la «corriente simple» de la clase c (para nivel 1, la mitad
   de la norma mínima de la clase). Así k_Y = k_min(h_c) + 4m, con m ≥ 0. Sin pegamento (c = 0)
   sale la escalera de R720, 5/3 + 4m.
2. **La ventana (R731).** Con centros hechos de los primos 2 y 3 (su(2), su(3), su(4), su(6),
   so(2n), E6, E7), k_Y está en múltiplos de 1/6 y en la ventana 1,26–1,7 solo caben **tres
   valores: 4/3, 3/2 y 5/3**, que piden h_c ≡ 1/12, 1/24 y 0 (mód. 1). Solo c = 0 (SU(5)) llega
   a la ventana con una raíz, es decir con un bosón gauge tipo GUT que habría que romper. Las
   clases no triviales llegan sin raíz: el vector que satura la cota es masivo (norma ≥ 4).
3. **Los datos (R732–R733) encajan.**
   * En la línea de Astra, el punto 37/15 pide h = 4/5, que es un centro Z5 (dos su(5)). La
     auditoría encuentra en los 8 puntos con 37/15 **exactamente un** elemento del centro que
     reproduce las cargas: color 3̄, su(3) oculto trivial y clase ±1 en los dos su(5). Su peso
     da h_J = 1/3 + 1/4 + 2/5 + 2/5 + 37/60 = **2**, un entero, como predice R730.
   * 19/9 pide un Z9, que ningún factor tiene, y la auditoría encuentra cargas libres. Para
     k = 2 (R474) la escalera lo permitiría (su(2) + E6), pero la auditoría falla: el teorema
     da una condición necesaria, no suficiente.
   * En el barrido de core-32, 53/24, 73/18 y 95/12 piden pesos (83/96, 29/72, 7/16) que no tiene
     ningún centro de su punto: esas Y dejan cargas fraccionarias **libres** en algún estado.
     13/6 sí tiene pegamento posible (7/8) en c90 y c79.
   * En el Z3 de R721, 7/6 pide h = 1/8, que no existe allí (cargas libres, como se veía). En
     Z6-I, 17/3 y 29/3 están en la escalera sin pegamento.
4. **¿Quién llega a la ventana con cargas confinadas, tres familias y sin SU(5) que romper?
   (R734–R735).** En lo calculado, **nadie**.
   * **D4 + E7 + E8:** búsqueda exacta con cuantización módulo el centro oculto en todos los
     estados sin masa, en las 56 clases y en las dos lecturas. Por debajo de 1,7 solo sale el
     5/3 de SU(5). Las clases de la ventana sin raíz (h ≡ 0 con su(3)³ o con su(2)₁ × su(2)₃, y
     h ≡ 1/12 con un su(3) y el su(2)₃, que daría **4/3**) no tienen tres familias en la
     ventana. Con su(2)₁ × su(2)₃ el mínimo es 17/3, en su escalera; las demás no tienen nada
     por debajo de 6.
   * **Línea de Astra:** k_Y ≥ 2 en los 1098 pares (R530), fuera de la ventana con o sin
     confinamiento.
   * **E7, c52/c33, c48, su(4)₁, trinificación:** suelos de tres familias > 1,7 sin ninguna
     condición de carga (R600–R605). Confinar solo puede subirlos.
   * **Z6-I:** 5/3 es un ínfimo que no se alcanza (R674).
   * **A2 + D4 + E6 + E8, A2² + D4 + E6 + E8 y D4 + E8²** (reconstruidos): en todas las clases
     de la ventana y en las dos lecturas, solo el 5/3 de SU(5). D4 + E8² y A2² + D4 + E6 + E8
     tenían clases de 4/3 sin raíz (por ejemplo su(6)[3] + su(3) en D4 + E8²), y tampoco tienen
     tres familias.

   Lo que queda abierto: las 20 lecturas cortadas por tiempo de core-32 y las 47 clases Z6-II
   sin calcular (los 956 pares de Astra sin auditar están fuera de todos modos
   por R530).

| Registro | Contenido | Confianza |
|---|---|---|
| R730 | Escalera con pegamento oculto: h_J = 7/12 + h_c + k_Y/4 ∈ ℤ, k_Y = k_min(h_c) + 4m, raíz solo si μ(c) < 5/6 | demostrado (prueba abajo); aritmética en Lean; tabla comprobada por código |
| R731 | Ventana 1,26–1,7 con centros de 2 y 3: k_Y ∈ {4/3, 3/2, 5/3}; sin raíz salvo c = 0 | demostrado (Lean: `window`, `root_in_window`) |
| R732 | Barrido de core-32, Z3 y Z6-I contra la escalera | comprobado por código |
| R733 | Línea de Astra: 37/15 en su escalera (h_J = 2 exacto en 8 puntos); 19/9 sin Z9; k = 2 permitido pero no realizado | comprobado por código |
| R734 | Suelo exacto con cargas confinadas en D4 + E7 + E8 (56 clases), A2 + D4 + E6 + E8, A2² + D4 + E6 + E8 y D4 + E8² (clases de ventana): nada sin raíz en la ventana | comprobado por código (búsqueda exacta) |
| R735 | Ranking: en lo calculado, nadie llega a la ventana sin SU(5); abiertos las lecturas cortadas y Z6-II sin calcular | comprobado por código en lo calculado; abierto en el resto |
| R736 | Versión CFT (nivel > 1, factores no simplemente enlazados): la misma regla con el peso de la corriente simple | argumento físico |

## 1. Lo básico

**Qué es el centro y por qué tapa cargas.** Un quark tiene carga 2/3 o −1/3, pero nunca está
suelto: el color lo encierra en hadrones de carga entera. Funciona porque la parte fraccionaria
de la carga está atada al color. Todo triplete tiene Q ≡ 2/3 (mód. 1) y todo antitriplete
Q ≡ 1/3. El «centro» de SU(3) son las tres fases 1, e^{2πi/3} y e^{4πi/3}, que actúan sobre un
triplete como e^{2πi/3}: es la misma fase que e^{2πiQ}. Si un grupo oculto H también confina,
una partícula puede tener carga fraccionaria siempre que esa fracción la «pague» el centro de
H (Wen y Witten, Nucl. Phys. B261 (1985) 651). Los experimentos tipo Millikan solo excluyen
cargas fraccionarias **libres**.

**La condición, en fórmulas.** Un estado tiene clase t (0, 1 o 2: trialidad de color), d (0 o 1:
doblete o no de su(2)_L) y una clase oculta. El Modelo Estándar con confinamiento oculto pide que
exista un elemento c del centro oculto tal que

  Y + d/2 + t/3 + ⟨c, estado⟩ ∈ ℤ para todos los estados,

donde ⟨c, estado⟩ ∈ {0, 1/n, …} es la fase del centro (por ejemplo, para un triplete de un
su(3) oculto, c = 1 da 1/3).

**El peso de una corriente simple.** A cada clase c del centro de un grupo a nivel k le
corresponde un campo con peso conforme h_c (Schellekens y Yankielowicz; Di Francesco et al.,
*Conformal Field Theory*, cap. 17):

* su(n)_k, clase a: h = k·a(n − a)/(2n). Por ejemplo su(3)₁: 1·1·2/6 = 1/3; su(2)₁: 1·1·1/4 = 1/4;
  su(4)₁, a = 1: 3/8; su(6)₁: a = 1, 2, 3 dan 5/12, 2/3 y 3/4.
* so(2n)_k: vector k/2, espinores k·n/8 (so(10): 5/8; so(16): 1).
* E6_k: 2k/3; E7_k: 3k/4; E8: centro trivial.

A nivel 1, h_c es la mitad de la norma mínima de la clase en el retículo de pesos: su(3)₁ tiene
pesos mínimos de norma 2/3, y 2/3 ÷ 2 = 1/3.

**De dónde salen el 1/3 y el 1/4 del Modelo Estándar.** Son los pesos del 3̄ de color (1/3) y del
doblete de su(2)_L (1/4). Sumados dan 7/12, la mitad del 7/6 de core-37 (la norma mínima de la
clase «color 3̄ y doblete»).

## 2. R730: el teorema

**Enunciado.** Sea Γ un retículo par y autodual (euclídeo o lorentziano). S = A2 ⊕ A1 contiene el
color y el su(2)_L, y H es un subretículo de raíces oculto (nivel 1, simplemente enlazado), con
S ⊕ H primitivo en Γ. Sea Y un vector levógiro ortogonal a S ⊕ H. Si hay una clase c ∈ H*/H tal
que todo x ∈ Γ cumple Y·x + t(x)/3 + d(x)/2 + ⟨c, x⟩ ∈ ℤ, entonces

  |Y|² = 2N − 7/6 − μ(c), con N entero, es decir h_J = 1/3 + 1/4 + μ(c)/2 + k_Y/4 = N,

donde μ(c) es la norma mínima de la clase c. Por tanto k_Y = k_min(h_c) + 4m, m ≥ 0, con k_min el
menor número positivo congruente con −7/3 − 4h_c módulo 4.

**Prueba.** Es la de R720 cambiando S por S ⊕ H.

1. El discriminante de S ⊕ H es (ℤ/3 × ℤ/2) × H*/H, con forma no degenerada. Todo carácter es
   x ↦ −⟨w, x⟩ para una sola clase w. Por el lema de R720 (Lean: `glue_class_unique`), la
   parte de S es (2, 1), y la parte de H es la clase c (cambiando el signo de c si hace falta).
2. Como S ⊕ H es primitivo y Γ autodual, la proyección de Γ sobre (S ⊕ H) ⊗ ℝ es todo
   (S ⊕ H)*. Tomamos u ∈ Γ en la clase w. Entonces z = Y − π′(u) tiene producto entero con todo
   Γ, así que está en Γ. El vector v = u + z está en Γ, en la clase w, y su parte ortogonal es Y.
3. Restando raíces de S ⊕ H llevamos π(v) al representante más corto de w, de norma
   μ_w = 7/6 + μ(c). Como Γ es par, |v|² = μ_w + |Y|² = 2N.
4. El mínimo |Y|² se alcanza con |v|² igual al menor par mayor que μ_w. Si μ_w < 2, v es una
   raíz: un bosón gauge con color, doblete y carga oculta, que **agranda** el grupo gauge (tipo
   GUT, hay que romperlo). Si μ_w > 2, |v|² ≥ 4 y no hay bosón nuevo (Lean:
   `no_root_of_heavy_class`).

Si S ⊕ H no es primitivo, las clases permitidas se reducen a las de un sobrerretículo, pero la
congruencia módulo 2 de |Y|² no cambia: la escalera sigue valiendo.

**Tabla (nivel 1; Lean: `table`).** Multiplicamos por 24 para tener enteros: H = 24h, K = 6k_Y,
y la condición es 14 + H + K = 24N.

| grupo oculto, clase | h_c | k_min | ¿raíz? |
|---|---|---|---|
| ninguno (c = 0) | 0 | **5/3** | sí (SU(5)) |
| su(2), doblete | 1/4 | 2/3 | sí |
| su(3), triplete | 1/3 | 1/3 | sí |
| su(4), 4 | 3/8 | 1/6 | sí |
| su(4), 6 | 1/2 | 11/3 | no |
| su(6), clases 1, 2, 3 | 5/12, 2/3, 3/4 | 4, 3, 8/3 | no |
| so(2n), vector | 1/2 | 11/3 | no |
| so(10), so(14), so(16), espinor | 5/8, 7/8, 1 | 19/6, 13/6, **5/3** | no |
| E6 | 2/3 | 3 | no |
| E7 | 3/4 | 8/3 | no |

Para varios factores los h se suman. Ejemplo: su(3) × E7 con las dos clases no triviales da
h = 1/3 + 3/4 = 13/12 ≡ 1/12, y entonces k_min = 4/3.

**Cómo leer la tabla.** Los valores más bajos (1/6, 1/3, 2/3) existen, pero solo con una raíz:
el color, el su(2)_L y el grupo oculto se juntan en un grupo mayor sin romper. Es otra versión
del problema de SU(5) (R622).

## 3. R731: la ventana

Con h en múltiplos de 1/24, k_Y = −7/3 − 4h + 4m está en múltiplos de 1/6. Los únicos múltiplos
de 1/6 entre 1,26 y 1,7 son 8/6 = 4/3, 9/6 = 3/2 y 10/6 = 5/3; 7/6 ≈ 1,17 y 11/6 ≈ 1,83 se quedan
fuera. Resolviendo h_J ∈ ℤ:

* k_Y = 5/3 ⇔ h ≡ 0: c = 0 (SU(5), con raíz) o c no trivial con h entero (su(3)³ con las tres
  clases, su(2)⁴, so(16) espinor, su(3) + E6, …), **sin raíz**;
* k_Y = 3/2 ⇔ h ≡ 1/24: por ejemplo su(4) + E6 (3/8 + 2/3 = 25/24), **sin raíz**;
* k_Y = 4/3 ⇔ h ≡ 1/12: por ejemplo su(3) + E7 o su(3) + su(6)[clase 3] (13/12), **sin raíz**.

Lean: `window` (de 756 ≤ 100K ≤ 1020 sale K ∈ {8, 9, 10} con H mód. 24 ∈ {2, 1, 0}) y
`root_in_window` (en la ventana una raíz obliga a c = 0 y k_Y = 5/3).

**Qué significa.** Hay salida por debajo de 5/3 con cargas físicas (confinadas), y además sin
SU(5) que romper. Pero tiene un precio claro: el grupo oculto que confina tiene que llevar una
clase con h ≡ 1/12 o 1/24, y los estados de carga fraccionaria (los «criptones») existen y están
confinados por ese grupo.

## 4. R732–R733: los datos sobre la escalera

**Cómo se comprueba.** Para un valor k, el peso oculto que necesita es h ≡ −(7/3 + k)/4 (mód. 1).
Si ningún elemento del centro de los grupos que conmutan con Y tiene ese peso, la Y deja cargas
fraccionarias libres en algún estado (sin masa o masivo).

**Barrido de core-32** (`sweep_ladder`). Usamos todos los factores de g0, un conjunto que contiene
al grupo oculto, así que un «no» es seguro:

| punto | k_Y | h necesario | ¿hay pegamento? | lectura |
|---|---|---|---|---|
| 4 puntos tipo su(6)₁ | 5/3 | 0 | sí (c = 0) | SU(5), R720 |
| c59 | 53/24 | 83/96 | no | cargas libres forzadas |
| c57, c63 | 73/18 | 29/72 | no | cargas libres forzadas |
| c77 | 95/12 | 7/16 | no | cargas libres forzadas |
| c90, c79 | 13/6 | 7/8 | sí (so(10) espinor + su(2); su(4) + so(8)) | posible, sin comprobar |

**Línea de Astra** (puntos E6⁴). Reconstruimos los puntos con `astra_line21.FastQuant` (unos 10 s
cada uno) y buscamos todos los elementos del centro (color × componentes ocultas sin romper) que
reproducen Q mód. 1 en todos los pesos levógiros:

* **37/15** (los 8 pares de R644 que pasan, entre ellos el de R534): grupos ocultos su(3) × su(5) × su(5). Hay **un
  solo** elemento que funciona: color con h = 1/3, su(3) trivial, su(5) con h = 2/5 dos veces.
  Entonces h_J = 1/3 + 1/4 + 0 + 2/5 + 2/5 + (37/15)/4 = 20/60 + 15/60 + 24/60 + 24/60 + 37/60 =
  120/60 = **2**. Es entero, en los 8 puntos (Lean: `astra_37_15`). La predicción es fina: de las
  2 × 5 × 5 = 50 combinaciones, R730 solo deja pasar las que tienen su(3) trivial y clase ±1 en
  los dos su(5) (3/5 + 3/5 = 6/5 no sirve), y la auditoría encuentra justo esa.
* **19/9** (9 puntos distintos de los 18 pares de R531): necesita h ≡ 8/9, es decir un centro Z9. Los grupos son su(3) (1/3) y un
  su(6) (5/12, 2/3, 3/4): no hay Z9. Predicción: cargas libres. La auditoría encuentra 54 pesos
  libres. ✓
* **k = 2** (13 puntos: R474 y los de R534): necesita h ≡ 11/12, que sí existe (su(2) + E6: 1/4 + 2/3). Aun
  así ningún elemento del centro funciona (16 pesos libres). La escalera es necesaria, no
  suficiente: dice qué k pueden funcionar, no que funcionen.

**Z3 (R721).** 7/6 necesita h ≡ 1/8. Los grupos que conmutan con el SM son el su(3) de familia, el
su(3) de E6 que conmuta con el color y el su(2)_L (6 raíces, comprobado), y E8: h ∈ {0, 1/3, 2/3}.
No hay pegamento, así que 7/6 tiene cargas libres, como se veía (singletes con Y = 3/4). En la
ventana solo cabe 5/3 con c = 0.

**Z6-I.** 17/3 y 29/3 están en la escalera sin pegamento. 44/3 y 116/3 piden h ≡ 3/4. Allí la
cuantización solo se exigió en los singletes libres, así que la comparación no es estricta.

## 5. R734–R735: ¿quién llega a la ventana?

**Método (R734).** Usamos la búsqueda exacta de core-30 (`quant_floor`) cambiando la carga
permitida de cada estado: Y ∈ (desplazamiento del SM) + χ_c(estado) + ℤ, donde χ_c es la fase
del centro oculto sacada de las etiquetas de Dynkin con la inversa de la matriz de Cartan
(`confined_point`, `confined_floor`). Los factores que llevan pegamento deben quedar sin romper:
añadimos sus raíces como filas fijas (Y ortogonal). La condición se pide en **todos** los estados
sin masa, que son menos que todo el retículo. Así que un «nada por debajo de X» es seguro también
con la condición completa.

**El nivel importa.** En D4 + E7 + E8 el factor 5 es un su(2) cuya raíz tiene norma 2/3 en la
forma invariante: es **su(2)₃** (etiquetas hasta 3), con h = 3/4, no 1/4. Con ese peso los dos
suelos que salían «fuera de la escalera» en una primera pasada (17/3 y 13/3, con 1/4) caen
exactamente en ella (5/3 + 4 y 1/3 + 4). Es la comprobación interna más clara de R730 con un
factor de nivel 3 (R736).

**D4 + E7 + E8** (color y su(2)_L en su(6)₁; ocultos su(3)₁³ × su(2)₁ × su(2)₃). Las clases de la
ventana son (Lean: `d4e7e8_window`):

* h ≡ 0: c = 0 (SU(5)), su(3)³ con las tres clases, su(2)₁ × su(2)₃, y las dos cosas a la vez;
* h ≡ 1/12 (k = **4/3**): un su(3) y el su(2)₃.

Resultado de la búsqueda exacta (tope 6 en las 13 clases de la ventana; tope 1,7 en las 56
clases; las dos lecturas):

| pegamento | h | k_min | suelo de tres familias | ¿raíz? |
|---|---|---|---|---|
| c = 0 (conjugada) | 0 | 5/3 | **5/3** (SU(5), R722) | sí |
| su(2)₁ × su(2)₃ (conjugada) | 1 | 5/3 | 17/3 (en la escalera), índices (3, 3, 7, 7, 11) | no |
| su(3)³ (8 clases) | 1, 2 | 5/3 | nada por debajo de 6 | — |
| un su(3) + su(2)₃ (3 clases) | 13/12 | **4/3** | nada por debajo de 6 | — |
| las demás 43 clases | — | fuera | nada por debajo de 1,7 | — |

Conclusión: en D4 + E7 + E8 confinar no abre la ventana. Las tres familias con k_Y ≤ 1,7 solo
existen con la hipercarga de SU(5).

**Una regla que simplifica mucho.** Confinar es **añadir** condiciones, así que el suelo con cargas
confinadas nunca baja del suelo sin condiciones de carga. En todos los puntos calculados ese suelo
es ≥ 5/3. Entonces, en la ventana [1,26; 1,7], el único valor posible es **5/3 exacto**, con
h ≡ 0 y c ≠ 0. Los valores 4/3 y 3/2 de R731 exigen un punto nuevo cuyo suelo sin condiciones
baje de 5/3, como el Z3 de R721 (7/6). Pero el Z3 no tiene pegamento de la ventana: allí solo
cabe el 5/3 de SU(5).

**A2 + D4 + E6 + E8** (reconstruido con `core_thirtytwo.build_balanced_point`, 13 min). Color y
su(2)_L en el su(6)₁. Los ocultos son su(3)₁, su(2)₃, su(3)₂, su(2)₁ y su(2)₄; el su(2)₄ tiene
h = 4 · 1/4 = 1 ≡ 0. Hay 14 clases de ventana (h ≡ 0 o 1/12), y en las dos lecturas, con tope 6,
salen solo el 5/3 de SU(5) y 17/3 (su(2)₃ × su(2)₁, en su escalera). Nada sin raíz en la ventana.

**D4 + E8²** (reconstruido, 23 min). Color y su(2)_L en uno de los dos su(6)₁ (lectura
(1, 0)/(1, 2)). Los ocultos son el otro su(6)₁, su(3)₁, dos su(2)₁ y un su(2)₃. Aquí sí hay
clases que darían **4/3** sin raíz: el su(6) en su clase 3 (h = 3/4) más el su(3) (1/3) da 13/12.
Hay 22 clases de ventana (18 de 5/3 y 4 de 4/3). En las dos lecturas, con tope 1,7, la única
hipercarga de tres familias es otra vez el 5/3 de SU(5) (c = 0).

**A2² + D4 + E6 + E8** (reconstruido, 15 min). Color y su(2)_L en el su(6)₁. Los ocultos son
su(3)₂, su(3)₁, su(3)₂, su(2)₃ y su(2)₁. Hay 13 clases de ventana (10 de 5/3 y 3 de 4/3). En las
dos lecturas, con tope 1,7, solo sale el 5/3 de SU(5).

**Ranking (R735).** Lo que puede llegar a [1,26; 1,7] con cargas solo confinadas, tres familias y
sin SU(5) que romper:

| puesto | punto | k_Y posible en la ventana | estado |
|---|---|---|---|
| 1 | Las 20 lecturas cortadas de core-32 y las 47 clases Z6-II sin calcular | 4/3, 3/2 o 5/3 según su pegamento | **abierto** |
| — | D4 + E7 + E8 (56 clases, dos lecturas) | ninguno sin SU(5) | descartado (búsqueda exacta) |
| — | A2 + D4 + E6 + E8, A2² + D4 + E6 + E8, D4 + E8² (clases de ventana, dos lecturas) | ninguno sin SU(5) | descartado (búsqueda exacta) |
| — | Línea de Astra (E6⁴), 1098 pares | ninguno: k_Y ≥ 2 sin condiciones (R530) | descartado |
| — | E7, c52/c33, c48, su(4)₁, trinificación D4 + E7 + E8 | ninguno: suelos > 1,7 sin condiciones (R600–R605) | descartado |
| — | Z6-I (censo de core-35) | ninguno: 5/3 no se alcanza (R674) | descartado |
| — | Z3 estándar (R721) | solo el 5/3 de SU(5) (no hay pegamento de ventana) | descartado por R730 |

Lo único que queda es lo no calculado, y es lo único que podría dar 4/3 o 3/2. De esos puntos
no sabemos ni siquiera el suelo sin condiciones.

**Conclusión (R735).** En todos los puntos calculados, **no hay hipercarga de tres familias con
k_Y en [1,26; 1,7] y solo cargas confinadas, salvo la de SU(5)**. Confinar cargas fraccionarias
abre la puerta en teoría (R731), pero en nuestros puntos nadie la cruza. La razón es doble. Los
suelos sin condiciones ya son ≥ 5/3, así que solo podría servir un 5/3 con pegamento no trivial.
Y en los cuatro puntos su(6)₁ calculados, ese 5/3 sin raíz no tiene tres familias.

## 6. R736: versión CFT

Para factores de nivel k > 1 (como el su(2)₃ de D4 + E7 + E8, o los su(2)₂, su(2)₃ y su(3)₂ de las
clases Z6-II) o no simplemente enlazados (sp(4), sp(6)), no hay subretículo de raíces. El
argumento de core-37 §2.5 da lo mismo. Si todos los estados cumplen la condición con la clase c,
la corriente J = (3̄ de color) × (doblete) × (corriente simple c de H) × e^{iY·φ} es local con todo
el espectro. En una teoría invariante modular eso la mete en el álgebra quiral, así que su peso,
h_J = 1/3 + 1/4 + h_c + |Y|²/2, es entero. Confianza: argumento físico (es el argumento de
Schellekens, Phys. Lett. B237 (1990) 363, que no hemos releído). El caso su(2)₃ de §5 lo apoya
con números.

## 7. Qué es conocido y qué es nuestro

**Conocido:** la regla del centro para cargas confinadas (Wen y Witten, Nucl. Phys. B261 (1985)
651); que la cuantización de carga en cuerdas está ligada a corrientes simples (Schellekens,
Phys. Lett. B237 (1990) 363; no releído); los pesos de las corrientes simples (Schellekens y
Yankielowicz, Nucl. Phys. B327 (1989) 673; Di Francesco, Mathieu y Sénéchal, cap. 17); la
normalización k_Y (Ibáñez, Phys. Lett. B318 (1993) 73; Dienes, hep-th/9602045). Los «criptones»
confinados de modelos flipped (Ellis, Lopez y Nanopoulos, Phys. Lett. B245 (1990) 375) son el
ejemplo clásico de cargas fraccionarias confinadas en cuerdas.

**Nuestro:** la forma k_Y = k_min(h_c) + 4m con el criterio de raíz, la ventana {4/3, 3/2, 5/3},
la comprobación exacta de 37/15 (un solo elemento del centro, h_J = 2), la búsqueda exacta con
cargas confinadas en D4 + E7 + E8 y el ranking.

## 8. Siguiente paso

1. Lo que de verdad podría bajar de 5/3 con cargas físicas son puntos con suelo sin condiciones
   < 5/3 **y** un grupo oculto con una clase de h ≡ 1/12 o 1/24. Por ejemplo, su(3) + E7 o
   su(3) + su(6)[3] darían 4/3, y su(4) + E6 daría 3/2. Un filtro barato para el censo Z6-II
   (las 47 clases sin calcular) y las lecturas cortadas: mirar g0 y descartar las que no tengan
   esas clases antes de lanzar la búsqueda (`window_glue`).
2. Para el objetivo, la conclusión de core-37 se mantiene. En lo calculado, k_Y ≤ 1,7 obliga a
   la hipercarga de SU(5), y la salida sigue siendo romper el su(6)₁ por geometría (líneas de
   Wilson o móduli), no por vevs (R622).
