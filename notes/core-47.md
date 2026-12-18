# R820–R826 · El punto AFIU de SU(5) de nivel 2, por nuestras pruebas, y una variante de 3 familias sin sextete

Registros R820–R826 (tarea #130). Autor `opus-5.5-high`, 17 de diciembre de 2026. Continúa
[core-46.md](core-46.md) (R810–R815). Código:
[`src/strings4d/core_fortyseven.py`](../src/strings4d/core_fortyseven.py); barrido:
[`scripts/core47_scan.py`](../scripts/core47_scan.py); pruebas rápidas (≈ 13 s):
[`tests/test_core_fortyseven.py`](../tests/test_core_fortyseven.py). Solo aparecen los primos 2 y 3.

## Respuesta corta

**Veredicto (R826).** **Sí: en esta familia hay modelos de SU(5) de nivel 2 que pasan cargas, Yukawa
del top y acoplamientos, con supersimetría espacio-temporal y con las condiciones de abajo.**

* **No es el punto AFIU.** AFIU pasa las cargas y tiene Yukawa del top, pero arrastra un **sextete
  de color quiral que no puede tener masa**.
* **Es una variante con dos líneas de Wilson de orden 2** en el tercer plano: una espinorial (W₅) y
  otra entera (W₆). Representante `P47`:
  * V = (1/6)(−1, 1⁸, 2⁵, 3, 0);
  * W₅ = (1/4)(−1, 1⁴, −1, 3³, −1⁶, 3);
  * W₆ = (1/2)(0⁶, 1³, 0⁵, −1, 2).

  Sus propiedades:
  * el grupo es SU(5) × SU(5) × SU(3) × U(1)⁶;
  * bajo la diagonal SU(5)₂ quedan **exactamente 3 familias netas, sin 15 y sin ningún otro exótico
    quiral**, además de pares vectoriales y dos 24.
* **Las condiciones** que quedan por comprobar:
  * que los pares vectoriales y el segundo 24 pesen al menos lo que la escala de ruptura de la GUT;
  * la planitud F;
  * el coeficiente del Yukawa;
  * la separación doblete-triplete.

**Sin supersimetría de tipo 2 los acoplamientos fallan** en todos los casos (α_s ≈ 0,07).

Detalle:

1. **Cargas (R820, *comprobado por código*).**
   * **AFIU:** en el vacío SU(5)₂ y en el SU(3)₂ × SU(2)₂ × U(1)_Y hay **0 cargas fraccionarias
     libres**. De los 740 pesos, 357 tienen carga fraccionaria, todos con color, y no hay
     ninguna violación de trialidad.
   * **P47:** 234 pesos fraccionarios, 0 libres.
   * **Por qué es siempre así:** si Y está dentro de SU(5)₂, e^{2πiQ} es un elemento del centro del
     color.
2. **Escalera (R821, *comprobado por código*; Lean `HyperchargeGlueLevel`).** La carga está
   cuantizada en toda la red D16⁺, así que k_Y ∈ 10/3 + 4ℤ en (k₃, k₂) = (2, 2). Los dos puntos
   están en el suelo, k_Y = 10/3: normalizado, k_Y/k₂ = 5/3 y sin²θ_W = 3/8 en la escala de
   cuerdas.
3. **El sextete de AFIU (R822; el índice está *comprobado por código* y la exclusión es un
   *argumento físico*).** El índice quiral neto bajo el Modelo Estándar contiene un **(6̄, 1, +2/3)**.
   Un fermión de Weyl sextete sin compañero no puede tener masa en ningún vacío que conserve el
   color, porque 6̄ ⊗ 6̄ no contiene singlete. Un quark sextete sin masa y de carga 2/3 queda excluido
   por la experiencia.
4. **Yukawa del top (R823, *comprobado por código*, reglas de selección).**
   * En AFIU **sí existe** el cúbico 1̄0 · 1̄0 · 5̄ (θ³ θ³ U2). Corrige R815, que repetía la frase de
     AFIU sobre «1̄0 5 1̄0», un acoplamiento que no es invariante bajo SU(5).
   * En P47 también: θ³ θ³ U2 y θ θ θ⁴. El Yukawa de tipo down sale de θ θ² θ³.
   * Los coeficientes no están calculados.
5. **Acoplamientos (R824, *comprobado por código*, un lazo).**
   * **AFIU:** los exóticos 15̄ + 9 × 5 son quirales bajo el Modelo Estándar y deben ser ligeros. Con
     supersimetría dan un polo de Landau de α₃ hacia 1,2 · 10⁹ GeV, así que no hay unificación.
   * **P47:** no tiene exóticos quirales. Con supersimetría sale la unificación habitual:
     * M_X ≈ 10¹⁶ GeV y α_s(M_Z) = 0,110 a un lazo;
     * SU(5)₂ corre hasta una M_cuerda ≈ 5 · 10¹⁷ GeV autoconsistente con k = 2, si por encima de
       M_X solo quedan 3 familias, un 24 y un par 5 + 5̄;
     * si todos los pares vectoriales y los dos 24 fueran ligeros por encima de M_X, SU(5)₂
       llegaría a un polo de Landau antes de M_cuerda.
   * **Sin supersimetría de tipo 2:** α_s = 0,071 en los dos modelos, así que fallan.
6. **Variantes y lema del 15 (R825; el lema es una *demostración simbólica con comprobación por
   código*; el barrido está *comprobado por código*).**
   * **Lema del 15.**
     * Los sectores torcidos de Z6-II nunca contienen un bifundamental de dos SU(5) de nivel 1:
       hace falta p² ≥ 8/5, y lo máximo es 14/9.
     * Sin líneas de Wilson, la raíz no torcida (R, R) da siempre **exactamente un 15 quiral**.
       Así ocurre en las 33 direcciones diagonales de los 56 desplazamientos.
     * Una línea de Wilson con 2w ∉ ℤ en las 10 coordenadas diagonales (orden 3 con w = 1/3, o
       espinorial de orden 2 con w = 1/4) quita ese estado y deja los vevs. Entonces **n(15) = 0**.
   * **Barrido** (2 procesos, unos 30 minutos de reloj). En total son 3537 modelos con invariancia
     modular, **todos libres de anomalías no abelianas**. Las familias que salen
     dependen del número de líneas que separan los 4 puntos fijos del plano 3:
     * W de orden 3: 0, ±4 y ±8;
     * W₅ espinorial sola: valores pares;
     * W + W₅ + W₆: 0, ±1, ±2, ±4, ±6 y ±8;
     * **W₅ espinorial + W₆ entera: aparecen ±3**, en 160 modelos de 1735, con 14 desplazamientos
       y siempre con el grupo A4 + A4 + A2.
   * **Una condición de invariancia modular, corregida por los datos.** N·V·W tiene que ser
     **par**. En los primeros 444 modelos con orden 3, los 247 con 3V·W impar tienen anomalías y
     los 197 con 3V·W par no las tienen.
   * **Validación del motor:** universalidad de Green–Schwarz. Los U(1) no anómalos están libres de
     anomalías mixtas, y la razón Tr T / (anomalía mixta normalizada) vale 12 en AFIU y en P47.

## 1. El punto AFIU y el motor nuevo

**El punto AFIU** (core-46, R811–R812):

* Spin(32)/Z2 con v = (1, 2, −3)/6, red SU(3)³ y V = (1/6)(1⁶, −2⁵, 3⁴, 0);
* grupo SU(6) × SU(5) × SO(8) × U(1)³;
* los vevs de (6, 5̄) + (6̄, 5) en U3 dan la diagonal SU(5)₂, con 3 × (1̄0 + 5) netos, un 15̄,
  9 × 5 y un 24.

**El motor nuevo.** `core_fortyseven.spectrum` rehace el espectro por clases de puntos fijos y con
líneas de Wilson (§5). Sin líneas reproduce peso a peso los 740 estados de core-46.

## 2. Auditoría de cargas (R820) y escalera (R821)

**La regla** es la de R641. Un peso es *fraccionario* si Q = Y + T₃ no es entera. Es *libre* si
además no tiene color ni carga de ningún grupo oculto no roto, es decir, de las raíces ortogonales a
Y, al Cartan de SU(5)₂ y a los vevs.

| modelo, vacío | pesos | fraccionarios | libres | violaciones de trialidad |
|---|---|---|---|---|
| AFIU, SU(5)₂ (oculto SO(8)) | 740 | 357 | 0 | 0 |
| AFIU, SU(3)₂ × SU(2)₂ × U(1)_Y (FI: SO(8) → SO(6)) | 740 | 357 | 0 | 0 |
| P47, SU(5)₂ (oculto SU(3)) | 416 | 234 | 0 | 0 |

**Cuantización en toda la red.** En cada generador de D16⁺ (e_i − e_{i+1}, e₁₅ + e₁₆ y (½)¹⁶) se
cumple Q + t/3 ∈ ℤ. Por tanto vale la escalera de R770, k_Y = 10/3 + 4m, con Lean
`HyperchargeGlueLevel.table` dando `kmin6 2 2 = 20`. Los dos puntos tienen m = 0.

## 3. El sextete quiral de AFIU (R822)

**El índice neto** bajo SU(3) × SU(2) × U(1)_Y se ha calculado de dos formas independientes, por la
ramificación de los irreps de SU(5)₂ y descomponiendo los pesos:

| | (3̄,2,−1/6) | (3,1,2/3) | (1,1,−1) | (3,1,−1/3) | (1,2,1/2) | (6̄,1,2/3) | (1,3,−1) |
|---|---|---|---|---|---|---|---|
| AFIU | 4 | 3 | 3 | 12 | 12 | **1** | 1 |
| P47 | 3 | 3 | 3 | 3 | 3 | 0 | 0 |

P47 tiene exactamente 3 familias del Modelo Estándar (en lectura conjugada) y nada más quiral.

**El sextete de AFIU no puede tener masa:**

* no hay ningún 6 que le sirva de compañero de Dirac;
* 6̄ ⊗ 6̄ no contiene singlete (la trialidad es 4 ≡ 1), así que tampoco hay masa de Majorana.

**Por qué lo excluye la experiencia** (*argumento físico*):

* cambiaría b₃ de −7 a −16/3;
* daría hadrones exóticos ligeros.

AFIU ya escribían «we would have at least an extra colour-sextet quark».

## 4. Yukawa del top (R823)

**Las reglas** son las de core-35: gauge (los pesos de 16 componentes suman cero), Z6, momento H
exacto (Σ R = (1, 1, 1), con R = q_sh + ½ − osciladores) y grupo espacial (estados del mismo sector
torcido en la misma clase de punto fijo, y Σγ ≡ 0).

**AFIU.**

* **top** (1̄0 · 1̄0 · 5̄): 60 triples, todos **θ³ θ³ U2**. Los 1̄0 de θ³ tienen γ = 0, ningún
  oscilador y R = (½, 0, ½). El 5̄ es el (1, 5̄) de U2 con Q₃ = +1.
* **down:** U1 U2 U3.
* **Comparación con AFIU** (§5.2, fuente TeX): escriben «there are no Yukawa couplings of the type
  1̄0 5 1̄0, so that, for instance, the top-quark would have no Yukawas at this level». Pero
  1̄0 · 5 · 1̄0 no es invariante (1̄0 ⊗ 1̄0 ⊃ 5), y el invariante 1̄0 · 1̄0 · 5̄ sí está permitido.

**P47.**

* **top:** θ³ θ³ U2 (15 triples) y θ θ θ⁴ (405);
* **down:** θ θ² θ³;
* **espejo** 10 · 10 · 5̄: ninguno.

**Lo que no está calculado:**

* los coeficientes de los correladores;
* el contenido exacto de los dobletes de Higgs ligeros;
* la regla de grupo espacial completa para θ θ θ⁴ en el plano 2. Solo se exige que las etiquetas
  de los dos θ coincidan.

## 5. El motor con líneas de Wilson (R825)

**Las líneas posibles** en la red SU(3)³ con v = (1, 2, −3)/6:

* plano 1 (orden 6): no hay línea, porque det(1 − θ) = 1;
* plano 2 (orden 3): una línea W, con e₃ ~ e₄;
* plano 3 (orden 2): dos líneas independientes, W₅ y W₆.

**Las clases.** Cada sector θ^k se divide en clases. Cada clase tiene el V_g de su elemento
g = (θ^k, l), el V_h del elemento h = (θ, m) que fija el mismo punto, y las traslaciones de su toro
fijo.

**Las fases:**

* para h: Φ_h = p_sh·V_h − q_sh·v + osc·v − ½(V_g·V_h − v_g·v) ≡ −γ;
* para cada traslación t: Φ_t = p_sh·W_t − ½V_g·W_t ≡ 0.

**Las traslaciones exactas** importan, porque cambian ½V_g·V_h:

* en el plano 2, m ∈ {0, e₃, e₃ + e₄}, con l(θ²) = l(θ⁵) = (0, 2W, W) y l(θ⁴) = (0, W, 2W);
* en el plano 3, m = l = a₅e₅ + a₆e₆ para k impar, y 0 para k par.

**La invariancia modular** exige que sean pares 6(V² − v²), 3V·W, 2V·W₅, 2V·W₆, 3W², 2W₅², 2W₆²,
W·W₅, W·W₆ y 2W₅·W₆, y que 6V, 3W, 2W₅ y 2W₆ estén en la red.

**Las validaciones:**

* anomalías no abelianas nulas en los 3537 modelos;
* universalidad de Green–Schwarz en AFIU y P47 (`u1_anomaly_check`);
* reproducción exacta de core-46 sin líneas de Wilson.

## 6. El barrido (R825)

**Los desplazamientos** tienen dos bloques unitarios de tamaño ≥ 5. Hay dos familias: V = a/6 con
|a| ∈ {0, 1, 2, 3}, y V = b/12 con b impar. En ambas hay como mucho una entrada negativa y se exige
la condición de nivel. Salen 56 desplazamientos.

**Las líneas** valen w por los signos de los bloques en las 10 coordenadas diagonales, de modo que se
conservan los vevs y las raíces de los dos SU(5). En el resto de coordenadas los valores están
acotados, como multiconjuntos por clase de V.

| etapa | modelos | anomalías | n(15) | familias netas |
|---|---|---|---|---|
| sin líneas | 56 (33 diagonales) | ninguna | −1 siempre | 3 (16, tipo AFIU), −5 (7), −13 (6), −1 (4) |
| W de orden 3 (w = 1/3) | 709 | ninguna | 0 | 0, ±4, ±8 |
| W₅ espinorial (w = 1/4) | 332 | ninguna | 0 | 0, ±2, ±4, 6, ±8 |
| W + W₅ + W₆ | 705 | ninguna | 0 | 0, ±1, ±2, ±4, ±6, ±8 |
| W₅ espinorial + W₆ (bases w2s) | 1735 | ninguna | 0 | 0, ±1, ±2, **±3** (160 modelos, 14 V, todos A4 + A4 + A2), ±4, 6, ±8 |

**De dónde salen las familias.** Cada clase de punto fijo del plano 3, en θ³ y en θ, aporta 0 o ±1.
Para tener un número impar de familias hacen falta dos líneas de orden 2 que separen los 4 puntos.

**El 15.** Para quitarlo hace falta, además, que una de las líneas tenga 2w ∉ ℤ en la diagonal.
Esto lo cumple la W₅ espinorial y no lo cumplen las W₅ y W₆ enteras.

## 7. Veredicto y siguiente paso (R826)

**AFIU:**

* pasa: cargas (R820), escalera (R821) y Yukawa del top, permitido (R823);
* falla: el sextete quiral sin masa (R822) y, por él, los acoplamientos (R824).

**P47** y su clase (160 modelos):

* 3 familias exactas, sin exóticos quirales;
* 0 cargas fraccionarias libres y k_Y = 10/3 en el suelo de la escalera;
* Yukawa del top permitido por las reglas de selección;
* el término FI se cancela manteniendo SU(5)₂ (a nivel de Cartan, con un singlete de θ³);
* unificación supersimetría a un lazo con k = 2.

**Respuesta llana:** **sí**, hay un modelo de SU(5) de nivel 2 en esta familia que pasa cargas,
Yukawa del top (reglas de selección) y acoplamientos (con supersimetría de tipo 2, a un lazo y con
los pares vectoriales pesados). Sin supersimetría de tipo 2, no.

**Confianza:**

* **alta** en el espectro, la ausencia de exóticos quirales y las cargas: código exacto y dos
  validaciones de anomalías;
* **media** en el Yukawa: son reglas de selección y no hay coeficientes;
* **baja** en los acoplamientos: un lazo, pares vectoriales supuestos pesados, sin umbrales de
  cuerda.

**Siguiente paso concreto con P47:**

1. masas de los pares vectoriales 3 × (10 + 1̄0) + 20 × (5 + 5̄) en el vacío con los vevs de U3 y
   el singlete FI;
2. planitud F a orden alto;
3. dobletes de Higgs y separación doblete-triplete;
4. coeficientes θ³θ³U2 y θθθ⁴;
5. dos lazos con umbrales.

**Siguiente paso concreto con el barrido:**

* la etapa `w3w2b` (más bases de orden 3 con dos líneas de orden 2) se paró al empezar, para
  respetar el presupuesto de tiempo;
* falta comparar las 160 variantes de 3 familias entre sí: espectros vectoriales, Higgs y
  Yukawas, para elegir la mejor.

Los datos están en `local/core47/*.jsonl`, que no se suben al repositorio; se rehacen con
`scripts/core47_scan.py`.

## Referencias (leídas en esta sesión)

* G. Aldazabal, A. Font, L. E. Ibáñez, A. M. Uranga, *Building GUTs from strings*,
  hep-th/9508033, Nucl. Phys. B465 (1996) 34. Fuente TeX, §5.2: el modelo SU(6) × SU(5), la
  «exotic family» 15̄ + 9 · 5, el sextete de color y la frase sobre «1̄0 5 1̄0».
* La forma de las fases de proyección con líneas de Wilson es la del «orbifolder», en la notación
  de core-46. Esta sesión **no** ha vuelto a leer hep-th/0702176. La paridad de N·V·W se ha fijado
  con los datos (§5), y las demás condiciones con las anomalías.
