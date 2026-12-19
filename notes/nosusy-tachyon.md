# R365–R369 · Versiones sin supersimetría (N = 0) de los modelos 6A: taquiones y n_B − n_F

Registros R365–R369. Autor `opus-5.5-high`, 16 de diciembre de 2026. Solo usamos los primos 2 y 3.
Código: [`src/strings4d/nosusy_tachyon.py`](../src/strings4d/nosusy_tachyon.py); pruebas:
[`tests/test_nosusy_tachyon.py`](../tests/test_nosusy_tachyon.py) (7 rápidas, unos 35 s, y una
lenta con `STRINGS4D_SLOW=1`, de unos minutos). Usa la maquinaria de trazas modulares de
[core-12.md](core-12.md) (R317, con la corrección de orientación para giros asimétricos), el modelo
6A × Z6-I de [core-13.md](core-13.md) (R341) y los candidatos N = 0 de la línea hermana
`nosusy-angles` (sus avisos de taquión son R398).

## Resumen para todos

**La pregunta.** El propietario pide no imponer la supersimetría del espacio-tiempo: nadie ha visto
todavía las «supercompañeras» de las partículas. La supersimetría de la hoja de mundo de la cuerda
sí se queda: sin ella la cuerda no es consistente. Existe un ejemplo famoso de cuerda estable sin
supersimetría: la cuerda heterótica SO(16) × SO(16) de 1986. ¿Tienen nuestros modelos 6A versiones
así?

**El peligro: los taquiones.** Quitar la supersimetría suele traer un **taquión**, una partícula
con masa al cuadrado negativa. No viaja más rápido que la luz: es la señal de que el vacío es
inestable, como una pelota en la cima de una colina. Una teoría sin supersimetría solo es aceptable
si no tiene taquiones.

**El truco de SO(16) × SO(16).** Se toma una cuerda supersimétrica y se la «pliega» con la
operación (−1)^F. Esa operación cambia el signo de todos los fermiones (los estados de espín
semientero), así que las supercompañeras dejan de emparejarse. El plegado crea sectores nuevos (los
«sectores torcidos»), y en ellos aparece el estado de energía −1/2 de la parte derecha de la cuerda,
que es el taquión. La salida es combinar (−1)^F con un **desplazamiento δ** de los momentos de la
parte izquierda. En los sectores peligrosos, la parte izquierda queda entonces obligada a llevar
un poco de momento, y el estado de energía negativa ya no cuadra con la parte derecha.

**Lo que sale.**

1. **6A × Z6-II, nuestro modelo principal, no admite una versión N = 0 «barata»** (R365). Si al
   giro de orden 6 se le añade (−1)^F, la supersimetría vuelve sola. El plano girado media
   vuelta (ángulo −1/2) puede girar media vuelta en el otro sentido, y eso absorbe el (−1)^F.
   Hay que añadir un segundo generador independiente: el grupo pasa a ser Z6 × Z2.
2. **6A × Z6-I sí se puede romper con (−1)^F, pero con un grupo de orden 6 siempre hay un
   taquión** (R366). En el sector torcido θ la parte derecha tiene energía −1/6 y la izquierda
   también: el estado fundamental sobrevive. Ningún desplazamiento de orden 6 lo arregla: los que
   no son triviales rompen el ajuste de niveles (una cuenta con fracciones de 1/9 y 1/6 que nunca
   suma lo que debe).
3. **El candidato prioritario de la línea hermana, 6A × (1/2, 1/2, 1/3), es taquiónico** (R367).
   El sector θ² tiene un taquión (energía −1/3) que sobrevive a la proyección. Esto vale en todo el
   espacio de módulos. Con desplazamientos de orden 12 se va el de θ², pero queda un candidato en
   θ⁴ cuya proyección no está calculada.
4. **Resultado principal: existe una versión N = 0 sin taquiones de 6A × Z6-I** (R368). Es el
   grupo cíclico de orden 12 generado por g·(−1)^F·e^{2πi p·δ}, con δ de orden 12 en la parte
   izquierda B1 (por ejemplo δ = (0, 1/4 | 0, 1/12, 1/12, 1/12)). Comprobado por código:
   * las trazas son coherentes (no dependen del camino modular) y las cuentas son enteras;
   * no hay taquiones en ningún sector y en ningún punto del espacio de módulos;
   * no queda ningún gravitino: N = 0;
   * la estructura 6A en D = 4 sigue intacta: la forma izquierda no cambia, el U(1)⁶ sigue y no
     aparecen raíces nuevas;
   * a masa cero hay **48 bosones más que fermiones**: n_B − n_F = +48.
5. **6A × Z6-II × Z2 con desplazamiento** (R369). Hay 63 desplazamientos posibles: 48 rompen el
   ajuste de niveles y 6 dan candidatos a taquión. Los otros **9** no tienen ningún candidato a
   taquión en un punto genérico. Falta la proyección (con su «torsión discreta»), los estados con
   momento derecho y n_B − n_F. Es la mejor pista para el modelo Z6-II, pero queda abierta.

**¿Y la constante cosmológica?** Sin supersimetría, la energía del vacío a un lazo ya no se anula.
Solo sabemos el recuento a masa cero, n_B − n_F = +48. Con la regla habitual (Itoyama–Taylor en
compactificaciones de Scherk–Schwarz; idea de «supersimetría desalineada» de Dienes), un exceso de
bosones sin masa empuja hacia una constante cosmológica **negativa**. Es una **idea por
comprobar**: el signo de verdad necesita la integral modular completa, y no está hecha.

| Registro | Contenido | Confianza |
|---|---|---|
| R365 | Levantamientos de espín: en Z6-II todo levantamiento de g (también g·(−1)^F) conserva una supercarga; en Z6-I y en el giro T⁴, g·(−1)^F no conserva ninguna | comprobado por código (exacto) |
| R366 | 6A × Z6-I con g·(−1)^F (orden 6): coherente, N = 0, un taquión complejo en θ (y θ⁵) de nivel −1/6; todo desplazamiento de orden 6 en B1 o es trivial (δ ∈ B1*) o rompe el ajuste de niveles; n_B − n_F = 0 a masa cero | comprobado por código |
| R367 | 6A × (1/2, 1/2, 1/3) de la línea hermana (cíclico, orden 6): taquión en θ² y θ⁴ (nivel −1/3) que sobrevive a la proyección, en todo el espacio de módulos; con desplazamientos de orden 12 queda un candidato sin proyectar en θ⁴ | comprobado por código (taquión); abierto (orden 12) |
| R368 | 6A × Z6-I con g·(−1)^F·e(p·δ) de orden 12: sectores θ coherentes y enteros, sin taquiones en ningún sector ni punto de módulos, N = 0, B1 + 6δ sin raíces, n_B − n_F = +48 a masa cero | comprobado por código + argumento físico (sectores sin palabra modular, supercargas) |
| R369 | 6A × Z6-II × Z2, h = (−1)^F e(p·δ), 2δ ∈ B1: δ = 0 devuelve el gravitino; de 63 clases δ ≠ 0, 48 rompen el ajuste de niveles, 6 tienen candidatos a taquión y 9 (δ² = 4) ninguno en un punto genérico | comprobado por código (sin proyectar, p_R = 0); abierto (proyección, p_R ≠ 0, n_B − n_F) |

## 1. Lo básico

**Supersimetría del espacio-tiempo y fermiones de la cuerda.** En el cono de luz, la parte derecha
de la cuerda heterótica tiene 8 fermiones de la hoja de mundo. Se agrupan en 4 planos complejos: el
primero es el espacio-tiempo transverso y los otros tres son los planos internos que el giro rota
los ángulos v = (v₁, v₂, v₃). Al bosonizarlos, cada estado lleva un peso r = (r₀, r₁, r₂, r₃) del
grupo SO(8): enteros en el sector NS (bosones del espacio-tiempo) y semienteros en el sector R
(fermiones). La proyección GSO se queda con los pesos de suma impar. Una **supercarga** es un peso
de espín r = (±½, ±½, ±½, ±½) con un número impar de signos menos. Sobrevive a un giro u si r·u es
entero. Para Z6-II, u = (0, 1/6, 1/3, −1/2), y r = (−½, ½, ½, ½), que tiene un signo menos, da
r·u = (1/6 + 1/3 − 1/2)/2 = 0: sobrevive. Dos pesos (las dos helicidades) son
una supersimetría N = 1 de 4D.

**Levantamiento de espín y (−1)^F.** Sobre los bosones, girar un plano 1/2 o −1/2 de vuelta es lo
mismo. Sobre los fermiones no: la diferencia es una vuelta entera, que cambia el signo de los
espinores. Por eso un mismo giro de la red tiene dos levantamientos: u = (0, v) y
u′ = (1, v) = g·(−1)^F, que difieren en una vuelta del plano del espacio-tiempo. Solo cuenta la
paridad de la suma de esos enteros.

**Energías.** En el sector torcido θ^k la parte derecha tiene energía
E_R = −½ + E_bos + r²/2 + N. Aquí E_bos = Σ_j x_j(1 − x_j)/2, con x_j la parte fraccionaria de
k·v_j, es la energía de punto cero de los bosones girados; r = q + k·u, y N es el nivel de los
osciladores. La parte izquierda tiene E_L = vacío(6A, k) + p²/2 + N_L. Para la forma 6A,
vacío(6A, 1) = −(1/24)(2 + 2/2 + 2/3 + 2/6) = −1/6. Un estado físico necesita E_L = E_R. Un taquión
es un estado físico con E < 0, de masa al cuadrado m² = 4E/α′.

## 2. R365: qué levantamientos rompen la supersimetría

`lift_table(v, w)` cuenta las supercargas de cada potencia g^k:

| giro | g | g·(−1)^F |
|---|---|---|
| Z6-II (1/6, 1/3, −1/2) | 2, 4, 4, 4, 2 | 2, 4, 4, 4, 2 (igual: N = 1) |
| Z6-I (1/6, 1/6, −1/3) | 2, 2, 4, 2, 2 | **0**, 2, 4, 2, **0** |
| T⁴ (1/6, −1/6, 0) | 4, 4, 4, 4, 4 | **0**, 4, 4, 4, **0** |
| (1/2, 1/2, 1/3) (hermana) | 0, 0, 4, 0, 0 | 0, 0, 4, 0, 0 (igual) |

**Por qué Z6-II no se deja.** Sea r = ½(s₀, s₁, s₂, s₃). Con u′ = (1, 1/6, 1/3, −1/2) hay que pedir
que s₀ + s₁/6 + s₂/3 − s₃/2 sea par. Con s₁ = s₂ = +1 y s₃ = −1 queda s₀ + 1, par con s₀ = +1:
r = (½, ½, ½, −½) tiene un solo signo menos, así que es una supercarga, y sobrevive a g·(−1)^F. La
búsqueda exhaustiva (`all_lifts_supersymmetric`) confirma que **todos** los levantamientos de Z6-II
conservan una supercarga. La
razón es el ángulo 1/2: girar +1/2 o −1/2 difiere justo en (−1)^F. Lo mismo pasa con
(1/2, 1/2, 1/3). Además, un desplazamiento de la red izquierda no toca las supercargas (tienen
momento cero). Así que **un grupo cíclico generado por un solo elemento nunca rompe la
supersimetría de 6A × Z6-II**: hace falta Z6 × Z2 (R369).

Confianza: **comprobado por código** (enumeración exacta con fracciones).

## 3. R366: 6A × Z6-I con g·(−1)^F (orden 6) tiene un taquión

**Niveles derechos** (`right_levels`). Con u′ = (1, 1/6, 1/6, −1/3) en θ: r = q + u′ con q de suma
impar equivale a q′ de suma par más (0, 1/6, 1/6, −1/3). Con q′ = 0, r²/2 = (1 + 1 + 4)/72 = 1/12,
E_bos = (5/36 + 5/36 + 2/9)/2 = 1/4 y E_R = −½ + 1/4 + 1/12 = **−1/6**, con un único estado NS.
Los sectores θ², θ³ y θ⁴ empiezan en 0. En θ³ hay 2 estados NS y 2 R, así que no hay taquión.

**Niveles izquierdos.** En θ los momentos están en B1* (B1 = A2(2) ⊕ D4(3), la parte invariante,
puramente izquierda y sin módulos). El fundamental p = 0 tiene E_L = −1/6. Coincide con E_R: es un
**taquión candidato**.

**Cálculo exacto.** `coprime_sector(Spec(), 1, −1/6)` obtiene Z(1, l) para l = 0, …, 5 con palabras
en S y T desde Z(0, 1) y Z(0, 5) (como R317). Las trazas cumplen Z(1, l) = Z(1, l + 1), no dependen
de la palabra y dan cuentas enteras. Resultado: **1 estado invariante** a nivel −1/6, un escalar
complejo taquiónico (θ y θ⁵ son conjugados), con m² = −2/(3α′). Control: con el levantamiento
supersimétrico (w = 0) el mismo código da 0 a nivel −1/6 y 32 bosones + 32 fermiones a masa cero,
como en R341.

**Ningún desplazamiento de orden 6 lo cura.** Se combina g·(−1)^F con e^{2πi p·δ}, con δ ∈ B1 ⊗ ℚ
(lo que no está en B1 se quita conjugando) y 6δ ∈ B1. Los momentos de θ pasan a B1* + δ.
* Si δ ∈ B1*, entonces B1* + δ = B1* y el taquión p = 0 sigue.
* Si no, el ajuste de niveles pide que E_L − E_R esté en (1/6)ℤ (porque g⁶ = 1 actúa en θ como
  e^{2πi·6(L₀ − L̄₀)}), es decir δ²/2 ∈ (1/6)ℤ, o sea δ² ∈ (1/3)ℤ. Pero (`shift_classes`) las
  clases de A2(2) fuera del dual tienen δ² ≡ 1/9 (mod 1/3) y las de D4(3) tienen δ² ≡ 1/6. Ninguna
  suma da 0: 1/9, 1/6 y 1/9 + 1/6 = 5/18 no son múltiplos de 1/3.

Así que **toda versión cíclica de orden 6 es taquiónica**.

**Curiosidad.** A masa cero, este modelo taquiónico tiene **n_B − n_F = 0**: por sectores
+4, +32, −26, −16, −26, +32. Hay igualdad de bosones y fermiones sin supersimetría.

Confianza: **comprobado por código**. El ajuste de niveles es un criterio estándar (Vafa, Nucl.
Phys. B273 (1986) 592; Narain–Sarmadi–Vafa, Nucl. Phys. B288 (1987) 551, para orbifolds
asimétricos).

## 4. R367: el candidato prioritario 6A × (1/2, 1/2, 1/3)

Es el modelo N = 0 de la línea hermana que gira los tres planos (red `CHOICE_HHT`, con la misma
B1 = A2(2) ⊕ D4(3)). Con (1/2, 1/2, 1/3), (−1)^F no cambia nada (R365). Los niveles derechos
negativos solo aparecen en θ² y θ⁴: −1/3, con un estado NS. A la izquierda,
vacío(6A, 2) = −(1/24)(2 + 2·4/2 + 2/3 + 2·4/6) = −1/3, y los momentos puramente izquierdos de θ²
en un punto genérico son P₂* = (π_B1 I₂)*, con normas/2 iguales a 0 (1 vector) y 1/3 (24
vectores). Así que **p = 0 da un candidato**.

**Proyección.** Con D₂ = 3 (degeneración NSV: det′(1 − g²)/|I₂*/I₂| = 9), las trazas Z(2, 0),
Z(2, 2) y Z(2, 4) valen D₂ = 3 cada una, y Z(2, 1) = Z(2, 3) = Z(2, 5) = −1 (palabras modulares).
Los estados invariantes son (3·3 − 3)/6 = **1**. **El taquión sobrevive**, en θ² y en su conjugado
θ⁴. No depende de los módulos: p = 0 está en todo punto y la parte derecha no tiene momento.

**Desplazamientos.** Los de orden 6 fallan como en R366. Los de orden 12 que cumplen el ajuste de
niveles (36 × 3888 clases) cumplen todos 2δ ∉ P₂*, pero también todos 4δ ∈ P₂*. Por tanto en θ⁴ y
θ⁸ (el elemento g⁴, de orden 3) queda un candidato sin proyectar. Su proyección necesita trazas
Z(4, 2) con g² insertado en el sector sin torcer, que nuestra maquinaria no hace porque la red fija
de g² tiene partes derechas. **Abierto.**

Confianza: **comprobado por código** (taquión de orden 6). El caso de orden 12 está **abierto**.

## 5. R368: una versión N = 0 sin taquiones de 6A × Z6-I

**El modelo.** Es el orbifold cíclico por g″ = g·(−1)^F·e^{2πi p·δ}, de orden 12, con δ ∈ (1/12)B1
tal que 6δ ∉ B1. La potencia g″⁶ = e^{2πi p·6δ} es un desplazamiento puro de orden 2. Ejemplo:
δ = (0, 1/4) en A2(2) y (0, 1/12, 1/12, 1/12) en D4(3) (`Z12_DELTA`).

**Ajuste de niveles.** Ahora hace falta δ²/2 ∈ (1/12)ℤ. Las clases de orden 12 tienen
δ² ≡ 1/12 o 1/36 (mod 1/6) en A2(2) y 1/12, 1/24 o 1/8 en D4(3). Las que suman 0 son
**1/12 + 1/12** (36 × 3888 clases). `theta_level_offsets` comprueba que E_L − E_R ≡ 0 (mod 1/12)
en θ para el ejemplo y para (1/12, 1/6 | 0, 1/12, 1/12, 1/12).

**Sin taquiones en ningún sector ni en ningún punto de módulos.**
* Solo los sectores θ^k con k = 1, 5, 7, 11 tienen niveles derechos negativos (−1/6). Ahí g″^k
  rota como g o g⁵ por (−1)^F, la red fija es B1 (puramente izquierda, sin módulos) y los momentos
  están en B1* + kδ. El taquión necesitaría p + kδ = 0, es decir δ ∈ B1*, y no lo es. El cálculo
  exacto `coprime_sector(s, 1, −1/6)` da **0 estados**: coherente, entero e independiente de la
  palabra.
* En los demás sectores (k par: rotación supersimétrica o desplazamiento puro; k = 3, 9: E_R ≥ 0)
  la energía derecha nunca es negativa, ni siquiera sumando p_R²/2 ≥ 0. Por eso vale en todo el
  espacio de módulos.

**Sin gravitino (N = 0).** g″ no conserva ninguna supercarga (R365). En el único sector con bosones
sin torcer (θ⁶, el desplazamiento) el gravitino necesitaría p = 0 ∈ Γ + 6δ, y 6δ ∉ B1. En los demás
sectores el vacío izquierdo está por encima de −1, así que α^μ₋₁|0⟩ no puede tener masa cero.

**La estructura 6A sigue intacta.** La forma izquierda 6A, la red Γ^{22,6} y el giro g no cambian.
Los bosones gauge U(1)⁶ de B1 son neutros bajo el desplazamiento. En θ⁶, los momentos puramente
izquierdos B1 + 6δ no tienen ningún vector de norma ≤ 2 (`shift_sector_norms` vacío), así que no
aparecen raíces nuevas y el modelo sigue sin raíces. D = 4.

**n_B − n_F a masa cero** (`massless_supertrace`, punto genérico): +4 (sin torcer), +20 en cada
uno de θ, θ⁵, θ⁷ y θ¹¹, −8 en θ², θ³, θ⁹ y θ¹⁰, −2 en θ⁴ y θ⁸ y 0 en θ⁶. Total **+48**. Por
ejemplo, θ solo tiene 40 bosones y 20 fermiones invariantes. Cómo se obtiene: las trazas con
mcd(k, l, 12) = 1 salen de palabras modulares. Las que tienen k y l pares son 0, porque g″^k y g″^l
conservan una supercarga común. Las de la familia del 3 (k o l múltiplo de 3 con uno impar) son
cero por tres razones distintas: (i) en θ³ y θ⁹ la parte derecha sin masa tiene 2 estados NS y
2 R; (ii) las inserciones sin torcer Z(0, 3) y Z(0, 9) dan tr₂₄(g³) × (Σ_V − Σ_S) = 8 × 0 = 0;
(iii) θ⁶ no tiene vectores de norma 2. Controles: el modelo supersimétrico da 0 en cada sector, y
Z(0, 1) de la maquinaria coincide con el cálculo directo (12).

**Constante cosmológica.** Solo calculamos n_B − n_F = +48 a masa cero. El signo de la energía del
vacío a un lazo necesita la integral modular sobre todo el espectro, que **no está hecha**. Como
**idea por comprobar**: en compactificaciones de Scherk–Schwarz Λ va como (n_F − n_B)/R⁴
(Itoyama–Taylor, 1987, cita de memoria). Aquí no hay radio grande, pero esa regla apunta a Λ < 0.

Confianza: **comprobado por código** (sectores θ^k con k primo con 12: exactos y con el control de
independencia de palabra; recuentos a masa cero) + **argumento físico** (supercargas comunes, el
sector θ⁶ y las inserciones de la familia del 3, cada una calculada a mano en el código). El ajuste
de niveles de los sectores que no salen de palabras se apoya en el criterio de Vafa para el
generador (literatura), no en un cálculo explícito.

## 6. R369: 6A × Z6-II necesita Z6 × Z2

Como ningún elemento cíclico rompe la supersimetría de Z6-II (R365), seguimos el modelo de
SO(16) × SO(16): un segundo generador h = (−1)^F·e^{2πi p·δ} con 2δ ∈ B1, que conmuta con g.

* **δ = 0 no sirve.** El sector torcido por h tiene momentos Γ y el GSO derecho al revés. Ahí vive
  α^μ₋₁|p = 0⟩ con un espinor de la otra clase invariante bajo g: es un gravitino, y la
  supersimetría vuelve (el mismo fenómeno que E8 × E8/(−1)^F). Con δ ∉ B1 el gravitino necesitaría
  p = 0 ∈ Γ + δ, y no está.
* **Clases de δ** (`z6ii_h_sector`, las 63 clases no nulas de (½B1)/B1, en un punto genérico y
  solo con momentos puramente izquierdos P_k* + δ, donde P_k = π_B1(Γ ∩ ker(g^k − 1))):
  * 48 clases tienen δ² semientero y rompen el ajuste de niveles del sector h, que pide
    δ² ∈ ℤ;
  * 3 clases con δ² = 1 dan candidatos en h (−1/2) y en g²h y g⁴h (−1/6);
  * 3 clases con δ² = 3 dan candidatos en g²h y g⁴h;
  * **9 clases con δ² = 4, por ejemplo δ = (0, ½ | 0, ½, ½, ½), no dan ningún candidato** en
    ningún sector g^k h, con el ajuste de niveles cumplido.

**Lo que falta.** La proyección completa de Z6 × Z2 depende de una torsión discreta (un signo) y no
sale de las palabras modulares desde el sector sin torcer. Los estados del sector h con p_R ≠ 0
dependen de los módulos: en algunas regiones podrían aparecer taquiones, como en Scherk–Schwarz a
radio pequeño. Y n_B − n_F no está calculado. Para las 9 clases buenas, lo que tenemos es un
**candidato sin taquiones en un punto genérico (sin proyectar)**: **abierto**, y la mejor pista para
una versión N = 0 estable del modelo principal.

## 7. Qué significa para el objetivo

* **Existen** versiones estables (sin taquiones) y sin supersimetría de un modelo 6A en D = 4, sin
  tocar la forma 6A ni el giro: 6A × Z6-I con g·(−1)^F·e(p·δ) de orden 12 (R368). El orden 12 usa
  solo los primos 2 y 3.
* El modelo principal Z6-II resiste más: hace falta el grupo Z6 × Z2 de SO(16) × SO(16), y la mejor
  pista (R369) está a medio calcular.
* Los modelos N = 0 «con ángulos» (R367) son taquiónicos con grupo cíclico de orden 6.

**Siguiente paso.**
1. Programar las trazas con inserciones cuya red fija tiene partes derechas (Z(0, g²) con I₂
   indefinida). Con eso se cierran la proyección de θ⁴ en R367 y la de Z6 × Z2 en R369.
2. El espectro sin masa de R368 por representaciones: cargas U(1)⁶ y quiralidad.
3. La integral modular de la constante cosmológica de R368.

## Referencias

* L. Alvarez-Gaumé, P. Ginsparg, G. Moore, C. Vafa, «An O(16) × O(16) heterotic string», Phys.
  Lett. B171 (1986) 155.
* L. J. Dixon, J. A. Harvey, «String theories in ten dimensions without spacetime supersymmetry»,
  Nucl. Phys. B274 (1986) 93.
* C. Vafa, «Modular invariance and discrete torsion on orbifolds», Nucl. Phys. B273 (1986) 592.
* K. S. Narain, M. H. Sarmadi, C. Vafa, «Asymmetric orbifolds», Nucl. Phys. B288 (1987) 551.
* H. Itoyama, T. R. Taylor, Phys. Lett. B186 (1987) 129 (Λ en Scherk–Schwarz; cita de memoria).
* K. R. Dienes, «Modular invariance, finiteness, and misaligned supersymmetry», Nucl. Phys. B429
  (1994) 533 (cita de memoria).
* S. Abel, K. R. Dienes, E. Mavroudi, construcción fenomenológica de cuerdas heteróticas sin
  supersimetría (Phys. Rev. D, 2015; cita de memoria, sin número arXiv comprobado).
