# R335–R339 · De 6D a 4D en un toro torcido: ¿basta «único en 6D + un 2-toro girado»?

Registros R335–R339. Autor `opus-5.5-high`, 16 de diciembre de 2026. Continúa
[core-11.md](core-11.md) (R310–R314: 6A es la única forma sin raíces en D = 6),
[core-12.md](core-12.md) (R315–R319: el modelo 6A × Z6-II en 4D),
[rootless-6a.md](rootless-6a.md) y [rootless-spectrum.md](rootless-spectrum.md) (R185–R198: el
modelo 6A de 6D). Solo usamos los primos 2 y 3. Código:
[`src/strings4d/core_fifteen.py`](../src/strings4d/core_fifteen.py); pruebas:
[`tests/test_core_fifteen.py`](../tests/test_core_fifteen.py) (5 rápidas, unos 15 s, y una lenta con
`STRINGS4D_SLOW=1`, un minuto largo).

## Resumen para todos

**La idea que queríamos probar.** Sabemos (R310–R311) que en seis dimensiones hay un único modelo
«sin raíces»: el 6A. Su espacio interno se comporta como una superficie K3, una forma de cuatro
dimensiones reales muy rígida. La propuesta del propietario es que nuestro universo sea ese modelo
de 6D con dos dimensiones más enrolladas en un toro, la superficie de un donut. Si el toro es
plano y no se gira, salen dos supersimetrías en 4D (N = 2), y con N = 2 las partículas vienen
siempre en pares izquierda-derecha: no hay quiralidad, y por tanto no hay familias como las del
Modelo Estándar. Para conseguir quiralidad hay que identificar los puntos del toro girados un
ángulo de 1/k de vuelta (k = 2, 3 o 6): eso es T²/Z_k.

**La condición de supersimetría (aviso de Astra, incorporado).** El giro del toro, por sí solo,
rompe toda la supersimetría. Para que quede exactamente una (N = 1) hay que girar a la vez la K3
en sentido contrario, de forma que el producto «forma de volumen de K3 × dz del toro» no cambie.
Lo comprobamos contando espinores (R336): el giro debe rotar los dos planos de la K3 con una
diferencia de ángulos de ±1/k.

**Lo que sale (en palabras llanas).**

1. **El modelo 4D que ya teníamos (6A × Z6-II, R317) no es «6D único + toro girado».** Su giro de
   orden 6 mueve los tres planos a la vez (1/6, 1/3 y 1/2 de vuelta). Ningún elemento de orden 6
   deja un plano quieto. Solo lo hacen su cuadrado (orden 3) y su cubo (orden 2). Por eso sus
   «padres de 6D» son un modelo de K3 con simetría Z3 (forma 1⁶3⁶, 6 puntos fijos) y otro con Z2
   (forma 1⁸2⁸, 8 puntos fijos), no el 6A (2 puntos fijos). *Comprobado por código.*
2. **El 6A de 6D en T²/Z_k, sin líneas de Wilson, no da ningún modelo consistente** dentro de la
   clase que hemos podido recorrer entera. Con k = 2 y k = 6 no existe ninguna simetría de la red
   que haga el giro (el pegado de la red lo impide). Con k = 3 existen 4608 candidatas, y
   **ninguna cumple el ajuste de niveles**, la condición de consistencia básica de la cuerda
   cerrada. Ninguna, de hecho, la cumple ni siquiera para el propio giro h. *Comprobado por código.*
3. **Por qué falla**, con una imagen: girar el toro es como girar un trozo de K3 × T². En la cuerda
   heterótica ese giro hay que compensarlo en el sector gauge («incrustación gauge»). Aquí el único
   sector gauge que podría compensarlo es el SO(8) de nivel 3 del modelo de 6D (R197). Su red es
   demasiado «gruesa»: todos sus desplazamientos de orden 3 tienen norma múltiplo de 2/3, y el giro
   pide un resto de 2/9. *Comprobado por código + argumento aritmético.*
4. **Conclusión física.** «Único en 6D + un paso simple» no funciona en su forma más directa. Lo que
   sí funciona (R302, R317) es lo contrario: un único giro de orden 6 que mezcla la K3 y el toro.
   Ese modelo nace en 4D: su unicidad es la de los ángulos Z6-II, no la del 6A de 6D. Caminos que
   siguen abiertos: líneas de Wilson discretas, desplazamientos gauge de orden 6 o 9 (que cambian
   el modelo de 6D), o giros de la K3 con raíces duodécimas de la unidad (R336). *Idea por
   comprobar.*

| Registro | Contenido | Confianza |
|---|---|---|
| R335 | En Z6-II solo g² (orden 3, fija el plano 3) y g³ (orden 2, fija el plano 2) fijan un plano. En la red de R302 sus formas izquierdas son 1⁶3⁶ y 1⁸2⁸, y sus redes invariantes ((10, 2), det 729; (14, 2), det 64) se parten en U ⊕ U. El modelo 6A × Z6-II es «Z3 de 6D en T²/Z2» = «Z2 de 6D en T²/Z3», no el 6A de 6D en T²/Z_k | comprobado por código (exacto) + literatura (Nikulin 1.13.5) |
| R336 | Con el giro de 6A, (1/6, 1/6, 0) en la estructura J_A, sobrevive N = 2. Un giro desnudo del toro lo rompe todo (N = 0). N = 1 exactamente cuando h gira los dos planos derechos de la K3 con α₁ − α₂ = ±1/k (Ω_K3 → e^{∓2πi/k}Ω_K3). Módulo g quedan 1 (k = 2) o 2 (k = 3, 6) clases con raíces sextas, más clases con raíces duodécimas | comprobado por código (exacto) |
| R337 | Búsqueda de h por bloques en el conmutante de g (completa en K2, K3 y G1; 16 formas en G6 por k; T con giro derecho 1/k). k = 2 y k = 6: ninguna. k = 3: 8 formas de G6 × 192 compleciones (× 3 giros izquierdos del toro = 4608) | comprobado por código (exacto) |
| R338 | Ninguna de las 4608 candidatas con k = 3 ajusta niveles (falla ya h solo). Los desplazamientos gauge de orden 3 en el Cartan de SO(8)₃ no cambian la condición módulo 1. No hay T²/Z_k N = 1 del 6A de 6D en esta clase, así que no hay espectro que calcular | comprobado por código (exacto en fracciones; ángulos redondeados a 1/12) |
| R339 | Todo Z6 × Z_k con N = 1 contiene elementos con el giro Z6-II (g⁴h para k = 2, g³h para k = 3). El modelo de R302 es la elección cíclica «diagonal». Veredicto: la unicidad de 6D no se transporta a 4D con un toro torcido simple; la de 4D está en los ángulos Z6-II | deducción a partir de R335–R338 |

## 1. Lo básico

**Red de Narain y giros.** En la cuerda heterótica en el cono de luz, los momentos internos viven
en una red par y autodual Γ^{22,6}: 22 direcciones izquierdas y 6 derechas (tres planos complejos).
Un orbifold toma una simetría de esa red y se queda con los estados invariantes, añadiendo
«sectores torcidos». El giro derecho manda sobre la supersimetría. Si gira los planos por ángulos
v = (v₁, v₂, v₃), en fracciones de vuelta, cada supercarga de peso r = (±½, ±½, ±½) gana la fase
e^{2πi r·v}. Sobreviven las que tienen fase 1.

**Ejemplos con números.** El giro 6A de la K3 es v = (1/6, −1/6, 0). Para r = (½, ½, ±½),
r·v = 1/12 − 1/12 = 0: sobreviven dos (N = 2), como en un modelo de 6D sobre un toro. Un giro
desnudo del toro, v = (0, 0, 1/3), da r·v = ±1/6 ≠ 0 para toda r: ninguna sobrevive. Z6-II,
v = (1/6, 1/3, −1/2), da para r = (½, ½, ½) la suma (1/6 + 1/3 − 1/2)/2 = 0: sobrevive una
(N = 1).

**Forma de ciclos.** Para un giro de orden 6 sobre 24 bosones izquierdos, ∏ d^{m_d} dice cuántos
ciclos de cada longitud d hay. 6A = 1²2²3²6²: 2·1 + 2·2 + 2·3 + 2·6 = 24. Al elevar a una
potencia, los ciclos se rompen: g² convierte cada 2-ciclo en dos 1-ciclos y cada 6-ciclo en dos
3-ciclos, y queda 1⁶3⁶ (6 + 18 = 24). g³ deja 1⁸2⁸ (8 + 16 = 24).

**Puntos fijos de K3 (R210).** Un automorfismo simpléctico de K3 de orden N tiene 24/σ(N) puntos
fijos, donde σ(N) es la suma de los divisores de N. σ(2) = 1 + 2 = 3, así que 24/3 = 8. σ(3) =
1 + 3 = 4, así que 24/4 = 6. σ(6) = 1 + 2 + 3 + 6 = 12, así que 24/12 = 2. El 24 es la
característica de Euler de K3.

**Ajuste de niveles.** En el sector torcido por un elemento x de orden n, toda la energía
L₀ − L̄₀ tiene que ser múltiplo de 1/n. Si no, la suma sobre sectores no es invariante modular y
el modelo no existe. Para el estado fundamental: E_L = −1 + ¼ Σ t(1 − t), sumando sobre los
autovalores e^{2πit} del giro en los 24 bosones izquierdos. Por ejemplo, un par complejo girado
1/3 aporta 2·(1/3)(2/3)/4 = 1/9. E_R se calcula igual, con los fermiones derechos (Vafa;
Narain–Sarmadi–Vafa).

## 2. R335: el modelo 6A × Z6-II no es 6A de 6D sobre un toro

Para que un modelo de 4D sea «un modelo de 6D sobre un toro», tiene que haber un elemento del grupo
que deje quieto un plano derecho (el toro) y actúe en los otros dos como el giro de 6D. En Z6-II,
con v = (1/6, 1/3, −1/2), las potencias θʲ giran (j/6, j/3, −j/2) módulo 1:

| j | giro | orden | plano fijo |
|---|---|---|---|
| 1, 5 | (1/6, 1/3, 1/2), (5/6, 2/3, 1/2) | 6 | ninguno |
| 2, 4 | (1/3, 2/3, 0), (2/3, 1/3, 0) | 3 | el 3 |
| 3 | (1/2, 0, 1/2) | 2 | el 2 |

**No hay ningún elemento de orden 6 que fije un plano.** Leemos los padres en la red explícita de
R302 (`z6ii_parents`):

| potencia | forma izquierda (24) | red invariante: signatura, det, ℓ | ¿U ⊕ U? |
|---|---|---|---|
| g | 1²2²3²6² (6A) | (6, 0), 3888, 5 | no (definida) |
| g² | 1⁶3⁶ | (10, 2), 729 = 3⁶, 6 | sí: 12 ≥ 3 + 6 y 10 ≥ 3 + 6 |
| g³ | 1⁸2⁸ | (14, 2), 64 = 2⁶, 6 | sí |

Aquí ℓ es el número mínimo de generadores del grupo discriminante (el «sobrante» L*/L), y el
criterio de Nikulin (cor. 1.13.5, literatura) dice que una red par indefinida de rango ≥ 3 + ℓ
contiene un plano hiperbólico U. Se aplica dos veces. Así que R317 se puede leer de dos formas:
como el modelo K3/Z3 de 6D (forma 1⁶3⁶, 6 puntos fijos) en T²/Z2, o como el modelo K3/Z2 de 6D
(1⁸2⁸, 8 puntos fijos) en T²/Z3. **Nunca como el 6A de 6D en T²/Z_k.** Confianza: comprobado por
código (exacto) + literatura (Nikulin).

## 3. R336: qué giros del toro dejan exactamente N = 1

Sea h el nuevo generador: gira el plano derecho del toro 1/k y los dos planos derechos de la K3
(W₁ y W₂) ciertos ángulos α₁ y α₂. Los medimos en la estructura compleja J_A de cada factor A2 de
la red, en la que g gira (1/6, 1/6, 0). `n_susy` cuenta las supercargas del grupo ⟨g, h⟩ sobre
los pesos del 4 de SU(4), con el mejor signo de levantamiento a Spin(6) para cada generador.
Recorremos α₁, α₂ ∈ (1/12)ℤ (`right_class_census`):

* g solo: N = 2. g con el toro girado y la K3 quieta: **N = 0** (el aviso de Astra).
* N = 1 **exactamente** cuando α₁ − α₂ = ±1/k (mód 1). Es la fase compensadora:
  Ω_K3 → e^{∓2πi/k}Ω_K3 y dz → e^{±2πi/k}dz, y Ω_K3 ∧ dz no cambia. En Z6-II es
  1/3 − 1/2 = −1/6, como en el aviso.
* Módulo g (que suma 1/6 a los dos ángulos), con raíces sextas de la unidad: **una clase para
  k = 2** (W₁ girado 1/2) y **dos para k = 3 y k = 6** (W₁ girado −1/k, o W₂ girado +1/k). Hay
  además 1, 2 y 2 clases con raíces duodécimas (h² ≈ g en un plano). Esas no las exploramos.

Los grupos resultantes son los Z6 × Z_k «de libro» con N = 1: v_g = (1/6, −1/6, 0) y
v_h = (−1/k, 0, 1/k), de órdenes 12, 18 y 36. Confianza: comprobado por código (exacto).

## 4. R337: buscar h en la red

**La red.** Γ^{22,6} = Γ^{20,4} ⊕ T, con Γ^{20,4} el modelo de 6D de R196 pegado a partir de
K2 = D4(3) (g = −1), K3 = A2 ⊗ D4 (g = ω), G6 = A2 ⊗ (U ⊕ U(2)) (g = giro de 60°; lleva los
dos planos derechos de la K3) y G1 = D4(3) (g = 1; es el Cartan del SO(8)₃ de R197). T = A2 ⊕
A2(−1), pegados por sus partes 3, es el toro hexagonal Γ^{2,2}. Comprobado: par, det 1,
signatura (22, 6).

**Por qué basta buscar por bloques.** h tiene que conmutar con g, así que conserva sus
autoespacios. K2 (autovalor −1), K3 (ω) y G6 (ζ₆) no se pueden mezclar. Solo G1 y T comparten
autovalor (1), y mezclarlos es poner líneas de Wilson. Eso lo dejamos fuera. En cada bloque:

* K2 y G1: O(D4(3)) = W(F4), de orden 1152 (todo el grupo).
* K3: el centralizador de ω ⊗ 1 en O(A2 ⊗ D4). PARI (`qfauto`) da |O| = 6912, y el centralizador
  tiene 3456 elementos, justo los R60ᵐ ⊗ w (w ∈ W(F4)). Es todo el grupo.
* G6: (R60ᵐ ⊗ σ₁) ⊕ (1 ⊗ σ₂), con σ ∈ O(U) = {1, −1, intercambio, −intercambio}, filtradas por
  R336. Salen 16 formas por cada k. **Esta es la única restricción de la búsqueda.**
* T: giro derecho 1/k y giro izquierdo m_L/6, con la paridad que pide el pegado.

h preserva la red si y solo si respeta los cuatro pegados (partes 2 y 3 de los discriminantes).
Lo comprobamos en las bases 𝔽_p de cada grupo discriminante (`commutant_solutions`).

**Resultado.**

* **k = 2 y k = 6: ninguna solución** en las 16 formas. Una potencia impar en G6 actúa como −1
  sobre parte de su grupo 3, y eso obliga en K2 a un único compensador. Ese compensador no encaja,
  a través de G1, con ninguna elección de K3.
* **k = 3: 8 de las 16 formas tienen 192 compleciones cada una.** Hay 1 que no toca las raíces de
  SO(8) (h_K3 = h_G1 = 1). Con los 3 giros izquierdos posibles de T salen 4608 candidatas. Una
  de ellas, ya pasada a la red, es una isometría entera que conmuta con g.

Confianza: comprobado por código (exacto). La búsqueda es completa salvo en G6, donde hay más
elementos del conmutante (con entradas en ℤ[ω] o mezclando U y U(2)).

## 5. R338: ninguna candidata ajusta niveles

`vacuum_census(3)` recorre las 4608 candidatas y los 17 elementos no triviales g^a h^b de cada una:
**ninguna pasa**, y **ninguna pasa ni siquiera para h solo**. Controles: el mismo test da «pasa»
en las cinco potencias del modelo Z6-II de R302 y en todos los g^a de aquí (el modelo de 6D).

**La cuenta, en el caso más simple** (G6 = R60⁴ en W₁, K2 = 1, raíces intactas). h gira un par
izquierdo de G6 1/3 y, como mucho, el par izquierdo del toro. Cada par aporta 1/9 a E_L, así que
E_L = −1 + 1/9 o −1 + 2/9. Para un elemento de orden 3 hace falta E_L ∈ (1/3)ℤ, igual que las
energías derechas {0, 1/3, 2/3}. Haría falta que el número de pares girados fuera múltiplo de 3,
y aquí es 1 o 2.

**¿Lo arregla un desplazamiento gauge?** El único retículo fijo por g y por h es G1 = D4(3), el
Cartan de SO(8)₃. Un desplazamiento δ de orden 3 es δ = c/3 con c en D4(3). Su norma es
δ² = 3·(c·c)_{D4}/9 = (c·c)_{D4}/3 ∈ (2/3)ℤ, porque D4 es par. Entonces n·b²δ²/2 es entero para
todo elemento (n = 3 o 6): **el desplazamiento no cambia nada módulo 1** (`shifts_do_not_help`).
En el lenguaje habitual de orbifolds simétricos, el giro (1/3, −1/3) del trozo T²₁ × T² pide una
incrustación con V² ≡ v² = 2/9 (mód 2/3), y aquí todos los V² son ≡ 0. Confianza: comprobado por
código + argumento aritmético.

**Consecuencia.** En esta clase (sin líneas de Wilson, G6 en las 16 formas) no hay ningún T²/Z_k
N = 1 del modelo 6A de 6D. **No hay espectros ni quiralidades que tabular.** El único modelo N = 1
consistente de la familia sigue siendo el cíclico Z6-II de R317, que en un punto genérico es
vectorial (cero familias netas).

## 6. R339: Z6-II está dentro, pero como elección cíclica

En Z6 × Z_k con v_g = (1/6, −1/6, 0) y v_h = (−1/k, 0, 1/k) hay elementos con el giro Z6-II
(`z6ii_like_elements`): para k = 2, g h, g² h, g⁴ h y g⁵ h. Por ejemplo, g⁴h gira
(4/6 − 1/2, −4/6, −1/2) ≡ (1/6, 1/3, 1/2). Para k = 3 están g³h, g⁵h y otros dos, y para k = 6, 12.
Así que el modelo de R302 es «un solo elemento Z6-II» en vez de «6A de 6D × un toro girado». Allí
la acción izquierda 6A reparte el giro sobre los 22 bosones izquierdos, y eso hace de incrustación
gauge y permite el ajuste de niveles.

**Veredicto.** «Único en 6D + un 2-toro girado» no da una historia natural de 4D en su forma
directa: el 6A de 6D no admite el giro sin otros ingredientes. La unicidad que tenemos en 4D está
en los ángulos Z6-II y en un giro que mezcla la K3 y el toro desde el principio. Confianza:
deducción a partir de R335–R338.

## 7. Qué es conocido y qué es nuestro

**Conocido (literatura):** la condición de supersimetría de los orbifolds Z_N × Z_M y sus vectores
de giro (Font, Ibáñez, Quevedo, Phys. Lett. B217 (1989) 272, no releído); la prescripción de Vafa
y las degeneraciones NSV (Vafa, Nucl. Phys. B273 (1986) 592; Narain, Sarmadi, Vafa, Nucl. Phys.
B288 (1987) 551, no releídos); la necesidad de incrustación gauge con V² ≡ v² (estándar en
orbifolds heteróticos simétricos); el criterio de Nikulin (Math. USSR Izv. 14 (1980) 103, cor.
1.13.5); el contaje de puntos fijos 24/σ(N) (R210).

**Nuestro** (sin búsqueda en la literatura): que los padres de 6D de 6A × Z6-II son Z3 y Z2 y no 6A;
la búsqueda en el conmutante y su obstrucción para k = 2 y 6; el censo de ajuste de niveles con
k = 3, y el argumento de que el SO(8)₃ no puede hacer de incrustación gauge.

## 8. Lo que no está hecho

* Elementos de G6 fuera de las 16 formas (entradas en ℤ[ω], mezcla de U y U(2)) y las clases con
  raíces duodécimas de R336.
* Líneas de Wilson discretas: mezclar G1 con T, o pegar T al resto de la red.
* Desplazamientos gauge de orden 6 o 9. Hacen que el grupo contenga un desplazamiento puro, y por
  tanto cambian el modelo de 6D de partida.
* Para los padres de 6D de R335 (Z3 y Z2), si tienen raíces (grupo gauge no abeliano en 6D).

## Siguiente paso

1. Líneas de Wilson discretas con k = 3: buscar h en O(G1 ⊕ T) (mezclando el Cartan de SO(8) con
   el toro) y repetir el censo. Si alguna ajusta niveles, calcular su espectro y su quiralidad
   (los grupos no cíclicos necesitan trazas Z(x, y) con ⟨x, y⟩ no cíclico).
2. Recorrer el conmutante completo de g en G6 (red hermítica sobre ℤ[ω] de signatura (2, 2)) para
   k = 2 y 6.
3. Para la línea de D = 4: si (1) y (2) fallan, la afirmación «el 6A de 6D no se compactifica a
   N = 1 en ningún T²/Z_k» sería un resultado fuerte a favor de que la unicidad viva en 4D
   (ángulos Z6-II).

## Referencias

* L. E. Ibáñez, J. Mas, H.-P. Nilles, F. Quevedo, Nucl. Phys. B301 (1988) 157; A. Font, L. E.
  Ibáñez, F. Quevedo, Phys. Lett. B217 (1989) 272 (orbifolds Z_N × Z_M; citados de memoria, no releídos).
* C. Vafa, Nucl. Phys. B273 (1986) 592; K. S. Narain, M. H. Sarmadi, C. Vafa, Nucl. Phys. B288
  (1987) 551 (no releídos).
* V. V. Nikulin, Math. USSR Izv. 14 (1980) 103, cor. 1.13.5.
* Para R185–R198, R210, R302, R310–R319: [rootless-6a.md](rootless-6a.md),
  [rootless-spectrum.md](rootless-spectrum.md), [core-9.md](core-9.md), [core-11.md](core-11.md),
  [core-12.md](core-12.md).
