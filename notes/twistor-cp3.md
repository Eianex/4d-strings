# R450–R454 · El CP³ de Penrose y los tres planos internos: ¿la misma cosa vista de otra forma?

Registros R450–R454. Autor `opus-5.5-high`, 16 de diciembre de 2026. Continúa la línea de
twistores de [R140–R145](twistor-link.md) y [R146–R149](twistor-k3.md). Solo usamos los primos 2
y 3 en la física; Z₃ y Z₄ aparecen como controles. Todo el cálculo está en
[`src/strings4d/twistor_cp3.py`](../src/strings4d/twistor_cp3.py) y
[`tests/test_twistor_cp3.py`](../tests/test_twistor_cp3.py) (11 pruebas, menos de un segundo).
Es aritmética exacta con fracciones, salvo dos comprobaciones numéricas con matrices, con una
tolerancia de 10⁻⁹.

## Resumen divulgativo

**Lo básico.**

* **Números complejos y planos.** Un número complejo z = x + iy es un punto de un plano. Por
  eso «3 dimensiones complejas» son 3 planos, es decir, 6 dimensiones reales.
* **Nuestro espacio interno.** La cuerda vive en 10 dimensiones: 4 son nuestro espacio-tiempo
  y 6 son internas y diminutas. En nuestros modelos esas 6 forman un **toro** T⁶, como una caja
  cuyas caras opuestas están pegadas, partido en 3 planos complejos. Lo «doblamos» con un giro de
  orden 6, lo que se escribe T⁶/Z₆. El giro rota cada plano un ángulo, en fracciones de vuelta:
  (1/6, 1/3, −1/2) en el modelo Z₆-II y (1/6, 1/6, −1/3) en Z₆-I. Los ángulos suman 0. Esa es la
  condición de «Calabi–Yau», que conserva una supersimetría. El espacio es plano salvo en los
  puntos fijos del giro, donde tiene picos.
* **CP³ (el espacio proyectivo complejo).** Se toman 4 números complejos (Z₀, Z₁, Z₂, Z₃), sin
  ser todos cero, y se identifican los que son proporcionales: Z ~ λZ. Quedan 4 − 1 = 3
  dimensiones complejas, o 6 reales. Es compacto y está **curvado positivamente**, como una
  esfera. La esfera ordinaria es CP¹.
* **Twistor (Penrose).** Un twistor es un punto de CP³ (de hecho, de la versión con signatura de
  Minkowski). Un punto del espacio-tiempo corresponde a una **recta** CP¹ dentro de CP³, y un
  rayo de luz a un **punto**. Funciona en 4 dimensiones y no en otras (R140).
* **K3.** Es la superficie compacta más sencilla que está curvada pero tiene «curvatura media
  cero» (es Ricci-plana). Tiene 4 dimensiones reales, y su número de Euler es 24: el mismo 24 de
  la cuerda.
* **Espacio de twistores de una superficie, Z(M).** A cada punto de una superficie M de
  4 dimensiones se le cuelga una esfera CP¹: la de todas las formas de ver ese punto como un
  plano complejo doble. Así sale un espacio de 4 + 2 = 6 dimensiones reales (Atiyah, Hitchin y
  Singer, 1978). Por ejemplo, el de la esfera S⁴ es justamente CP³.

**La pregunta del propietario.** ¿Los 3 planos complejos internos y el CP³ de Penrose son la
misma cosa, o solo comparten el número 6?

**La respuesta, en cinco frases.**

1. **No son el mismo espacio** (comprobado por código + literatura). CP³ tiene número de Euler 4
   y está curvado positivamente. Nuestros T⁶/Z₆ tienen número de Euler 48 y son planos (sus
   «Calabi–Yau» resueltos tienen curvatura media cero). Sus «agujeros» (números de Hodge) no se
   parecen en nada.
2. **Pero hay un vínculo exacto y estándar, y no es una coincidencia** (comprobado por código +
   matemática estándar). CP³ es el **espacio de todas las formas de partir el R⁶ interno en
   3 planos complejos** (con una orientación fijada). Elegir nuestros 3 planos es elegir un
   punto de CP³. El giro de orden 6 mueve CP³ y deja fijo ese punto, y alrededor de él gira CP³
   exactamente con los mismos ángulos (1/6, 1/3, −1/2). Es así porque las 4 coordenadas de CP³
   son las 4 componentes de un **espinor** de las rotaciones de R⁶: «4 complejas = espinor de
   6 reales».
3. **Esto explica la relación con las 4 dimensiones del espacio-tiempo** (comprobado por código +
   literatura; la lectura es un argumento físico). El CP³ de Penrose es el espacio de espinores
   del grupo conforme del espacio-tiempo de dimensión D, que actúa en D + 2 = 6 dimensiones. El
   CP³ interno es el de espinores de las rotaciones de las 10 − D = 6 dimensiones internas.
   **D + 2 = 10 − D solo si D = 4.** Solo entonces los dos grupos coinciden en su versión compleja
   (los dos son SL(4, ℂ)). Es la misma simetría que tiene la teoría N = 4 de Yang–Mills y que usa
   la cuerda de twistores de Witten. Allí las 6 dimensiones internas aparecen en las 4 direcciones
   «fermiónicas» de CP^{3|4}, no en el CP³ visible.
4. **El giro Z₆-II sí encaja con un espacio de twistores; Z₆-I no** (comprobado por código).
   Tomamos un giro de 2 planos, (a, b), y lo «subimos» al espacio de twistores. La esfera colgada
   gira el ángulo a + b, así que los tres ángulos son (a, b, a + b). Para que sumen 0 (la
   condición Calabi–Yau) hace falta que a + b valga 0 o 1/2. Con a = 1/6 y b = 1/3 sale
   (1/6, 1/3, 1/2) = Z₆-II, porque girar −1/2 o +1/2 de vuelta es lo mismo. En cambio
   (1/6, 1/6) da (1/6, 1/6, 1/3), cuya suma no es 0: Z₆-I no es una subida de twistores.
5. **Z₆-II es una familia de K3 sobre una esfera, igual que el espacio de twistores de K3, pero
   «retorcida» de forma distinta** (comprobado por código + literatura). T⁶/Z₆-II se puede ver
   como (K3 × T²)/Z₂, una construcción de tipo Borcea–Voisin. Al proyectar sobre el tercer plano
   queda una esfera T²/Z₂ con una K3 encima de cada punto. El espacio de twistores de K3 también
   es «K3 sobre una esfera», y los dos tienen número de Euler 48. Pero los twistores no son
   Kähler (Hitchin, 1981) ni Calabi–Yau, y Z₆-II sí. El 48 tampoco es especial: el control Z₄
   también da 48.

**Veredicto llano.** No es «el mismo espacio visto de otra forma»: CP³ y T⁶/Z₆ son geometrías
distintas. Tampoco es una pura coincidencia del 6. Hay un hecho matemático preciso: **CP³ es el
espacio de las orientaciones complejas posibles de nuestros 3 planos**, y su simetría coincide
con el grupo conforme del espacio-tiempo **solo en D = 4**. Esto es conocido: es la simetría de
la teoría N = 4 y de la cuerda de twistores. Lo nuevo y modesto para nuestra línea es que, entre
nuestros dos giros, solo **Z₆-II** es compatible con la subida de twistores. Ninguna de estas
cosas **deduce** D = 4 ni los ángulos. Confianza: alta en los cálculos; media-baja en que la
lectura física lleve a algo más.

| Registro | Contenido | Estado |
|---|---|---|
| R450 | Topología: CP³ (Betti 1,0,1,0,1,0,1; χ = 4; Fano) frente a T⁶/Z₆-I (h¹¹, h²¹) = (29, 5) y Z₆-II (35, 11), χ = 48; Z(K3) ≅ K3 × S², Betti (1,0,23,0,23,0,1), χ = 48; el 48 lo comparte también Z₄ (31, 7). No son el mismo espacio | comprobado por código (exacto) + literatura |
| R451 | Subida de twistores: 6A actúa trivialmente sobre las esferas de Z(K3), fija 2 rectas twistoriales, ángulos (1/6, −1/6, 0), χ_cuerda(Z(K3)/6A) = 48. Una rotación (a, b) de ℂ² sube a (a, b, a + b) en ζ = 0; es SU(3) solo si a + b ∈ {0, 1/2}: Z₆-II y Z₄ sí; Z₆-I y Z₃ no | comprobado por código (coordenadas explícitas) |
| R452 | T⁶/Z₆-II = (K3_{Z₃} × T²)/Z₂ (Borcea–Voisin) con r = 14, a = 6 (curva fija de género 1 + 4 rectas). La traza de Lefschetz de la involución da 8, y eso es consistente con (35, 11). Es una fibración en K3 sobre T²/Z₂ = P¹, como Z(K3) → P¹, pero con K trivial frente a K_Z de grado −4 en las rectas | comprobado por código (consistencia) + literatura |
| R453 | CP³ = SO(6)/U(3) = estructuras complejas ortogonales de R⁶ = espinores puros proyectivos de Spin(6) = SU(4). El giro v fija los 4 espinores propios (pesos 0, 1/6, 1/3, −1/2 para Z₆-II), y el tangente en J tiene exactamente los ángulos v. Solo 2 de los 4 puntos fijos son de tipo SU(3). Z₆-I fija 2 puntos y 1 recta. Lefschetz holomorfa = 1 | comprobado por código + matemática estándar |
| R454 | CP^{3|4}: el Z₆ de simetría R (pesos fermiónicos (0, 1, 2, 3)/6 para Z₆-II, (0, 1, 1, 4)/6 para Z₆-I) conserva el berezinano y deja 1 de las 4 ψ: N = 4 → N = 1. D + 2 = 10 − D ⇔ D = 4 iguala, en versión compleja, el grupo conforme y el de rotaciones internas | comprobado por código (aritmética) + argumento físico |

## 1. La comparación directa (R450)

**Topología.** Calculamos los números de Hodge de cuerdas de T⁶/Z_N, con el toro factorizado
T² × T² × T², usando la cohomología de orbifold de Chen–Ruan. Cada sector g^k aporta la
cohomología de su conjunto fijo, proyectada a los estados invariantes y desplazada por la
«edad» de g^k (`orbifold_hodge`). Resultados exactos:

| espacio | h¹¹ | h²¹ | χ | curvatura | c₁ |
|---|---|---|---|---|---|
| CP³ | 1 | 0 | 4 | positiva (Fubini–Study) | 4H ≠ 0 |
| T⁶/Z₃ (control) | 36 | 0 | 72 | plana + picos | 0 |
| T⁶/Z₄ (control) | 31 | 7 | 48 | plana + picos | 0 |
| T⁶/Z₆-I | 29 | 5 | 48 | plana + picos | 0 |
| T⁶/Z₆-II | 35 | 11 | 48 | plana + picos | 0 |
| Z(K3) ≅ K3 × S² | Betti 1,0,23,0,23,0,1 | — | 48 | no Kähler | ≠ 0 |

Los valores de la tabla de orbifolds son los conocidos en la literatura de orbifolds Z_N. Aquí
salen del cálculo, y el número de Euler se comprueba aparte con la fórmula de pares que conmutan,
(1/N) Σ_{a,b} χ(Fix⟨g^a, g^b⟩) (`orbifold_euler`). En CP³ toda la cohomología está en los
grados pares (b = 1, 0, 1, 0, 1, 0, 1, así que χ = 4) y no hay ni 3-ciclos ni formas
holomorfas. Un Calabi–Yau tiene, en cambio, una 3-forma holomorfa. CP³ es «Fano»: su fibrado
anticanónico es O(4), positivo. Por eso **ningún T⁶/Z₆ es CP³**, ni siquiera topológicamente.

**Simetrías.** Las isometrías de CP³ forman PSU(4) = SU(4)/Z₄, un grupo continuo de dimensión
15. El de T⁶/Z₆ es discreto (más las traslaciones del toro que sobreviven). Toda simetría de
orden finito de CP³ tiene un conjunto fijo con χ = 4. La razón es que actúa trivialmente sobre
la cohomología, porque PSU(4) es conexo, y entonces el número de Lefschetz es 4. Comparado con
los 12 puntos fijos de Z₆-II en T⁶ y los 2 de 6A en K3, no hay nada en común.

**El 48.** χ(Z(K3)) = χ(K3) · χ(S²) = 24 · 2 = 48 coincide con χ(T⁶/Z₆) = 48. **Es una
coincidencia**: Z₄ también da 48, y Z₃ da 72. Lo anotamos para que nadie lo tome como señal.

Estado: **comprobado por código (exacto)**; la clasificación de CP³ (Fano, PSU(4)) es literatura
estándar.

## 2. La subida de twistores y K3 (R451)

**6A en Z(K3).** Para una métrica hiperkähler de K3 hay toda una esfera S² de estructuras
complejas aI + bJ + cK (a² + b² + c² = 1), y Z(K3) es, como variedad diferenciable, K3 × S².
Un automorfismo simpléctico como 6A conserva la forma de Kähler y la 2-forma holomorfa Ω, así
que conserva I, J y K: **actúa trivialmente sobre la esfera**. Su subida es 6A × id. Así:

* el conjunto fijo son **2 rectas twistoriales** (las esferas sobre los 2 puntos fijos de 6A),
  con χ = 2 · 2 = 4;
* los ángulos en cada punto fijo son (1/6, −1/6, 0). Es el giro «K3 × algo» de R152, **no**
  Z₆-II;
* χ(K3/6A) = (24 + 2 + 6 + 8 + 6 + 2)/6 = 8 sin tener en cuenta las cuerdas torcidas, y 24 con
  la fórmula de cuerdas (el cociente resuelto vuelve a ser K3). Así χ_cuerda(Z(K3)/6A) = 48
  (`k3_quotient_euler`).

**La subida general.** Para ver qué giro *sí* rota la esfera calculamos en el modelo local,
ℂ² = ℝ⁴. Su espacio de twistores es el fibrado O(1) ⊕ O(1) sobre CP¹, con coordenadas
holomorfas (ζ, w₁ = z₁ + ζ z̄₂, w₂ = z₂ − ζ z̄₁). En ζ = 0 está la estructura I. Comprobamos
en puntos aleatorios (`twistor_lift_angles`) que g = diag(e^{2πia}, e^{2πib}) actúa como

    (ζ, w₁, w₂)  →  (e^{2πi(a+b)} ζ,  e^{2πia} w₁,  e^{2πib} w₂).

En el punto fijo (origen, ζ = 0) los ángulos son, pues, **(a, b, a + b)**. La esfera gira como
la 2-forma holomorfa Ω = dz₁ ∧ dz₂. En ζ = ∞ son (−b, −a, −(a + b)). Los ángulos suman
±2(a + b), y la diferencia entre los dos polos, 4(a + b), es el grado 4 del anticanónico de
Z sobre una recta twistorial. **El espacio de twistores no es Calabi–Yau:** el giro subido solo
es de tipo SU(3) si 2(a + b) ≡ 0, es decir, si a + b ≡ 0 o 1/2 (mod 1). Entre los giros de
orden 6:

* a + b = 0: (1/6, −1/6, 0), el 6A simpléctico;
* a + b = 1/2: (1/6, 1/3, 1/2) ≡ (1/6, 1/3, −1/2) = **Z₆-II**, porque −1/2 y +1/2 de vuelta son
  el mismo giro;
* Z₆-I = (1/6, 1/6, −1/3) **no** se puede escribir así (`is_twistor_lift`). Ninguno de sus
  ángulos es 0 ni 1/2.

Controles: Z₄ = (1/4, 1/4, −1/2) sí es una subida; Z₃ = (1/3, 1/3, 1/3) no.

**Lectura.** En Z₆-II, el tercer plano, el que gira media vuelta, puede hacer de «esfera de
twistores» de los dos primeros: gira exactamente como su 2-forma holomorfa. En K3 esto
corresponde a un automorfismo σ de orden 6 con ángulos locales (1/6, 1/3). Su cuadrado σ² es
simpléctico (3A, ángulos (1/3, −1/3)) y su cubo σ³ es una involución **no** simpléctica (cambia
el signo de Ω). Es un hecho local y exacto. Globalmente, T⁶ no es un espacio de twistores: el
tercer plano es un toro T², no una esfera. Lo que sí hay es la estructura de la sección 3.

Estado: **comprobado por código** (coordenadas explícitas, tolerancia 10⁻¹²). La construcción
de Z(M) es literatura: Atiyah, Hitchin y Singer, doi:10.1098/rspa.1978.0143.

## 3. Z₆-II como familia de K3 sobre una esfera (R452)

El grupo Z₆ es Z₃ × Z₂. En Z₆-II, g² = (1/3, −1/3, 0) solo mueve los planos 1 y 2, así que
T⁴/Z₃ es una K3, llamada K3_{Z₃}. Por su parte g³ = (1/2, 0, 1/2) actúa como una involución ι
en K3_{Z₃} junto con −1 en el tercer toro. Por tanto

    T⁶/Z₆-II  =  (K3_{Z₃} × T²) / Z₂,

que es la forma de una variedad de **Borcea–Voisin**: una K3 con una involución que cambia el
signo de Ω, por una curva elíptica con −1 (ver p. ej. Cattaneo y Garbagnati, arXiv:1312.3481).

**Comprobación cruzada.** El número de Lefschetz de ι sobre K3_{Z₃} sale del orbifold:
(1/3) Σ_k Σ_{h ∈ {g, g³, g⁵}} |Fix⟨g^{2k}, h⟩| = (6 + 9 + 9)/3 = **8**. Como 8 = 2 + tr(ι | H²)
y tr = 2r − 22, el rango invariante es **r = 14**. Las fórmulas de Borcea–Voisin, h¹¹ = 5 +
3r − 2a y h²¹ = 65 − 3r − 2a, con (35, 11), dan a = 6, y la resta h¹¹ − h²¹ = 6r − 60 = 24 da
de forma independiente r = 14 (`borcea_voisin_check`). Por tanto la curva fija de ι es una curva
de género (22 − r − a)/2 = 1 más (r − a)/2 = 4 curvas racionales.

**Comparación con los twistores.** Al proyectar sobre el tercer plano, T²/Z₂ es una esfera
(una «almohada» con 4 esquinas). T⁶/Z₆-II es así una **familia de K3 sobre una esfera**, con
fibras especiales en las 4 esquinas. El espacio de twistores de K3 hiperkähler *también* se
proyecta de forma holomorfa sobre la esfera de estructuras complejas, con una K3 encima de cada
punto: la «familia twistorial». Mismo esqueleto: «K3 sobre CP¹», y el mismo χ = 48. Pero:

* en Borcea–Voisin las K3 son todas iguales (familia isotrivial) y el fibrado canónico es
  trivial (Calabi–Yau);
* en la familia twistorial la estructura compleja de la K3 cambia de un punto a otro, el
  canónico es trivial sobre cada K3 pero de grado −4 sobre las rectas twistoriales (sección 2), y
  el espacio total **no es Kähler**: por el teorema de Hitchin, los únicos espacios de twistores
  compactos Kähler son CP³ y la variedad de banderas de ℂ³ (doi:10.1112/plms/s3-43.1.133).

Estado: **comprobado por código** (la consistencia de las dos determinaciones de r) +
**literatura** (Borcea–Voisin, Hitchin). Que la coincidencia de esqueleto signifique algo
físico es una **idea por comprobar**, y no muy prometedora.

## 4. CP³ como espacio de estructuras complejas de R⁶ (R453): el vínculo real

**El hecho.** Una estructura compleja ortogonal en R⁶ es una rotación J con J² = −1. Es lo mismo
que decidir cómo se parte R⁶ en 3 planos complejos y en qué sentido gira cada uno. El espacio de
todas ellas, con una orientación fijada, es SO(6)/U(3), de dimensión 15 − 9 = 6, y resulta ser
**CP³**. La razón: cada J determina un espinor «puro», el que aniquilan las 3 combinaciones
γ(x + iJx), y en dimensión 6 todo espinor de Weyl es puro. Las 4 componentes de ese espinor son
las coordenadas homogéneas de CP³, y Spin(6) = SU(4). Lo comprobamos numéricamente con matrices
gamma explícitas (`pure_spinor`). Para J estándar y para una J girada al azar, el espacio
aniquilado es una sola recta, de quiralidad definida, y cambiar J por −J invierte la quiralidad.

**El giro sobre CP³.** La rotación v sube a Spin(6) con valores propios e^{2πi w}, donde los
pesos son w = (±v₁ ± v₂ ± v₃)/2 con un número par de signos menos (`spinor_weights`):

* Z₆-II: w = (0, 1/6, 1/3, −1/2), los cuatro distintos ⇒ **4 puntos fijos** en CP³;
* Z₆-I: w = (0, 1/6, 1/6, −1/3) ⇒ **2 puntos fijos y una recta fija** (χ = 1 + 1 + 2 = 4).

Comprobamos con las matrices gamma que los 4 puntos fijos de Z₆-II son exactamente los
espinores puros de las 4 estructuras invariantes (±J₁, ±J₂, ±J₃) (con un número par de cambios
de signo). Los valores propios son 0, 1/6, 1/3 y −1/2, en sextos de vuelta. Los ángulos del
tangente en el punto fijo de peso w_i son w_j − w_i (`cp3_fixed_points`):

* en J (peso 0): **(1/6, 1/3, 1/2) = v**. El tangente de CP³ en J es Λ²(ℂ³)*, y para un giro de
  SU(3) eso es ℂ³ con los mismos ángulos;
* en el punto de peso −1/2: (1/2, 2/3, 5/6), que también suma 0 (es el giro conjugado);
* en los otros dos: sumas 1/3 y 2/3, no de tipo SU(3).

Como control, la suma de Atiyah–Bott Σ_i 1/∏_{j≠i}(1 − e^{2πi(w_j − w_i)}) vale 1 = χ(O_{CP³}).

**Lectura.** «Nuestros 3 planos complejos» no son CP³: son **un punto de CP³**. CP³ es el
abanico de todas las maneras de complejificar el R⁶ interno, y el giro del orbifold es una
simetría de ese abanico que fija nuestra elección. La supersimetría que sobrevive (el peso 0)
*es* ese punto fijo. Es matemática estándar (espinores puros; SO(2n)/U(n) como espacio de
estructuras complejas). Lo comprobamos aquí con nuestros giros concretos.

Estado: **comprobado por código** + **matemática estándar**.

## 5. La cuerda de twistores CP^{3|4} y por qué D = 4 (R454)

**Twistores de Penrose frente a CP³ interno.** Los twistores de Penrose son espinores del grupo
conforme del espacio-tiempo de 4 dimensiones, SO(4, 2), cuyo recubrimiento es SU(2, 2). Ese
grupo actúa sobre ℝ^{4,2}: D + 2 = 6 dimensiones. El CP³ de la sección 4 es de espinores de
SO(6), las rotaciones de las 10 − D = 6 dimensiones internas, con recubrimiento SU(4). Las dos
son **formas reales distintas** del mismo grupo complejo, SL(4, ℂ) = Spin(6, ℂ). La igualdad de
dimensiones es

    D + 2 = 10 − D   ⇔   D = 4.

En cualquier otra D los dos grupos son distintos incluso en versión compleja. Es una ecuación
lineal, trivial. Lo que no es trivial es la estructura que hay detrás, y es conocida: SU(2, 2) ×
SU(4) es la parte bosónica de la simetría PSU(2, 2|4) de la teoría N = 4 de Yang–Mills, que es
la reducción a 4D de la teoría de 10D sobre el R⁶ interno.

**CP^{3|4}.** En la cuerda de twistores de Witten (arXiv:hep-th/0312171) el espacio objetivo
tiene 4 coordenadas bosónicas Z y 4 fermiónicas ψ. Es «Calabi–Yau» en sentido super porque su
forma de volumen (el berezinano) es invariante. Las ψ se transforman bajo SU(4)_R, que es
exactamente el Spin(6) del R⁶ interno de la sección 4. Así que **las 6 dimensiones internas no
están en el CP³ bosónico de Penrose, sino en las ψ**. Un Z₆ con pesos a en las Z y b en las ψ
conserva el berezinano si Σa − Σb ≡ 0 (mod 6). Si actúa solo sobre las ψ (a = 0) con los pesos
espinoriales de nuestros giros:

* Z₆-II: b = (0, 1, 2, 3)/6, suma 6 ≡ 0 ✓, deja 1 de las 4 ψ fija ⇒ N = 4 → N = 1;
* Z₆-I: b = (0, 1, 1, 4)/6, suma 6 ≡ 0 ✓, también N = 1.

(`super_cy_twists` enumera los 6 casos posibles con exactamente un b = 0.) Esta acción no toca
el CP³ bosónico: no hay «puntos fijos con ángulos (1/6, 1/3, −1/2)» en el CP³ de Penrose. El
giro aparece como simetría R, y es el análogo twistorial de los orbifolds de N = 4 por
subgrupos de SU(4)_R. Si además se hace actuar el mismo Z₆ en las Z con pesos a = b, el
berezinano se conserva trivialmente. Entonces 2 de los 4 puntos fijos de CP³ tienen ángulos de
tipo Z₆-II (sección 4), pero los otros 2 no, porque CP³ no es Calabi–Yau.

**¿Y sin supersimetría?** El propietario no exige supersimetría en el espacio-tiempo. Entonces
el giro puede ser cualquier elemento de orden 6 de SU(4)_R. La condición del berezinano sigue
siendo Σb ≡ 0 (det = 1). Los dos giros siguen pasando.

Estado: la aritmética está **comprobada por código**. La identificación SU(4)_R = Spin(6)
interno y CP^{3|4} son **literatura** (hep-th/0312171). La lectura «D = 4 porque solo ahí el
grupo conforme y el interno coinciden» es un **argumento físico**: no deduce D = 4 de nada
nuestro, solo dice dónde encaja.

## 6. Veredicto

| afirmación | estado |
|---|---|
| CP³ y T⁶/Z₆ son espacios distintos (topología, curvatura, c₁, simetrías) | comprobado por código + literatura |
| χ(Z(K3)) = χ(T⁶/Z₆) = 48 | comprobado por código; **coincidencia** (Z₄ también da 48) |
| CP³ = espacio de las estructuras complejas del R⁶ interno; nuestro giro fija nuestra elección y en ese punto gira CP³ con los ángulos v | comprobado por código + matemática estándar |
| Solo Z₆-II (no Z₆-I) es la subida de twistores de un giro de ℂ² con carácter SU(3) | comprobado por código |
| Z₆-II = (K3 × T²)/Z₂ de tipo Borcea–Voisin, «K3 sobre CP¹» como Z(K3) | comprobado por código + literatura; el parecido con Z(K3) es solo de esqueleto |
| Penrose (SU(2,2)) e interno (SU(4)) son formas reales del mismo SL(4, ℂ) solo si D = 4 | aritmética trivial + literatura (N = 4, cuerda de twistores); lectura = argumento físico |
| Que esto **fije** D = 4 o los ángulos (1/6, 1/3, −1/2) | **no**: idea por comprobar, sin apoyo hoy |

**En una frase:** el 6 de CP³ y el 6 interno no son una coincidencia vacía. CP³ es el espacio de
las orientaciones complejas del R⁶ interno, y coincide con el espacio de twistores del
espacio-tiempo solo en D = 4. Pero eso es una relación de **simetría**, no una igualdad de
**espacios**, y es conocida. Lo nuevo para nosotros es un filtro pequeño y exacto: Z₆-II es
compatible con la subida de twistores y Z₆-I no.

## 7. Siguiente paso posible

* Buscar en la red de Narain de R302 si la involución ι (r = 14, a = 6) aparece como simetría
  del lado izquierdo, para conectar con el 6A izquierdo de R146–R153. Es una idea por comprobar.
* Ver si el orbifold de la cuerda de twistores por el Z₆ de simetría R (pesos (0, 1, 2, 3)/6)
  reproduce las amplitudes árbol de la teoría N = 1 orbifoldada. Está en la literatura de
  orbifolds de N = 4, pero no lo hemos verificado aquí.

## Referencias (verificadas)

* M. F. Atiyah, N. J. Hitchin, I. M. Singer, *Self-duality in four-dimensional Riemannian
  geometry*, Proc. R. Soc. A 362 (1978) 425, doi:10.1098/rspa.1978.0143.
* N. J. Hitchin, *Kählerian twistor spaces*, Proc. London Math. Soc. (3) 43 (1981) 133,
  doi:10.1112/plms/s3-43.1.133.
* E. Witten, *Perturbative gauge theory as a string theory in twistor space*,
  arXiv:hep-th/0312171.
* A. Cattaneo, A. Garbagnati, *Calabi–Yau 3-folds of Borcea–Voisin type and elliptic
  fibrations*, arXiv:1312.3481 (contexto de Borcea–Voisin; no hemos cotejado su tabla línea a
  línea).
* M. Atiyah, M. Dunajski, L. Mason, *Twistor theory at fifty*, arXiv:1704.07464.
