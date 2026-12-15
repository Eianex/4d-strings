# R140–R145 · Twistores y la línea intrínseca de D = 4: qué es estructura y qué es analogía

Registros R140–R145. Autor `opus-5.5-high`, 15 de diciembre de 2026. Línea pedida por el
propietario: la relación entre nuestra búsqueda de una cuerda intrínsecamente cuatridimensional
y la teoría de twistores de Penrose. Solo usamos los primos 2 y 3 en la física; otros órdenes
aparecen únicamente como controles. Las comprobaciones exactas están en
[`src/strings4d/twistor_link.py`](../src/strings4d/twistor_link.py) y
[`tests/test_twistor_link.py`](../tests/test_twistor_link.py) (6 pruebas, menos de un segundo).

El material de lectura (Penrose y Rindler, vol. 2, y los artículos de la lista) se ha leído en
una copia privada que no forma parte del repositorio. Citamos por referencia bibliográfica y
página; no reproducimos pasajes.

## Resumen para quien tenga prisa

**La pregunta.** Nuestra cadena (R120–R129) obtiene D = 4 de un giro de orden 6 de los 24
bosones izquierdos, con forma de ciclos 6A = 1²2²3²6², pero solo bajo el ansatz **A2**: «las
direcciones transversas del espacio-tiempo son exactamente los ciclos de longitud 1 del giro».
¿Puede la teoría de twistores, que es la matemática más conocida *exclusiva* de cuatro
dimensiones, dar el principio que fije A2, o relacionarse con el 2 (signo del espín 1/2) y el 3
(vértice cúbico)?

**La respuesta corta, honesta.**

1. Las estructuras de twistores **sí son genuinamente exclusivas de D = 4** y lo comprobamos de
   forma exacta (R140): el espacio de twistores cabe en los datos de Cauchy solo si
   (m − 2)(m − 3) ≤ 0, con m = (D + 2)/2, es decir, solo en D = 2 y D = 4.
2. Pero **ninguna cuenta dimensiones a través de la carga central**, que es como las cuenta
   nuestra cadena. En la cuerda de twistores el espacio-tiempo aporta c = 0 (R141). Por eso los
   twistores **no pueden sustituir a A2 directamente**: presuponen la geometría de 4D, no la
   deducen.
3. El Z₆ no aparece de forma natural en la geometría de twistores plana. Su parte Z₂ sí: es el
   signo de los fermiones, Z → −Z (R142). Su parte Z₃ es una redundancia gauge y no puede llevar
   las etiquetas del canal 1/6 + 1/3 = 1/2 (R142, R144).
4. **El puente más concreto pasa por K3**, la superficie que la construcción del «gravitón no
   lineal» de Penrose asocia a un espacio de twistores. Comprobamos de forma exacta (R143) que la
   condición P1 de nuestra cadena, aplicada a todas las potencias del giro, coincide con la
   fórmula de puntos fijos de Lefschetz holomorfa en K3, en todo el censo de órdenes
   cristalográficos. Con 6 | N solo queda 6A. Su número de ciclos de longitud 1 es 2 porque
   |1 − e^{2πi/6}| = 1: en un hexágono regular el lado mide lo mismo que el radio.
   Esto da una **lectura nueva de A2**: «D − 2 es el índice de Witten torcido de la teoría
   interna». Es una idea por comprobar, no una deducción.

| Registro | Contenido | Tipo de vínculo | Estado |
|---|---|---|---|
| R140 | Los twistores solo funcionan sin restricciones en D = 2 y D = 4 | estructura de 4D genuina, pero no conecta con A2 | comprobado por código (exacto) + literatura |
| R141 | Contabilidad de carga central de la cuerda de twistores: c = 28, el espacio-tiempo aporta 0 | contraste estructural; «28 = 4 + 24» es numerología | comprobado por código + literatura |
| R142 | Z₆ ⊂ C* de los twistores: Z₂ = (−1)^F; Z₃ es gauge | Z₂ genuino; Z₃ negativo | comprobado por código + literatura |
| R143 | P1 para todas las potencias ⇔ Lefschetz holomorfa en K3; 6A único con 6 \| N; m₁ = 2 porque \|1 − ζ₆\| = 1 | vínculo estructural vía K3; reformula A2, no la fija | comprobado por código (exacto) + literatura |
| R144 | Las etiquetas 1, 2, 3 del canal no caben como homogeneidades de un vértice cúbico de twistores | negativo | comprobado por código |
| R145 | El 2 y el 3 en las amplitudes de 4D: espinores + vértice de tres puntos generan las amplitudes árbol | analogía conceptual | literatura |

## 0. Recordatorio: qué queremos fijar

La cadena de [R120–R124](intrinsic-core.md) y [R125–R129](intrinsic-core-assumptions.md) usa
la anomalía en el cono de luz: **24** unidades de carga central a la izquierda. Un bosón libre
aporta c = 1, así que en D dimensiones hay D − 2 bosones transversos del espacio-tiempo y el
resto es interno. Un giro que permuta los 24 bosones con forma ∏ d^{m_d} (m_d ciclos de
longitud d) tiene energía de vacío E_g = −(1/24) Σ m_d/d. La condición **P1** pide E_g = −1/N,
con N el orden del giro. Con 6 | N (el canal 1/6 + 1/3 = 1/2 de la derecha), P1 deja una sola
forma, 6A = 1²2²3²6², que tiene **m₁ = 2** ciclos de longitud 1. Con **A2** (D − 2 = m₁),
D = 4.

El árbitro B mostró que A2 no es obligatoria: una permutación deja invariantes Σ m_d = 8
direcciones, no 2. Lo que buscamos es un principio que diga por qué el espacio-tiempo debe ser
«lo que el giro fija punto a punto» (m₁, la traza) y no «lo que el giro deja invariante»
(Σ m_d, el número de ciclos).

## 1. Mapa de herramientas: qué es exclusivo de cuatro dimensiones

Atiyah, Dunajski y Mason resumen por qué los twistores funcionan en D = 4 con tres isomorfismos
(*Twistor theory at fifty*, Proc. R. Soc. A 473 (2017) 20170530, §2, p. 4; arXiv:1704.07464).
Los repasamos uno a uno, junto con los demás candidatos de la tarea.

### 1.1 Los espinores de dos componentes, SL(2, ℂ)

**Qué es.** En 4D el grupo de Lorentz (su recubrimiento) es SL(2, ℂ), y un vector es un par de
espinores: x^{AA'} es una matriz 2 × 2. Por eso T M ≅ S ⊗ S' (ADM, ec. (2.2)). Comprobado por
código: para D par, la igualdad de dimensiones 2^{D/2−1} · 2^{D/2−1} = D solo se cumple en
D = 4 (`vector_is_bispinor`).

**¿Relación con el 2?** Sí, de forma genérica: el «2» de los fermiones es la dimensión de S y el
signo −1 del giro de 2π. Pero eso vale en cualquier D par para el signo, y la factorización
vector = espinor ⊗ espinor es lo que hace a D = 4 especial.

**¿Puede fijar A2?** No directamente. Dice que en 4D hay **dos** direcciones transversas
(D − 2 = 2 = dim S), es decir, que la dimensión del espinor coincide con el número de bosones
transversos. Es una coincidencia exclusiva de 4D (en D = 6 también se da: 4 = 4, pero allí el
vector no es S ⊗ S'). Leerla como «los dos ciclos fijos de 6A son las dos componentes de un
espinor» sería **analogía**. Estado: comprobado por código para la aritmética; la lectura es
una idea sin apoyo.

### 1.2 La correspondencia de Klein

**Qué es.** Los puntos del espacio-tiempo complejo compactificado son las rectas de CP³, es
decir, los planos de dimensión 2 de ℂ⁴. Estos forman la Grassmanniana G(2, 4), de dimensión
compleja 2 × 2 = 4. Mediante las coordenadas de Plücker, G(2, 4) es una cuádrica de dimensión 4
dentro de CP⁵. Las seis coordenadas son los C(4, 2) = 6 menores 2 × 2 (Penrose y Rindler,
vol. 2, §9.3, p. 307; ADM, §2a).

**¿Relación con el 6?** El 6 de CP⁵ es **D + 2** (el espacio de inmersión del grupo conforme
SO(4, 2)), no el orden de un giro. Entre las formas uniformes, D + 2 = N solo ocurre en N = 6
(N = 1, 2, 3 dan D + 2 = 28, 12 y 10). Lo anotamos y lo descartamos como **numerología**: no hay
ninguna acción de Z₆ en la cuádrica de Klein que distinga ese 6. El grupo que actúa es
SU(2, 2), cuyo centro es Z₄ = {1, i, −1, −i}, no Z₆. Su Z₂ sí es el signo de los fermiones: −1
actúa trivialmente sobre los bivectores (los puntos de CP⁵) y cambia el signo de los twistores.

**«2 + 2 = 4».** Un twistor es Z = (λ_α, μ^{α'}): 2 + 2 componentes, y el espacio-tiempo es
G(2, 4) de dimensión 2 × 2. En el cono de luz D = 2 + (D − 2) = 2 + 2. Son tres «2 + 2»
distintos; ninguno se identifica con «2 ciclos fijos + 2 longitudinales» por un argumento.
Estado: **analogía**.

### 1.3 La transformada de Penrose y la helicidad como grado de homogeneidad

**Qué es.** Una función de twistores f(Z) homogénea de grado n describe un campo sin masa de
helicidad h, con n = −2h − 2 (Penrose y Rindler, vol. 2, ec. (6.10.25), p. 144: grado −q − 2
corresponde a helicidad q/2). La helicidad es un único número solo porque en 4D el grupo
pequeño de una partícula sin masa es SO(D − 2) = SO(2), que es abeliano. Es una estructura
genuina de 4D.

**¿Relación con el 2 y el 3?** El grupo de escalas C* de los twistores contiene a Z₆. Lo
estudiamos en R142 (sección 2.3). Su parte Z₂ es el signo de los fermiones; su parte Z₃ no
lleva ninguna carga física.

**¿Puede fijar A2?** Solo de forma circular: «la helicidad es un número» equivale a
D − 2 = 2, que es lo que queremos obtener. Estado: **argumento físico**, sin poder selectivo.

### 1.4 (Anti)autodualidad

**Qué es.** En 4D la estrella de Hodge lleva 2-formas a 2-formas, y Λ² = Λ²₊ ⊕ Λ²₋ (ADM,
ec. (2.1)). Además SO(4, ℂ) = (SL(2) × SL(2))/Z₂ no es simple (ADM, ec. (2.4)). Los campos
autoduales son los que la transformada de Penrose y el gravitón no lineal codifican sin
restricciones.

**¿Relación con nuestra cadena?** Es la que lleva a K3 (sección 2.5). Una rotación que actúa
solo sobre un factor SL(2) (una rotación anti-autodual, del tipo diag(ζ, ζ⁻¹) en ℂ²) es
exactamente un giro que conserva la supersimetría, con suma de ángulos nula. Un automorfismo
simpléctico de K3 actúa así en cada punto fijo. La existencia de giros que solo tocan una
quiralidad es exclusiva de 4D (es la no simplicidad de SO(4)). Estado: **literatura** (ADM §2).

### 1.5 El grupo conforme SU(2, 2)

**Qué es.** Spin(4, 2) ≅ SU(2, 2): los twistores son los espinores del grupo conforme de 4D. En
general, el espacio de twistores en D dimensiones se define como los espinores puros proyectivos
de SO(D + 2) (Penrose y Rindler, vol. 2, Apéndice, pp. 452–453 y 462–463).

**Resultado (R140, exacto).** Sea n = D + 2. La dimensión compleja de los espinores puros
proyectivos es n(n − 2)/8 para n par y (n² − 1)/8 para n impar (tabla (B.65) de Penrose y
Rindler, p. 453). Comprobado por código:

* Todos los espinores de Weyl son puros (el espacio de twistores es un CP^k entero, sin
  ecuaciones) solo si D ≤ 4.
* ADM (§1, p. 3) señalan que en dimensión mayor el espacio de twistores supera la dimensión
  D − 1 de los datos de Cauchy, y entonces los datos de twistores dejan de ser libres. Con
  m = (D + 2)/2 la condición es m(m − 1)/2 ≤ 2m − 3, es decir

      m² − 5m + 6 = (m − 2)(m − 3) ≤ 0.

  Solo se cumple para m = 2 y m = 3, es decir **D = 2 y D = 4**. En D impar nunca se cumple.

Que las raíces sean 2 y 3 es aritmética del polinomio, no los primos de nuestra regla: no hay
ningún giro detrás. Lo apuntamos como curiosidad para la divulgación y lo clasificamos como
**numerología**. Lo que sí es sólido: D = 4 es la única dimensión no trivial en la que la teoría
de twistores funciona sin restricciones. Pero es un criterio de la geometría del espacio-tiempo,
no de la hoja de mundo.

### 1.6 Los «hexágonos»

Hay tres hexágonos en este tema, y conviene separarlos:

1. **Klein/Plücker:** 6 = C(4, 2) coordenadas de CP⁵. Es D + 2. Numerología respecto a N = 6
   (sección 1.2).
2. **Amplitudes de seis partículas:** con twistores de momento (n puntos de CP³ módulo SL(4)),
   hay 4(n − 4) − (n − 1) = 3n − 15 razones cruzadas. La primera amplitud no fijada por la
   simetría conforme dual es la de n = 6, con 3 razones cruzadas (el «hexágono» de N = 4).
   El 6 sale de 3n − 15 > 0 y del 4 de CP³. No vemos relación con el orden del giro. Estado:
   **analogía**, sin contenido para nosotros.
3. **McKay:** el subgrupo Z₆ ⊂ SU(2) generado por diag(ζ₆, ζ₆⁻¹) tiene como diagrama de McKay
   el diagrama de Dynkin afín Â₅, que es un hexágono de 6 nodos (uno por cada representación de
   Z₆). Es la singularidad local de un punto fijo de 6A en K3. Este sí está ligado a nuestro
   giro (sección 2.5). Estado: **literatura**.

## 2. Correlaciones concretas

### 2.1 La cuerda de twistores: carga central, fantasmas y la «gravedad equivocada» (R141)

**Contabilidad (comprobada por código).** En la cuerda abierta de Berkovits (hep-th/0402045,
p. 3) los campos de la hoja de mundo son los supertwistores Z^I = (λ, μ, ψ) y sus conjugados
Y_I. Son 4 sistemas βγ bosónicos de peso 1 (c = +2 cada uno) y 4 sistemas bc fermiónicos
(c = −2 cada uno). Total: 0. Los fantasmas de reparametrización aportan −26 y los del GL(1)
proyectivo −2. Por tanto el álgebra de corrientes debe aportar

    c_G = 26 + 2 − (2·4 − 2·4) = 28.

Para un supertwistor CP^{M−1|P}, c_G = 28 − 2(M − P). La medida holomorfa es neutra bajo GL(1)
(es decir, CP^{M−1|P} es Calabi–Yau) si y solo si M = P (Witten, hep-th/0312171, §4.1, ec.
(4.10), p. 49). En la prueba, CY ⇔ c_G = 28 para todos los M ≤ 8 y P ≤ 8.

**Contraste estructural (genuino).** En la cuerda de twistores **el espacio-tiempo no aporta
carga central**: Z e Y forman un sistema de c = 0 gracias al equilibrio 4|4 entre bosones y
fermiones, que es exactamente la condición de Calabi–Yau. En nuestra cadena, en cambio, cada
dirección transversa aporta c = 1, y D sale de repartir el 24. Por eso la cuerda de twistores
**no puede dar una cuenta de D desde c**: toma D = 4 como dato (por CP³). Esto responde a la
tarea 2, primera parte: el «3» de CP^{3|4} es la dimensión compleja de un espacio que ya es 4D,
no una carga central que fije D.

**«Gravedad equivocada».** Berkovits y Witten (hep-th/0406051) muestran que los estados
cerrados dan supergravedad conforme N = 4 (acción de Weyl², cuatro derivadas), no la gravedad
de Einstein. En nuestra cadena el gravitón es el estado sin masa usual del cono de luz, con
dos derivadas. Lección, a nivel de **argumento físico**: describir los dos ciclos fijos de 6A
con variables de twistores cambiaría c = 2 por c = 0 y conduciría precisamente al sector que
da gravedad conforme. Sería un mal intercambio, y no lo proponemos.

**dim G = 4 y «28 = 4 + 24».** Berkovits y Witten (§7, p. 35) recuerdan que la anomalía
SU(4)_R se cancela solo si el grupo gauge tiene dimensión 4 (por ejemplo U(1)⁴), y que la cuerda
abierta solo exige c = 28. Si las cuatro corrientes fuesen cuatro bosones libres (c = 4),
quedaría un sector de c = 24 sin corrientes. Pero con SU(2) × U(1) a nivel 1 (c = 2) quedaría
c = 26, el número de la cuerda bosónica. Cualquier número sale así. Lo clasificamos como
**numerología** y no lo usamos.

### 2.2 El Z₆ dentro del grupo de escalas de los twistores (R142)

Los twistores proyectivos identifican Z con tZ para todo t en C*. El elemento t = e^{iπ/3}
genera un Z₆ ⊂ C*, y actúa sobre una función de grado n con la fase e^{iπn/3}.

* **Parte Z₂ (t³ = −1): genuina.** Actúa como (−1)^n. Como n = −2h − 2, esto es (−1)^{2h}: el
  signo de espín-estadística, la rotación de 2π. Comprobado por código para |n| ≤ 12. Es el «2
  de los fermiones» de nuestra cadena en lenguaje de twistores. Estado: **literatura**
  (Penrose y Rindler, vol. 2, §6.10) más comprobación trivial.
* **Parte Z₃ (t²): negativa.** C* es una redundancia de la descripción (una simetría gauge): en
  la cuerda de twistores el GL(1) de la hoja de mundo está gaugeado (Berkovits, ec. (6)). Todo
  observable es neutro bajo C*. Por eso Z₃ ⊂ C* **no puede llevar la etiqueta conservada** de
  nuestro canal, que distingue estados físicos. El centro de SU(2, 2) es Z₄, así que tampoco
  hay un Z₃ global en el grupo conforme.

### 2.3 ¿Cabe el canal 1 + 2 + 3 en un vértice cúbico de twistores? (R144)

El vértice cúbico de Chern–Simons holomorfo, ∫ Ω ∧ tr(A ∧ A ∧ A) (Witten, hep-th/0312171), es
el análogo en twistores de nuestra interacción cúbica. Solo está definido si el grado total es
cero: n₁ + n₂ + n₃ + w(Ω) = 0, con w(Ω) = 4 en CP³ y 0 en CP^{3|4} (Calabi–Yau). Probamos a leer
las etiquetas del canal (1, 2, 3) o (−1, −2, −3) como homogeneidades. **Ninguna combinación
funciona** (comprobado por código). Y si solo se pide la igualdad módulo 6, el resultado depende
de la elección del origen de la etiqueta, así que no dice nada. El vértice de gluones
(−4, 0, 0) en CP³ sí funciona, con helicidades que suman −1: es el conocido vértice de tres
puntos. Estado: **negativo, comprobado por código**.

Lo genuino que comparten ambos lados: en los dos casos el vértice cúbico exige una condición de
Calabi–Yau, es decir, una medida neutra. En el modelo de Landau–Ginzburg W = X³ el superpotencial
debe tener carga R igual a 1 (de ahí q = 1/3 y h = 1/6); en twistores, la medida de CP^{3|4}
debe tener peso 0 (de ahí N = 4). Es la **misma idea** (anomalía cero de un U(1) que se mezcla
con el tensor de energía-momento), con números distintos. Estado: **analogía estructural**.

### 2.4 El peso conforme como carga torcida (de nuevo R141)

En la cuerda de Berkovits, para el sector de grado d se usa T_d = T₀ + (d/2)∂J, donde J es la
corriente del GL(1) de los twistores. Entonces Z tiene peso conforme −d/2 (Berkovits, ec. (13),
p. 3). Es decir, **la homogeneidad de los twistores se convierte en peso conforme de la hoja de
mundo**. En los modelos N = 2 pasa lo mismo: los primarios quirales tienen h = q/2, y el campo X
de W = X³ tiene q = 1/3 y h = 1/6. Es la dirección 2 del propietario («el espín conforme
fraccionario de la hoja de mundo puede producir espín ordinario en el espacio-tiempo»)
realizada en una teoría conocida.

**Pero** en la cuerda de twistores los pesos son múltiplos de 1/2. Obtener h = 1/6 exigiría
d = −1/3, que no es un grado. Así que la cuerda de twistores realiza el *mecanismo*, pero con el
primo 2 solo. Para d impar, Z es una sección de K^{−d/2} y hace falta una raíz cuadrada del fibrado
canónico K de la curva: una estructura de espín. El análogo cúbico es la «estructura 3-espín» de
los modelos W = X³ (X es una sección de una raíz cúbica de K; Witten, *Algebraic geometry
associated with matrix models of two-dimensional gravity*, 1993, conocido en la literatura como
la conjetura r-espín). Un campo de peso 1/6 corresponde a una raíz sexta. Estado: **analogía
estructural (idea por comprobar)**. Es la herramienta más prometedora para importar del lado
de la geometría de curvas (sección 3).

### 2.5 K3: la fórmula de Lefschetz holomorfa y el hexágono (R143)

**El puente.** El árbitro B (`notes/verify-core-b.md`, §1.2) señaló que las formas 1⁸2⁸, 1⁶3⁶ y
6A son las formas de ciclos de los automorfismos simplécticos de K3 sobre H*(K3, ℚ) ≅ ℚ²⁴
(Nikulin 1979; Mukai, Invent. Math. 94 (1988) 183). K3 con su métrica hiperkähler es el ejemplo
de libro del **gravitón no lineal** de Penrose: un espacio anti-autodual de 4D que se codifica en
un espacio de twistores (ADM §3a y §3d). Un automorfismo simpléctico conserva las tres formas de Kähler.
Por eso actúa trivialmente sobre la esfera de estructuras complejas, y se levanta al espacio de
twistores Z(K3) fibra a fibra. Su conjunto fijo en Z(K3) son las rectas de twistores situadas
sobre sus puntos fijos. Estado: **literatura** (salvo el levantamiento, que es un argumento
estándar: idea comprobada solo de palabra).

**Las dos fórmulas de Lefschetz.** Para un automorfismo g de K3 de orden N con puntos fijos
aislados:

* *Topológica:* el número de puntos fijos es Σ (−1)^i tr(g | H^i). En K3 solo hay cohomología
  par, así que es la traza de g sobre los 24 de H*. Si g actúa como una permutación, la traza
  es el número de ciclos de longitud 1: **#Fix(g) = m₁**.
* *Holomorfa:* Σ_p 1/det(1 − dg_p) = Σ_q (−1)^q tr(g | H^{0,q}) = 1 + 1 = 2, porque g conserva
  la 2-forma holomorfa. En cada punto fijo dg_p = diag(ζ, ζ⁻¹), así que
  det(1 − dg_p) = |1 − ζ|² = 4 sen²(π/N).

Para N = 2, 3, 4, 6 todos los exponentes primitivos dan el mismo |1 − ζ|², que vale 4, 3, 2 y 1.
Las dos fórmulas juntas dan **m₁ = 2 · |1 − ζ_N|²**, es decir 8, 6, 4 y 2.

**Resultado (exacto, censo completo).** Entre todas las permutaciones de 24 puntos con orden
2^a·3^b, las que cumplen m₁(g^k) = 2|1 − ζ|² para **toda** potencia no trivial (condición «K»)
son exactamente cuatro: 1⁸2⁸, 1⁶3⁶, 1⁴2²4⁴ y 6A. Todas son equilibradas (simétricas de Fricke).
Comparación con nuestra cadena:

* La condición «P1 para todas las potencias» de R121 da esas cuatro **más** 1²2·4·8², que tiene
  orden 8. El orden 8 no es cristalográfico: 4 sen²(π/8) es irracional, y en K3 sus dos puntos
  fijos tienen tipos locales distintos. Por tanto **K = P1 en todas las potencias, restringida a
  órdenes cristalográficos**. Los órdenes cristalográficos son exactamente 1, 2, 3, 4 y 6, los
  de las rotaciones que conservan una red plana (comprobado hasta 400; equivale a φ(N) ≤ 2).
  Fuera del 4, son justamente los productos de los primos 2 y 3 sin cuadrados.
* Con 6 | N solo queda 6A. Su m₁ = 2 se debe a que **|1 − ζ₆| = 1**: el triángulo de vértices 0,
  1 y e^{iπ/3} es equilátero. Es el hexágono regular: lado igual a radio.
* Para las formas uniformes de R001, m = 24/σ(N), donde σ(N) es la suma de los divisores de N.
  La fórmula holomorfa se cumple si y solo si **σ(N) · |1 − ζ_N|² = 12**. Comprobado:
  N = 2: σ(2) = 1 + 2 = 3 y 3 · 4 = 12. N = 3: σ(3) = 1 + 3 = 4 y 4 · 3 = 12.
  N = 6: σ(6) = 1 + 2 + 3 + 6 = 12 y 12 · 1 = 12. N = 4 no es uniforme: σ(4) = 7 y 7 · 2 = 14.
  El 12 es 24/2, la característica de Euler de K3 dividida por su característica de Euler
  holomorfa.

**Lectura.** La condición P1 de la cuerda (vacío con giro −1/N) y la fórmula de Lefschetz
holomorfa de K3 son **la misma condición** en este censo. Esto concuerda con la lectura de Fricke
del árbitro, pero ahora con un origen geométrico explícito: el 2 de χ(𝒪_K3) = 1 + 1 y el
|1 − ζ|² local.

**¿Fija A2?** No. A2 se convierte en «D − 2 = número de puntos fijos de g en K3 = número de
rectas de twistores invariantes en Z(K3)». Para N = 6 eso vale 2 = χ(𝒪_K3). En el lenguaje de la
teoría conforme de K3 (c = 6, N = 4), la traza de g sobre los 24 es el **índice de Witten
torcido**, Tr_RR((−1)^F g), es decir, el género elíptico torcido en z = 0 (Cheng,
arXiv:1005.5415; Gaberdiel, Hohenegger y Volpato, arXiv:1106.4315, que no he releído). Para g = 1
es χ(K3) = 24, lo que corresponde a D − 2 = 24, la cuerda bosónica. Así que A2 se reformula como:

> **A2′ (idea por comprobar).** El número de direcciones transversas no compactas es el índice
> de Witten de la teoría interna torcida por g.

Un índice es invariante por deformaciones, que es lo que pediríamos a un principio. Pero no
tenemos ningún mecanismo que convierta los estados fundamentales de Ramond–Ramond fijos por g en
direcciones del espacio-tiempo. Estado: **idea por comprobar**. El hecho aritmético (m₁ =
traza = índice torcido) es **literatura**.

### 2.6 El 2 y el 3 en las amplitudes de 4D (R145)

En 4D un momento sin masa es p = λλ̃ (espinor por espinor). Con tres momentos sin masa que suman
cero (momentos complejos), o bien todas las λ son proporcionales o todas las λ̃ lo son. Por eso la
amplitud de tres puntos existe y queda fijada por las helicidades. La recursión BCFW
(hep-th/0412308, hep-th/0501052) construye todas las amplitudes árbol de Yang–Mills a partir de
ella. Así que en 4D **los espinores (el 2) y el vértice cúbico (el 3) generan toda la matriz S
árbol**. Es una frase bonita, paralela a la intuición del propietario. Pero no es una
correlación con nuestros números: en ninguna parte aparece un 6 ni un peso 1/6. Estado:
**literatura** para el hecho; **analogía** para el paralelo.

El amplituhedro (arXiv:1312.2007) usa la Grassmanniana positiva con m = 4 por el 4 de los
twistores de momento. No encontramos ninguna estructura Z₆ ni de ciclos de una permutación
ligada a nuestro giro. Las permutaciones que clasifican las celdas de la Grassmanniana positiva
son de otra naturaleza (permutaciones decoradas). Estado: **sin vínculo encontrado**.

## 3. Veredicto y herramientas para importar

### Vínculos genuinos

1. **D = 4 es la única dimensión no trivial de los twistores** (R140; exacto). Es una prueba
   independiente de que 4 es especial. Pero procede de la geometría conforme del espacio-tiempo,
   no de la hoja de mundo.
2. **El Z₂ de los fermiones es Z → −Z** (R142). El 2 de nuestra cadena tiene un hogar natural en
   los twistores.
3. **P1 en todas las potencias ⇔ Lefschetz holomorfa en K3** (R143; exacto en el censo
   cristalográfico). K3 es el objeto de twistores (gravitón no lineal) donde vive nuestro 6A, y el
   2 de 6A es 2 = χ(𝒪_K3) dividido por |1 − ζ₆|² = 1.

### Solo analogía (no usar como evidencia)

* El 6 de CP⁵ (es D + 2), las raíces 2 y 3 de (m − 2)(m − 3), el hexágono de 6 partículas,
  «28 = 4 + 24», los «2 + 2 = 4» de los twistores.
* «Twistores ⇒ A2»: ninguna herramienta de twistores distingue la traza m₁ del número de ciclos
  Σ m_d sin pasar por K3.

### Negativo

* La parte Z₃ de C* es gauge y no lleva etiquetas (R142); las etiquetas del canal no caben en un
  vértice cúbico de twistores (R144). La cuerda de twistores no cuenta D con la carga central
  (R141).

### Herramientas que se pueden importar, con el cálculo exacto siguiente

| Herramienta | Cálculo siguiente |
|---|---|
| Lefschetz holomorfa / índice torcido de K3 (R143) | Calcular los géneros elípticos torcidos φ_g(τ, z) de K3 para 1A, 2A, 3A y 6A (fórmula de Cheng: (m₁/12)·φ_{0,1} + T_g(τ)·φ_{−2,1}), comprobar φ_g(τ, 0) = m₁ y ver si el sector con giro del φ_{6A} (vía S) tiene vacío −1/6 en la misma normalización que P1. Si sí, P1 y A2′ serían dos caras de un mismo objeto modular. |
| A2′ como principio | Buscar un modelo (por ejemplo heterótico en T⁴ ↔ IIA en K3, donde 24 = 4 + 20 = H*(K3)) en el que los estados RR fijos por g se emparejen con bosones transversos. Prueba concreta: en la red Γ^{4,20} ≅ H*(K3, ℤ), ¿coincide la parte de signatura positiva fijada por 6A con las 2 direcciones de m₁? |
| Raíces del fibrado canónico (r-espín, §2.4) | Escribir el canal 1/6 + 1/3 = 1/2 como una condición sobre raíces sextas de K en una curva (2-espín × 3-espín) y comprobar, en género 1, si la invariancia modular de esos fibrados reproduce E_g = −1/6. |
| Autodualidad y giros de un solo factor SL(2) (§1.4) | Comprobar si el giro derecho Z₆-II, v = (1/6, 1/3, −1/2), se descompone en rotaciones de un solo factor en cada plano y si eso fuerza la cuenta de ciclos fijos a la izquierda. |

> **Hecho (R146–R149, [nota](twistor-k3.md)).** La primera fila está calculada: P1 y A2′ son
> un solo enunciado modular (el cero del género torcido en z = 1/N); K3 sigue siendo una elección.

**Lo más prometedor** es la primera fila. Es un cálculo cerrado con funciones eta (sin elegir
nada a mano) que diría si «D − 2 = m₁» y «vacío −1/N» son el mismo enunciado modular sobre K3.
Si lo son, A2 dejaría de ser un ansatz suelto y pasaría a ser la elección de K3 como teoría
interna: seguiría siendo una elección, pero una con nombre y con geometría de twistores detrás.

## Referencias

* R. Penrose y W. Rindler, *Spinors and Space-Time*, vol. 2 (Cambridge UP, 1986): §6.10
  (ec. (6.10.25), p. 144), §9.3 (correspondencia de Klein, p. 307), Apéndice (tabla (B.65),
  p. 453; twistores en n dimensiones, pp. 462–463).
* M. Atiyah, M. Dunajski y L. Mason, *Twistor theory at fifty*, Proc. R. Soc. A 473 (2017)
  20170530, arXiv:1704.07464: §1 (p. 3) y §2 (p. 4).
* E. Witten, hep-th/0312171, §4.1 (condición de Calabi–Yau, ec. (4.10), p. 49).
* N. Berkovits, hep-th/0402045, ecs. (6)–(13), pp. 2–3.
* N. Berkovits y E. Witten, hep-th/0406051, §7, p. 35.
* R. Britto, F. Cachazo, B. Feng, hep-th/0412308; con E. Witten, hep-th/0501052.
* N. Arkani-Hamed y J. Trnka, arXiv:1312.2007.
* T. Adamo, arXiv:1712.02196; M. Wolf, arXiv:1001.3871; P. Baird, *An introduction to twistors*
  (notas). Se consultaron como apoyo pedagógico.
* V. Nikulin (1979); S. Mukai, Invent. Math. 94 (1988) 183 (citados del informe del árbitro B).
* M. Cheng, arXiv:1005.5415; M. Gaberdiel, S. Hohenegger, R. Volpato, arXiv:1106.4315 (no
  releídos en esta sesión).
* E. Witten, *Algebraic geometry associated with matrix models of two-dimensional gravity*, en
  *Topological Methods in Modern Mathematics* (Publish or Perish, 1993) (no releído).
