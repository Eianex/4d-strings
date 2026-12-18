# Frente B-38 · El modelo ℤ₆ × ℤ₂ en los puntos V_W y P*: con «familias = puntos fijos» no sale ningún (3, 2)

Registros R1940–R1947 (issue #606). Autor `opus-5.5-high`, 18 de diciembre de 2026. Código:
[`src/strings4d/front_b38.py`](../src/strings4d/front_b38.py); pruebas:
[`tests/test_front_b38.py`](../tests/test_front_b38.py) (las rápidas tardan 40 s con una CPU; las del
motor exacto, unos 25 min, con `STRINGS4D_SLOW=1`); informe:
[`scripts/front_b38_report.py`](../scripts/front_b38_report.py). Sin Lean. Continúa
[front-b-34](front-b-34.md) (R1740–R1747) y usa los puntos de [front-b-28](front-b-28.md) (P*) y
[front-b-30](front-b-30.md)/[front-b-31](front-b-31.md) (V_W). No toca E8³(a), N(A₅⁴D₄) ni Z6-I
frente a Z6-II.

## La idea en seis frases

1. **El modelo de front-b-34 se puede llevar entero a V_W y a P*.** k = θ³_L fija los dos puntos, y las
   fases de Bakalov–Kac (`EPS1`, `EPS3` y las dos constantes) no dependen de los módulos: en los dos
   puntos pasan las pruebas de soporte y los 12 sectores salen enteros, con las dos torsiones.
   *(Código: R1940.)*
2. **En V_W el grupo gauge no cambia:** su(3)_F ⊕ su(3)_W ⊕ u(1)⁶ (22 bosones). **En P*, k «muda»
   8 raíces al sector torcido por k:** el sector sin torcer pierde 8 bosones cargados y el sector k
   trae 8 con las mismas cargas. El álgebra de 30 dimensiones de ⟨θ⟩ queda igual. *(Código: R1941,
   R1942.)*
3. **Con «familias = puntos fijos», la parte de ⅙ es la misma que en ⟨θ⟩.** Las 17 cargas de θ y las
   10 de θk son, juntas y sin repetirse, las 27 cargas de ⟨θ⟩. Por familia hay, en V_W, 3 antitripletes
   de su(3)_W y 18 singletes; en P*, 3 triángulos que mezclan θ y θk, unidos por los bosones del sector
   k. **Ningún sector tiene el patrón de un (3, 2)**, y el sector ⅓ no tiene ningún triplete ni
   antitriplete: no hay antiquarks quirales. *(Código: R1943.)*
4. **Las anomalías cuadran.** Las U(1)⁶ se anulan (torsión +). Para su(3)_F, los 27 tripletes de los
   puntos fijos se compensan con el 10̄ sin torcer, que k deja intacto. Con la torsión − queda un solo
   U(1) anómalo de Green–Schwarz, como en el punto base, y el sector k trae 12 bosones. *(Código:
   R1941, R1944.)*
5. **Los Yukawas ⅙ + ⅓ + ½ = 1 existen, pero ninguno es invariante.** Hay 18 canales en V_W y 54 en
   P* (42 en el punto base). En V_W ningún triplete Q de su(3)_W se acopla entero: 0 acoplamientos
   invariantes. *(Código: R1945.)*
6. **Por qué falla, en una frase.** En la lectura «familias = puntos fijos», los factores del Modelo
   Estándar tienen que ser raíces **ciegas a las familias** (clase 0). En V_W eso es solo su(3)_W, y
   en P* no hay ninguna, y k no puede cambiarlo, porque no toca L_ω. La cota c² ≤ 4/3 de R1803 no es
   el obstáculo: todas las raíces cargadas tienen c² = 2/3. **Callejón sin salida para el Modelo
   Estándar en Leech con ⟨θ⟩ × ⟨θ³_L⟩.** *(Argumento físico sobre código: R1946, R1947.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1940 | k fija V_W y P*; fases de Bakalov–Kac independientes de los módulos; 12 sectores enteros | código |
| R1941 | V_W (torsión +): espectro, gauge su(3)_F ⊕ su(3)_W ⊕ u(1)⁶, sin anomalías U(1)⁶, 10̄ intacto | código |
| R1942 | P* (torsión +): 22 bosones sin torcer + 8 en el sector k = las mismas 30 de ⟨θ⟩ | código |
| R1943 | Familias = puntos fijos: θ ∪ θk = las 27 cargas; 0 patrones (3, 2); ⅓ sin tripletes | código |
| R1944 | Torsión − en los puntos: 12 bosones en k (raíces duplicadas), GS con κ = ¼, sin triángulos | código |
| R1945 | Yukawas: 18 canales (V_W), 54 (P*), 24 (torsión −); 0 invariantes bajo su(3)_W | código |
| R1946 | Por qué: el álgebra ciega a las familias no tiene su(2); k no cambia los pesos de las raíces | argumento físico |
| R1947 | Veredicto: callejón sin salida en Leech; el siguiente paso es salir de Leech | argumento físico |

## 1. Lo básico

* **El modelo.** Es G = ⟨θ⟩ × ⟨k⟩ de front-b-34: la cuerda heterótica sobre la red Γ (22 dimensiones a
  la izquierda, 6 a la derecha), θ de orden 6 (6A a la izquierda, Z6-II a la derecha) y k = θ³_L, la
  media vuelta de los bosones izquierdos de los trozos WLm y WL6. Tiene 12 sectores θʲkˡ.
* **Los puntos.** La red Γ es la misma en todas partes. Lo que cambia es el **punto de los módulos**:
  qué parte de cada vector cuenta como izquierda y cuál como derecha. Un punto v de la bola de líneas de
  Wilson B⁴ mueve el plano derecho ⅓ a R = span(v, θv). En dos puntos especiales aparecen bosones
  gauge nuevos (R1704, R1482):
  * **V_W:** su(3)_F ⊕ su(3)_W ⊕ u(1)⁶ (22 bosones). su(3)_F actúa sobre los 3 puntos fijos; su(3)_W
    es ciego a las familias (clase 0, R1713);
  * **P*:** un álgebra de 30 dimensiones (12 raíces con carga U(1)⁶ y 18 bosones neutros) cuya parte
    ciega a las familias es abeliana (R1704).
* **La lectura «familias = puntos fijos».** Cada carga del sector ⅙ viene tres veces, una por punto fijo
  del toro H. Aquí las tres copias son las **tres familias**. Entonces el grupo del Modelo Estándar
  tiene que actuar **dentro** de cada familia: sus raíces no pueden mover un estado de un punto fijo a
  otro. Son las raíces de clase 0. su(3)_F, que sí mueve los puntos fijos, sería una simetría de
  familia (horizontal).
* **Qué se busca.** Un quark izquierdo del Modelo Estándar es un (3, 2) de SU(3) × SU(2): 6 estados
  que forman un triángulo (el triplete de color) repetido en dos copias (el doblete débil). En las cargas
  U(1)⁶ eso deja una huella: un triángulo q, q + a, q + a + b, con a, b y a + b pesos de raíces,
  desplazado entero por otro peso r. Si la huella no está, el (3, 2) no está (R1473).

## 2. R1940: el modelo funciona en los dos puntos

* **k fija los puntos.** k es −1 solo en WLm ⊕ WL6 (izquierda) y fija L_ω, donde viven v y θv. Se
  comprueba que v·k = v y (θv)·k = θv para V_W y P* (`k_fixes_point`). Así G sigue siendo una simetría
  en esos puntos.
* **Las fases no dependen de los módulos.** La forma cuadrática de R1740 se construye con la red, θ y k,
  y nada de eso depende del punto. Se comprueba de todos modos:
  * la prueba de soporte sobre las órbitas de (θ, k) (48 pares) y (θ³, k) (6 pares) da 0 estados fuera,
    con cierre 1,2 · 10⁻¹³ y 1,8 · 10⁻¹⁴;
  * los 12 sectores dan enteros no negativos con las mismas constantes (c₁, c₃) = (ω, 1) y (−ω, −1).

## 3. R1941: el espectro en V_W (torsión +)

| sector | zurdos | diestros | cargas | vectores |
|---|---|---|---|---|
| sin torcer | 42 | 42 | 7 | 22 |
| θ | 51 | 0 | 17 | 0 |
| θk | 30 | 0 | 10 | 0 |
| θ² | 6 | 12 | 6 | 0 |
| θ²k | 12 | 6 | 6 | 0 |
| θ³ | 13 | 13 | 14 | 0 |
| θ³k | 42 | 42 | 23 | 0 |
| k | 22 | 22 | 7 | 0 |

(Los sectores θ⁵, θ⁴, θ⁵k y θ⁴k son los conjugados.) Los sectores ⅙ y ⅓ no dependen del punto: son
los de front-b-34. Cambian θ³, θ³k, k y el sector sin torcer.

* **Gauge.** Los 22 bosones de ⟨θ⟩ sobreviven todos a k, y el sector k no trae ninguno:
  su(3)_F ⊕ su(3)_W ⊕ u(1)⁶. Los 6 pesos cargados son los del hexágono de su(3)_W (norma 2/3).
* **Anomalías.** Los tensores U(1)⁶ cúbico y lineal son 0. Para su(3)_F, los fermiones de raíz sin
  torcer en la fase ⅔ (las 10 componentes del 10 de color de R1711) sobreviven todos. Los 2 + 2 de
  D4_W en las fases ⅚ y ½ desaparecen. Por eso los 27 tripletes de los puntos fijos (17 + 10) siguen
  compensados por el 10̄ (índice 27).

## 4. R1942: en P*, k muda 8 raíces al sector k

En P* el sector sin torcer de G tiene 22 bosones: los 18 neutros y solo 4 de las 12 raíces cargadas. Las
otras 8 son impares bajo k y se proyectan. Pero el **sector torcido por k** trae exactamente 8 bosones
sin masa, con las **mismas 8 cargas**. La suma es igual, carga por carga, a los 30 bosones de ⟨θ⟩ en P*.
Esto es habitual en los orbifolds: lo que un giro proyecta en un sector puede reaparecer en el sector
torcido. Las anomalías U(1)⁶ se anulan también aquí.

Una consecuencia: los bosones del sector k llevan un estado de θ a uno de θk (k · θ = θk). Por eso en P*
los multipletes de ⅙ mezclan los dos sectores (§5).

## 5. R1943: familias = puntos fijos, sin (3, 2) y sin antiquarks

* **Las cargas ⅙ son las de ⟨θ⟩.** Las 17 cargas de θ y las 10 de θk no se repiten, y juntas son
  exactamente las 27 cargas del sector θ de ⟨θ⟩. Cada una lleva sus 3 puntos fijos: 3 familias.
* **V_W.** Por familia: en θ, **3 antitripletes de su(3)_W** (3 triángulos completos) y 8 singletes;
  en θk, 10 singletes. El sector ⅓ (θ², θ²k y sus conjugados) es todo singlete: ningún par y ningún
  triángulo. No hay su(2), así que **no hay (3, 2)**.
* **P*.** θ solo no tiene triángulos, pero θ ∪ θk tiene **3**, cada uno con estados de los dos
  sectores, unidos por los bosones del sector k. Hay 18 pares y **0 patrones (3, 2)**. En el sector ⅓
  zurdo hay 6 pares sueltos y **ningún triángulo**.
* **Antiquarks.** En ningún punto aparece un triplete ni un antitriplete en ⅓. La ranura u^c, que la
  lectura de color abría en front-b-34, no se llena con un (3̄, 1) de ningún su(3).

## 6. R1944: la otra torsión

Con (c₁, c₃) = (−ω, −1) el modelo también es entero en los dos puntos. El sector k trae ahora **12
bosones**:

* en V_W, 6 neutros y 6 cargados con los mismos pesos que el hexágono de su(3)_W, que queda duplicado;
* en P*, 8 neutros y 4 cargados que duplican los 4 del sector sin torcer.

En total hay 34 bosones. Las anomalías U(1)⁶ tienen la forma de Green–Schwarz de un solo U(1) anómalo,
con κ = ¼ como en el punto base (R1745). Las cargas ⅙ son 10 en θ, contenidas en las 13 de θk, y no
forman **ningún triángulo** en ningún punto. Tampoco hay (3, 2).

## 7. R1945: los Yukawas ⅙ + ⅓ + ½ = 1

Las cargas de Q (⅙) y u^c (⅓) no cambian, pero los escalares H de θ³ y θ³k sí. Contando canales con
conservación de U(1)⁶ (como en R1746):

| trío | V_W | P* | punto base |
|---|---|---|---|
| θ · θ² · θ³ | 0 | 12 | 8 |
| θ · θ²k · θ³k | 8 | 22 | 16 |
| θk · θ² · θ³k | 6 | 6 | 6 |
| θk · θ²k · θ³ | 4 | 14 | 12 |
| total | 18 | 54 | 42 |

Con la torsión − hay 24 en los dos puntos (6 por trío). En V_W se pide además la invariancia de su(3)_W:
si Q está en uno de los 3 triángulos, el acoplamiento tiene que existir para los tres estados del
triángulo con el mismo u^c. Eso **no pasa nunca** (0 de 6 triángulos posibles en los dos tríos con θ).
Los canales que existen solo acoplan singletes de su(3)_W.

## 8. R1946: por qué ninguno de los dos puntos funciona

1. **Qué hace falta.** Con «familias = puntos fijos», un (3, 2) que se repita en las tres familias
   necesita raíces de clase 0 (ciegas a las familias) que actúen sobre las cargas ⅙. Para eso hay que
   formar dentro de ellas un su(3) y un su(2).
2. **La cota R1803 no es el obstáculo.** Una raíz con carga c solo puede llevar una carga ⅙ a otra si
   c² ≤ 4/3. Todas las raíces cargadas de V_W y P* tienen c² = 2/3, así que podrían actuar.
3. **Lo que falla es el contenido de raíces.** La parte de clase 0 es su(3)_W en V_W y abeliana en P*.
   Además, en el barrido de B² de R1704, los pesos de clase 0 llegan siempre en hexágonos completos
   (su(3)), nunca como un su(2) suelto.
4. **k no lo puede cambiar.** k fija L_ω entero. En los dos puntos calculados (torsión +), los pesos de
   las raíces de G son los de ⟨θ⟩: k las deja en el sector sin torcer o las muda al sector k con la
   misma carga. Y las cargas ⅙ son siempre las mismas 27. Así que la estructura de multipletes de ⅙
   bajo G es la de ⟨θ⟩, y el resultado de R1481 (ningún doblete repetido por familias en B⁴) pasa a G.
   *(Que esto valga en todo B⁴, y no solo en los dos puntos, es un argumento físico.)*

## 9. R1947: veredicto y lo que implica

* **Real (código):** ⟨θ⟩ × ⟨θ³_L⟩ es consistente en V_W y en P*, con las dos torsiones y las mismas
  fases. En P*, k muda raíces al sector torcido. Con la torsión −, el sector k duplica las raíces.
* **No:** con «familias = puntos fijos» no aparece ningún (3, 2) ni antiquarks quirales del sector ⅓.
  En V_W el único factor ciego a las familias es su(3)_W, sin su(2). En P* no hay ninguno.
* **Lo que implica para la línea Leech ℤ₆ × ℤ₂:** las dos lecturas de los 3 puntos fijos están ya
  cerradas en Leech. «Color = puntos fijos» deja 27 tripletes netos (R1747). «Familias = puntos
  fijos» no tiene su(2) ciego a las familias. Cualquier ℤ₂ que fije L_ω hereda las dos cosas.
* **Lo más prometedor:** salir de Leech. Hace falta una red con plano sin raíces (D₁ = 3, Z6-II, R1804)
  que tenga raíces de clase 0 con c² < 4/3 formando su(3) ⊕ su(2). R1803 lo deja abierto: en N(D₄⁶)
  las 18 raíces tienen c² = 4/3 exacto y no tocan las familias.

## 10. Callejones sin salida (contados pronto)

* **«En los puntos enhanced, k rompe o agranda el álgebra de forma útil»:** no. En V_W no la toca. En
  P* la recompone igual. Con la torsión −, la duplica sin crear su(2) ni triángulos nuevos.
* **«El sector ⅓ da antiquarks quirales en V_W o P*»:** no. Es singlete de todos los su(3).
* **«Con un Yukawa ⅙ + ⅓ + ½ = 1 basta»:** los canales existen (18 o 54), pero ninguno acopla un
  triplete entero de su(3)_W.
* **front-b-37** (la cota R1803 en otras redes) no está publicado en el remoto. La coordinación queda en
  el issue #606.

## Referencias

* B. Bakalov, V. G. Kac, *Twisted modules over lattice vertex algebras*, arXiv:math/0402315 (§4).
* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551 (sin
  arXiv).
* C. Vafa, *Modular invariance and discrete torsion on orbifolds*, Nucl. Phys. B 273 (1986) 592 (sin
  arXiv).
