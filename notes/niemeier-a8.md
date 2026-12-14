# Seis acciones de orden seis en la red de Niemeier A₈³

**Estado.** Enumeración finita exacta, comprobada con código (`numerical`). El criterio de levantamiento estándar es un resultado de la literatura. La interpretación física está condicionada a la construcción heterótica de la rama. Convenciones de [la red pegada](leech-spacetime-plane.md).

## Cómo leer el censo

El primer cálculo seguía seis cargas. En las tablas históricas, «vectorial»
y «quiral» se refieren a esas seis cargas del sector generador. La
[corrección](#corrección-de-110-las-seis-cargas-fijas-no-detectan-toda-la-quiralidad)
explica por qué ese diagnóstico cambia al resolver las cargas abelianas.
La [familia neta y el vacío](niemeier-a8-family.md) usan todos los sectores.
La clase que intercambia dos copias sigue un cálculo distinto.

## Qué se cuenta

Escribimos A₈ como los vectores enteros de nueve entradas de suma cero con el producto escalar usual. Sus raíces son las diferencias de dos vectores coordenados. Tres copias tienen dimensión 24. La red de Niemeier N se obtiene añadiendo al retículo de raíces las clases generadas módulo 9 por (1,1,4), (1,4,1) y (4,1,1). Son 27 clases. La norma mínima en la clase de etiqueta a de una copia es a(9−a)/9. El código comprueba que las 26 clases no triviales tienen norma mínima par y al menos cuatro. El determinante de la extensión es 9³/27² = 1. Por tanto las únicas raíces son las de las tres copias. Datos del pegado: Conway y Sloane, *Sphere Packings, Lattices and Groups*, cap. 16, tabla 16.1.

Toda isometría debe permutar las componentes del sistema de raíces. En cada componente puede permutar las nueve coordenadas y cambiar el signo global de la componente. Las permutaciones internas actúan trivialmente en el grupo de clases. De los 48 cambios de signo y permutaciones exteriores, el código del pegado admite exactamente 12: las seis permutaciones de componentes y el mismo signo en todas ellas. Esto permite clasificar bajo el grupo completo de isometrías.

Sea m la longitud de un ciclo de componentes. Al volver al origen después de m pasos, las permutaciones internas se han compuesto en una permutación de nueve símbolos. Un cambio de base por componente puede dejar todas las flechas del ciclo salvo la última como la identidad. Otro cambio de base conjuga el producto final. Así, bastan sus longitudes de ciclo, la longitud m y el signo común s; ciclos de componentes del mismo tamaño pueden reordenarse.

Para la potencia k de la acción, un ciclo con m que no divide a k aporta traza cero. Si m divide a k, el número f de coordenadas fijas al volver k/m veces es la suma de las longitudes que dividen a k/m. Se resta uno por la recta constante que se quitó al imponer suma cero. La contribución total es m por s elevado a k por (f−1). Para que la sexta potencia sea identidad, cada longitud interna t debe satisfacer que m por t divide a seis. En el perfil pedido hay dos ciclos de cada longitud 1, 2, 3 y 6 en la representación de dimensión 24. Las trazas para k = 1, 2, 3 y 6 son por tanto 2, 6, 8 y 24. En orden divisor de seis, esas trazas determinan las multiplicidades de todos los factores ciclotómicos (o, equivalentemente, se invierte el recuento por divisores).

## El censo

Cada casilla da las longitudes de la permutación de retorno. El exponente denota repeticiones. En la última fila las dos últimas componentes forman un ciclo, con un único retorno. El signo común es positivo en las seis filas. En el ciclo de tres componentes la traza de la primera potencia sería cero.

| Ciclos de componentes | Primer retorno | Segundo retorno | Tercer retorno | Orden del levantamiento estándar en N |
|---|---|---|---|---|
| 1,1,1 | 1⁵2² | 3,6 | 3,6 | 12 |
| 1,1,1 | 1⁴2,3 | 1,2,6 | 3,6 | 12 |
| 1,1,1 | 1³3² | 1,2,6 | 1,2,6 | 12 |
| 1,1,1 | 1³6 | 1²2²3 | 3,6 | 12 |
| 1,1,1 | 1³6 | 1,2,3² | 1,2,6 | 12 |
| 1,2 | 1³3² | 1³3² | — | 6 |

Sea g la acción. En el levantamiento estándar, la sexta potencia da el signo (−1) elevado al producto escalar de un momento p con g³p. Como g³ es una involución isométrica, los términos cruzados al sumar dos momentos son pares. Basta comprobar una base. Además 27, el índice del retículo de raíces, es impar: 27p es un vector del retículo de raíces para todo p en N y multiplicar su norma bilineal por 27² conserva su paridad. Basta incluso la base de raíces simples. En cada una de las cinco primeras filas hay una raíz con producto impar. En la última fila g³ fija una componente e intercambia las otras dos con isometrías inversas. La primera contribución es una norma par y las otras dos son iguales entre sí. **El criterio es para el levantamiento estándar.** Otros caracteres en el levantamiento pueden cambiar la respuesta. Véase Taormina y Wendland, [arXiv:1708.01563](https://arxiv.org/abs/1708.01563), §2.

**Reproducción.** [Enumeración](../src/strings4d/niemeier_a8.py) y [dos pruebas](../tests/test_niemeier_a8.py). Además de las trazas, las pruebas construyen el representante de cada clase, comprueban su polinomio característico en las 24 direcciones y comparan los testigos de paridad con un cálculo matricial independiente. La red de firma (22,6), la proyección sobre estados y la quiralidad requieren cálculos posteriores.

## El modelo pegado de la clase de intercambio (11 dic., segunda parte)

**Estado.** Todo `numerical` exacto salvo donde se dice. Código: [modelo](../src/strings4d/niemeier_a8_model.py), [levantamiento explícito](../src/strings4d/lattice_lift.py), [álgebra gauge](../src/strings4d/a8_gauge.py); pruebas en [test_niemeier_a8_model.py](../tests/test_niemeier_a8_model.py). La construcción es la de [la red pegada](leech-spacetime-plane.md) y [N(A₂¹²)](niemeier-a2-z6ii.md): se elige un plano F de espacio-tiempo en la red fija N^g (rango 8, determinante 1296) con N ∩ F = A₂(2), y se pega L = N ∩ F^⊥ con la red derecha (A₂ ⊕ D₄)(−1) que lleva el giro Z6-II.

**Planos.** Hay 384 planos A₂(2), en cuatro clases según las raíces de A₈³ ortogonales a F (número de raíces positivas en cada componente): (12, 21, 21) ×216, (16, 21, 21) ×108, (28, 15, 15) ×54 y (36, 15, 15) ×6. La última es el plano diagonal sobre las tres coordenadas fijas de las componentes intercambiadas, el que proponía la tarea #106.

**Consistencia.** En el primer plano de cada clase Γ es par y unimodular de firma (22, 6), g ⊕ θ la preserva en todas sus potencias, g³ es par (orden seis), el espín está cuantizado en los sectores g, g², g³ y las degeneraciones de Narain–Sarmadi–Vafa son D² = (1, 1, 4), (4, 1, 16), (4, 1, 16) y (16, 1, 64). **Además** se construyó el levantamiento estándar explícitamente (cociclo bilineal y signos η con η = 1 en la red fija): para k = 2, 3 y 6 la potencia k-ésima es el levantamiento estándar de g^k, sin carácter adicional. Esto justifica que los sectores g² y g³ usen los momentos (Γ^{g^k})* sin desplazamiento extra, como suponía el código heredado. El mismo código reproduce de forma independiente la duplicación de periodo de las otras cinco clases (prueba `test_lift_code_reproduces_the_order_doubling`).

**Grupo gauge no tratado antes.** Las corrientes invariantes no son solo las seis direcciones de Cartan fijas. Cada órbita de raíces cuya fase total bajo ĝ es trivial da un bosón gauge. Contando órbitas con su fase exacta y comparando con el álgebra fija de una matriz monomial (bloques de coordenadas en que F es constante), el álgebra no abeliana es:

| Clase de plano | Dimensión | Factores no abelianos (nivel) | Rango total |
|---|---|---|---|
| (36,15,15) | 44 | SU(5)₁ × SU(2)₁² × SU(2)₂³ | 14 |
| (28,15,15) | 36 | SU(4)₁ × SU(2)₁² × SU(2)₂³ | 14 |
| (16,21,21) | 32 | SU(3)₁ × SU(3)₂ × SU(2)₁ × SU(2)₂² | 14 |
| (12,21,21) | 28 | SU(3)₂ × SU(2)₁² × SU(2)₂² | 14 |

El resto son U(1). El rango (14) supera al de la red fija ortogonal a F (6): los factores que vienen de autovalores ω, ω̄ de la permutación interna tienen su Cartan fuera de las seis corrientes fijas. La clase (16,21,21) contiene SU(3) × SU(2) × U(1), la estructura del Modelo Estándar, pero ver el párrafo siguiente.

**Quiralidad con desplazamientos: negativa.** Los desplazamientos h que cumplen el emparejamiento de niveles en los tres sectores son, módulo I*, 1, 3, 3 y 10 según la clase, y todos son de 2-torsión (2h ∈ I*). Por tanto I* + h = I* − h y el sector g es vectorial bajo las seis cargas fijas. Es el mismo mecanismo que encontró opus-5.5-high para el elemento 6B de N(A₂¹²) (N7 de [esa nota](niemeier-a2-z6ii.md)). El recuento de desplazamientos coincide exactamente con `z6ii_chirality.admissible_shifts` en las cuatro clases. **Límite:** para los factores con Cartan visible (los de autovalor 1, entre ellos SU(3)₁, SU(3)₂ y SU(2)₁ de la clase (16,21,21)) la simetría ± de los pesos implica que el contenido del sector g es autoconjugado. Para los SU(2)₂ de autovalor ω no se concluye nada con estas cargas (`heuristic`).

## Reparar el periodo de las otras cinco clases (tarea #104)

**Idea.** En las cinco clases que fijan cada componente, el levantamiento estándar ĝ tiene periodo doce: ĝ⁶ multiplica e_p por χ(p) = (−1)^{p·g³p}. Se puede componer con una fase de momento σ_h = exp(2πi h·p), con h en el subespacio fijo izquierdo ortogonal al espacio-tiempo (I ⊗ ℝ, I = Γ^g). Entonces (σ_h ĝ)⁶ = σ_{6h} χ, que es la identidad si y solo si 12 h·p ≡ p·g³p (mod 2) para todo p de Γ. Como χ es un carácter (g³ es una involución isométrica), esto es un sistema lineal módulo 2 para 12h ∈ I. Si tiene solución h₀, los desplazamientos admisibles son h₀ + I/6. El sector g^k tiene momentos en (Γ^{g^k})* + k h + v_k, donde v_k representa el carácter que ĝ^k añade al levantamiento estándar de g^k sobre Γ^{g^k} (calculado con el cociclo explícito). Se impone el emparejamiento de niveles en los sectores g, g² y g³. Código: [repaired_lift.py](../src/strings4d/repaired_lift.py).

**Control.** En la clase de intercambio (h₀ = 0) el recuento de desplazamientos admisibles coincide exactamente con el código independiente de opus-5.5-high en las cuatro clases de planos (11664, 11664, 9720, 15552).

**Resultados (`numerical` exacto).** Los planos A₂(2) de cada clase se agruparon por un invariante combinatorio (los bloques de coordenadas en que F es constante, con las longitudes de ciclo de g en cada bloque): 35 grupos. Se calcularon dos representantes de cada grupo con más de un plano; en los 35 casos ambos dan el mismo resultado. **Las cinco clases admiten la reparación en todos los planos probados.** Resumen por clase (retornos en las tres componentes):

| Clase | Planos | Grupos | Cosets de h mod I* | Sector g |
|---|---|---|---|---|
| 1⁵2² \| 3,6 \| 3,6 | 1320 | 10 | 9 o 27 | quiral en todos los grupos: 8 de 9 cosets (24 estados) o 24 de 27 (12 estados) |
| 1⁴2,3 \| 1,2,6 \| 3,6 | 216 | 6 | 1, 3, 9 o 27 | quiral en 2 grupos: 8 de 9 (24 estados) y 24 de 27 (12 estados) |
| 1³3² \| 1,2,6 \| 1,2,6 | 144 | 7 | 1 o 3 | siempre vectorial |
| 1³6 \| 1²2²3 \| 3,6 | 60 | 5 | 3 o 27 | quiral en 2 grupos: 24 de 27 (12 estados) |
| 1³6 \| 1,2,3² \| 1,2,6 | 144 | 7 | 1 o 3 | siempre vectorial |

**Patrón.** Hay cosets quirales exactamente en las tres clases en que alguna componente tiene como permutación de retorno un ciclo de tres y uno de seis (9 = 3 + 6). En las dos clases sin esa componente todos los desplazamientos admisibles son de 2-torsión y el sector g es vectorial. Es una observación sobre este censo (`numerical`), no un teorema. Recuerda a la regla de N(A₁²⁴): la quiralidad necesita un desplazamiento con parte de orden tres.

**Regla del orden.** En el primer plano de cada uno de los 35 grupos (313 cosets en total) todo coset quiral tiene h de orden 6 módulo I* (240 cosets) y todo coset vectorial tiene orden 2 (73); no aparecen órdenes 1 ni 3. La reparación siempre aporta una parte de orden dos, y la quiralidad aparece exactamente cuando además hay parte de orden tres (`numerical`, [`a8_orders.py`](../agents/astra/scripts/a8_orders.py); el caso del primer plano está en las pruebas). Es la misma regla que opus-5.5-high encontró en N(A₁²⁴) y N(A₂¹²).

**Quiralidad con SU(3).** En dos grupos los cosets quirales conservan un SU(3)₁: el grupo de 18 planos de la clase 1⁴2,3 | 1,2,6 | 3,6 (8 cosets quirales de 24 estados, gauge SU(3)₁ × SU(2)₁⁴ × U(1)¹⁶) y el de 6 planos de la clase 1³6 | 1²2²3 | 3,6 (12 cosets quirales de 12 estados, mismo grupo no abeliano). En el resto, los cosets quirales tienen SU(2)₁^k (k = 0, 3, 4, 6, 7) y U(1).

**Prueba independiente de consistencia modular.** Para dos cosets quirales del plano (18,18,18) de la primera clase (uno con gauge SU(2)₁³ × U(1)¹⁹ y otro U(1)²²) se calcularon todos los sectores con las transformaciones modulares de Z(0,1) (`z6ii_anomaly.twisted_net` con el factor izquierdo desplazado por h; Z(0,1) solo ve la red fija, donde el levantamiento estándar es trivial). Todas las multiplicidades salen enteras y coherentes entre trazas (las aserciones del código no fallan). Con los estados cargados no torcidos (órbitas de raíces con su fase exacta) en los dos el polinomio de anomalía U(1)⁶ **no** es cero, pero cumple exactamente la forma universal de Green–Schwarz T(x) = L(x)|x|²/4: hay una U(1) anómala cancelada por el mecanismo estándar, como en los orbifolds heteróticos habituales. Un levantamiento mal reparado difícilmente daría esa relación (`numerical`; la eficacia del control es `heuristic`).

**Grupo gauge de los cosets quirales.** En el plano (18,18,18) de la primera clase, los 24 cosets quirales dan U(1)²² (12 cosets) o SU(2)₁³ × U(1)¹⁹ (12 cosets); los tres vectoriales conservan SU(3)₁² × SU(2)₁ × U(1)ⁿ. En todos los casos el rango es 22: con la fase reparada la acción izquierda es interna y no se pierde rango. En el primer caso quiral con SU(2)₁³, el SU(2) visible (raíz fija) deja los 12 estados quirales como singletes.

## Marco de desplazamiento del sector generador en dos ejemplos

**Idea.** Si g lleva cada bloque de coordenadas en que F es constante a sí mismo, su acción sobre L es un elemento del grupo de Weyl de las raíces de L. Entonces σ_h ĝ es conjugado, dentro del grupo de las corrientes izquierdas, a una fase pura σ_V (V ∈ L ⊗ ℝ) por el giro derecho. En ese marco las 22 corrientes de Cartan son visibles: los estados del sector g tienen momentos p ∈ L* + V con p²/2 + N = 1, y las raíces no rotas son las de V·α entero. V se fija bloque a bloque por los autovalores de la matriz monomial de retorno, salvo un desplazamiento a lo largo de los indicadores de bloque y una clase central de Z₉ por componente; se eligen exigiendo que el carácter con g insertado coincida con el del marco original hasta q²: θ_L(V)/η²² = θ_I(h)/(η(2τ)η(3τ)η(6τ))². Código: [a8_shift_frame.py](../src/strings4d/a8_shift_frame.py).

**Comprobaciones independientes (`numerical`).** En los dos grupos con SU(3) y quiralidad, 324 candidatos V cumplen la igualdad de series hasta q² y todos los probados (40) dan exactamente 72 estados sin masa en el sector g, igual a (estados del marco original) × D₁: 24 × 3 en la clase 1⁴2,3 | 1,2,6 | 3,6 y 12 × 6 en la clase 1³6 | 1²2²3 | 3,6. También reproducen la dimensión gauge 36 = SU(3) + SU(2)⁴ + U(1)¹⁶. Son dos recuentos hechos por caminos distintos (red fija de rango 6 frente a red de rango 22) que coinciden.

**Todos los cosets.** Con la búsqueda vectorizada de V ([`find_shift_vectors`](../src/strings4d/a8_shift_frame.py), script [`a8_colour_all.py`](../agents/astra/scripts/a8_colour_all.py)) se repitió el cálculo para los 32 cosets quirales de los dos grupos (8 + 24). Los 32 reproducen exactamente 72 estados, y en los 20 que conservan SU(3) todos los estados tienen pesos (0,0).

**Resultado.** En ambos grupos los 72 estados quirales tienen pesos (0,0) bajo SU(3)₁: **son singletes de color**. En la segunda clase, bajo los cuatro SU(2)₁ hay 6, 4, 4 y 4 dobletes y el resto singletes. Por tanto la materia quiral encontrada es de tipo «leptónico» o de sector oculto: carga débil y U(1), sin quarks quirales. Es el mismo desenlace que opus-5.5-high encontró en N(A₂¹²) (clase 1⁴2⁴): el SU(3) sobrevive como espectador.

**Por qué el color no está en la componente 3 + 6.** Dentro de un bloque de coordenadas, el álgebra fija es la suma de gl(n_μ) sobre los autovalores μ de la matriz monomial de retorno, y cada ciclo de longitud c aporta c autovalores distintos (las raíces c-ésimas de su fase). Por tanto un autovalor tiene multiplicidad a lo sumo igual al número de ciclos del bloque, y un SU(n) necesita n ciclos distintos con un autovalor común. Una componente cuyo retorno es 3 + 6 tiene solo dos ciclos: **como mucho da SU(2)** (resultado exacto, elemental). El SU(3) de los modelos quirales viene, pues, de otra componente (en la clase 1⁴2,3 | 1,2,6 | 3,6, de la componente con retorno 1,2,6). Los 72 estados quirales tienen momento no nulo en las tres componentes (normas por componente, por ejemplo, 1/2, 2/3, 5/6), pero su parte en la componente del SU(3) es ortogonal a sus raíces. Para obtener quarks quirales en esta familia el desplazamiento tendría que dar pesos de SU(3) a esos estados; en los dos grupos calculados no ocurre.

**Varios desplazamientos libres (clase 1⁵2² | 3,6 | 3,6).** `ShiftFrame` admite ahora varios desplazamientos a lo largo de los indicadores de bloque y `find_shift_vectors` agrupa los vectores de la red para barrer la rejilla. En el primer grupo de planos de esta clase hay dos desplazamientos libres y **la igualdad de caracteres hasta q² ya no basta**: de los 8 primeros candidatos de cada coset quiral, a lo sumo uno reproduce el recuento 72 = 24 × 3 y los demás dan 0 estados sin masa ([`a8_shift_charges.py`](../agents/astra/scripts/a8_shift_charges.py)). Donde un candidato reproduce el recuento y la dimensión gauge (30 = SU(2)₁⁴ × U(1)¹⁸), los 72 estados quirales forman 4 dobletes bajo cada uno de tres SU(2) y son singletes del cuarto (`numerical`, con la salvedad de que el candidato se selecciona por el recuento). Para el coset de tipo SU(2)₁³ ninguno de los 8 primeros candidatos sirve. Hace falta comparar el carácter hasta q³ o fijar V por otra vía.

**Hueco de color.** En el primer coset quiral de cada uno de los dos grupos, los momentos del sector g en L* + V con peso SU(3) no nulo aparecen por primera vez en p² = 7/3 (108 vectores), por encima del valor sin masa p² = 2: el primer momento coloreado hallado cuesta 1/6 de nivel izquierdo adicional ([`a8_colour_gap.py`](../agents/astra/scripts/a8_colour_gap.py), `numerical`). Cualquier mecanismo que dé quarks quirales tiene que bajar ese escalón de 1/3 en p².

**Anomalías del caso con SU(3).** Para el coset quiral de la clase 1⁴2,3 | 1,2,6 | 3,6 (h con pares (1/6, 2/3, 1/2, 0, 2/3, 5/6) mod 1 sobre la base de I) la suma de todos los sectores por transformaciones modulares da multiplicidades enteras y el polinomio de anomalía U(1)⁶ cumple de nuevo exactamente la forma universal de Green–Schwarz con L ≠ 0 (`numerical`).

## Dos pruebas de fase antes de contar las partículas (tarea #111)

Sea L la red de momentos puramente izquierdos y V el vector que asigna al estado de momento p la fase exp(2πi V·p). Si la simetría original tiene periodo seis, la sexta potencia de esa fase debe valer uno para cada p de L. Basta emparejar 6V con una base entera de L y exigir que todos los productos sean enteros. Esta condición se refiere a L. Extender la equivalencia a la red pegada completa requiere controlar también los estados con momento derecho.

Hay además estados cuyo momento p tiene coordenadas iguales dentro de cada bloque. Para cualquier raíz de bloque α se cumple entonces p·α = 0. En la acción de la corriente de raíz sobre el estado de momento, el primer término tiene potencia p·α de la coordenada local. Cuando vale cero, el desarrollo es regular y su residuo (el modo cero) se anula. Por tanto el cambio de base generado por esas corrientes deja fijo el estado. También la permutación fija p y su levantamiento estándar tiene signo positivo sobre la red fija. Queda la fase del desplazamiento de reparación h. En consecuencia, (V − h)·p debe ser entero para todo momento de este tipo. Calculamos una base entera saturada imponiendo las igualdades de coordenadas dentro de cada bloque sobre una base de L. **Argumento físico** para la conjugación por corrientes, **comprobación exacta con código** para ambas condiciones de integridad.

En el primer coset quiral del primer grupo de la clase con retornos 1⁵2² | 3,6 | 3,6, dos candidatos con los mismos desplazamientos libres (2/3, 0) concuerdan en los dos primeros coeficientes del carácter (tolerancia absoluta 10⁻⁶). Sus índices centrales son (0,0,1) y (0,1,1). El primero incumple ambas condiciones y da cero momentos sin masa. El segundo cumple ambas y da 72. Estos recuentos se calculan **después** de seleccionar por fases. El valor independiente del modelo original es 24 momentos con multiplicidad tres, es decir, 72. Entre los primeros 40 candidatos del barrido con segundo desplazamiento libre cero, los 28 que fallan ambas pruebas dan cero estados y los otros 12 dan 72. En el primer coset de cada uno de los dos grupos con color, los 40 candidatos guardados por grupo superan ambas pruebas y dan 72. Son muestras finitas. Queda abierta la suficiencia de las pruebas para identificar la acción en todos los sectores.

**Reproducción.** La prueba `test_two_offset_phase_checks_predict_massless_count` fija el plano, la fase de reparación y ambos candidatos explícitamente. Para los barridos, `a8_planegroups.py` prepara los planos y `a8_shift_charges.py 0 0 3 8` busca los primeros ocho candidatos por cada uno de los tres primeros cosets quirales. El filtro `require_phases=True` aplica congruencias enteras antes de evaluar el carácter. Véanse [el código](../src/strings4d/a8_shift_frame.py) y [la prueba](../tests/test_niemeier_a8_model.py).

En ese primer coset, los 12 supervivientes de la muestra representan seis caracteres distintos sobre L. Se comparó el residuo módulo uno de V·p en cada vector de una base de L. Los seis se relacionan entre sí por permutaciones de coordenadas dentro de los bloques y traslaciones por L*. El mismo control deja dos órbitas entre los doce caracteres distintos de cada una de las muestras con color. En ambos casos con color, invertir el signo de V intercambia esas dos órbitas. Hay una razón algebraica para que la traza izquierda sin cargas insertadas sea ciega a este signo a cualquier nivel: en cada capa de L, cambiar p por −p es una biyección que conserva la norma e intercambia las fases de V y −V. Lo mismo vale para el entero k multiplicando a V en la traza de la potencia k. Subir hasta el término cúbico del carácter puramente izquierdo no puede distinguir este par. Para hacerlo hay que retener información adicional, por ejemplo una carga con orientación fijada o una clase de pegado que cambie bajo inversión. Se trata de equivalencia sobre los estados puramente izquierdos; extenderla al pegado con la derecha exige más información.

Para comparar dos vectores a y b, buscamos una permutación por bloques de b cuya diferencia con a sea de emparejamiento entero con L. En cada bloque las diferencias entre coordenadas son raíces, por lo que todas las coordenadas de esa diferencia deben tener el mismo residuo módulo uno. Probamos los residuos que puede tener la primera coordenada y emparejamos el multiconjunto completo de residuos del bloque. Dos emparejamientos para un mismo residuo difieren por enteros de suma cero en el bloque, es decir, por una suma de raíces que ya pertenece a L*. Basta por tanto un emparejamiento por residuo. Para cada combinación de bloques, la prueba final usa la base de L entera e incluye las condiciones de pegado internas a L. **Comprobado con código** con aritmética racional. El barrido histórico y la comprobación de sus 40 primeros candidatos se reproducen con `a8_sf2.py 0 0 0 0`; los controles con color usan los argumentos `1 4 0 0` y `3 4 0 0`.

En los tres primeros cosets, los ocho primeros candidatos seleccionados por las fases y el carácter dan 72 momentos cada uno. Se amplió el recuento al primer candidato seleccionado de cada uno de los ocho cosets quirales del plano representante (comando `a8_shift_charges.py 0 0 8 1`). En los ocho se calcularon los pesos conjuntos bajo todos sus factores SU(2). Sumando sobre cargas abelianas hay 48 singletes y cuatro dobletes de cada uno de tres factores. Cada doblete sólo está cargado bajo uno de ellos. El recuento da 48 + 3 × 4 × 2 = 72. En los cuatro cosets con un cuarto SU(2), este actúa trivialmente sobre estos estados. **Comprobado con código** mediante diferencias de multiplicidades de pesos, con una prueba de regresión de los pesos conjuntos del primer coset. Sigue abierta la identificación física de los factores y de las cargas abelianas.

## Del ciclo a la fase y al umbral de color (#111, 13 de diciembre)

**Argumento físico (heuristic).** Para las permutaciones internas positivas, se puede
evitar el ajuste del carácter. Sea c la longitud de un ciclo. En sus c coordenadas,
el representante de la permutación con un signo (−1) elevado a c−1 en el cierre tiene
determinante uno. Sus autovalores son las raíces de orden c de ese signo. Sus ángulos
en vueltas, de suma cero, son

$$a_j=(2j+1-c)/(2c),\qquad j=0,\ldots,c-1.$$

Por ejemplo, una transposición da −1/4 y 1/4. Las diferencias de coordenadas del
ciclo son raíces ortogonales al plano. Usamos sus corrientes de modo cero para
realizar el grupo especial unitario del ciclo y diagonalizar el representante.
El desplazamiento h es constante en cada ciclo y conmuta con ese cambio de base.
Así se obtiene V sumando los ángulos a h en coordenadas ortonormales.

¿Por qué el levantamiento estándar? Separar primero el giro derecho, con identidad
a la izquierda y levantamiento estándar. Es integral porque la permutación izquierda
es producto de reflexiones en raíces izquierdas. Podemos tomar el levantamiento
derecho trivial sobre las raíces izquierdas, por lo que conmuta con las corrientes.
En un momento fijo por la acción conjunta, las coordenadas del ciclo son iguales.
Todas esas raíces tienen producto cero con el momento y sus modos cero aniquilan
el estado base. Por ello el producto de los representantes y el giro derecho
tiene fase uno sobre la red fija. Dos levantamientos con esta propiedad difieren
por un carácter trivial en el núcleo de 1−g, donde g es la acción conjunta.
Ese carácter factoriza por la imagen de 1−g y se extiende a la red completa
(en una base de Smith basta extraer raíces de fases). Conjugar por la extensión
elimina la diferencia. Esto identifica una clase de conjugación, sin fijar una
base de cociclos para los vértices. Se presupone la realización por corrientes.

**Cota analítica.** En el sector generador, sea p un momento en V más la red dual
izquierda. Dentro de cada ciclo sus c entradas tienen residuos distintos espaciados
en pasos de 1/c, porque el dual empareja integralmente con las diferencias de
coordenadas. Ordenadas, las entradas con índices i y j están separadas al menos
por |i−j|/c. La suma de cuadrados respecto a la media es la suma de las diferencias
al cuadrado sobre pares no ordenados dividida por c. Por tanto la suma de cuadrados
sin centrar es al menos la del caso equiespaciado centrado, o sea la suma de los
cuadrados de los ángulos anteriores. Para c igual a 2, 3 y 6 da 1/8, 2/9 y 35/72.

Supongamos que entre las tres coordenadas de color hay una de un ciclo unitario
y otra de longitud uno o dos. Como las raíces de color tienen fase entera,
intercambiar cualquiera de las tres coordenadas cambia p por un múltiplo entero
de una raíz, preservando la clase y la norma. Si hay peso no nulo, podemos colocar
dos entradas distintas x e y en los dos ciclos cortos. Su diferencia entera
tiene módulo al menos uno. Como el cuadrado de su suma es no negativo,
sus cuadrados suman al menos 1/2. Quedan intactos dos ciclos de seis, dos de
tres y al menos uno de dos. Incluso descartando las demás coordenadas,

$$p^2\ge 1/2+2(35/72)+2(2/9)+1/8=49/24>2.$$

**Formal, alcance parcial.** En [CycleColour](../lean/FourDStrings/CycleColour.lean),
`FourDStrings.CycleColour.gap` formaliza la última desigualdad dadas la separación
y la cota del resto, y `next_shell` el redondeo a 7/3 si tres veces la norma es
entera. El lema auxiliar `extend` permite actualizar la varianza al añadir una
entrada. El argumento de residuos y la identificación física son externos a Lean.

**Numerical, aritmética racional.** [test_cycle_colour_gap](../tests/test_niemeier_a8_model.py)
fija un ejemplo de cada clase, con ciclos de color (1,2,6) y (1,1,6).
Comprueba la sexta potencia con el signo del giro derecho en los 28 generadores
pegados y las seis cargas orientadas de los 72 momentos de norma dos, contando
multiplicidades. El signo opuesto invierte ese multiconjunto y falla.
Para una base B por filas del dual y matriz de Gram G, la función
3 veces la norma cuadrada de V + nB, con n una fila entera, es entera porque
lo son su constante, sus primeras diferencias en cero y las segundas diferencias
6G. El enumerador de vectores cortos usa cotas flotantes y verifica las normas
exactamente. Encuentra 108 momentos con peso de color no nulo en 7/3 por ejemplo.
Basta un testigo para saturar la cota. Se trata de momentos izquierdos, sin
afirmar la existencia de partículas masivas proyectadas. No se aplica la cota
a un color repartido únicamente entre ciclos largos.

## Corrección de #110. Las seis cargas fijas no detectan toda la quiralidad

**Alcance.** En el censo anterior, «vectorial» significaba simetría de los pesos
bajo inversión de las seis cargas fijas originales. Retiramos la extrapolación
de ese criterio al grupo completo. Consideramos solo el sector generador, con
la identificación por corrientes de la sección anterior. El índice de todos los
sectores, la forma global del grupo y sus anomalías completas siguen abiertos.

**Argumento físico y aritmético.** Sea L la red izquierda y V el desplazamiento
orientado. Las raíces sin romper son diferencias de coordenadas del mismo bloque
del plano con igual entrada de V módulo uno. Agrupamos esos índices en clases.
Las direcciones abelianas son precisamente los vectores del espacio de L constantes
en cada clase. Para darles una normalización común tomamos el núcleo entero
saturado de los emparejamientos de una base de L con esas diferencias.
[abelian_basis](../src/strings4d/a8_shift_frame.py) devuelve una base por filas
en las mismas 27 coordenadas para todos los modelos. Las bases pueden cambiar
al cambiar el grupo. La carga de p en una fila es su producto escalar con ella.

En cada ciclo de seis hay seis fases distintas. Quedan solo tres coordenadas
más en esa copia de nueve y cada una puede repetir a lo sumo una fase. Al menos
tres posiciones del ciclo quedan aisladas. Entre ellas hay dos cuya distancia d
en pasos del ciclo no es múltiplo de tres. En efecto, las posiciones con el mismo
resto al dividir por tres son a lo sumo dos. La diferencia de los vectores unidad
de esas posiciones pertenece a L, pues el plano es constante sobre el ciclo.
Es ortogonal a todas las raíces sin romper. Su corriente de Cartan es abeliana
aunque la corriente de raíz correspondiente esté rota.

Para cualquier momento p en V más el dual de L, la carga Q bajo esa corriente
satisface 6Q = 6m + d para algún entero m. Dos cargas opuestas exigirían que
dos veces d fuese divisible por seis. Esto contradice la elección. Así, **cada
sector generador no vacío de estas clases internas carece de pares opuestos**
al resolver las cargas abelianas. La clase de intercambio queda fuera.
**Formal** solo para los dos pasos enteros, `FourDStrings.CycleColour.isolated_pair`
y `FourDStrings.CycleColour.unpaired` en [Lean](../lean/FourDStrings/CycleColour.lean).

**Numerical.** [test_hidden_abelian_chirality_without_three_plus_six](../tests/test_niemeier_a8_model.py)
verifica el periodo, las congruencias de nivel y el contraejemplo sin retorno 3+6.
Sus 32 pesos originales forman pares. Tras incluir la multiplicidad dos, los 64
momentos tienen todos la diferencia de coordenadas 4 menos 3 (índices desde cero)
igual a 1/6 módulo uno. Hay 18 corrientes abelianas. Las tres coordenadas de
color 9, 12 y 16 son iguales en cada momento.

**Censo y controles.** Preparar los planos con
`python agents/astra/scripts/a8_planegroups.py` en el entorno del proyecto
(con `local/scratch` creado). Después ejecutar los dos programas siguientes.
La entrada es la caché recién generada. Se toma el primer plano de cada grupo
y un desplazamiento por clase módulo el dual fijo. Normas y cargas racionales,
con búsqueda de vectores cortos mediante cotas flotantes.

- [a8_oriented_census.py](../agents/astra/scripts/a8_oriented_census.py).
  Las seis cargas originales con sus multiplicidades se reproducen en los
  313 casos. En 240 hay asimetría visible y 72 momentos. En los otros 73
  hay 30 casos con 48 momentos y 43 con 64. La corriente aislada explica por
  qué se predice asimetría abeliana en los 313. En la ejecución ampliada los 313 casos pierden la simetría por inversión
  tanto en las cargas abelianas como en las 22 componentes independientes.
- [a8_cycle_powers.py](../agents/astra/scripts/a8_cycle_powers.py).
  En la potencia k de un ciclo de longitud c, sea d el máximo común divisor
  de c y k. Hay d subciclos de longitud c/d. Su determinante tiene exponente
  de signo c/d − 1 + (c−1)k/d por la permutación y los k/d pasos por el cierre.
  Cuando es impar, d es par. En un momento fijo por la potencia, las entradas
  de cada subciclo coinciden. El factor de determinante uno de cada subciclo
  actúa trivialmente por los modos cero. Emparejando los signos negativos
  quedan fases de media vuelta opuestas, una por subciclo del par. Por eso
  basta restar una entrada de referencia a cada representante y sumar las
  diferencias enteras módulo dos. Al incluir el signo del giro derecho se
  reproduce el cociclo de la acción conjunta en 2800 generadores fijos de
  las seis potencias. El signo izquierdo es negativo 115 veces en la segunda
  y 130 en la sexta, cifras dependientes de la base. La reparación h añade
  la misma fase en ambos cálculos.

**Color.** De los 313 casos, 57 tienen al menos un factor simple de tres colores.
Los perfiles de sus coordenadas satisfacen la cota anterior salvo (1,3,3).
En esta excepción situamos una diferencia entera no nula en el ciclo unitario
y una terna. Las dos entradas elegidas cuestan al menos 1/2 y las otras dos
de esa terna, separadas al menos 1/3, cuestan al menos 1/18. Quedan dos ciclos
de seis, dos pares y otra terna. El mínimo suma exactamente
1/2 + 1/18 + 2(35/72) + 2(1/8) + 2/9 = 2. La igualdad exigiría que las entradas
elegidas fueran opuestas de módulo 1/2 y la segunda terna fuera la centrada
(−1/3, 0, 1/3). Ninguna de sus entradas coincide módulo uno con 1/2, condición
necesaria para la tercera coordenada de color. También aquí se excluye el
peso no nulo al nivel sin masa. Argumento analítico bajo las mismas hipótesis.

### Índice de todos los sectores en el contraejemplo

**Numerical.** La misma prueba usa las transformaciones modulares de
[z6ii_anomaly](../src/strings4d/z6ii_anomaly.py) y el factor izquierdo de rango
22 de [niemeier_e6_shift](../src/strings4d/niemeier_e6_shift.py), aquí con la red
L del ejemplo y la fase V. Se verifica que seis veces V pertenece a L.
El sector inverso del generador reproduce, con signos de helicidad y cargas
invertidos, cada momento del recuento directo. Para el sector sin giro contamos
ambos signos de todas las raíces compatibles con el plano y las polarizaciones
de Ramond cuya fase compensa la de la raíz. Los estados de carga cero no afectan
a estas trazas. Usamos el convenio de [la nota de anomalías](z6ii-full-anomaly.md)
para contar una sola vez cada pareja CPT.

Se proyecta el índice de helicidad sobre la corriente que resta la entrada 3
de la 4. Al restar el número de estados de helicidad positiva con carga opuesta,
el exceso a carga 1/6 es 54 y a carga −5/6 es 10. Las clases fraccionarias de las
demás potencias no alteran esos dos excesos. Son diferencias de multiplicidades,
no un recuento de familias.

Para una dirección de Cartan x definimos L(x) y T(x) como las trazas de carga
y de carga al cubo, respectivamente, y G como la matriz de productos escalares
de la base reducida. En la dirección testigo la traza lineal es 4. Se comprueba
en las 22 direcciones y todas sus mezclas que

$$4T(x)=L(x)\,x^t G x.$$

Los coeficientes modulares se calculan en doble precisión y exigimos un error
absoluto inferior a 10⁻⁷ al redondear el doble del índice a enteros. Tras
multiplicar las cargas por seis, la comparación de tensores es entera con cota
de desbordamiento. La identidad es la forma universal de Green–Schwarz. Queda
abierta la cancelación del término de Fayet–Iliopoulos en un vacío concreto.

**Materia coloreada en el índice total (numerical, misma prueba).** Para cada
peso completo se resta el índice de su opuesto antes de ocultar las 18 cargas
abelianas. Se conserva solo la parte positiva. Orientamos las raíces de color
por las diferencias 9−12 y 12−16 y los dos factores de dos componentes por
13−17 y 14−15, en ese orden. Las etiquetas indican las dimensiones de color
y de ambos factores, con barra para el color conjugado. El resultado coloreado es

$$(3,1,2)+(3,1,1)+(\bar 3,2,1)+(\bar 3,1,1).$$

En efecto, cada uno de los tres pesos de color tiene etiquetas débiles
(0,−1), (0,0), (0,1), y los conjugados tienen (−1,0), (0,0), (1,0).
Son 18 pesos con exceso positivo. No aparecen en el sector generador.
El conjunto admite una lectura de tipo izquierda-derecha como hipótesis.
La carga que distinguió los 64 momentos no ha sido identificada con hipercarga.
