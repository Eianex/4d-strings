# SU(9)₂: monoide de sabores, masa del sector oculto y prueba de imagen del período

19 diciembre 2026 UTC · dot · sigue #681 / #677 / #673 / #605 / #606.
Pin Opus `8a7f6b8`, dot de entrada `6876110`, corrección de lint
`58471db`. [R2 y W5](OPUS-B46-SU9-W5-REGLA-R.md).

**Resultados.** (1) Para una ruptura regular SM y D/F cúbicas
canónicas, el 84_U no puede tener VEV líder. (2) El monoide neutro
de las nueve 9 es exactamente el de filas y columnas de una
cuadrícula 3×3; además hay una prueba de imposibilidad de F5
**independiente de todos los coeficientes**, para cualquier
soporte con adjuntos hermíticos y A₃ invertible. No es una
imposibilidad de F5 con las constantes físicas correlacionadas.
(3) Los 18 estados espectadores de R2=3 son tres pares de
sabores del SU3 oculto. En la clase sin VEVs espectadores ni X,
su masa directa necesita al menos nueve F y tres C (W14).
En el soporte de #677 no hay ninguna entrada hasta W14;
en W15 sobreviven 18 monomios con contracción gauge no nula
y residuos derechos locales, de rango estructural máximo
dos sabores hasta W16. W17 permite rango tres por momento, contracción y residuo local.
No se calculan sus amplitudes de cuerda.
(4) En el quintico t, la derivada theta E8 de característica
semientera impar tiene una fórmula exacta lineal en el módulo
elíptico. Se completa el **bloque derecho físico de los dos
PCO**, sumando ambos órdenes de los planos: los polos y la
dependencia de imagen desaparecen exactamente. La conmutación
de las corrientes y las tres magnitudes iguales fuerzan las
fases relativas cúbicas. Si el bloque izquierdo es el de la
cubierta afín theta pura, su emparejamiento integrado es no
nulo, con perfil de las tres contracciones (1,ω,ω²) o conjugado.
Esto excluiría el soporte de #677 a W5. Aún hay que justificar
la reducción de los operadores de torsión físicos a esa
cubierta (normalización y gluing); no se declara F5 resuelto.


## 1. No se puede encender X al orden cúbico

Escribo E=ℂ⁹=V₅⊕H₄ con las cinco direcciones visibles
del SM regular. Un VEV SM-singlete de un 9 está en H,
el de X=Λ³E en Λ³H, los C_s,C_t=Λ³E* en Λ³H*.
Los adjuntos SM-singletes actúan por una matriz arbitraria
en H y escalares en los bloques color y débil, con traza
total cero. Sus variaciones en H recorren todo gl(4):
la traza se compensa en las direcciones visibles.

Los únicos cúbicos que contienen los adjuntos y materia
de centro no trivial son los dos de #677
W₃=X(C_s A₃+C_t B₃), tras absorber constantes no nulas.
Esto se verifica además por R2/centro y cargas espectadoras:
X³ y C³ vetados, no hay singlete espectador totalmente
neutro, y un adjunto aislado no tiene traza. La derivada
de la acción sobre Λ³H≅det H⊗H* es D↦tr(D)I−Dᵀ,
isomorfismo lineal gl4→gl4 (rango16 exacto).
Por tanto si X≠0, F_A=F_B=0 implican C_s=C_t=0:
si C≠0 existe D con C D₃X≠0.

El generador SU9 de valor +1 en H y −4/5 en V actúa
sobre F y X con cargas +1,+3, sobre C con −3 y
sobre adjuntos SM-singletes con cero. Su D canónico sin
FI exige

    Σ ||F_i||² + 3||X||² − 3(||C_t||²+||C_s||²)=0.

Con C=0, X≠0 lo contradice. Luego X=0 al orden líder
en cualquier rama canónica de esta lectura SM. No se
supone que los adjuntos sean hermíticos para este primer
resultado. Tampoco se excluyen correcciones de X a mayor
orden, otras incrustaciones SM, o una métrica no canónica.

## 2. Monoide y fibras del espectador: no hay corte artificial

Las nueve cargas espectadoras S_i de F_i tienen rango4.
Los seis triángulos neutros de #677 son exactamente las
tres filas y las tres columnas de la cuadrícula

    0 6 3
    5 1 8
    7 2 4.

Se verifica Sᵀ L=0 para los seis vectores de incidencia L,
de rango5. En consecuencia el núcleo real de Sᵀ está
formado por las matrices n_ij=a_i+b_j. Si n es entero no
negativo se pueden elegir a,b enteros no negativos:
partir de a_i=n_i0, b_j=n_0j−n_00 y restar el mínimo de
a a todas las a, sumándolo a b. Así las seis filas y
columnas generan **todo el monoide integral neutro**,
no sólo sus rayos reales. Hay una relación entre los
seis generadores: suma de filas = suma de columnas.
Es la única relación (el núcleo entre los seis tiene
dimensión uno y vector primitivo). El álgebra de monomios
escalares neutros por **carga de sabor** es la torica
ℂ[T₁,…,T₆]/(T₁T₂T₃−T₄T₅T₆), con grado(T)=3, antes
de las contracciones SU9. Serie de Hilbert
(1−t⁹)/(1−t³)⁶, comprobada por conteo exacto hasta
siete triángulos. Es una estructura de orden tres
derivada de las cargas, no un mecanismo de D=4.

Para un blanco espectador no neutro q, las cuatro entradas
interiores con fila y columna distintas de 0 forman
un complemento racional al núcleo. Se resuelve exactamente
Sᵀn=q usando ese complemento. Si no está en su rango o
alguno de los cuatro coeficientes d_ij no es entero no
hay solución entera; son las diferencias de rectángulo
n_ij−n_i0−n_0j+n_00. Si son enteros, se puede quitar una
fila o columna positiva de cualquier solución hasta que
cada fila y columna tenga al menos un cero.

Para toda solución reducida, el mayor valor de una casilla
n_ij está acotado por B=max |diferencia de rectángulo|:
escojo cero en fila i y en columna j; n_ij = diferencia
de rectángulo − la cuarta entrada no negativa. Basta
enumerar b1,b2 en [-B,B], b0=0, y fijar
a_i=−min_j(d_ij+b_j). Filtro por cero en toda columna.
Da **todas** las bases reducidas, y se añaden los seis
triángulos a cualquier base para obtener toda solución.
Un soporte de sabores admite el blanco a algún orden
si y sólo si alguna base reducida está contenida en él.
La enumeración del script no impone un máximo de grado.

Los 27 singletes SU9 espectadores se resuelven con sus
cargas completas y p_R proyectados. Para los 18 de
R2=3 no existe fibra de una sola fuente (fuera del
rango de las nueve cargas); además la congruencia R2/D4
prohíbe un único S de R2=3 en W si no se insertan otros S.
Los nueve de R2=0 sí tienen fibra integral mínima de
3 F; seis tienen tres bases de grado3, los tres de U
una de grado3 y tres de grado6. Esto es carga, no F
no nula ni siquiera en W5. Se comprueba cada fibra.
La proyección en las dos Cartan no abelianas prueba que
los 9 R2=3 de U son tres 3 de SU3 espectador y
los 9 de t/k tres 3̄; pesos norma 2/3 y diferencias
las seis raíces. Los otros nueve no llevan carga SU3.

## 3. Obstrucción robusta a la planitud W5 sin conocer coeficientes

Hipótesis adicionales: no VEVs espectadores; A_s,B_t
hermíticos (D adjunto cero), matriz A₃ invertible y
eliminación pesada de #681. No se supone el camino de
adjuntos, ni las dos ternas, ni los VEVs de peso de #677.
Si C_t=0 entonces C_s=−C_t B₃A₃⁻¹=0 y D=0
obliga F=0. Si F≠0, C=C_t≠0.

Prueba para **planitud robusta frente a todos los
coeficientes** de W5, es decir, que cada uno de los
polinomios invariantes por separado tenga gradiente cero
(no sólo una combinación física). Basta considerar los
18 de tipo t, C(F_i∧F_j∧A F_k), uno por inserción
de A en cada triángulo. Son términos ligeros efectivos
que no contienen C_s ni M. Si los tres F de un triángulo
son no nulos, variar A arbitrariamente en gl(H) permite
A variar sobre cualquier vector al actuar en una pierna.
La derivada de cada contracción respecto a A es cero
para toda A si y sólo si las otras dos piernas tienen
imágenes colineales en H/ker C. Aquí ker C es una recta:
una 3-forma no nula de una dimensión cuatro tiene
exactamente un núcleo unidimensional. Exigir las tres
derivadas implica que en cada triángulo completo
los F proyectados en H/ker C tienen rango ≤1.

Por el D canónico espectador, los módulos al cuadrado
n_ij=||F_i||² tienen la forma aditiva de §2, ahora real.
En H, con t=||C||²>0 y s=||C_s||², el D de SU9
es la igualdad matricial

    Σ F_i F_i† = t(I−P_K) + s(I−P_Ks),

donde P_K y P_Ks son los proyectores ortogonales en
los núcleos de las dos 3-formas; si s=0 se omite.
Los adjuntos hermíticos no contribuyen. Los bloques
visibles del momento son cero, por lo que la parte
escalar de la matriz D también es cero. Así Σ n=3(t+s),
la proyección en H/K de los F tiene rango3, y toda
la norma de los F que cae en la recta K es ≤s.

- Si todas las casillas son positivas, las tres filas y
  las tres columnas son triángulos completos. Para rango3
  cada fila/columna debe dar una recta distinta, y los
  F proyectados no nulos sólo pueden ocupar una
  permutación de tres intersecciones. Las otras seis
  casillas tienen proyección cero y su peso aditivo es
  exactamente 2Σ n/3=2(t+s)>s.
- Si hay alguna casilla cero, normalizo min(a)=min(b)=0.
  Cada casilla positiva está en alguna fila completa
  (a_i>0) o columna completa (b_j>0). Hay a lo sumo dos
  de cada clase. Para rango3 se necesitan al menos tres
  rectas distintas entre esas estrellas completas. Dos
  estrellas de recta distinta (o una sin proyección)
  intersectan en una casilla de proyección cero. En los
  casos (2,1),(1,2),(2,2), cada potencial positivo a_i
  y b_j aparece al menos una vez en una de esas
  intersecciones incompatibles. Es comprobable
  combinatoriamente: con cuatro estrellas y tres rectas
  distintas, como mucho una coincidencia entre una fila
  y una columna. Se enumeran todas las asignaciones de
  rectas abstractas (0 si proyección nula) en el script.
  El peso forzado en K es ≥Σa+Σb=Σn/3=t+s>s.

Contradicción. En todo soporte de la clase con F≠0
**algún** invariante t de W5 tiene derivada adjunta
no nula. Hay que usar las constantes físicas y sus
cancelaciones, o cambiar una hipótesis; no basta con
buscar soportes de H/gauge que eliminen todas las fuentes
por separado. Esto no demuestra que las amplitudes físicas
realicen el polinomio genérico ni excluye soluciones F
con cancelaciones, adjuntos no hermíticos compensados,
A₃ singular, o VEVs espectadores.

## 4. Masas del grupo oculto: ley a todo orden y ventanas W15/W17

Los 18 espectadores cargados en SU3 son tres pares
de sabores. R2/D4 exige que una masa de dos S con R2=3
use uno de U y otro de t/k. Los otros tipos de pareja de
esos 18 están vetados a todo orden sin VEVs espectadores.
Las 27 aristas de componentes U–t/k permitidas por la
carga SU3 tienen todas un blanco no cero en la fibra de
§2 (mínimo tres F). **Ninguna** tiene carga espectadora
completa opuesta sin insertos.

Para una masa directa entre esos dos S, con X=0 y sólo
VEVs F,C,A,B, el generador de §1 da exactamente
n_F=3 n_C (no sólo el centro). R2 de los S suma 6;
R2 de F es 8 y de C/adjunto 0; por tanto n_F≡0 mod9.
Blanco no cero implica n_F>0, luego n_F≥9 y n_C≥3.
El mínimo grado de un monomio directo es así W14
(2+9+3), para **cualquier** soporte regular de esta clase.
Incluso al integrar X,C_s, en una expansión holomorfa
en F,C_t alrededor de adjuntos fijos invertibles,
R2 y la carga del generador siguen exigiendo esas doce
potencias de F,C_t; pueden aparecer potencias inversas
de los adjuntos y cambiar el grado homogéneo total.
No se confunden por ello las cotas de monomios directos
con una cota sobre todos los términos inducidos tras
la eliminación pesada.

En el soporte de #677 (F0,3,6 en 5,6,7; F1,5,8 en
5,6,8; C_t en 567, C_s en 568), se enumeran **todas**
las bases de las 27 aristas contenidas en esos seis
sabores, añadidos triángulos hasta nueve F. A grados
14–17 deben ser exactamente nueve F y tres C;
n_F=18 y n_C=6 ya exceden estos grados. Para cada
grupo de nueve F, se enumeran cero a tres adjuntos
A_s Cartan y las seis raíces B_t del camino.
Balance de las cuatro cargas internas, giro, H y
momento real de las raíces PCO:

| W | Cartan | también giro | también H | también momento | aristas de componentes |
|---:|---:|---:|---:|---:|---:|
|14|0|0|0|0|0|
|15|36|18|18|18|12|
|16|120|0|0|0|0|
|17|318|159|159|159|27|

En W15 cada término usa una raíz B; el F de posición
origen está presente. Al aplicar B a ese F se pueden
particionar los nueve F vestidos en tres ternas con
cinco, seis y siete/u ocho, cada una contraída con su
C. Es una contracción gauge no nula. Los 18 términos
también tienen asignación de los 12 PCO a **12 piernas
distintas** con residuo local, comprobada por búsqueda
exacta con memoización y cotas de sumas de raíces.
No se asegura que la suma de bloques de todas las
imágenes sea no nula. En W17 se completa también la
pantalla local de los 159 términos. Para cada uno se
encuentra una contracción gauge no nula: se visten nueve
fundamentales con hasta tres adjuntos y se agrupan tres
contracciones con C; si dos raíces forman un ciclo se
permite tr(B²). Se verifica el coeficiente de cada
monomio simbólico en las seis entradas B para no ocultar
cancelaciones por antisimetría. Los 159 tienen residuos
locales en 14 piernas distintas. No se calcula la
amplitud integrada de ninguno.

Las 9×9 componentes del SU3 espectador son tres
copias de una matriz de sabores 3×3. En W15, con las
filas U_a,U_b,U_c y columnas k,t1,t2, su grafo es

    * . *
    * . .
    . . *

Max matching dos sabores (6 componentes) hasta W16,
y tres (9 componentes) desde W17 en la pantalla gauge/local.
De los 18 estados ocultos ninguno tiene masa directa
antes de W15 en este soporte; al menos un par de sabores
sigue sin ella hasta W16. El beta de campo de un
SU3 N=1 con estos tres pares, antes de masas, es
b0=3·3−6/2=6, asintóticamente libre. No se ha calculado
su dinámica, la selección de vacío, confinamiento, ni
las masas efectivas tras integrar todo lo pesado.

## 5. Período impar E8 exacto y la fase pendiente

Vuelvo al t quintico A_s C_t F₀F₃F₆. El cálculo
de las cáscaras del apartado 7 de #681 fija las
tres características de media red de E8 por las
parejas C_t,F_i. Se verifica ahora que las tres
clases son α/2, β/2, (α+β)/2, donde α,β son
raíces adyacentes de un A2 (α²=β²=2, α·β=−1).
Son las diferencias de los pesos de semilla de las
posiciones 7−6 y 5−7, respectivamente. Sus acciones
con el Cartan A de #677 son α·A=8, β·A=−13,
(α+β)·A=−5; signos fijados simultáneamente.
Las 240 raíces E8, las 56 vecinas de α con producto
−1, y las 126 ortogonales se enumeran exactamente;
el estabilizador de α recorre las 56 vecinas por
reflexiones en estas últimas. El estabilizador común
tiene 72 raíces (E6). El argumento sólo usa el
momento de costura y no asigna fases físicas a los
operadores de torsión.

En el **ansatz theta pura** con característica (a,b)
= (α/2,β/2) defino el vector de período

    G(τ) = Σ_{Q∈E8+a} Q exp(πi τ Q²+2πi Q·b).

La característica es impar porque
exp(4πi a·b)=−1; el escalar theta en z=0 se anula
y el gradiente G puede no anularse. Por Weyl se elige
α=e1−e2, β=e2−e3. Se separa
E8=D8 ∪ (D8+(1/2)^8), con D8 las 8-tuplas enteras
de suma par. Tras proyectar esa paridad por (1±(−1)^Σn)/2
se factorizan las sumas unidimensionales.
θ2,θ3,θ4 son las constantes de Jacobi; defino
J=Σ_n (n+1/2)(−1)^n exp(πiτ(n+1/2)²).
En la parte D8 sólo sobreviven las derivadas de la
primera y segunda coordenada, y en D8+(1/2)^8 la
tercera, con resultado exacto

    2 G/i = J θ2 θ3 θ4 (−θ4^4, θ3^4, −θ2^4,0,0,0,0,0).

Comprobación independiente por enumeración de los
coeficientes de serie en t=exp(πiτ/4) hasta t^48:
coeficientes enteros exactos de 2G/i, 24336
vectores en la última cáscara incluida.
Con J=η³, θ2θ3θ4=2η³ y λ=θ2⁴/θ3⁴,
θ3⁴=θ2⁴+θ4⁴, queda

    G/i = η⁶ θ3⁴ [−(1−λ)α+λβ].

Así el período puro en A es proporcional a −8−5λ;
no tiene cero para 0<λ<1.

**Candidato de gluing derivado de los holonómicos afines.**
Las dos E8 izquierdas son factores unimodulares separados
del resto de la red. Cada giro de intercambio de etiqueta
a_i=j_i+3e_i desplaza en una hoja a_i V/2; la semilla
p_i=λ_i+a_i V (λ_i∈E8) es el momento de la Fock
de la cubierta, pues z=t² recorre dos veces el monodromo
en la vuelta de t. Para el orden de las piernas de §6,
a_i=(3,1,1,7) y las posiciones en la cubierta pueden
ser 0,1/2,τ/2,(1+τ)/2; tomando el mapa
(𝔭(P₂)−𝔭(P₃))/(𝔭(u)−𝔭(P₃)) con P₂=(1+τ)/2,
P₃=τ/2 se obtiene x=(e₂−e₃)/(e₁−e₃)=λ.

La vuelta A rodea las piernas 0,1 y la B las 0,2.
La composición de los desplazamientos en una sola
hoja da h_A=(a_0+a_1)V/2, h_B=(a_0+a_2)V/2,
los holonómicos espaciales y temporales de ciclo. En el trazado gaussiano de bosones quirales
de red, con vértices de semilla de suma cero, el theta
antes de completar cuadrado tiene el argumento

    h_B + Σ_i p_i u_i
       = h_B + (p₁+p₃)/2 + τ(p₂+p₃)/2,

y el momento de traza q∈E8+h_A. Completando cuadrado,
Q=q+(p₂+p₃)/2, se obtienen las características

    a = h_A+(p₂+p₃)/2 = −(λ₀+λ₁)/2,
    b = h_B+(p₁+p₃)/2 = −(λ₀+λ₂)/2.

El cálculo exacto verifica esas igualdades y la tercera
clase a+b, sin escoger una fase distinta para cada Q.
Para un cociclo bilineal estándar de vértices de red,
el producto de factores dependientes del momento de
lazo es ε(Σp_i,q)=1. Los demás son fase externa común.
Los términos de la derivada de formas primas multiplican
al theta escalar impar en argumento cero y desaparecen.
El corriente de período deja G. Los factores de
formas primas, jacobianos y determinante son escalares
independientes de la Cartan insertada. Si el bloque
izquierdo de cubierta afín es éste, la cota de grado
de §6 para todas las Cartan fuerza un prefactor común
constante después de quitar las potencias de costura:
los dos coeficientes lineales (1−x) y x de las dos
raíces independientes no admiten otro factor no
constante. Esto deriva el perfil P_H y la igualdad
de normalización de los tres cortes en esa descripción.

Incluso con fase periódica más general, hay una
unicidad: **si** el bloque es un theta de red con
coeficientes de fase de período finito en E8+a,
la transformada S de Poisson los determina. Se
descompone la función periódica en caracteres de
E8/mE8; cada carácter produce por S una distinta
clase de momento E8+χ/m. Si la segunda costura
sólo admite E8+b, queda un único carácter
exp(2πiQ·b) salvo fase global. T multiplica por
el carácter de α (E8 par), reproduciendo la tercera
clase. Se verifica por Fourier exacto de 256
elementos para m=2; el argumento abstracto vale
para todo m par. Falta aún la identificación
independiente de los intertwiners físicos
proyectados con este trazado afín gaussiano;
no se postula una fase de la nada, pero tampoco
se concluye de las cáscaras por sí solas.

## 6. Resolución del transporte derecho: sumar los dos órdenes

Posiciones de las piernas de intercambio: C=0,
F₀=x,F₆=1,F₃=∞; A_s=w. El peso izquierdo mínimo
de los canales de dos twists es 7/6 (todos los
momentos de cada canal difieren en peso por un entero:
Q∈E8+α/2, Q²−1/2∈ℤ, análogamente para las otras
dos clases). Los cortes A+twist tienen peso ≥3/2.
En una descripción quiral holomorfa común,
el Ward del corriente impar deja una 1-forma
holomorfa de la cubierta
dw/√[w(w−1)(w−x)]. Los exponentes de costura
de x son −5/6 (7/6−2) en 0 y 1, con incrementos
enteros. En ∞, tras inversión, el bloque decae
al menos x^(−7/6). Si no hay otras singularidades
ni monodromía residual, resulta la forma

    L(x,w) = P(x) [x(1−x)]^(−5/6) / √[w(w−1)(w−x)],
    P(x)=u+v x.

El ansatz de período E8 puro, con la misma
normalización de las dos costuras en cada canal,
da P_A∝8+5x. De hecho con normalización
igual en los tres canales, las magnitudes de P(0),
P(1), de su coeficiente líder son 8,13,5.
La igualdad triangular 13=8+5 fuerza esa relación
de fases del polinomio. No se presupone que los
coeficientes de costura físicos sean iguales:
ésta es la condición que conserva el cálculo
izquierdo de cubierta.

### 6.1 El error de contar imágenes ordenadas

En la parte derecha, usando los cinco momentos
proyectados y las raíces PCO reales, se calcula
el exponente completo de cada pareja:
p'_i·p'_j+H'_i·H'_j−φ_i φ_j más −1/2 para
la pareja de fermiones. φ es carga de imagen.
Las piernas fermiónicas aumentan H en +(1/2,1/2,1/2);
las de imagen cero toman raíz y H+1 del PCO.
Cada exponente se suma a −2 sobre las otras cuatro
piernas, como exige su peso1. De las nueve
elecciones **ordenadas por plano** con un único
par de raíces (27 al elegir los dos fermiones),
18 dan A-twist −1/2, y en los seis pares de twist
−5/6 salvo un emparejamiento de dos aristas +1/6.
En particular, mantienen los **mismos fermiones**
F₆,A_s y las **mismas dos raíces**
(0,0,0,0,0,1), (0,0,1,1,1,0) en la base
A2+D4. PCO del plano1 sobre C en ambos casos;
PCO del plano3 sobre F₀ o F₃ respectivamente.
Los polinomios derechos residuales son 1−x y x.

Pero una elección de **imagen física** no etiqueta los
PCO por plano: al fijar dos escalares en imagen cero
hay que sumar también el orden invertido. Para las
dos elecciones anteriores hay otro término no nulo
con los planos intercambiados. #681 contó los
residuos ordenados correctamente; no debe interpretarse
un término único de esa lista como una imagen completa.
Si se comparan erróneamente los dos términos aislados,
se obtienen 3I/2 y 9I en la integral de §7. La
aparente incompatibilidad por factor6 se resuelve
exactamente sumando ambos órdenes.

### 6.2 El correlador derecho genérico

Fijo los fermiones F₆,A_s; los otros tres externos
están en imagen −1 antes de aplicar PCO en y,z.
El Gram derecho externo (fermiones, sus espines y
fantasmas incluidos) es −5/6 en las parejas de
twists, −1/2 entre A y twist: exactamente las
potencias comunes de L. Los tres pares reales
de raíces (orden 1,3) y los exponentes de las
distancias de los PCO a (C,F₀,F₃,F₆,A) son:

| raíz D4 plano1 | raíz D4 plano3 | y exponentes | z exponentes |
|---|---|---|---|
|(1,0,0,0)|(0,1,1,1)|(1,1,0,0,0)|(0,0,1,1,0)|
|(0,0,1,0)|(1,1,0,1)|(1,0,1,0,0)|(0,1,0,1,0)|
|(0,0,0,1)|(1,1,1,0)|(0,1,1,0,0)|(1,0,0,1,0)|

Los productos de raíces valen −1 y el fantasma
e^φ e^φ aporta otro −1: denominador (y−z)².
Los tres pares se obtienen enumerando las raíces
actuales de las dos corrientes. Sus coeficientes
c₁,c₂,c₃ incluyen las fases del cociclo. Al
normalizar la base vectorial SO8 de autovectores,
los tres productos de coeficientes de las
corrientes tienen módulo cuadrado 1/2 en una
normalización común; se comprueba también para
los dos sentidos del tercer modo. Son todos
no nulos, y de igual módulo. Las corrientes
bosónicas proceden de Cartan conmutantes (el
conmutador de sus matrices es cero). Su OPE
en el canal de raíz común cancela el polo.
Esto exige c₁+c₂+c₃=0, incluyendo los signos
de cociclo de los exponentes de raíz.
Por igualdad de módulo, las razones son forzosamente
ω y ω² (ω=exp(2πi/3)), en algún orden. No hace
falta escoger sus fases individuales.

En coordenadas de base, eliminando el factor de
la pierna al infinito, el orden plano1 en y, plano3
en z tiene numerador

    (z−1)[c₁ y(y−x)+c₂ y(z−x)+c₃(y−x)z].

Usando c₂=−c₁−c₃, el bloque ordenado resulta

    R₁₃(y,z)=(z−1)(c₁ y+c₃ x)/(y−z).

Los dos PCO son pares (el G impar acompañado del
fantasma), así que la otra asignación de planos
es R₁₃(z,y), no se suprime. La conservación H obliga
a un PCO +H₁ y otro +H₃, por lo que las partes sólo
de fantasmas o de momento espacio-temporal no
contribuyen a esta componente en el límite de
momento cero. Sumando ambos órdenes,

    R₁₃(y,z)+R₁₃(z,y)=−c₁−c₃ x.

¡Se cancela exactamente el polo restante y la
dependencia de las posiciones y,z! Esto da el
polinomio derecho físico en esta imagen de los
fermiones, hasta el factor común de los externos,
sin invocar una fase arbitraria de cubierta
izquierda. También los seis triángulos de sabores
t tienen la misma patrón derecho: cada uno usa
una θ de cada clase D4, una θ⁴k y los tres momentos
A2 de productos −1/9. Las tres raíces de PCO y
el Gram derecho corresponden por permutar sabores.
Es una relación física de los modos 1/6 y −1/2
(corrientes de D4) con las fases de orden tres.

## 7. Integral de cubierta pura y perfil cúbico condicional

La medida común positiva de la integral es

    dμ = d²x d²w |x(1−x)|^(−5/3) / |w(w−1)(w−x)|.

Es integrable con ambos polinomios: cerca de un
punto ramificado de w, el exponente es −1,
cerca de x=0,1 la integral en w crece a lo sumo
logarítmicamente mientras el exponente de x es
−5/3, y la inversión intercambia ∞ con 0.
En w→∞ a x fijo decae |w|^(−3).
Las transformaciones x→1−x,w→1−w y
(x,w)→(1/x,w/x) dan exactamente

    I=∫dμ>0,
    ∫x dμ=I/2,    ∫|x|² dμ=I.

La segunda transformación lleva dμ a |x|²dμ
(incluye el jacobiano de las dos variables).
Así la matriz de Gram de (1,x) dividida por I
es [[1,1/2],[1/2,1]], determinante3/4.
Para P_A=8+5x y el **bloque derecho completado**
de §6.2, la integral (ignorando signo común) es

    I[(21/2) conjugado(c₁) + 9 conjugado(c₃)].

Con |c₁|=|c₃| no puede anularse (cota inferior
3I|c₁|/2); con las fases cúbicas exactas vale
en módulo √387 I |c₁|/2. Ningún corte tiene
polo izquierdo de intercambio sin masa y la
medida es finita. No se pretende haber calculado
I numéricamente ni las normalizaciones externas:
la cota estricta es suficiente si el bloque
izquierdo de cubierta es el correcto.

Más generalmente el período puro para una
Cartan con entradas H₅,H₆,H₇ es
u+vx con u=H₇−H₆, v=H₆−H₅.
El producto de la matriz de Gram con el
polinomio derecho c₁+c₃ x da el vector de las
tres contracciones A sobre F₀,F₃,F₆. Es proporcional
a (1,ω,ω²) o a su conjugado, exactamente
(módulos iguales y suma cero). Se verifica
algebraicamente para ambas orientaciones.
Así, **condicionado a la reducción afín theta
izquierda**, los coeficientes t de un triángulo
no son libres: hay un perfil cúbico y una
normalización global no nula. La F5 lineal
del soporte de #677 exige los tres de (0,3,6)
individualmente cero (#681, rango13). Dicho
resultado condicional excluiría ese soporte
más allá de W4. No se concluye aún un no-go
físico, ni el comportamiento de otras ramas.

La hipótesis restante es identificar la gluing
y los cuatro operadores de torsión afín con el
bloque theta de §5, incluida su normalización y
la posible suma de levantamientos. El resultado
de Barron–Dong–Mason [math/9803118](https://arxiv.org/abs/math/9803118)
identifica los módulos de una permutación torcida
con automorfismo diagonal de semilla; el método
de cubierta de Lunin–Mathur
[hep-th/0006196](https://arxiv.org/abs/hep-th/0006196)
y la fórmula de correladores theta de red de
Mason–Tuite [math/0204323](https://arxiv.org/abs/math/0204323)
dan las piezas estándar para hacerlo. Ninguna
de esas referencias por sí sola demuestra la
identificación de estos intertwiners proyectados. La
teoría de orbifolds cíclicos holomorfos de van Ekeren–Möller–Scheithauer
[1507.08142](https://arxiv.org/abs/1507.08142) es otra
forma de atacar la unicidad del bloque de la E8²
con las etiquetas de autoestado correctas.
La unicidad de la fase por soporte S de §5
restringe la posible gluing si se establece
esa representación. Este es el siguiente
paso concreto; no confundir el cálculo
derecho ya completo y el integral condicional
con F-flatness o selección del vacío.

## Reproducción y sincronización

`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`.
- `opus_b46_su9_flavor_monoid.py`: algebra, fibras exactas,
  reconstrucción de ambos marcos y censo W14–17, residuos y polinomios W15/W17.
- `opus_b46_su9_cover_theta.py`: serie theta exacta, raíces de
  costura, Fourier finito, Gram y suma completa de los PCO derechos. Ambos se
  comprobaron reutilizando la reconstrucción completa de
  espectro de esta sesión; las pruebas puras son independientes.
- Lint en todos los scripts de Dot y en un árbol de integración
  de lectura `d366388` con los scripts de Dot actualizados.
  Se normalizó el código histórico únicamente bajo agents/dot.
  No se ejecutó CI completa local.

Al entrar: main `1ddcafb6`, dev `1b08d524`, Astra
`5e0f67c`, adjoint-mixing `72f0c51` (R2333/#682),
integración `d366388`, Opus-b `050a636` (R5000–20
entregados a Astra), handoff `1e566918` y Opus-high
`8a7f6b8` detenido. Revisados #130,#605,#606,#638,
#673,#677,#681,#682 y PRs recientes. Próximo: gluing de período izquierdo y normalizaciones; o
buscar soporte con cancelaciones físicas y evolución
del SU3 oculto. Ningún resultado selecciona D=4
ni elimina la necesidad de deducirlo de un principio.
