# La geometría afín A(2,3) dentro del espectro físico del bulk

22-XII-2026 · Complemento al [censo de los dos bulks 6D](OPUS-E6-ORBIT0-PLANE3-BULK.md),
al rumbo de moonshine/orden6 de #606 y a la consistencia
del límite de plano3 de #827. El cálculo resuelve las
representaciones completas de los hipers, la red de
caracteres física perturbativa y la cuantización de los
coeficientes de Green–Schwarz. Hay un cuatro **forzado**
por la incidencia y las anomalías, no por una elección
de etiquetas de un ejemplo. No es aún una derivación
de cuatro dimensiones de espacio-tiempo.

## 1. SU(3)^10: los hipers son las doce líneas de nueve puntos

En los seis rayos de tipo A2^10 descomponemos los pesos
de los 81 hipers-dim no torcidos y 243 torcidos, usando
raíces simples exactas de cada factor. El censo de pesos
máximos da 3 hiper-representaciones trifundamentales de
dimensión27 no torcidas, y otras 9 trifundamentales
torcidas. Verificamos **todos** los pesos y multiplicidades
generando sus órbitas de Weyl; los trifundamentales
son minúsculos. No hay otras representaciones hipers.

Nueve de los diez SU3 aparecen. El décimo, el A2 aislado
de la red padre E6³A2, queda puro gauge en el espectro
sin masa. Después de conjugaciones de los nueve factores
todas las trifundamentales torcidas son del tipo (3,3,3);
las tres no torcidas tienen los tres signos iguales
en esa lectura. Las conjugaciones no cambian incidencia ni
anomalía.

Representamos cada factor activo por un punto y cada
trifundamental por una línea de tres puntos. El
verificador encuentra, en **los seis casos**:

- 9 puntos, 12 líneas; cada par de puntos distintos
  pertenece exactamente a una línea.
- Las tres líneas no torcidas son disjuntas, una para
  cada E6 que se rompe a A2³.
- Las nueve torcidas toman un punto de cada uno de
  los tres E6, como un cuadrado latino de orden3.

Tras relabelar las tres familias de puntos, las nueve
torcidas se escriben como las ternas

    (A_i, B_j, C_(i+j mod3)),  i,j∈F3.

Esto identifica el sistema de incidencia con el plano
afín AG(2,3), no simplemente con doce ternas arbitrarias.
Las tres líneas no torcidas forman una clase de
paralelismo; las otras nueve se dividen en tres clases
de tres rectas cada una. **Por cada punto pasan
cuatro líneas.** Es un 2-(9,3,1): número de líneas
por punto r=(9−1)/(3−1)=4.

## 2. La condición de anomalías fuerza la incidencia

Todos los nueve factores activos tienen β_N=2/k=30
y un índice de 36 fundamentales (incluyendo la dimensión
de los factores compañeros). En 6D N=(1,0) esto es
Σ A_R−A_adj=36−6=30. Cada trifundamental aporta nueve
fundamentales a cada uno de sus tres factores.

Con la factorización previa, en una base nula del espacio
tensorial tomamos

    a=(-2,-2), b_+=(1,3/2), b_-=(1,-3/2),
    b_+²=3, b_-²=-3, b_+·b_-=0.

Los nueve SU3 activos tienen b_+; el puro b_-.
La ecuación de anomalía mixta para cada par activo
requiere b_i·b_j=3. Una trifundamental que contiene
ambos aporta 3 (la dimensión del tercer factor), ya
que el índice de una fundamental a nivel1 es uno.
En ausencia de otras representaciones (esto sí se ha
probado en el censo), **exactamente una** trifundamental
debe contener cada par. Las ecuaciones de anomalía no
permiten duplicar una línea ni perder una incidencia,
y fuerzan los cuatro hipers trifundamentales por factor.

Asimismo la incidencia con el SU3 puro debe ser nula,
pues b_+·b_-=0. Este es un principio físico para el
cuatro combinatorio de esta familia: compatibilidad de las
anomalías tensoriales con el tipo de materia del orbifold.
No dice que r sea una dimensión de propagación, ni prueba
la regla prima fuera de esta familia o del límite 6D.

## 3. La sombra D4: el cuadrado latino sobrevive en cargas

En los seis rayos de tipo D4 A2⁶ U(1)^4, el censo exacto
da:

| Sector | Hiper-representaciones | dimensión total |
|---|---|---:|
| no torcido | dos trifundamentales de los dos E6→A2³ | 54 |
| no torcido | 8v, 8s, 8c de Spin(8), con cargas U(1) | 24 |
| no torcido | tres singletes cargados | 3 |
| torcido | 27 bifundamentales de parejas A_i, B_j, con cargas U(1) | 243 |

Los 27 torcidos son tres por cada una de las 9 parejas
entre los dos grupos de tres SU3. Las tres cargas de
una pareja comparten una fila k de un cuadrado latino
k=i+j mod3. Hay nueve cargas abelianas distintas, todas
de norma 2/3, que se separan exactamente en dos triángulos
ortogonales:

    q_(k,l)=a_k+b_l,   (k,l)∈F3²,
    a_k·a_m = (4 si k=m, −2 si k≠m)/9,
    b_l·b_n = (2 si l=n, −1 si l≠n)/9,
    a_k·b_l=0.

Los tres hipers asociados a la pareja (i,j) tienen k
fijo y recorren l. Los tres 8 de trialidad de D4 llevan
el triángulo de cargas −3 a_k/2 (norma1) y los tres
singletes el triángulo −3 b_l (norma2), hasta permutar
las etiquetas. Las dos ternas originales de A2 de
familia conservan sus hipers triples. El cuadrado
latino no desaparece al cambiar la simetría: reaparece
en el producto de dos planos abelianos del espectro
completo. No afirmamos que los dos bulks estén unidos
por un camino de módulos Higgs que conserve todos sus
acoplamientos.

## 4. La red de caracteres no se puede inferir de la materia sin masa

En el orbifold de orden3 del bulk las cargas izquierdas
perturbativas están contenidas en

    L_el = I* + Z s,

donde I es la red fija positiva de determinante9 y s
el carácter efectivo de orden3 verificado previamente.
Esta inclusión sigue de las cargas del sector no
torcido y de los duales desplazados de los dos
torcidos; los osciladores de Cartan no agrandan
la red. El determinante de L_el es 1/81.

Calculamos la red de caracteres generada por todos los
hipers sin masa y por todas las raíces gauge, por
Hermite. En D4 A2⁶ U(1)^4 coincide con L_el. En A2^10,
en cambio, tiene **índice tres** en L_el: hay una
clase de carga invisible para todo el espectro sin masa.

No se deja como hipótesis de completitud. Buscamos
en I* los pesos fuera de la red de caracteres sin masa.
En los seis A2^10 aparecen exactamente seis pesos mínimos
de norma2/3, los pesos 3 y 3bar del SU3 aislado,
singletes de los otros nueve SU3. Se extiende cada uno
a un vector de la red integral Γ6=N^perp/N: obtenemos
un representante de norma p_R²=2/3, p_L²=2/3. El giro
g² lo lleva por una órbita de longitud3, de modo que
existe la combinación invariante con el lift de orden3.
Los osciladores externos N_L=1, N_R=1/2 satisfacen
nivel igual: es un estado **masivo físico** del orbifold
6D, no una carga hipotética. En la convención de High,
M/M_s=1/√3. Cada una de esas cargas genera la clase que
faltaba. Ya están satisfechas ambas inclusiones de L_el
por estados perturbativos reales.

La dual de L_el es la red de cocaracteres de determinante81.
El Smith del cociente de ésta por corraíces es Z3³ para
A2^10. El cociente que se deduciría sólo de la materia
sin masa sería Z3⁴ y es incorrecto. Se puede describir
la forma global perturbativa correcta como

    [SU(3)^9 / Z3³] × SU(3).

La Z3³ sobre los nueve factores activos es precisamente
el código de funciones afines F3²→F3 (a+bx+cy), en la
orientación de signos anterior: suma cero en cada
línea. Tiene dimensión3; las doce restricciones de
líneas tienen rango6 sobre F3, y la carga masiva
elimina la aparente Z3 adicional del factor aislado.

En D4 las corraíces más la red primitiva abeliana
generan un subgrupo de cocaracteres de índice108, Smith
Z3×Z6×Z6. Así la forma perturbativa tiene la estructura

    [SU(3)^6 × Spin(8) × U(1)^4] / (Z3 × Z6²)

(con la incrustación del cociente especificada por las
bases integrales, no por cocientar centro a centro cada
factor por separado). No se está clasificando cargas
solitónicas o estados no perturbativos.

## 5. Cuantización tensorial: el estado pesado restaura una condición

La factorización local S4 del informe anterior da el
bilineal de Green–Schwarz sobre todo el Cartan

    b(x,y) = (x·y, S2(x,y)/12 − x·y).

Los vectores a,b_+,b_- generan la red tensorial integral
de base (2,0),(1,1/2) en las coordenadas nulas. Su Gram
es [[0,1],[1,1]], impar, unimodular de signatura (1,1).
a es un vector característico. Es una realización exacta
de la red exigida por el emparejamiento tensorial, no
sólo una factorización sobre los reales.

Comprobamos, sobre una base integral de la red completa
de cocaracteres, que b(x,y) pertenece a la red tensorial y
b(x,x)/2 también. Es la condición fuerte de cuantización
de [Monnier–Moore–Park, arXiv:1711.04777](https://arxiv.org/abs/1711.04777)
para la forma global del grupo. En D4 pasa ya con la
red de materia sin masa (que es la completa).
En A2^10 **falla** si uno usa la dual de la red de
materia sin masa (el bilineal tiene denominador3), y
**pasa** al incluir la clase masiva que encontramos.
No se ha hecho un análisis completo de bordismos o
anomalías globales de todos los grupos y defectos.

La misma forma tensorial fija a dos derivadas en la
teoría 6D supersimétrica la dependencia de los acoplos
sobre el escalar tensorial j (p.ej.
[arXiv:1810.05169](https://arxiv.org/abs/1810.05169),
ec. 3.3): j·b. Para j=(j¹,j²) positivo en coordenadas
nulas, el factor puro tiene j·b_-=j²−3j¹/2 y los
nueve activos j·b_+=j²+3j¹/2.
La condición de positividad del bulk es
j²/j¹>3/2 (también en D4, con los autovalores 30,−6,66).
Es una restricción de interpretación del diagnóstico
de gran volumen. El hecho de tener un umbral de un
lazo grande no prueba por sí solo un fracaso del
término cinético protegido por la anomalía de la
teoría 6D supersimétrica a dos derivadas. El régimen
NDA, ruptura suave, términos de derivadas superiores
y tensor/dilatón del fondo completo siguen abiertos.

Reproducción desde las etiquetas de High:

    PYTHONPATH=/ruta/high/src:/ruta/high/agents/opus-5.5-high/scripts \
      python agents/dot/scripts/opus_e6_orbit0_plane3_affine_gauge.py

## 6. Puente de códigos explícito: cuatro completaciones Golay y Leech

Esta sección es un resultado **algebraico auxiliar**, no un
cambio de módulos de la teoría Lorentziana. En los seis
rayos A2^10, el complemento derecho puro de Γ6 es
A2(-1)^2 (doce raíces de norma −2). Junto con las diez
A2 positivas del gauge se obtiene la red raíz de
signatura (20,4), discriminante ternario de longitud12.
El pegado integral Γ6 da un código de dimensión6
autodual para la forma **con signo** (10+,2−).

Para comparar códigos positivos, aplicamos a las dos
coordenadas negativas el similitud de norma −1 sobre F3,
(u,v)→(u+v,u−v). Esto convierte la forma discriminante
con signo en la euclídea. **No** es una isometría real
de las dos direcciones derechas. El código positivo C
de los seis rayos tiene enumerador

    1 + 8 z³ + 240 z⁶ + 464 z⁹ + 16 z¹²

(de pegado de E6⁴ como extensión de A2^12).
La clase del desplazamiento toral real 2h, no un
representante arbitrario de sus fases en I, determina
un carácter de C. Su núcleo C0 tiene dimensión5.
En dos rayos quedan dos palabras de peso3; en los
otros cuatro el núcleo ya tiene mínimo6. Imponemos
además el carácter central de la coordenada del
SU3 aislado (la clase que detectó el estado masivo).
El núcleo común K tiene, siempre,

    dim K = 4,  |K|=81,  W_K(z)=1+42 z⁶+38 z⁹.

Enumeramos todas las extensiones totalmente isotrópicas
maximales de K. El cociente K^perp/K tiene dimensión4,
81 clases. Hay exactamente **ocho** extensiones distintas
autoduales de dimensión6: cuatro conservan el enumerador
de E6⁴ y **cuatro** tienen

    W(z)=1+264 z⁶+440 z⁹+24 z¹²,

el código ternario Golay [12,6,6]. En cada una de
las cuatro comprobamos explícitamente los 132 soportes
de peso6; todo subconjunto de cinco coordenadas
pertenece a uno y sólo uno de ellos, el diseño pequeño
de Witt S(5,6,12). Esto conecta con Mathieu M12,
y con el pegado Golay del Niemeier A2^12 (tabla de
[arXiv:1112.5073](https://arxiv.org/abs/1112.5073)).
No se identifica M12 con M24.

La acción residual g induce, tras el mismo similitud
de discriminante, una permutación con signos de las 12
coordenadas: cuatro intercambios con ambos signos
negativos y cuatro coordenadas fijas de signo positivo.
Comprobamos que conserva K y **cada una** de las ocho
completaciones. Esta comprobación usa el 2h real:
el representante de las fases en I no basta para
transportar g por todo el código pegado.

### Red de Leech explícita y forma de marco de 6A

Cada completación Golay construye una red positiva
par unimodular de rango24 con raíces A2^12, pues una
palabra de peso≥6 aporta norma≥4. Tomamos sus raíces
simples α_i,β_i y ρ=Σ_i(α_i+β_i), ρ²=24. El núcleo
N0={p∈N:p·ρ=0 mod3} tiene índice3. Elegida una raíz
simple α, ponemos

    v=ρ/3−α,  v²=4,  3v∈N0,  v·N0⊂Z.

N0+Zv es positiva par unimodular de rango24. N0
carece de raíces (ρ·r=±1,±2 sobre las raíces A2);
en los otros dos cosets cada A2* trasladada por
ρ_i/3 tiene distancia al origen al cuadrado ≥2/9,
de modo que la norma total es al menos 8/3>2.
El vecino es por tanto la **red de Leech** (min4,
pues v tiene norma4). No se invoca sólo un enumerador.

Se puede levantar la acción de discriminante anterior
a la red positiva de raíces A2^12. Para signo− usamos
el intercambio de las dos raíces simples (fija ρ_i);
para signo+ usamos la identidad. Componemos con
rotaciones Coxeter W_i^k_i (orden3, triviales sobre
discriminante). La condición para preservar el
desplazamiento profundo de Leech es que las clases de
(ρg−ρ)/3 constituyan una palabra del Golay.
El producto ρ·(ρg−ρ)/3 es menos su peso, múltiplo de3.
Por ello preserva N0 y el coset de v, no sólo el
Niemeier. En la matriz integral de la red de Leech
comprobamos directamente invertibilidad e isometría.

De los 4 pares de componentes A2, tomamos exactamente
2 con producto de rotaciones no trivial (longitud6)
y de los 4 fijos tomamos exactamente 2 con rotación
no trivial (longitud3). Los otros dos pares y dos
fijos no giran así. Resulta el polinomio

    (x−1)^2 (x²−1)^2 (x³−1)^2 (x⁶−1)^2,

la forma de marco **1²2²3²6² de 6A**.
En cada una de las cuatro completaciones Golay de cada
uno de los seis rayos hay exactamente 216 elecciones
de las rotaciones que satisfacen estas condiciones.
Se construye un representante explícito y se verifica
su orden6, su Gram integral de Leech y su red fija.
El determinante de la fija es1296, Smith
(1,1,1,1,6,6,6,6), tiene 72 vectores de norma4,
como la referencia 6A de la permutación M24 del
proyecto. Más aún: para los 24 representantes
explícitos (cuatro por rayo) se encuentra una
isometría integral de la Gram fija a la fija de
ELEMENT_6A de la construcción binaria de Leech,
mediante búsqueda exacta en su capa de norma4.
Separamos estas pruebas de una afirmación de
conjugación del giro completo en Co0.

Este puente usa un signo-cambio de discriminante y
una **nueva completación** positiva del núcleo; el
giro de Leech es un levantamiento auxiliar que
preserva la acción física en el discriminante,
no se ha derivado por dualidad del giro completo
de la cuerda original. La elección de dos de cuatro
pares y dos de cuatro fijos no está forzada por
las ecuaciones físicas actuales. Los seis rayos
A2^10 son además los de pendiente diferencial cero,
no la solución de hipercarga D4 estudiada antes.
Se gana un camino algebraico exacto del espectro
6D y sus cargas hacia Golay, Leech y la forma6A;
todavía queda demostrar un mecanismo físico
para seleccionar la forma y derivar la regla
prima y la dimensión cuatro.

## 7. Criba de selección de marco: el giro derecho y ciclos positivos seleccionan 6A

El levantamiento auxiliar anterior permitía 216 rotaciones
de forma6A por código Golay. La mitad de ellas tienen
también los autovalores derechos correctos. Podemos
hacer una criba más informativa sin fijar de entrada
la multiplicidad de ningún ciclo:

1. Exigir que las dos coordenadas que procedían de los
   trits derechos conserven el polinomio característico
   del giro derecho original en el bulk,
   (x²−x+1)(x²+x+1): un plano 1/6 y uno 1/3.
   En el par intercambiado de las dos coordenadas
   convertidas esto equivale a producto de rotaciones
   no trivial. No afirma que la similitud positiva
   preserve los vectores derechos originales, sólo
   sus autovalores en el auxiliar.
2. Exigir una forma de marco de permutación ordinaria:
   multiplicidades de ciclos no negativas. Es condición
   necesaria para la interpretación de 24 bosones como
   coordenadas permutadas/ciclos de cuerda, frente a una
   forma de marco de Conway con denominadores. No se
   deduce todavía del background heterótico.

La permutación con signos de los trits tiene cuatro
pares y cuatro fijos. Sea r el número de pares cuyo
producto de rotaciones es no trivial, y s el número
de fijos que gira. Sin suponer 6A, la forma del marco
de la red positiva es exactamente

    1^(8−3s) 2^(8−3r) 3^s 6^r.

Enumeramos todas las 729 palabras de cada una de
las cuatro completaciones Golay en los seis rayos
(24 códigos con su marca y su permutación). Con el
giro derecho impuesto (primer criterio), quedan
486 palabras por código, con el **mismo** censo
en todos los casos:

| r,s | número | forma de marco |
|---|---:|---|
| 1,4 | 18 | 1^(-4) 2^5 3^4 6 |
| 2,2 | 108 | 1² 2² 3² 6² |
| 3,3 | 216 | 1^(-1) 2^(-1) 3³ 6³ |
| 4,1 | 72 | 1^5 2^(-4) 3 6⁴ |
| 4,4 | 72 | 1^(-4) 2^(-4) 3⁴ 6⁴ |

Así el segundo criterio deja **únicamente 6A como
forma de marco**, sin imponer su uniformidad por
adelantado. No selecciona una de las 108 rotaciones
concretas ni una de las cuatro completaciones;
se construye un representante por completación con
el polinomio derecho verificado en sus cuatro
direcciones auxiliares, integral en Leech, y con
red fija isométrica a la referencia M24 6A.

La condición de permutación ordinaria sigue siendo
un postulado sobre la interpretación de los bosones,
nada más que una condición necesaria (no una
demostración de que toda isometría con este marco
pertenezca a M24 en la misma base). Pero ya no
necesitamos escoger el número de ciclos como un
ajuste: la positividad de sus multiplicidades y
el giro derecho 1/6,1/3 lo fuerzan **dentro de este
puente algebraico**.

También se aclara la obstrucción a una identificación
física directa: el giro g² original actúa trivial
sobre las 20 direcciones izquierdas gauge del bulk,
mientras la forma6A tiene sólo 12 direcciones fijas
de g² en las 24 auxiliares. Con el par derecho activo,
6A requiere un par izquierdo activo y dos A2 fijos
izquierdos que giren: cuatro factores A2 izquierdos
(ocho direcciones) adquieren rotación de orden3.
El mismo giro físico sobre las raíces izquierdas no
se puede conservar en un levantamiento6A. Hace falta
una operación física adicional o una justificación
de por qué la red positiva y la acción auxiliar
codifican la dinámica relevante; no se ha probado
una dualidad Lorentziana ni una elección de cuatro
dimensiones de espacio-tiempo.

En las mismas muestras de Leech comprobamos la fase
del lift de red: p·g³p es par en la base integral,
por lo que el lift estándar de orden6 no se dobla.
El sistema lineal de signos admite un lift trivial
en las subredes fijas de las potencias 1,2,3,6.
Las energías de vacío oscilatorias de los giros
positivos g,g²,g³ son respectivamente 5/6,2/3,1/2
(por las formas de ciclo, sumando (d−1/d)/24 por
ciclo), con orden por energía entero en cada caso.
Es un control de level matching y lift del
**Leech auxiliar**; no traslada automáticamente esta
conclusión a una CFT de cuerda Lorentziana nueva.

**Control negativo importante.** La condición de
level matching por sí sola no selecciona 6A entre
estos cinco perfiles. Sus energías de vacío son

    h(g)=1/2+r/18+s/9,   h(g²)=(2r+s)/9,   h(g³)=1/2.

En todos los cinco casos, 6h(g),3h(g²),2h(g³) son
enteros. Construimos además un representante integral
de cada perfil en una completación Golay de cada uno
de los seis rayos (30 muestras); el lift estándar de
signos existe y no dobla orden en todas. Las otras
formas de marco con exponentes negativos no son
excluidas por esta prueba de modularidad oscilatoria.
Así queda identificado con precisión el supuesto
adicional que hace falta explicar físicamente: la
interpretación de ciclos de permutación ordinaria.
