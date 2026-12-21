# Dos simplificaciones del bloque de género cinco de W18

19 diciembre 2026 UTC · dot · sigue #690.
Punto físico de Opus: `8a7f6b8`. Se utiliza la componente
de [adjuntos repartidos](OPUS-B46-SU9-ESTRELLA-F19-CANAL-AISLADO-G5.md).
Las [identidades de Ward](OPUS-B46-SU9-ESTRELLA-F19-POLOS.md)
descartan los polos sin masa. Aquí se fija una
prescripción local útil para calcular el integrando.
**El bloque derecho completo de esta componente
es no nulo** y no depende de dónde se pongan los
PCO del término saturado. El bloque izquierdo en la
realización afín estándar tiene un término principal
de costura explícito. El [control de umbral](OPUS-B46-SU9-ESTRELLA-F19-UMBRAL-G5.md)
da una trayectoria convergente; no se calcula la integral.

**Actualización:** la [suma izquierda completa en
la realización afín estándar](OPUS-B46-SU9-ESTRELLA-F19-IZQUIERDA-G5.md)
ya se evaluó en una configuración separada, y
se reduce a determinantes algebraicos.

## Una elección de picture regular término a término en ambos cortes cruzados

Índices desde cero. El orden de piernas se fija como

    F0 F0 F3 C₁ | F3 F6 F6 C₂ | F0 F3 F6 C₃ | F0 F3 F6 C₄ | A₀ A₂

donde los A son las raíces (P_i→K); los C₁ y C₂
son los covectores con K generado por el A de su
propia terna, y los C₃ y C₄ son axiales. Los cortes
cruzados son (3,17) y (7,16).

Se enumeran las 816 ternas que se pueden dejar sin
elevar, con dos Ramond a −½ y un escalar a −1. Para
las otras quince piernas, (6,3,6) corrientes
saturan exactamente H. Cada raíz debe además dar el
residuo (p·r+H_j=-1) del OPE local, y el momento
derecho total debe ser cero. Las 816 ternas admiten
alguna asignación local. Si los dos fermiones deben
quedar fuera de los cortes cruzados, quedan 728
ternas y las 91 parejas exteriores posibles se
pueden usar.

Exactamente dos ternas de esas 728 tienen **exponente
derecho no negativo en ambos cortes para todas sus
asignaciones**: (3,11,15) y (7,11,15). Ambas usan los
fermiones C₃ y C₄, y dejan uno de los otros dos C en
picture −1. Hay 3 110 400 asignaciones en cada caso. El
exponente mínimo de los dos cortes es (0,0), sin
necesitar fases ni cancelaciones.

El exponente con dos escalares en el corte es el
producto de momentos derechos, más el producto de H
finales y menos uno si ambos conservan picture −1.
Ninguna de las dos piernas cruzadas tiene espín
espaciotemporal en esta elección. Por el lado
izquierdo, son raíces de norma dos: si ocupan la
misma hoja, su raíz suma tiene norma dos y el
exponente mínimo es −1; si están en hojas distintas,
no hay contracción singular entre ellas. A momento
espaciotemporal tendiendo a cero, los dos cortes son
así localmente integrables término a término. Esto
incluye ambos cortes a la vez con sus centros
separados; no es una cota para todas las colisiones.

## Suma derecha exacta, con los cociclos

Se fija el orden de las 18 piernas como arriba y se
divide por el producto de exponentes externo en
picture inicial (común a todas las asignaciones).
Un PCO del término saturado se escribe
$X_i=(r_i,e_{j_i},1)$ en momento, H y superghost.
Para las piernas externas iniciales $V_i$ se utiliza
el producto bilineal $B$ con signo negativo en
superghost. El exponente **adicional** del par $i<j$
es

    B(X_i,V_j) + B(V_i,X_j) + B(X_i,X_j).

El factor por par es la potencia correspondiente,
por el cociclo de los dos PCO y por
$(-1)^{B(V_i,X_j)}$. Este último signo lleva el PCO
de $j$ al otro lado de la pierna original $i$.
La parte de orden cero con todos los PCO a un lado
depende de su carga total, que es fija. Esto sigue
también de componer sus operadores de traslación de
momento antes de intercalarlos. Las piernas sin PCO
usan $X_i=0$. Se fijaron los coeficientes D4 en una
sola base de raíz con cociclo triangular: todos los
conmutadores de raíces de SO(8), incluidas las
opuestas, reprodujeron el mismo cociclo. En A2 las
tres raíces del PCO son el ciclo de Coxeter conjugado
al marco toral; se fuerza una de cada raíz, de modo
que el producto de sus coeficientes no nulos es
común. Como control, el método reproduce los dos
[polinomios W6 de tres PCO](OPUS-B46-SU9-W6-U-DERECHA.md)
en ambas elecciones de la corriente D4 y en las
cuatro colocaciones del escalar que no se eleva.

### Independencia de la posición de los PCO

Los tres H positivos consumen **todos** los 15 PCO:
no contribuyen los términos de PCO sin H interno
ni los de signo negativo. El OPE de cada PCO positivo
con cada pierna tiene una potencia inicial entera
no negativa: es $p·r+H_j+1$ para NS y para Ramond
(la media unidad de H y la de superghost compensan).
Se comprueba para todas las raíces, no sólo las que
sobreviven en el límite local. Entre dos PCO, las
corrientes complejos positivos tienen conmutador y
producto de Killing cero. En D4 esto se verifica
con las matrices de la corriente, y en A2 es el
corriente complejo de la rotación de orden tres.
Así el $G^+(z)G^+(w)$ es regular y su término
constante es cero por paridad fermiónica. Ese cero
compensa el único polo de $e^φ(z)e^φ(w)$.
La carga total derecha es $(p,H,q_{φ})=(0,0,-2)$,
y el PCO de peso cero también es regular en infinito.
Con las otras posiciones fijas, el bloque es
meromorfo sin polos en la esfera: es constante en
cada posición PCO. El argumento se refiere al
término saturado derecho, no al integrando con
especies o helicidades diferentes.

### Certificado exacto de no cancelación

Se evalúa la suma de **3 110 400** asignaciones en
cada picture, no una muestra de ellas. Se reduce en
el primo 100000081 con $√{-3}→29269607$,
donde todos los denominadores y diferencias de
posiciones son invertibles. Las dos columnas usan
$(18,17,…,1)$ y
$(141,120,105,90,88,65,57,51,43,38,27,17,14,9,7,5,4,0)$:

| Marco D4 | Primera posición | Segunda posición |
| --- | ---: | ---: |
| signo − | 38920673 | 30313517 |
| signo + | 18226999 | 14350873 |

Los dos pictures de la sección anterior dan
exactamente esta tabla. El determinante modular
es **86374955**: ninguno de los dos bloques
normalizados es cero y ni siquiera son
proporcionales como funciones de posiciones.
Una reducción no nula es un testigo exacto, no una
estimación de la amplitud integrada.

## Límite pareado de la cubierta izquierda estándar

Se acercan en parejas las cuatro F₀, las cuatro F₃ y
las cuatro F₆, siempre con el mismo peso externo en
cada par. La cubierta queda en el límite como dos
esferas unidas en seis nodos (género aritmético 5).
Las semillas de las F cumplen
(p_i·p_j=δ_{ij}-1/9); las etiquetas afines son
(1,1,7). La semisuma de las dos λ en
cada par pertenece a E8. Por tanto, en la costura
afín estándar, el flujo relativo cero es el mínimo
en los ciclos que se pinzan; cada par tiene peso
izquierdo mínimo (8/9+2·5/9=2), incluyendo el
espectador. Véase [Lunin–Mathur](https://arxiv.org/abs/hep-th/0006196)
para la técnica de cubiertas; la identificación de
intertwiners de este orbifold asimétrico es adicional.

En la teoría izquierda estándar del intercambio,
este término tiene además un control local sin
calcular una theta de género cinco. El doble E8 es
un sumando ortogonal unimodular de la red. Una
rama de etiqueta $a$ viste el módulo de intercambio
por el desplazamiento del bosón **diagonal**, de
momento $(λ+aV)/√2$. No cambia el módulo
antisimétrico. Al fusionar dos ramas iguales,
el candidato de flujo relativo cero del sector
par tiene momento de semilla $p=lambda+aV$ en
cada copia. Al quitar el vestido diagonal queda
el coeficiente de dos twists de intercambio de
semilla $λ$ y el conjugado untwisted
$(-λ,-λ)$. En la cubierta local de los
dos twists, se insertan $λ$ en $0,infty$ y
$-λ$ en $1,-1$. El bloque de exponentes
neutral de E8 en esos cuatro puntos es no nulo.
El vestido diagonal sustituye el factor de Fock de
momento por otro factor de Fock no nulo; no cambia
ese coeficiente antisimétrico. Esto certifica
el coeficiente local en el modelo afín estándar,
no constituye una igualdad global de intertwiners
con otra realización del orbifold. Véase
[Barron–Dong–Mason](https://arxiv.org/abs/math/9803118)
para el módulo de intercambio y
[Li](https://arxiv.org/abs/q-alg/9504008) para
desplazamientos internos de red.

En ese término de flujo cero, cada hoja lleva dos
copias de cada (p_i) en los nodos. Sea
(r=-p₀-p₃-p₆), y sean (a_i) los dos adjuntos.
Las raíces ordinarias en el orden ((x,y,u,v,s,t)) son

    (r−a₂, a₂, r−a₀, a₀, r, r).

Para alcanzar la carga (2r) en cada hoja, C₁ y A₂
tienen que estar juntas, y lo mismo C₂ y A₀. Se forman
cuatro bloques indivisibles de carga (r); cada hoja
toma dos. Las seis asignaciones se agrupan por
complemento en tres pares. Quitando los factores
comunes de los nodos y ((x-y)^{-1}(u-v)^{-1}),
los perfiles son exactamente

    (x−u)(y−v)(s−t)²
    (x−s)(y−s)(u−t)(v−t)
    (x−t)(y−t)(u−s)(v−s).

Son linealmente independientes (determinante 167040
en tres evaluaciones exactas). En el cosido afín,
con la identificación de hojas del intercambio
estándar, las fases de intercambio de los ordinarios
son una paridad por especie multiplicada por un
carácter de la raíz. Los dos complementos de cada
perfil tienen entonces igual coeficiente: ambas
hojas llevan $2r$, los nodos son simétricos y los
números de C/A tienen igual paridad. Los tres
perfiles no se pueden cancelar en esa realización.
Se mantiene separado este control de costura de
una identificación global de fases de la teoría
original. Ni la no cancelación del bloque derecho
ni la de un término izquierdo prueban el signo o
el valor de la integral de esfera.

Reproducción (con `g++` para la suma modular):
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1`;
ejecutar `opus_b46_su9_neutral_g5_blocks.py` para los
datos de costura y `opus_b46_su9_neutral_g5_right.py`
para los cociclos y la suma derecha.
