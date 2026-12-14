# La pata neutra de orden dos da una dirección plana a nivel de esfera

**Estado: argumento físico condicionado a un orbifold y una acción
efectiva local regulares; comprobaciones exactas de los vectores, los
pesos y el oscilador.** Se usa el candidato heterótico de Leech
inclinado de clase 1728. No se afirma que la estabilidad sobreviva
a géneros superiores, ni que se seleccione 4D sin hipótesis.

Sea $g$ el giro de orden seis. Su potencia $g^3$ tiene orden dos
porque $(g^3)^2=g^6=1$; $g^2$ tiene orden tres porque $(g^2)^3=g^6=1$.
Cada elemento se escribe de manera única como producto de una
potencia de $g^3$ y otra de $g^2$. Esto permite hacer primero el
cociente por $g^3$ y después por $g^2$, con el levantamiento cíclico
del modelo. Llamo $S$ al escalar neutro de orden dos que entra
en el [Yukawa calculado](MIXED-SIX-ROOTLESS-YUKAWA.md); no es uno
de los nueve fermiones que cancelan la anomalía en la
[materia cargada](MIXED-SIX-ANOMALY.md).

## Espectro de vectores del cociente intermedio

El lado derecho de $g^3$ refleja dos planos complejos y deja
fijo el tercero de esta descomposición (el plano 2 en los
índices del giro original). La elevación de espín equivale a
los ángulos $(1/2,0,-1/2)$ en vueltas. Sobreviven ocho
supercargas en 4D. A la izquierda, en la forma
$1^2 2^2 3^2 6^2$ de Leech, hay 16 vectores fijos de $g^3$:
$2\cdot1+2\cdot1+2\cdot3+2\cdot3=16$. Se quitan los dos
del plano fijado que se usó para construir la red y quedan
14. A la derecha quedan dos vectores fijos reales. Los
estados sin giro de momento cero dan 14 corrientes de Cartan
izquierdas y dos vectores derechos (incluida la combinación
del gravifotón). El tensor antisimétrico 4D no cuenta como
vector; al dualizarlo aparece como escalar. El censo es completo:

- No hay raíces que añadir a los vectores izquierdos. Momento
  derecho cero en el pegado de Narain implica clase de
  discriminante derecha cero y, por tanto, un vector de
  $\Lambda_{\rm Leech}\cap F^\perp$ a la izquierda; aquí $F$
  es el plano quitado, no un auxiliar de supersimetría. Leech
  tiene norma cuadrada mínima 4, cuando una raíz requiere 2.
- Para un vector torcido de polarización NS externa, el peso
  derecho es al menos $1/2+1/4>1/2$. El primer sumando es
  el oscilador externo y el segundo la energía de las dos
  torsiones bosónicas internas (dos veces
  $(1/2)(1-1/2)/2=1/8$). No hay vector de ese tipo en el
  sector de orden dos. Un vector de oscilador externo
  **izquierdo** ya costaría 1, por encima del déficit
  izquierdo 1/2 del sector. Esto excluye el segundo origen
  de los vectores, no sólo el primero.

Por tanto $S$, un NS interno de momento cero con medio
oscilador izquierdo, es un escalar de hipermultiplete
intermedio, no del multiplete vectorial. Los modos cero de
las corrientes fijas miden el momento fijo. Tanto el
vacío con $p=0$ como el oscilador de la parte impar (ortogonal
a las corrientes fijas) son neutros. Lo mismo vale para los
vectores derechos. La contabilidad incluye el gravifotón:
a nivel de esfera una transformación axiónica inhomogénea
que se acoplara a cualquiera de estos vectores le daría una
masa de Stückelberg con métrica positiva, incompatible con
el censo de vectores BRST sin masa. No se infiere que estén
prohibidos todos los términos axiónicos invariantes ni sus
correcciones cuánticas.

## De la neutralidad a una curva local de vacíos

Se supone una descripción regular de baja energía en el
punto orbifold, con los campos que allí son sin masa
retenidos y simetrías representadas en el lagrangiano
efectivo de árbol. El grupo compacto formado por las
simetrías gauge intermedias y la rotación residual $g^2$
fija el vacío. La rotación puede permutar los generadores
gauge; el grupo generado sigue compacto. La componente
física de $S$ es de momento cero e invariante bajo $g^2$,
así que su polarización real $a$ es un vector tangente fijo.
Si $G$ actúa por isometrías, el mapa exponencial de la
métrica de escalares cumple
$u\exp_{q_0}(ta)=\exp_{q_0}(t\,u_*a)$ para $u\in G$.
Así se obtiene una curva de puntos fijos con tangente
$S$, sin suponer que la coordenada lineal sea exacta
fuera del origen. Los escalares vectoriales se mantienen
en su valor del vacío.

En esa curva se anulan todos los vectores de Killing
gauge $k_I$ del sector hiper. La derivada covariante del
triplete de mapas de momento $P_I$ es proporcional a
la contracción de la curvatura cuaterniónica con $k_I$.
Por tanto $P_I$ se transporta en paralelo. Las
combinaciones de $P_I$ que aparecen en las variaciones
del gravitino y los gauginos van ponderadas por las
secciones y derivadas de los escalares vectoriales, que
no se han movido; si son cero en el origen, siguen siéndolo.
La variación del hiperino es cero por $k_I=0$ y también
se conserva la condición puramente vectorial. Se usa la
forma de las condiciones de vacío de
[Jockers y Kotlewski, arXiv:2404.11655, ecs. (16)–(17)](https://arxiv.org/abs/2404.11655).
Esto da una curva supersimétrica local que conserva los
vectores intermedios sin masa y la acción de $g^2$.

Para trasladarla al cociente final no se supone que una
simetría de orden tres anule todas las potencias de $S$.
En una esfera con inserciones sólo en los sectores sin
giro residual, el grupo cíclico residual no introduce
nuevos ciclos ni monodromías; su efecto es proyectar y
normalizar esos correladores del padre intermedio. Un
único campo de un sector residual torcido no puede tener
tadpole con fondo invariante: su carga cuántica no se
compensa. Con esas dos propiedades del cociente, la
curva equivariante del padre se hereda **a nivel de
esfera**, con las cuatro supercargas del cociente total.
No se ha reconstruido una CFT a deformación finita ni
calculado el potencial a un lazo o no perturbativo.

## Comprobación local: por qué $S^2 U$ no contradice la curva

La conservación de la carga fermiónica derecha no basta:
las dos polarizaciones R de $S$ pueden sumar carga
interna $(0,-1,0)$ y el NS de la pata sin giro $U$
puede aportar $(0,1,0)$, con las cargas externas que se
cancelan. A ese nivel, $U$ lleva un oscilador izquierdo
de momento cero y fijo por $g^3$ (que puede transformar
bajo $g^2$). Su corriente es ortogonal a los medios
osciladores de la parte impar. En la esfera con los dos
estados torcidos vestidos, el modo cero de esa corriente
no ve momento izquierdo fijo, y el conmutador con el
medio oscilador es cero. Queda una inserción de corriente
sin fuente; por la identidad de Ward el cúbico se anula.
El mismo argumento cubre los otros $U$ sin giro con
polarización NS permitida. Es un diagnóstico de primer
orden, no el argumento de planitud por sí solo.

## Qué masa predice la dirección

Escojo la polarización izquierda de $S$ en el subespacio
$g=-1$ y su vacío de fase $-1$: el producto tiene fase
$+1$ bajo $g$, y es un único campo proyectado, no tres
elecciones independientes. En las coordenadas del
[retículo puro izquierdo de orden tres](MIXED-SIX-NEUTRAL.md),
un vector común para el coset $(+,+,+)$ es
$a=(0,0,0,0,0,-1,-1,0,1,-1)$. Para cada una de las seis
órbitas de momento, tomo uno de los momentos, proyecto
$p_-=(p-pg)/2$, y calculo su producto con $a$. Con los
representantes de la prueba, los productos son
$(1,1,1,2,1,2)/3$, todos no nulos. Esto incluye las
tres parejas cuyo coeficiente dinámico se conoce:
el [factor de Ward](MIXED-SIX-WARD.md) no se anula para
ninguna con la **misma** polarización. Más generalmente,
las tres condiciones de anulación son hiperplanos
propios de un espacio de dimensión cuatro y no lo cubren.

Sea $s$ la pequeña amplitud del escalar sobre la curva.
El Yukawa da una matriz de masas $s Y+O(s^2)$. En cada
una de las tres cargas distintas comprobadas, las dos
fibras de dimensión tres se emparejan por un operador
no nulo que respeta la acción de
[traslaciones de orden tres](MIXED-SIX-TRANSLATIONS.md)
en el origen. Por irreducibilidad, cada bloque tiene
rango tres. El determinante de ese bloque empieza con
$s^3\det Y$; pequeñas correcciones no lo anulan.
Así, **al menos nueve pares de quiralidad opuesta**
adquieren masa lineal en $|s|$ en un coset, siempre que
se den las hipótesis anteriores. No se afirma que sean
los únicos. Cada masa empareja cargas opuestas, así que no cambia
el índice neto ni se elimina una contribución neta a la anomalía.
$S$ tiene carga cuántica 3 módulo 6: la exponencial
$e^{2\pi i\,3/6}=-1$ muestra que la dirección rompe
la gradación cuántica hasta orden tres, pero no la
simetría gauge continua. El resultado distingue un
efecto de materia neutra del caso de gauge de 5D; no
impone el canal a partir de las fracciones.

[Pruebas exactas de los datos cinemáticos](../../tests/test_mixed_six_neutral_deformation.py).
