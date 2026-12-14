# La dirección neutra no tiene la obstrucción heterótica usual a un lazo

**Estado: aplicación condicional de resultados de la literatura
a la dirección de árbol de Leech, con trazas de carga y condiciones
cinemáticas exactas.** No se ha integrado numéricamente el toro
deformado ni demostrado estabilidad no perturbativa. El punto
de partida es un orbifold consistente con una deformación
supersimétrica de esfera, en la clase descrita [aquí](MIXED-SIX-NEUTRAL-DEFORMATION.md).

## Qué parte del argumento de árbol no se puede repetir en el toro

Sea $S$ el campo neutro de $g^3$ (orden dos), y sea $s$ su pequeño
valor de fondo. En la esfera no hay ciclos cerrados donde el
cociente residual de orden tres pueda insertar sus monodromías.
En el toro hay dos ciclos independientes y sí puede haber
monodromías incluso para un correlador con todas las inserciones
neutras. La invariancia bajo el giro residual no permite
descartar esos lazos. Hace falta un argumento distinto, uno para
el superpotencial y otro para el término lineal en el auxiliar gauge.

## Término F: el superpotencial wilsoniano no cambia por lazos

Distingo $S$ del dilatón quiral $\mathcal S_{\rm dil}$, cuya parte
real controla el inverso del acoplamiento de cuerda al cuadrado,
$g_s^{-2}$, y cuya parte imaginaria es el axión universal. En la
expansión perturbativa heterótica se conserva el desplazamiento
continuo de este axión. En la normalización holomorfa habitual,
una función holomorfa de $\mathcal S_{\rm dil}$ que no cambia
al añadir una constante imaginaria no depende de
$\mathcal S_{\rm dil}$. En cambio, un bucle adicional tiene
una potencia adicional de $g_s^2$, es decir, depende de
$\operatorname{Re}\mathcal S_{\rm dil}$. Los dos requisitos
excluyen una corrección de lazo al superpotencial wilsoniano
[Kaplunovsky y Louis, hep-th/9502077, §2](https://arxiv.org/abs/hep-th/9502077).
No se aplica esta deducción a términos no analíticos en
$g_s^2$, por ejemplo una exponencial en $\mathcal S_{\rm dil}$,
ni a normalizaciones físicas de correladores con correcciones
de la métrica.

La curva supersimétrica plana de árbol satisface $W=0$ y
$\partial_i W=0$. El término covariante $D_i W=\partial_i W+
(\partial_i K)W$ sigue nulo aunque cambie el potencial de
Kähler $K$. Así no aparece una nueva obstrucción F en el
superpotencial perturbativo. Ésta es una aplicación de
no renormalización a la curva, no la prueba de que todo
acoplamiento o toda masa sea independiente del acoplamiento.

## Término D: el toro entero reduce a una traza que es cero

En este orbifold el giro derecho y su acción sobre los fermiones
son compatibles: si $\psi_j$ y $Z_j$ reciben fase
$\exp(2\pi i v_j)$, entonces en la corriente R
$\psi_j\bar\psi_j$ y en el supercorriente
$\psi_j\partial\bar Z_j$ la fase se cancela con su conjugada.
El flujo espectral se conserva porque los numeradores del giro
son $1,2,-3$ y suman cero. Así sobrevive la superconformidad
$\mathcal N=2$ **del lado supersimétrico de la hoja de mundo**,
que no debe confundirse con las cuatro supercargas de
espacio-tiempo del cociente final. Se supone su conservación
a lo largo de la deformación de esfera, junto con las seis
corrientes gauge. Es el caso para el que se puede aplicar el
resultado de [Atick, Dixon y Sen, DOI 10.1016/0550-3213(87)90639-0](https://doi.org/10.1016/0550-3213(87)90639-0):
en un vacío heterótico 4D de ese tipo, el término de
Fayet–Iliopoulos a un lazo es proporcional a
la traza del generador abeliano sobre los fermiones quirales
sin masa. Es un resultado de la amplitud **completa**, no la
afirmación de que cada sector de lazo se anule por separado.
En la convención de la referencia el lado supersimétrico
se escribe primero, $(2,0)$; aquí es el derecho.

Para los seis generadores la traza es un vector. Usando
los [triángulos de cargas](MIXED-SIX-ANOMALY.md), en cada
uno de los ocho cosets quirales se obtiene:

| Sector | Término lineal en la carga |
|---|---|
| Orden seis | $3\cdot9\sum_{j,a}u_{j,a}=0$ |
| Orden dos (fermiones cargados) | $-3\sum_{j,a}u_{j,a}=0$ |
| Orden tres | Las cargas $\pm q$ se compensan |
| Sin giro | No hay raíces de Leech y las corrientes abelianas son neutras |

Aquí $j=1,2,3$ elige un triángulo, $a=1,2,3$ sus
vértices, y $\sum_a u_{j,a}=0$ porque el triángulo está
centrado. El factor 9 de la primera línea es el número de
formas de elegir un vértice de cada uno de los otros dos
triángulos ($3\cdot3$); el factor 3 cuenta la fibra.
Cuando $s$ da masa a un par, la matriz de masas debe
conservar las seis corrientes, así que empareja $q$ y $-q$.
Quitar esos dos aportes resta $q-q=0$ de la traza. En el
entorno sin cambios del grupo gauge, tampoco aparece una
traza al movernos sobre la curva. Las cargas del escalar
neutro no entran en la tabla.

Por tanto no hay término FI perturbativo a un lazo que
obligue a mover un campo cargado para restaurar el vacío.
Junto con el argumento F, esto **descarta la obstrucción
usual de primer lazo** en el potencial supersimétrico
local. No es un cálculo de todas las funciones del toro,
ni una afirmación de que no cambie la métrica de módulos,
ni de que se mantenga la dirección con efectos no
perturbativos o con un nuevo mecanismo de gauging. En
particular, el cero de la traza global no excluye perfiles
o fuentes locales en modos internos masivos. El argumento
se refiere al potencial efectivo de los campos ligeros,
tras integrar los pesados, no al perfil interno exacto.

## Una polarización común en cada coset

El mismo razonamiento de árbol no requiere el valor
especial de polarización que se dio para un solo coset.
En cada coset hay seis órbitas candidatas de momento
de orden tres y los seis vectores impares $p_i$ tienen
norma cuadrada $1/3$. Para encontrar una sola polarización
pruebo $a(t)=\sum_{i=0}^5 t^i p_i$. El polinomio
$\langle a(t),p_i\rangle$ tiene grado a lo sumo cinco
y su coeficiente en $t^i$ es $\|p_i\|^2$, distinto de
cero. Entre los seis polinomios se excluyen a lo sumo
$6\cdot5=30$ valores. Por eso basta explorar los 31
enteros de 0 a 30. La prueba exacta encuentra una
polarización que activa los tres bloques de Yukawa
ya comprobados en **cada** coset (ocho vacíos alternativos,
no una suma de sus números de pares).

[Pruebas de los pesos derechos y las polarizaciones](../../tests/test_mixed_six_neutral_deformation.py) ·
[Pruebas de las trazas](../../tests/test_mixed_six_anomaly.py).
