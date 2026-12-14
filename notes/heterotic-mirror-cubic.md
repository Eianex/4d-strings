# Espectro quiral y cúbico en el encaje heterótico estándar del espejo

Estado: `literature` para el encaje estándar y la relación
(2,2) entre materia y Yukawas. `numerical` para el espectro y los
momentos de carga mediante aritmética exacta. `formal` para la
unicidad de los pesos de anomalía y la cinemática interna.
Convenciones de [CONVENTIONS.md](../docs/CONVENTIONS.md).

## El mismo cúbico aparece en una teoría quiral

Tomamos el [espejo geométrico](cubic-geometric-mirror.md) con grupo
$S_3\times C_3$. En la heterótica $E_8\times E_8$
identificamos la acción tangente con el $SU(3)$ de nivel uno
del primer $E_8$. Esto conserva supersimetría 4D.
El $SU(3)$ de los fermiones de la otra quiralidad también tiene
nivel uno, con signo opuesto de anomalía de hoja de mundo.
La restricción al grupo finito de la acción diagonal conserva
esa cancelación. Usamos el levantamiento geométrico, sin
líneas de Wilson. Para el recuento usamos radios genéricos
invariantes, de modo que no entran raíces de realce toroidal.
[Fischer, Ramos-Sánchez y Vaudrevange, §2, arXiv:1304.7742](https://arxiv.org/abs/1304.7742).

El adjunto visible se descompone en $E_6\times SU(3)$ como
$(78,1)+(1,8)+(27,3)+(\overline{27},\bar3)$.
La fase central actúa sobre los dos últimos sumandos. Los
otros generadores dejan en $SU(3)$ un $U(1)$ de generador
$Q=\operatorname{diag}(1,1,-2)$. El álgebra de gauge genérica
en el punto orbifold es $E_6\oplus\mathfrak u(1)\oplus E_8$.
La materia cargada contiene 49 multipletes $\overline{27}$
y un $27$, en la convención que asigna $h^{1,1}$ a
$\overline{27}$. La diferencia de 48 ya sigue de los números
de Hodge catalogados. El cálculo siguiente obtiene además
las cargas de $Q$, incluidas las de los singletes.
[Fischer et al., tabla 2, geometría 4235](https://arxiv.org/abs/1304.7742).

## Proyección exacta por centralizadores

**`numerical` (espectro exacto).** Para cada conjugado espacial $a$
se suman los elementos $b$ de su centralizador. Cada par se
diagonaliza en los tres planos y se usan sus ángulos $v_a,v_b$
en sextos con suma cero. El primer $E_8$ se desplaza por
$V_a=(v_a,0^5)$. La fase de la traza contiene
$$
(P+V_a)\cdot V_b-(r+v_a)\cdot v_b.
$$
El término de fase del vacío proporcional a
$V_a\cdot V_b-v_a\cdot v_b$ se anula en el encaje estándar.
La fase restante se multiplica por el carácter de los
osciladores y por el número de componentes fijas de $a$
preservadas por $b$. Se fija una helicidad externa de Ramond
a derecha para contar una sola quiralidad Weyl. El corte en masa
es exacto, con energías en unidades de $1/72$. Se computan
las sumas de fase en $\mathbb Z[e^{\pi i/3}]$. Un peso vectorial
fijo de $SO(10)$ extrae un estado de cada $27$ o
$\overline{27}$ y distingue sus cargas $Q$.
[Forma de la proyección](heterotic-six-a.md) ·
[Código](../src/strings4d/heterotic_mirror.py) ·
[Pruebas](../tests/test_heterotic_mirror_cubic.py).

| Clase espacial | Cargas Q de los multipletes E₆ de la quiralidad contada |
|---|---|
| Identidad | dos $\overline{27}$, con $Q=1,-2$ |
| Z | quince $\overline{27}$ con $Q=0$ |
| R, ZR, Z²R | nueve $\overline{27}$ por clase, con $Q=1,0,-1$ respectivamente |
| S | dos $\overline{27}$ con $Q=-1/2$ y un $27$ con $Q=+1/2$ |
| Z²S | tres $\overline{27}$ con $Q=+1/2$ |

Las clases de edades conjugadas $Z^2$ y $ZS$ no añaden
multipletes a la quiralidad elegida. El corte no incluye
momento de enrollamiento no nulo o realce accidental del retículo.
La carga $Q$ es neutra en el segundo $E_8$.

## La cancelación abeliana necesita todos los órdenes

**`numerical` (momentos exactos).** Incluyendo también los
singletes cargados, las contribuciones de cada orden son
como sigue. En la columna mixta se divide por el índice
cuadrático del $27$.

| Orden | E₆²–Q | Tr Q | Tr Q³ |
|---:|---:|---:|---:|
| 1 | −1 | −27 | −189 |
| 2 | −1/2 | −27/2 | −27/8 |
| 3 | 0 | 3 | 93 |
| 6 | 3/2 | 75/2 | 795/8 |
| **Total** | **0** | **0** | **0** |

**`formal`.** Permitamos multiplicar las contribuciones de
cada orden por un peso común $w_1,w_2,w_3,w_6$. La matriz
anterior tiene un núcleo de dimensión uno, dado por los
pesos iguales. Por tanto, si se exige cancelar las tres
anomalías de campo, eliminar uno de los órdenes hace que
la única solución sea eliminar todos. En particular, los
pesos recíprocos dejan la contribución mixta igual a $-1$
en la normalización de la tabla. El argumento se refiere al
espectro de este encaje y a una reponderación uniforme por
orden. En el mecanismo universal de Green–Schwarz también
se exigiría cancelación ordinaria de estos coeficientes,
pues no hay anomalía mixta con el $E_8$ oculto que permita
un coeficiente universal distinto de cero.
[Prueba en Lean](../lean/FourDStrings/HeteroticMirrorCubic.lean) ·
[Kobayashi–Nakano, arXiv:hep-th/9612066](https://arxiv.org/abs/hep-th/9612066).

## Yukawa del mismo rango que el residuo protegido

**`heuristic` (transporte de los vértices).** En el encaje
estándar, la pata de peso interno $1/2$ se viste en el lado
bosónico por un vector de $SO(10)$ de peso $1/2$. En las otras
dos patas se usa el medio flujo, seguido de un espinor de
$SO(10)$ de peso $5/8$ junto al estado interno de peso $3/8$.
Las tres patas tienen peso izquierdo uno. A derecha quedan
las imágenes $(-1,-1/2,-1/2)$ de un Yukawa. El espín del
lado bosónico puede elegirse con dos pesos espinoriales de
la misma quiralidad que suman el opuesto del peso vectorial.
Es la componente $10\cdot16\cdot16$ del invariante cúbico de
$E_6$. Las cargas internas y las partes neutras del correlador
son las mismas del tensor protegido transportado por espejo.
Lean verifica pesos y un ejemplo neutro para cada paridad
espinorial. [Dixon et al., DOI 10.1016/0550-3213(87)90676-6](https://doi.org/10.1016/0550-3213(87)90676-6).

La neutralidad abeliana de cada bloque se coteja con la tabla de
espectro. Las dos patas de orden seis tienen carga $+1/2$ y las
dos de orden dos tienen $-1/2$. Basta añadir las cargas de los
estados de la tercera pata que corresponden a cada clase.

| Órdenes de las dos patas | Clases de la tercera pata | Carga de la tercera pata | Suma de cargas | Rango en el residuo |
|---|---|---:|---:|---:|
| 6 y 2 | $Z$ y $ZR$ | $0$ | $0$ | 6 |
| 6 y 6 | $Z^2R$ | $-1$ | $0$ | 3 |
| 2 y 2 | identidad y $R$ | $+1$ | $0$ | 1 |

La fila de órdenes seis y dos, usando solo la clase central $Z$,
ya tiene rango seis. En la fila de dos giros de orden dos, la
pata sin giro es el multiplete de carga $+1$. Juntas, las filas
completan el aplanamiento de rango diez en el punto con espejo LG.
El encaje aporta una realización de las tres patas como escalares
y fermiones de materia quiral. Las cargas se calcularon para
radios genéricos, y la identificación del valor del tensor usa el
punto del espejo. [Descomposición del tensor](cubic-geometric-mirror.md).
