# El ascenso de 1/6 y la materia quiral en el mismo modelo heterótico

**Estado.** `formal` para la aritmética de fases, pesos y el numerador
de un bloque de cubierta. `numerical` exacto para raíces, pesos de
gauge proyectados y anomalías. `literature` para las reglas de
orbifold y correladores de campos de giro. `heuristic` para la
interpretación de la amplitud de esfera a áreas grandes. Tarea #62.
Convenciones de [CONVENTIONS.md](../docs/CONVENTIONS.md).

## Un encaje distinto del estándar

En el [espejo geométrico](cubic-geometric-mirror.md) de las nueve
cúbicas, los tres tori hexagonales llevan la acción de
$K=\langle R,S,Z\rangle\cong S_3\times C_3$. Aquí
$\omega=e^{2\pi i/3}$, $R=\operatorname{diag}(\omega,\omega^{-1},1)$,
$Z=\omega I$ y $S(z_1,z_2,z_3)=(z_2,z_1,-z_3)$.
El elemento $g=Z^2S$ cumple $g^2=Z$ y $g^3=S$. Usamos un toro
simétrico con líneas de Wilson nulas, sin torsión discreta y con
módulos genéricos invariantes. De las dos clases del
[censo cíclico](cyclic-e8-oscillator-census.md), realizamos la que
pone la involución y la fase central en factores $E_8$ distintos.

En el primer $E_8$, sean $r=(1,-1,0,0^5)$ una raíz y
$T=(1,1,2,0^5)$ un vector de la red ortogonal a $r$. Tomamos para $R$
la fase $r/3$ y para $S$ el representante de Weyl $n_r$ seguido de
la fase $T/4$. El elemento $n_r$ invierte las fases en $r$,
conmuta con $T$ y su cuadrado es la fase $r/2$. Como
$(r+T)/2=(1,0,1,0^5)$ pertenece a la red, $S$ tiene orden dos.
En el subgrupo de la raíz, $n_r$ se conjuga a la fase $r/4$.
Así, en una Cartan para $g$, el primer desplazamiento en sextos es
$A=3(r+T)/2=(3,0,3,0^5)$. En el segundo $E_8$, $Z$ actúa por
la fase $-C/6$, con $C=(-2,-2,4,0^5)$. Su cuadrado tiene fase
$C/6$ módulo la red. Esta fase conmuta con $R,S$ por construcción.

**Forma 6A.** La involución del primer $E_8$ se realiza mediante
cuatro reflexiones de ejes ortogonales en un $\operatorname{Spin}(16)$.
En la representación vectorial, las cuatro direcciones negativas
se pueden agrupar en dos rotaciones de ángulo $\pi$. Esto da la
fase conjugada $(3,3,0^6)$ en sextos, equivalente a $A$. En el
segundo $E_8$, las dos raíces de cada fila siguiente tienen norma
cuadrada dos y producto escalar menos uno. Las filas son ortogonales.
Mostramos el doble de las coordenadas.

| Componente | Doble de la primera raíz | Doble de la segunda raíz |
|---|---|---|
| 1 | $(-2,-2,0,0,0,0,0,0)$ | $(0,2,0,0,-2,0,0,0)$ |
| 2 | $(0,0,2,-2,0,0,0,0)$ | $(-1,1,-1,1,1,-1,-1,1)$ |
| 3 | $(0,0,2,2,0,0,0,0)$ | $(-1,1,-1,-1,1,1,1,-1)$ |

En cada $SU(3)$ de raíces, una permutación cíclica de tres
entradas se conjuga a fases $(1,\omega,\omega^{-1})$. El producto
de los tres ciclos se conjuga por tanto a $C/6$, pues la suma de
las primeras raíces es $C/2$. La acción de $g$ en la Cartan de
los dos $E_8$ da cuatro autovalores $-1$, tres pares cúbicos y las
demás direcciones fijas. Los seis bosones compactos añaden dos
pares de orden seis y uno de orden tres. Con los dos bosones
transversos resultan $8,4,4,2$ copias de los factores ciclotómicos
de órdenes $1,2,3,6$. Son dos ciclos de cada longitud. La energía
de vacío del cilindro vale $-(2/24)(1+1/2+1/3+1/6)=-1/6$.
[Normas y raíces exactas](../tests/test_heterotic_mirror_six_a.py)
· [Energía de los ciclos](permutation-twist-mechanism.md).

## Nivel y fases de los pares conmutantes

**`literature` y deducción.** Todo par conmutante o bien está
en el subgrupo $\langle R,Z\rangle$ o bien en un conjugado de
$\langle g\rangle$. En el primero, las normas de gauge y de giro
coinciden como formas cuadráticas en ambos generadores, incluidos
los términos cruzados. En el segundo, las normas de $g$ en gauge y
tangente son $7/6$ y $1/6$. La diferencia es uno, así que
$6(V^2-v^2)$ es par. Las potencias $g^k,g^l$ llevan en la
proyección la fase relativa $(-1)^{kl}$.

La acción bosónica geométrica es simétrica. Las contribuciones
quirales de los fermiones tangentes y las corrientes de gauge
se restringen desde las clases enteras de nivel uno de $SU(3)$ y
$E_8$. Para $K$, la clase en grado cuatro se detecta en
$\langle S\rangle$, $\langle R\rangle$ y $\langle Z\rangle$.
En $S_3$, la componente de orden tres de ese grado se obtiene
del subgrupo normal $C_3$ y es invariante bajo inversión. La
componente de orden dos se detecta en una reflexión. En el
producto con el $C_3$ central no hay término mixto, porque las
clases de grado dos de los factores tienen órdenes dos y tres,
respectivamente, y los grupos de grado impar inferiores son
nulos. Las normas de gauge y tangente en los tres generadores
son, respectivamente, $1/2,2/9,2/3$ en ambos lados.
[Condición de nivel y torsión discreta, DOI 10.1016/0550-3213(86)90379-2](https://doi.org/10.1016/0550-3213(86)90379-2)
· [Identidades en Lean](../lean/FourDStrings/NonabelianSixA.lean).

## Espectro cargado y anomalías en cuatro dimensiones

**`numerical`, con enteros.** Las raíces invariantes del
primer $E_8$ son las 72 ortogonales a $r,T$. En efecto, la fase
$R$ deja la Cartan y las raíces ortogonales a $r$, y $S$ invierte la
dirección de Cartan de $r$. Las demás raíces invariantes de $R$
sobreviven $S$ cuando su producto con $T$ es múltiplo de cuatro,
lo que aquí exige producto cero por la cota $\sqrt{2\cdot 6}<4$.
El álgebra resultante es $E_{6,1}\oplus\mathfrak u(1)_T$.
El segundo factor deja 78 raíces, las 72 de $E_{6,2}$ y
las seis de $SU(3)$. Los subíndices 1 y 2 distinguen los dos
$E_6$. Todas las álgebras simples tienen nivel uno.

Calculamos los caracteres de la materia de una helicidad externa
por proyección sobre cada centralizador. Suman sobre momentos de
ambos $E_8$, osciladores de la geometría y componentes fijas.
Los pesos de Cartan se calculan con las mismas raíces en las dos
descripciones de cada par. Las fases se suman en
$\mathbb Z[e^{\pi i/3}]$, con corte en energía de $1/72$.
El código verifica la igualdad de los caracteres por conjugación
y compara todos los pesos cargados con caracteres de las
representaciones que aparecen en la tabla. La notación
$(X,Y,Z')_q$ da las representaciones bajo $E_{6,1}$, $E_{6,2}$
y $SU(3)$ y la carga bajo $T$. Un $1$ indica un singlete.
[Cálculo](../src/strings4d/heterotic_mirror_six_a.py)
· [Prueba de caracteres y anomalías](../tests/test_heterotic_mirror_six_a.py).

| Clase | Multipletes de materia cargada |
|---|---|
| $Z$ | $15(1,\overline{27},1)_0+12(1,1,\overline3)_0$ |
| $ZR$ | $9(1,\overline{27},1)_0+9(1,1,\overline3)_0$ |
| $Z^2R$ | $9(1,1,3)_0$ |
| $S$ | $(27,1,1)_{1/2}+(\overline{27},1,1)_{-1/2}+7(1,1,1)_{3/2}+7(1,1,1)_{-3/2}$ |
| $g=Z^2S$ | $6(1,1,3)_{3/2}+6(1,1,3)_{-3/2}$ |

Las otras clases carecen de materia cargada. En la identidad
se recuperan los adjuntos de gauge, omitidos de la tabla. El
índice quiral bajo $E_{6,2}$ es de **24** multipletes
$\overline{27}$ sin el multiplete conjugado. Los 12 tripletes
del sector $g$ vienen todos del ascenso de $1/6$. Para cada
signo hay tres pesos de gauge mínimos, dos osciladores y tres
puntos fijos, de modo que cada peso aparece seis veces.
La fase primitiva de cualquier momento mínimo es la del
mínimo de referencia porque la diferencia viene de un
momento de norma par de la red. Cada oscilador suma
$1/6$ a la fase $5/6$ y los tres puntos fijos son invariantes
bajo el centralizador cíclico.
La anomalía cúbica de $SU(3)$ cancela al sumar $12+9=21$
tripletes y $12+9=21$ antitripletes. El test también da
cero para $\operatorname{Tr}T$, $\operatorname{Tr}T^3$
y los tres coeficientes mixtos. El término FI de un lazo
proporcional a $\operatorname{Tr}T$ se anula en este punto.
[Anomalía y FI heterótica, arXiv:hep-th/9612066](https://arxiv.org/abs/hep-th/9612066).

## Un Yukawa con el modo de 1/6

**`formal` para niveles y fase cíclica.** Los momentos de gauge
de las tres patas, en sextos, son $(A,C)$, $(0,-C)$ y $(-A,0)$.
Usamos los planos $(z_-,z_3,z_+)$, con $z_\pm=(z_1\pm z_2)/\sqrt2$.
El giro $g$ tiene ángulos $(1,1,-2)/6$. Las patas llevan
un oscilador en $z_-$, uno en $z_3$ y uno de conjugación
opuesta en $z_-$. Las energías $1/6,1/3,1/2$ completan los
pesos. Las cargas internas derechas son $(1,1,4)$,
$(-1,-1,-1)$ y $(0,0,-3)$ en sextos, y suman cero.
La fase cíclica antes del factor de punto fijo es $0,1/2,2/3$
en vueltas. Son las mismas que en la construcción cíclica.
El invariante de gauge une $3_{3/2}$, $\overline3_0$ y
$1_{-3/2}$. Las tres patas son singletes de los dos $E_6$.
La quiralidad de $E_{6,2}$ y el vértice excitado coexisten
en el espectro y corresponden a multipletes distintos.
[Comprobaciones Lean](../lean/FourDStrings/NonabelianSixA.lean)
· [Fases de las órbitas de puntos fijos](heterotic-six-a.md#canal-con-el-oscilador-de-energía-16).

**`heuristic` para la construcción de vértices.** Ponemos el origen
en los dos primeros tori. La holonomía $Z$ es central y su
pata tiene momento neutro bajo $R$ en el primer $E_8$. El
oscilador vive en $z_3$ y el suelo derecho tiene tres cargas
iguales, por lo que ambos son invariantes bajo $R$. Las patas
$g,S$ comparten el centralizador $\langle g\rangle$. Una
vez proyectadas, solo se acoplan pares de elementos impares
con la misma reflexión, porque $Z$ no cancela un producto
de dos reflexiones distintas. Las tres reflexiones
conjugadas aportan el mismo correlador.

En el tercer toro usamos los mismos centros no triviales de
orden tres y dos que en la construcción cíclica. El mapa
clásico es holomorfo y aporta una theta lineal en un coset
de la red hexagonal. El representante de norma mínima es
único y su coeficiente no es cero. Las fases de las ramas
proyectadas se suman con el mismo signo, así que a área
suficientemente grande el factor es distinto de cero.
[Kobayashi et al., arXiv:1107.2137](https://arxiv.org/abs/1107.2137)
· [Kobayashi et al., arXiv:1308.5669](https://arxiv.org/abs/1308.5669).

**Cubierta del intercambio.** En los dos primeros tori, colocamos
$g,Z,S$ en $0,1,\infty$ de la esfera base y tomamos la cubierta
doble $x=t^2$. Los giros de la cubierta son de orden tres
en $t=0,1,-1$, porque $g^2=Z$. El punto $t=\infty$ es
ordinario, porque $S^2=1$. El modo $1/6$ se vuelve el modo
$1/3$ de un campo girado y el modo conjugado de $S$ se
vuelve una corriente ordinaria evaluada en infinito.
[Lunin–Mathur, arXiv:hep-th/0006196](https://arxiv.org/abs/hep-th/0006196)
· [Burrington, Peet y Zadeh, arXiv:1211.6689](https://arxiv.org/abs/1211.6689).

Sea $p(t)=t(t^2-1)$. Para el correlador cuántico normalizado de
$\partial X(z)$ y $\partial\bar X(w)$, extraer las ramas de
los tres giros deja la forma
$$
p(z)^{-2/3}p(w)^{-1/3}\frac{P(z,w)}{(z-w)^2}.
$$
La caída de dos corrientes en infinito limita los grados
de $P$ a dos en $z$ y uno en $w$. El polo doble y la falta
de polo simple imponen $P(w,w)=p(w)$ y
$\partial_z P(w,w)=(2/3)p'(w)$. La solución única es
$P(z,w)=(z^2-1/3)w-2z/3$. En el límite excitado
$z\to0,w\to\infty$, el coeficiente del numerador
es $-1/3$, antes de las fases de rama y normalización.
El mapa constante en la cubierta tiene acción cero.
El factor de gauge es un correlador de exponenciales
con momento total cero en la Cartan común. Por tanto
se obtiene un Yukawa no nulo a áreas grandes con $B=0$.
El valor normalizado y su evolución en el espacio de módulos
quedan abiertos. [Polinomio verificado en Lean](../lean/FourDStrings/NonabelianSixA.lean).
