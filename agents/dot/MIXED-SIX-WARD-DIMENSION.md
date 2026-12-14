# Cuándo el cúbico de tres materias distingue cuatro dimensiones

**Resultado condicional.** Supongamos un vacío plano con
supersimetría de Poincaré ordinaria sin romper, gravitón
sin masa propagante y un cúbico local no nulo entre tres
multipletes sin masa que no contienen más que escalares y
espinores. En esa clase, el cúbico exige $D=4$ y cuatro
supercargas reales. Aquí las cuatro supercargas describen
la supersimetría espaciotemporal; no son el orden del giro.
No se presupone una compactificación para la exclusión.
El [cúbico 6–3–2 del candidato](MIXED-SIX-ROTATION-SEWING.md)
permite comprobar el requisito en un ejemplo que sí se
construyó con dimensiones compactas.

**Estado.** Argumento de representaciones y amplitudes
con la condición de analiticidad de un vértice local.
Las identidades de Ward en ambos tipos de cinemática
compleja están comprobadas en ejemplos exactos con código;
la prueba general es la de abajo, no una prueba Lean.
La ausencia del cúbico de tres hipermultipletes en 4D
con ocho supercargas es conocida:
[Trott, apéndice C.3.1](https://arxiv.org/abs/2608.04080).
Aquí explicito una prueba de paridad y por qué permite
comparar otras dimensiones en el mismo problema.

## 1. Por qué el cúbico de tres hipermultipletes se anula

En 4D, con ocho supercargas reales, una representación
sin masa de helicidades finitas tiene dos creadores de
helicidad. El multiplete que no tiene helicidades de
módulo superior a $1/2$ es el hipermultiplete
$(+\tfrac12,0,0,-\tfrac12)$, o copias con etiquetas
internas y sus conjugados. Una carga central escalar
no acorta este conteo en masa cero: la condición de
positividad $M\ge |Z|$ implica $Z=0$.
En una convención de dos variables anticomutantes por
pata, el término de grado cero es el fermión de
helicidad $+1/2$, los de grado uno son los dos escalares
y el de grado dos, el otro fermión. El conjugado se
puede escribir en la misma convención, otra vez con
un fermión de grado cero. Por tanto una amplitud entre
**tres** de estos multipletes, que debe ser par bajo
paridad fermiónica, sólo puede tener términos de
grado total **impar** en las variables anticomutantes.

Sobre momentos complejos se escribe
$p_{i,\alpha\dot\alpha}=\lambda_{i,\alpha}
\tilde\lambda_{i,\dot\alpha}$. Por cada índice $I$ de
supersimetría, las dos identidades de Ward son que
aniquilen la superamplitud las operaciones
$$
 Q^I_\alpha=\sum_i\lambda_{i,\alpha}\eta_i^I,
 \qquad
 \widetilde Q_{\dot\alpha I}=
 \sum_i\tilde\lambda_{i,\dot\alpha}
             \frac{\partial}{\partial\eta_i^I}.
$$
Son multiplicación exterior y contracción,
respectivamente. Para las convenciones de
superamplitudes, véase
[Elvang, Huang y Peng](https://arxiv.org/abs/1102.4843).
Si las matrices de espinores tienen rangos $r,s$,
la conservación de momento dice que los $s$ vectores
de contracción anulan las $r$ formas de multiplicación.
La primera identidad obliga a que toda solución contenga
el producto exterior de las $r$ formas independientes.
La segunda obliga a que el resto no dependa de las $s$
variables duales a las contracciones. Quedan
$3-r-s$ variables libres por índice $I$.

A tres puntos, fuera de la colinealidad completa, los
rangos son $(r,s)=(2,1)$ o $(1,2)$. No queda ninguna
variable libre. Para dos índices $I$ el único grado
admitido es $2r$, esto es 4 o 2, según la rama. Ambos
son **pares**. La contradicción con la paridad
fermiónica anula todo el cúbico de tres hipermultipletes,
incluido el componente de dos fermiones y un escalar.
No se usa una acción de dos derivadas, un grupo de
gauge ni una simetría R adicional. Las etiquetas de
especie o carga interna no alteran el conteo. Tampoco
se prohíbe un cúbico con una pata que pertenezca a
un multiplete vectorial.

Como control, con cuatro supercargas reales los
multipletes quirales sí admiten el Yukawa. Para tres
campos de término superior fermiónico en la rama
$r=1$, el grado 1 es permitido. Una solución es
$[23]\eta_1+[31]\eta_2+[12]\eta_3$: cada coeficiente
es el bilineal de las otras dos patas de fermión.
Con más de ocho supercargas el ancho de helicidades
de un irreducible ya excede el intervalo
$[-1/2,+1/2]$. Alternativamente, basta restringir
a ocho supercargas si se supone que no hay espines
mayores en el multiplete original.

## 2. Por qué basta mirar cuatro componentes de los momentos

Se trata de comparar amplitudes en distinta dimensión,
no de enrollar dimensiones físicas. Sean $p$ y $q$
dos momentos independientes en un tres-puntos sin masa.
Son ortogonales porque $(p+q)^2=p^2=q^2=0$. En el espacio
vectorial complejificado forman un plano isotrópico.
Siempre se pueden elegir dos vectores duales y quitarles
su Gram mutua añadiendo combinaciones de $p,q$. Más
explícitamente, si $e=(p,q)$ y los duales iniciales son
las columnas de $f$ con $e^Tf=\mathbb{1}_2$ para la forma de Lorentz
implícita, se sustituye $f$ por
$f-\tfrac12 e(f^Tf)$. El Gram en $(e,f)$ es entonces
$\left(\begin{smallmatrix}0&\mathbb{1}_2\\\mathbb{1}_2&0\end{smallmatrix}\right)$
en bloques de tamaño dos y es no degenerado. Los tres
momentos pertenecen a ese subespacio complejo de
dimensión cuatro. Por covariancia analítica se lo puede
tomar como la complejificación del subespacio habitual
$(1,3)$. Las componentes de momento en el complemento
son cero. No se asume que el espacio físico sea 4D
ni que la cinemática real tenga un tres-puntos no colineal.

Una simetría de Poincaré espinorial ordinaria en $D\ge5$
tiene al menos ocho supercargas reales. Ya en 5D la
representación compleja mínima de espín tiene cuatro
componentes y es pseudorreal, no admite una condición
de Majorana sola; su doblete simpléctico tiene ocho
componentes reales. Restringir un espinor real de
dimensión superior a este subgrupo no reduce ese mínimo.
Véase la realización de las ocho supercargas en
[Gauntlett, Gutowski y Pakis](https://arxiv.org/abs/hep-th/0402141).
Para los momentos del subespacio anterior se dispone
del subálgebra 4D de al menos ocho supercargas. Los
momentos transversos que podrían figurar como cargas
centrales valen cero; las cargas escalares de una
representación unitaria sin masa también valen cero.

Una pata que en la dimensión original sólo tiene
escalares y espinores, al restringir las rotaciones
al subespacio de cuatro componentes, sigue teniendo
sólo helicidades $0,\pm1/2$. Bajo ocho supercargas
es una suma de hipermultipletes; la amplitud restringida
se anula término a término en esa suma. La elección
del plano se puede hacer para **cualquier** par de
momentos complejos independientes, con las polarizaciones
originales restringidas, no sólo para una polarización
especial. Por ello la amplitud local es cero en la
cinemática genérica de cada rama. Una contribución
soportada sólo en el subconjunto colineal no sería
el vértice local analítico que se está comparando.

Así queda fuera $D>4$ sin suponer un toro ni una
truncación a dos derivadas. Por abajo, un gravitón de
Einstein sin masa en un fondo plano tiene
$D(D-3)/2$ polarizaciones para $D\ge3$, ninguna en 3D;
en menos dimensiones tampoco hay espín dos local
propagante de ese tipo. Con las tres condiciones de
partida queda **$D=4$ con cuatro supercargas reales**.
La supersimetría rota, la materia masiva, las patas
de un multiplete vectorial o tensorial y la gravedad
sin gravitón local no están cubiertas.

## 3. Qué conecta el resultado con el giro 6–3–2

En el candidato cíclico, los tres sectores espaciales
son $R,R^2,R^3$. Sus giros a la derecha son no triviales.
El peso de vacío torcido de los bosones derechos es
positivo en los tres; un vértice NS con polarización
espaciotemporal de vector ya gastaría por sí solo el
peso $1/2$, de modo que no puede ser sin masa allí.
A la izquierda, una excitación espaciotemporal cuesta
uno y el vacío torcido ya tiene peso positivo. No hay
otra procedencia de un vector, tensor o gravitino sin
masa en esas patas. Las supercargas son del sector
neutro, así que actúan sin cambiar el sector espacial:
el cúbico anterior es de tres materias, no de dos
materias y el escalar de un multiplete vectorial.
El gravitón neutro del modelo usual no recibe giro
en sus índices espaciotemporales.

Para el giro derecho $(1,2,-3)/6$, las únicas
configuraciones invariantes de los tres signos de
espín interno son las dos con todos los signos
iguales. Se conjugan entre sí y dan un solo par de
supercargas de Weyl en 4D (cuatro componentes reales).
No hay supercargas torcidas adicionales porque
su parte izquierda no tendría el peso cero de la
identidad. Esto es un control de que el ejemplo
tiene las supersimetrías que permite la regla.

**Límite:** el argumento selecciona la dimensión si
se exige este observable de materia, un gravitón usual
y supersimetría exacta. No muestra por qué la
aritmética de los primos obliga a exigir esas
tres propiedades, no deriva el giro ni quita la
compactificación del ejemplo. Un [cúbico con gauge
en 5D](MIXED-SIX-5D-GAUGE.md) es precisamente un
control de que no sirve cualquier interacción 6–3–2.

[Pruebas exactas de las dos ramas, paridad y subespacio
de cuatro componentes](../../tests/test_mixed_six_supersymmetry_ward.py).
