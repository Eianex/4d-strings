# El emparejamiento izquierdo–derecho conserva un cúbico 6–3–2

**Estado.** La aritmética del grafo se comprueba exactamente en
cuatro testigos y sus dos giros mixtos. La no anulación es un
argumento de cosido por defectos y corrientes invertibles en el
cociente heterótico cíclico usual, en el punto separado y para
radios grandes y finitos. No es una integración de la amplitud
normalizada ni una verificación independiente de todo el orbifold
espinorial. No se proyecta por una rotación adicional.

## 1. La extensión firmada tiene doce corrientes

Sea $R=C^{-1}=gt^{-b}$. Las tres inserciones están en
$R,R^2,R^3$. En la polarización adaptada a $C$, la red padre
separa $K\oplus Q$, de firmas $(4,4)$ y $(18,2)$.
Dentro de $Q$, escribo $L=Q\cap P_-^\perp$ y $P=-P_-$
para el retículo derecho con métrica positiva. Se usa el
levantamiento reticular de orden seis, no sólo su isometría.
La segunda potencia es la identidad en $V_P$: el giro allí
es $-1$ y el carácter fijo de $R^2$ es trivial. Así
$R$ y $R^3$ inducen la misma automorfía derecha.

El índice de $L\oplus P_-$ en $Q$ es 12. Proyectar los
vectores de $Q$ a las dos coordenadas discriminantes da
un grafo $H$, no una unión de varios grafos. Cada proyección
de $H$ es biyectiva y $q_L(x)-q_P(y)=0\bmod 1$ sobre $H$.
$R$ induce $-1$ en ambos discriminantes de orden 12,
trivial en la parte binaria y no trivial en la ternaria.
Por tanto en las tres patas el estabilizador de la
traslación por $H$ tiene tamaño $(3,1,3)$: son las
intersecciones con $(1-R^a)(D(L)\oplus D(P))$. Las órbitas
tienen $(4,12,4)$ puntos, y en cada una la proyección a
las etiquetas derechas es biyectiva. No es necesario
fijar un origen para las etiquetas torcidas.

## 2. Por qué el grafo no puede matar una pareja concreta

Considero los bloques entre módulos torcidos de las dos
álgebras quirales, conjugando el bloque derecho. Los sectores
derechos se indexan por $C_6$, aunque su álgebra quiral
sólo vea $C_2$; se conservan copias de los módulos para
cada grado. Para la parte quiral se usa la categoría
cruzada de [McRae](https://arxiv.org/abs/1910.13226).
El álgebra $A=\bigoplus_{h\in H} h$ es la extensión de
la teoría padre: sus intertwiners neutros son los
exponenciales de $Q$, con la multiplicación del cociclo
de vértices. Como ese mismo producto admite el levantamiento
$R$ de orden seis, el álgebra es equivariante coherente.
Esto es más fuerte que comprobar que $R$ preserve el
conjunto de cargas. El grafo es lagrangiano en la forma
discriminante izquierda menos derecha, de modo que la
parte neutra local de la extensión es Vec.

El teorema 5.1 de [Galindo, Lentner y Möller](https://arxiv.org/abs/2409.16357)
da el producto sobre $A$ de módulos cruzados locales. Al
ser una extensión graduada fiel de Vec, tiene un simple
invertible $M_a$ en cada grado $a$. No se requiere
que $Q$ se pueda orbifoldar solo: su asociador puede
ser anómalo. En el cosido usual, las condiciones de
localidad respecto de $A$ son la identidad de Ward
para transportar un vértice reticular a través de un
corte con giro $R^a$. La identificación del producto
con el tres-puntos usa esa identidad: el corte de una
simetría efectiva del toro padre es invertible, y al
unir dos cortes su unión con el corte producto es
invertible. Restringida a las dos álgebras quirales,
esa unión da un entrelazador balanceado sobre $A$.
Por unicidad es, salvo un escalar no nulo, el
entrelazador que representa $M_1\otimes_A M_2\simeq M_3$.
Así no se infiere un coeficiente de estados concretos
meramente de que sus números de fusión lo permitan.

Cada $M_a$ se restringe a una sola órbita: sumar las
ramas de una órbita separada daría un submódulo propio.
Los tipos quirales de ambas mitades tienen dimensiones
cuánticas $\sqrt3,1,\sqrt3$, respectivamente. El
producto de sus dimensiones en cada rama es $(3,1,3)$.
La dimensión como objeto antes de la extensión es
$\dim A=12$ para cada $M_a$, por lo que todas las
ramas anteriores tienen multiplicidad uno.

Sea $F:M_1\otimes M_2\to M_3$ la unión antes de pasar
al producto relativo. Es no nula y es un morfismo de
bimódulos: a la izquierda actúa $A$ en la primera
entrada, a la derecha actúa $A$ en la segunda. Ambas
acciones se definen por el trenzado cruzado, el mismo
transportado en la identidad de Ward. Una corriente
$h$ lleva una rama a otra mediante un isomorfismo:
su inversa y el término identidad lo recuperan.
Las dos identidades de bimódulo permiten trasladar
**por separado** la primera o la segunda etiqueta
de una proyección no nula de $F$, trasladando
también la salida. Si una acción transporta
$h$ por $R^a$, sigue recorriendo todo $H$.
Por transitividad hay una proyección no nula para
cada pareja de ramas de entrada.

En la pata media tomo el módulo derecho identidad,
con estado de momento $p_R=0$. En la primera tomo
el módulo de media vuelta invariante por $\tau$.
Es único: $\tau$ cicla los tres desplazamientos
no cero en las cuatro etiquetas binarias, y tiene
un único punto fijo incluso para una acción afín.
La tercera etiqueta derecha está forzada a ser la misma
media vuelta, porque la segunda es la identidad; la
proyección biyectiva del grafo determina entonces
la rama izquierda de salida. La media vuelta invariante
es autodual, ya que el dual conmuta con $\tau$.
Las tres ramas izquierdas coinciden con las seleccionadas
en el [cálculo quiral](MIXED-SIX-ROTATION-AUX-E8.md):
$\tau$ actúa sobre el grafo, y en la rama media el
momento cero fija la etiqueta izquierda también bajo $R$.
Aquí $\tau$ sólo identifica las etiquetas, no se hace
una proyección por ella.

En estas ramas el espacio de intertwiners izquierdo es
unidimensional (la pata media es invertible en la
categoría quiral de $L$); el derecho es el par de
dos puntos con la identidad. El correlador restringido
es un escalar no nulo por el tensor producto de esos
dos bloques. El bloque izquierdo **evaluado en los
estados elegidos** es el ya calculado: vibración
$1/6$ en $A_2(2)_+$ en la primera pata y
vibración $1/2$ en $D_0$ en la tercera.
El factor derecho en los vacíos es la norma no nula.
No hay una suma de doce fases con estos estados
externos: están en ramas concretas.

## 3. El paso al vértice de dos fermiones y un escalar

Se toma el punto fijo del origen en las tres patas del
[bloque $K$](MIXED-SIX-ROTATION-BOUNDARIES.md).
Su bloque bosónico sin osciladores no es nulo a radios
suficientemente grandes y finitos. Las tres patas
sobreviven a $C$ en el cociente cíclico usual:
la primera por emparejamiento de nivel tras añadir
$1/6$; la tercera porque el vacío de fase $\zeta_6$
se combina con el creador de fase $\zeta_6^{-1}$;
la [pata de orden tres](MIXED-SIX-ROTATION-TRIALITY.md)
por su paridad positiva total para el doblete elegido,
con origen compacto de paridad positiva. En esta última
la torsión espacial $C^4$ ya actúa como uno:
$C^4$ y $C^3$ generan $C$. En el cociente abeliano
el promedio de un estado ya invariante no lo cambia.

En las imágenes $(-1/2,-1/2,-1)$, las cargas $H$
**internas** derechas de las patas elegidas son
$$
 (-1/3,-1/6,0),qquad(-1/6,1/6,-1/2),qquad(1/2,0,1/2).
$$
Suman cero y la carga de superfantasma suma $-2$.
Las dos primeras son las ramas de Ramond que en
cono de luz se etiquetan $w_0=+1/2$ en ambos casos;
no se debe cambiar esa etiqueta a una polarización
Ramond interna diferente para conservar la carga
espaciotemporal. El vértice **covariante** usa las
dos componentes de la misma quiralidad de Weyl:
por ejemplo $(+1/2,+1/2)$ y $(-1/2,-1/2)$
en las dos coordenadas bosonizadas externas.
Los pesos internos sin desplazar de los dos Ramond
tienen en ambos casos dos signos menos, así que las
dos elecciones externas muestran la misma paridad
GSO de cinco componentes. Su contracción antisimétrica
es no nula para ondas espinoriales independientes en
la cinemática compleja de tres puntos. Para el cosido
de estos vértices y la bosonización en cinco
componentes, véase [Kobayashi et al.](https://arxiv.org/abs/1107.2137).
No se interpreta la colinealidad de momentos reales
sin masa como un cero del coeficiente local.

**Resultado acotado:** un coeficiente de Yukawa de
árbol de tres estados sin masa, para la orientación
y elección cruzada indicadas, en el modelo cíclico
separado con $p=0$. Quedan por determinar la
magnitud normalizada, el otro canal cruzado y si existe
un criterio físico que seleccione este mecanismo y
$D=4$ sin presuponer la compactificación. Este
ejemplo sólo usa el 2 y el 3: el carácter
primitivo de orden seis produce el modo literal $1/6$.
Si se orbifolda el toro padre sólo por el subgrupo de
orden dos o sólo por el de orden tres, la pata de
orden seis ni siquiera existe como sector espacial.
Esto no clasifica los cúbicos de otros modelos.

[Código del grafo](../../src/strings4d/mixed_six_rotation_sewing.py) ·
[prueba exacta del grafo](../../tests/test_mixed_six_rotation_hexacode.py) ·
[prueba de pesos covariantes](../../tests/test_mixed_six_rotation_sewing.py).
