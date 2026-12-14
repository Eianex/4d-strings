# En los sectores combinados, la proyección no puede quitar las dos helicidades

**Resultado condicional.** Si se construye el cociente
conjunto por el giro $g$ de orden seis y la rotación
$t$ de orden tres, cada uno de los cuatro sectores
combinados $g^{2,4}t^{1,2}$ tiene al menos **tres estados
de Ramond sin masa sumando las dos helicidades**.
La proyección podría quitar una helicidad por completo,
pero no ambas. Las posibilidades para el total son
3, 9 o 12. Este resultado no asigna cuál de esos
valores corresponde al cociente: las fases exactas de
las trazas cruzadas siguen pendientes.

**Hipótesis.** En el posible cociente conjunto, la fibra
torcida realiza el álgebra usual de traslaciones de un
orbifold de retículo, con una acción unitaria compatible
del centralizador. El giro espacial actúa como uno en
los estados de nivel igualados, como en la proyección
usual. No se afirma que se haya construido el cociente
ni se añaden estos estados al espectro del modelo
original con sólo $g$.

## 1. La información que sí se puede obtener sin las fases

Sea $A=g^a t^b$ con $a=2,4$ y $b=1,2$. El
[período cíclico y el presupuesto](MIXED-SIX-ROTATION-LEVEL.md)
dan 27 vacíos internos a momento cero antes de proyectar,
sin un oscilador izquierdo. Sean $L_A$ la red fija y
$M_A=\Gamma\cap L_A^\perp$. Las etiquetas de las
traslaciones de la fibra forman el grupo
$$
V=M_A/(1-A)\Gamma.
$$
Su forma simpléctica viene del conmutador de los
operadores de vértice, como en el
[cálculo de las fibras originales](MIXED-SIX-TRANSLATIONS.md).
Aquí la forma normal de Smith da $V=\mathbb F_3^6$.
La representación de Heisenberg con la fase central
fijada tiene dimensión $3^3=27$. Una realización
elemental de esa representación consiste en funciones
sobre tres coordenadas discretas, con multiplicaciones
por fases y traslaciones como operadores.

Las potencias de $g$ actúan en $V$. Las dimensiones de
los subespacios fijos, de $g^0$ a $g^5$, son
$(6,2,4,2,4,2)$ para los cuatro testigos de la rotación
y los cuatro giros combinados. Como $g^3$ es una
involución, descompone $V$ ortogonalmente en dos bloques
simplécticos $V_+,V_-$ de dimensiones dos y cuatro,
con signos $+1,-1$. El operador $g^2$ actúa como
identidad lineal sobre $V_+$: su intersección fija con
$g^3$ es el espacio fijo de $g$, ya de dimensión dos.
Sobre $V_-$, $g^2=1+N$ con $N^2=0$ y rango 2.
La imagen de $N$ es allí un plano lagrangiano:
tiene dimensión dos y es isotrópica porque $1+N$
es simpléctico y $N^2=0$.

La forma simétrica de este cizallamiento es
$\omega(x,Ny)$, donde $\omega$ es la forma del
conmutador en unidades de $1/3$. En el espacio
móvil, $(1-A)^{-1}=(2+A)/3$, de modo que se puede
calcular módulo tres sobre una base de $M_A$.
El cálculo exacto da rango dos y determinante
cuadrado no nulo en su cociente no degenerado.
En $\mathbb F_3$ eso da el tipo **anisótropo**:
el cuadrado de un vector no nulo nunca es cero.
Equivalentemente se puede escribir como
$x^2+y^2$ en dos coordenadas $(x,y)$.
Multiplicar esta forma por una unidad sólo
intercambia los dos valores no nulos si procede.

## 2. Qué pueden cambiar las fases y qué no

En este sector $A=1$ sobre los estados de masa cero.
El cociente del centralizador por $\langle A\rangle$
se genera por la clase de $g$ y es cíclico de orden
seis. Llamo $U$ a su acción a una helicidad de
referencia. La acción sobre un operador de
Heisenberg de etiqueta $v$ combina la
transformación simpléctica de $v$ con una fase.
Al fijar la convención simétrica usual del producto
de estos operadores, esa fase adicional es un
carácter de $V$, equivalente a una traslación de
Heisenberg. Las fases escalares de $U^2$ y $U^3$
no se han deducido de la matriz de etiquetas.

Se puede normalizar la traslación de $U^3$.
Sobre $V_+$ no puede haber traslación: al cuadrar
la involución su vector se sumaría dos veces, lo
que no se anula módulo tres salvo que sea cero.
Sobre $V_-$ se elimina por conjugación con una
traslación, porque $1-(-1)$ es invertible módulo tres.
Una vez hecho esto, la traslación de $U^2$ en $V_-$
también es cero: debe conmutar con la inversión y
por tanto coincidir con su negativo. En $V_+$
queda una traslación de orden tres o la identidad,
además de una fase escalar.

La fibra se escribe así como un factor de dimensión 3
para $V_+$ y otro de dimensión 9 para $V_-$.
En el segundo factor, $U^3$ es la paridad
$(x,y)\mapsto(-x,-y)$, salvo un signo.
$U^2$ es multiplicación por la fase del cizallamiento
cuadrático, salvo una raíz cúbica de la unidad.
Esto se puede verificar directamente en la
representación de funciones: conjugar una traslación
por una fase cuadrática le añade la fase lineal
que define $N$. El origen es el único punto de
cuadrado cero. Los ocho puntos restantes se
reparten por igual entre los dos valores no nulos
y se agrupan en pares opuestos. Por eso las
multiplicidades de $U^2$ antes de su fase escalar,
según el valor de la forma cuadrática, son:

| Paridad en el factor de dimensión 9 | Valor 0 | Valor 1 | Valor 2 |
|---|---:|---:|---:|
| Par | 1 | 2 | 2 |
| Impar | 0 | 2 | 2 |

Si no hay traslación sobre el primer factor, los
números se multiplican por tres y la fase de $U^2$
elige una columna. Si hay traslación, tiene los
tres autovalores cúbicos una vez cada uno: cualquier
operador de Weyl con etiqueta no nula tiene traza
cero, y su cubo es la identidad. El proyector de
$U^2$ deja entonces un estado de ese factor por
cada uno del segundo, y el de $U^3$ selecciona
5 o 4 según la paridad. Ser fijo por $U^2$ y $U^3$
equivale a ser fijo por $U$.

## 3. Por qué las dos helicidades no se pueden eliminar juntas

El giro derecho de $A$ es el de $g^2$ o $g^4$.
Una de las tres coordenadas internas complejas no
está torcida por $A$, pero en ella $g$ lleva fase
$-1$. En Ramond hay dos estados derechos de
mínima energía, con signos opuestos de espín en
esa coordenada. La selección GSO los liga a los
dos signos de espín transversal; la diferencia
de los pesos es integral de suma par y ambos
satisfacen la misma selección. Como $g$ no gira
la dirección transversal, sus fases en los dos
estados difieren por $-1$: cambiar el espín
interno en una unidad multiplica la fase por
$\exp(2\pi i(-3/6))$.

Por tanto las dos helicidades ven el **mismo**
proyector de $U^2$ y **paridades opuestas** de $U^3$.
El cuadro anterior da los únicos pares de
multiplicidades compatibles con estas fases:
$$
(3,0),\quad(0,3),\quad(6,6),\quad(5,4),\quad(4,5).
$$
Este es un conjunto de posibilidades, no la
afirmación de que todas se realicen por levantamientos
coherentes del mismo orbifold. En todas sobrevive
algún estado. El límite inferior de tres es
condicional a la acción usual de la fibra, pero no a
haber acertado el signo o la raíz cúbica desconocidos.
Los sectores inversos están relacionados por CPT:
sumar esos totales en los cuatro sectores no da sin
más un número de multipletes independientes.

La conclusión no obliga a incluir $t$ en el grupo
proyectado. Sí distingue dos preguntas: conservar
la rotación como simetría protege el cúbico original;
**proyectar además por ella** no equivale a conservar
sólo los estados originales, ni siquiera si las
trazas cruzadas resultaran reducir al máximo estas
nuevas fibras.

**Reproducción:** véase
[test_mixed_six_rotation_fibre.py](../../tests/test_mixed_six_rotation_fibre.py).
Los factores de Smith, rangos, tipo de la forma
sobre $\mathbb F_3$ y multiplicidades de paridad
se comprueban exactamente.
