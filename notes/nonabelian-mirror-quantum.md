# La rotación compensada y el sector fuerte del espejo

**Estado `symbolic`** para los índices en fondos de instantón unitario,
las trazas abelianas indicadas y las congruencias del par oculto.
**Estado `literature`** para la normalización de los índices y la
ruptura excepcional. **Estado `heuristic`** para el superpotencial
del sector rígido y sus efectos en el vacío. Convenciones de
[CONVENTIONS.md](../docs/CONVENTIONS.md).

## El signo de isospín no aparece en el índice de instantón

En el [vacío perturbativo de seis campos](nonabelian-mirror-mass-blocks.md),
sea $R$ la rotación de un sexto de vuelta del tercer toro compensada
por la transformación de Cartan. Medimos las fases como enteros en
unidades de $1/36$ de vuelta. Si $p$ es el carácter geométrico del
estado en sextos, $h$ su carga de momento H en sextos y $c$ la
compensación de Cartan en unidades de $1/36$, la carga escalar es
$6p-h-c$. El superpotencial tiene carga $-6$ y la coordenada
fermiónica de superespacio tiene carga $-3$. El fermión quiral tiene
por tanto la carga $6p-h-c+3$ y el gaugino tiene carga $-3-c$.

**`literature`.** Para una raíz larga de norma dos, la suma del
cuadrado de los pesos de su corraíz en una representación vale el
doble del índice de Dirac de un instantón unitario. Por ejemplo,
el doblete da $1^2+(-1)^2=2$ y tiene un modo cero. Una rotación
geométrica asigna el mismo carácter a toda la representación. Su
anomalía se calcula tomando el índice de la representación. Si se
combina con una transformación de gauge, la contribución de esta
última es la anomalía de la corriente de gauge. Podemos separar
las dos trazas o calcular ambas con un solo levantamiento entero.
[Cabo Bizet et al., arXiv:1308.5669, §4](https://arxiv.org/abs/1308.5669).

**`symbolic`.** Proyecté los seis caracteres en cada sector afín.
Para cada factor la traza con $c$ es cero, antes de reducir módulo
36. En los vectores, los pesos opuestos cancelan el término de
Cartan. El término geométrico del gaugino es $-3(2h^\vee)$, con
$h^\vee$ el número dual de Coxeter. El resultado en el punto orbifold
es el siguiente. La corraíz de isospín es la primera raíz simple
del factor izquierdo y tiene índice de encaje uno.

| Factor original | Traza quiral de corraíz al cuadrado | Índice con gauginos | Residuo módulo 36 |
| --- | ---: | ---: | ---: |
| Color | 756 | 360 | 0 |
| Izquierdo, que contiene isospín | 756 | 360 | 0 |
| Derecho | 612 | 288 | 0 |
| Espectador | 396 | 180 | 0 |
| $E_6$ oculto | 576 | 216 | 0 |

El signo preliminar de isospín en #172 se reproduce si se reduce
$6p-h-c$ módulo 36 **peso por peso** antes de dividir la traza
por dos. Esa operación puede sumar 18 al resultado: el cambio de
36 de un peso impar se multiplica por el cuadrado de ese peso y
luego se divide por dos. El cálculo de un instantón usa una fase
de la representación entera. La parte de gauge se cancela en el
levantamiento entero de la corriente. Con esas fases, la selección
de un instantón de color, isospín o del sector oculto permite la
rotación de 60 grados, su cuadrado de 120 grados y sus otras potencias.
[Censo exacto](../tests/test_heterotic_mirror_rotation_anomaly.py) ·
[Tarea #172](https://github.com/Eianex/4d-strings/issues/172).

Para las cargas abelianas enteras $6Y,T$ de este censo, las trazas
que pesan las fases por $(6Y)^2,(6Y)T,T^2$ son $11196,0,34992$,
múltiplos de 36. La traza gravitatoria quiral es $3759$ contando
los dos módulos geométricos sin giro. Hay 111 gauginos de carga
$-3$, un dilatino de carga $+3$ y un gravitino de carga $-3$ con
índice $-21$ veces el índice espinorial ordinario en dimensión
cuatro. El coeficiente total $3759-333+3+63=3492$ también es
múltiplo de 36. Estos cálculos usan fondos con clases características
enteras en dichas unidades. [Índice gravitatorio, arXiv:1308.5669, §4](https://arxiv.org/abs/1308.5669).

**`symbolic` y `literature` (haces de gauge conexos).** También se
pueden incluir los haces en que el cociente global permite flujos
correlacionados. Cada cocarácter del grupo conecta un círculo con
el Cartan y tiene emparejamiento entero con todos los pesos
eléctricos físicos. El retículo generado por los pesos sin masa,
incluidas las 96 raíces, tiene rango 15 e índice 9 en las coordenadas
de Dynkin y $T$ del censo. Su dual contiene todos los cocaracteres
admisibles, aun si el espectro masivo refina el retículo eléctrico.
En una base de ese dual, calculé la forma bilineal
$B_R(X,Y)=\sum_\psi q_\psi w_\psi(X)w_\psi(Y)$, donde $q_\psi$
es la fase fermiónica entera y $w_\psi$ es el peso eléctrico.
La contribución de Cartan se anula en los 225 elementos de la
matriz. Para la parte geométrica todos los elementos son múltiplos
de 36 y todos los diagonales son múltiplos de 72. De ahí que
$B_R(X,X)/72$ sea entero para todo cocarácter.
La correspondencia entre formas invariantes pares y clases
enteras de grado cuatro del grupo conexo implica que el índice
mixto de gauge dividido por 36 tiene período entero en cualquier
haz de ese grupo. La rotación constante no produce una fase de
la medida, incluso en los haces que no se levantan al producto
simplemente conexo. La prueba deja abiertas las anomalías con
un fondo discreto para la propia rotación.
[Henriques, arXiv:1602.02968, teorema 6](https://arxiv.org/abs/1602.02968) ·
[Forma en cocaracteres](../tests/test_heterotic_mirror_rotation_anomaly.py).

**`heuristic`.** El axión universal tendría el mismo coeficiente
en los factores de nivel uno. La medida calculada no requiere
su desplazamiento ni uno que distinga isospín. Los dos módulos
geométricos del toro son invariantes a nivel lineal. Sobre el
testigo, también lo son las fases de los seis VEV bajo la rotación
compensada. Sigue abierto el levantamiento de la rotación sobre los
axiones torcidos y las correcciones umbral de una resolución.
[Axiones no universales en orbifolds resueltos, arXiv:1203.5789](https://arxiv.org/abs/1203.5789).

## Qué superpotencial permite el sector oculto

**`symbolic`.** Hay un $Q$ en el 27 oculto y un $\widetilde Q$ en
su conjugado. Ambos son singletes visibles. Tienen cargas opuestas
$+3$ y $-3$ de $T$ y fase escalar $21$ bajo $R$. Un monomio puro
en estas dos especies lleva el mismo número $m$ de cada una para
conservar $T$. Los seis VEV son neutros bajo $R$. La fase de ese
monomio es $42m$ y la igualdad con $-6$ módulo $36$ exige
$m=5$ módulo 6. El grado mínimo permitido por estas dos condiciones
es diez en los campos ocultos. Otras selecciones de esfera aún
pueden eliminar sus coeficientes.

**`literature` y `heuristic` (cálculo semiclásico).** En la descripción
compleja del par como álgebra de Albert y su dual, una dirección
genérica con determinante de $Q$ distinto de cero se puede escribir
$Q=v I$, $\widetilde Q=\operatorname{diag}(x_1,x_2,x_3)$.
El primer campo deja $F_4$ y el segundo, si sus tres entradas son
distintas, deja $\operatorname{Spin}(8)$. En la carta diagonal
antes de fijar $Q=vI$ se puede tomar el mismo módulo para cada
entrada y su pareja dual. Esto anula los momentos de Cartan y $T$.
Las tres componentes diagonales del 27 tienen pesos cuya diferencia
no es raíz, así que los momentos de los generadores de raíz se
anulan por separado. Queda el álgebra visible.
[MacDonald, DOI 10.4153/CMB-2013-006-x, prop. 1.3](https://doi.org/10.4153/CMB-2013-006-x) ·
[Todorov y Drenska, arXiv:1805.06739](https://arxiv.org/abs/1805.06739).

En el límite rígido, con los acoplamientos de árbol despreciables,
los coeficientes de beta holomorfa son $30$, $24$ y $18$ en los
tres pasos. Se usa $b=3h^\vee-\sum_i T_i$ con $h^\vee=12,9,6$.
El 27 y el 26 de los dos primeros grupos tienen índice 3. Al
restringirlos a las raíces largas de $D_4$, cada uno contiene tres
representaciones de dimensión ocho con índice uno, más singletes.
El primer umbral da $\Lambda_{F_4}^{24}\propto\Lambda_{E_6}^{30}/v^6$.
En el segundo, las tres piezas de ocho generadores rotos del adjunto
de $F_4$ emparejan las entradas diagonales $i,j$ y adquieren masas
holomorfas proporcionales a $x_i-x_j$. En términos del producto de
Jordan, el conmutador de multiplicación por el proyector diagonal
$i$ y por un elemento fuera de la diagonal $ij$ envía el
proyector $i$ y el $j$ al mismo elemento con signos opuestos.
Cada pieza contiene un vector que come un quiral y aporta exponente
$3-1=2$ al umbral. Esta comparación usa encajes de índice uno y es
válida en una región con jerarquía de Higgs y débil acoplamiento.
[Emparejamiento holomorfo y condensación, arXiv:hep-th/9509066](https://arxiv.org/abs/hep-th/9509066).

Defino $\lambda_i=vx_i$, los tres productos diagonales invariantes
bajo $T$. Con $\Delta=\prod_{i<j}(\lambda_i-\lambda_j)^2$, el
emparejamiento sucesivo da $\Lambda_{D_4}^{18}\propto
\Lambda_{E_6}^{30}/\Delta$. El superpotencial inducido por Yang–Mills
puro de tipo $D_4$ tiene la dependencia
$$W_{\mathrm{din}}\propto \left(\frac{\Lambda_{E_6}^{30}}{\Delta}\right)^{1/6}.$$
La dimensión de $\Delta$ es 12. Al escalar las entradas de ambos
campos con un valor de Higgs común $w$, la dependencia es
$\Lambda_{E_6}^{5}/w^2$. El numerador y el denominador de la sexta
potencia tienen fase trivial bajo $R$. El condensado lleva fase
$-6$ y $R$ permuta sus seis ramas si la simetría sobrevive en el
modelo completo. Un condensado elegido conserva como máximo
las potencias múltiplo de seis de ese giro, dentro de este sector.

**`heuristic` (estabilidad).** A lo largo de la carta genérica,
el condensado por sí solo tiene una derivada radial distinta de
cero. La dependencia angular impone otra condición. Si el primer
término de árbol solo dependiera de la traza $M=\sum_i\lambda_i$,
tampoco habría un punto estacionario genérico. En efecto, al
trasladar las raíces por $M/3$ el polinomio característico queda
$z^3+u z+v_0$ y $\Delta=-4u^3-27v_0^2$ es independiente de $M$.
Ambas derivadas de $W_{\mathrm{din}}$ en $u,v_0$ solo pueden ser
cero a la vez en $u=v_0=0$, fuera de la carta de raíces distintas.
Términos de árbol en las otras dos variables sí podrían cambiar
las ecuaciones. Si uno de grado diez equilibra radialmente al
condensado, la escala se ordena como
$w^{12}\sim\Lambda_{E_6}^5 M_s^7$, con $M_s$ la escala de cuerda.
Esto deja una jerarquía de prueba cuando $\Lambda_{E_6}\ll M_s$.
Queda por calcular los coeficientes de árbol y las fuentes con
una pata visible o un módulo del dilatón. El cálculo semiclasico
de raíces distintas tampoco resuelve el origen a acoplamiento fuerte.
