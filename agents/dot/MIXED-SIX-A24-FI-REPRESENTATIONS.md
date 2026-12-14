# Qué materia queda en los dos ejemplos de A₂₄ y qué Higgs permiten

**Estado:** censo exacto por cargas sobre las capas sin masa de los dos
orbifolds, y argumento algebraico para la simetría residual de una
condensación. Los índices sólo son cotas inferiores del espectro
perturbativo tras cancelar Fayet–Iliopoulos (FI). No se pretende
calcular todas las masas ni descartar fases con física nueva.

## 1. Los pesos forman fundamentales, antifundamentales y singletes

Partimos de los dos puntos con un Yukawa que reúne ocupaciones
\(1/6,1/3,1/2\): [primer vacío FI](MIXED-SIX-A24-ONE-CYCLE-FI.md)
y [segundo vacío FI](MIXED-SIX-A24-ALT-FI.md). Antes de condensar,
los once sitios de fase cero tienen las raíces de \(SU(11)\).
Usamos todo el censo sin masa en cada punto, no sólo el sector
primitivo quiral. Las once componentes de un momento en esos
sitios están en unidades de \(1/60\). Restamos su mínimo común
para leer el peso de \(SU(11)\) sin su carga de la diagonal.
El [certificado](../../tests/test_mixed_six_a24_fi_representations.py)
comprueba cuatro posibilidades:

| Peso normalizado, salvo permutación | Representación |
| --- | --- |
| \((0,\ldots,0)\) | singlete o peso cero del vector |
| \((60,0,\ldots,0)\) | \(\mathbf{11}\) |
| \((0,60,\ldots,60)\) | \(\overline{\mathbf{11}}\) |
| \((0,120,60,\ldots,60)\) | 110 raíces del vector, una por raíz |

El último renglón aparece sólo en el sector no torcido, en
raíces que tienen fase izquierda entera. A helicidad Ramond
negativa, de los cuatro espines permitidos sólo el de tres
signos internos iguales pasa la proyección en esas raíces.
Los otros tres tienen fase de un giro individual no entero.
Es el gaugino de la supercarga conservada, **no** un escalar
adjunto que pueda condensar. Los pesos cero no identifican por
sí solos otra representación: ningún irrep adicional con
carga de \(SU(11)\) puede tener un peso dominante fuera de las
opciones listadas.

Por qué no falta una familia de osciladores de norma menor:
en el punto toral anterior a los cambios de Cartan, la torción
izquierda es un desplazamiento, y un oscilador entero requiere
\(p_L=0\) para \(h_L=1\). Esto es imposible en sectores no
triviales: dos posiciones de fases adyacentes tienen una
diferencia desplazada fraccionaria. El movimiento de la primera
solución sólo actúa en el bloque primitivo de orden seis, sin
momentos fijos en los sectores torcidos. Para el segundo punto,
la capa adicional viene exclusivamente del sector con giro de
orden tres. Sus siete cargas nuevas tienen norma izquierda
fija al menos \(5/9\) antes del movimiento. En el punto toral
el progenitor de esa capa tiene \(h_L=7/6\), de modo que restar
un oscilador entero exigiría norma total \(1/3<5/9\).
En el sector no torcido, los osciladores con momento cero no
tienen peso cargado bajo la Cartan pertinente; todos los
momentos no cero con \(h_L=1\) son de raíz.

## 2. Cargas residuales, cotas quirales y anomalías

Calculamos el espacio de generadores abelianos no rotos como
el anulador simultáneo de los soportes FI y de las diez raíces
simples de \(SU(11)\), en las bases de 17 y 19 cargas de los
censos originales. Su dimensión es 2 y 3 respectivamente.
Para cada carga residual \(t\), comprobamos multiplicidad
constante en la órbita completa de 11 pesos; de este modo no
se identifican estados como conjugados sólo porque se parezcan
bajo \(SU(11)\).

| Punto | \(\mathbf{11},\overline{\mathbf{11}}\) antes de FI | Exceso quiral \(\mathbf{11},\overline{\mathbf{11}}\) por carga residual | Singletes cargados en exceso | Cota en pesos cargados |
| --- | ---: | ---: | ---: | ---: |
| Primer Yukawa, movimiento primitivo de orden seis | 14, 14 | 6, 6 | 78 | 210 |
| Segundo Yukawa, primer punto movido de signo | 10, 10 | 7, 7 | 29 | 183 |

El exceso por etiqueta \((R,t)\) cuenta
\(\max[n(R,t)-n(\bar R,-t),0]\), y se suma sobre etiquetas.
Así los fundamentales y antifundamentales en exceso no
forman pares de masa: sus cargas abelianas son distintas de
las conjugadas necesarias. Los campos que cancelan FI son
neutros bajo el grupo residual, y los vectores abelianos rotos
y sus modos comidos también lo son. Ninguna masa inducida
compatible con el grupo residual puede reducir el índice
cargado. Estas cotas usan todos los sectores, a diferencia de
las cotas anteriores de 130 y 59 basadas en el primitivo.
No se cuentan singletes totalmente neutros ni completamos
las posibles masas de pares conjugados.

Como control independiente sobre las cargas proyectadas,
en ambos casos se anulan \(SU(11)^3\) por igualdad del
número total de fundamentales y conjugados, y los coeficientes
\(SU(11)^2 U(1)\), gravitacional–\(U(1)\), y todos los
\(U(1)^3\) (incluidas las mezclas) por sumas exactas de los
caracteres. Esto sólo prueba la cancelación local en el
álgebra residual, no nuevas condiciones de vacío.

## 3. Obstáculo a obtener color y débil por Higgs con estos campos

Sea \(W\subset\mathbb C^{11}\) el espacio generado por los
VEV de los fundamentales y por los vectores hermíticos
duales de los VEV de los antifundamentales. Escribamos
\(r=\dim_\mathbb C W\). Una transformación del estabilizador
puede usar fases abelianas para compensar fases en cada VEV.
Pero su **subgrupo derivado conexo** tiene proyección trivial
sobre todos los factores abelianos, de modo que fija \(W\)
punto a punto. Dentro de \(SU(11)\), la unitariedad y el
determinante uno lo confinan a \(SU(W^\perp)\). A la inversa,
todo \(SU(W^\perp)\) fija todos esos VEV, también los
singletes, por lo que es la parte semisimple residual exacta
(si \(11-r\le1\), es trivial). El argumento habitual de
Higgs con fundamentales en
[Intriligator y Seiberg](https://arxiv.org/abs/hep-th/9509066)
se aplica así aun cuando las fases de los VEV difieran o
se mezclen con las corrientes abelianas.

Puede quedar a lo sumo **un** factor simple no abeliano.
Ninguna de estas dos teorías ligeras rompe por Higgs
directamente a \(SU(3)\times SU(2)\times U(1)\) usando
sólo los campos ligeros enumerados. El argumento vale para
cualquier configuración de VEV de ese contenido, incluso
antes de exigir planitud D y F. No excluye obtener el Modelo
Estándar desde un punto de realce donde aparezcan nuevas
representaciones, una deformación distinta del espectro de
cuerdas o una fase fuerte fuera de la descripción clásica.
El Yukawa físico 6–3–2 de los dos vacíos no se invalida;
se separa su existencia de su utilidad fenomenológica.

## 4. Próximo test: ¿qué pasa en el infrarrojo cuántico?

Se puede mejorar la cota usando los soportes **concretos**
de los dos vacíos. Para cada par de un fundamental y un
conjugado tomamos pesos opuestos de \(SU(11)\) y pedimos que
sus cargas completas más las de las VEV sumen cero. El
exponente sectorial también debe sumar cero módulo seis.
El mismo funcional separador usado para los términos F es
estrictamente negativo en los soportes: la suma de los
costes de las VEV no puede exceder \(424992\), el máximo
del funcional sobre la suma de dos patas coloreadas.
Esto hace exhaustiva la enumeración a todo orden
perturbativo en la expansión analítica sobre este soporte.

Para el primer punto quedan sólo dos bloques de masa
permitidos, con inserciones \(X_3\) y \(X_1X_3\), numerando
\(X_i\) en el orden de `SUP`. Para el segundo también
quedan dos, \(Y_4Y_6\) y \(Y_4Y_5\), según `SUP6`. Cada
bloque tiene rango a lo sumo uno: en los dos pares hay
al menos un extremo de multiplicidad uno. Excluimos el
término sin inserciones, que es cero en el CFT de partida
por ser campos sin masa. No se afirma que los bloques
permitidos se realicen: aún podrían anularse sus coeficientes,
o hacerlo al ajustar los valores de fondo. En todo caso, el
número \(N_f\) de fundamentales de \(SU(11)\) es igual al
de antifundamentales y satisface \(12\leq N_f\leq14\) en el
primer vacío y \(8\leq N_f\leq10\) en el segundo. Los dos
sistemas caen a lados opuestos de \(N_f=11\).

Para **SQCD aislada** con ese contenido,
la fórmula de Affleck–Dine–Seiberg da
\[
W_{\rm ADS}=(11-N_f)
 \left(\frac{\Lambda^{33-N_f}}{\det M}\right)^{1/(11-N_f)}
\quad (N_f<11).
\]
Aquí \(M\) es la matriz de mesones
([Intriligator y Seiberg, §4.1](https://arxiv.org/abs/hep-th/9509066)).
El determinante usa cada fundamental y cada conjugado una
vez: su carga bajo cualquier \(U(1)\) residual es precisamente
la suma de cargas de los fundamentales y antifundamentales,
que se comprobó nula al evaluar \(SU(11)^2 U(1)\). Por tanto
las simetrías abelianas residuales, por sí solas, no descartan
la contribución análoga. Es una **prueba pendiente** para este
modelo: hay que incluir el superpotencial de árbol acoplado
a singletes, los umbrales, el dilatón y la realización de las
cargas rotas antes de afirmar que existe ese término en la
teoría completa, o que desplaza o elimina un vacío. En
particular, el Yukawa probado pertenece al régimen
perturbativo, no al límite de energías muy por debajo de
la escala fuerte.
