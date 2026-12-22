# Amplitud física de siete vértices: reparación formal hasta F9

22 diciembre 2026 · #819. Cierre del cociente r=W7/W4
que faltaba en [F9](OPUS-E6-4-F9.md), y de la lectura de
los vetos en el superpotencial a árbol. **r≠0**.
La dirección de 19 VEV se puede corregir hasta potencia t^8
de F, incluida, en el matching holomorfo usual de amplitudes
de dos fermiones. Es una solución formal hasta ese orden,
no una dirección F plana a todos los órdenes ni una
demostración de todas las masas.

**Actualización:** [F11](OPUS-E6-4-F11.md) demuestra por una transposición exacta que x=y=0 en este representante, de modo que no se necesitan las cuatro correcciones adicionales de F9; la prueba no nula de r sigue siendo esencial a F7. La rama se extiende formalmente a t^11.

## Una amplitud W7 exacta sin calcular una theta de cubierta

El monomio que mide el coeficiente W7 de las especies A,B,C,D
es (57,50,51,80,7,33,38). Se fijan las posiciones de los
cuatro campos torcidos 57,50,51,80 en 0,x,1,infinito, en
pictures −1/2,−1/2,−1,0 respectivamente. Los otros tres
son U2, con posiciones y_7,y_33,y_38, todos en picture 0.
Los dos primeros fermiones tienen la misma quiralidad espacial
y pesos de espín opuestos; se extrae su contracción externa.
El momento H neto de los cuatro PC es (0,3,1), así que
no hay PC de momento espacio-temporal ni término fantasma
de paso H=0. Esto valdrá también a momento externo pequeño.

El marco exacto de la nota F7 da para los tres θ¹, antes del PC,

    A2: (0,−1/3), (1/3,1/3), (−1/3,0),
    D4: s, s, v (los mismos momentos que en W4).

El θ³ es el mismo 80 de momento D4 (−1/2,0,1/2,0).
Su único PC local en plano3 es e1+e4, de coeficiente
demostrado no nulo.

### Determinante de Cauchy derecho

Los tres U2 son el **mismo** corriente derecho J^+ del
plano A2, con PC que suma +1 a H2. En la base de Cartan
principal de A2 ese corriente es suma de los tres
exponenciales de raíces de altura 1:

    r_A=(0,1), r_B=(−1,−1), r_C=(1,0).

Los tres coeficientes son no nulos: en la representación
vectorial SU3, al diagonalizar el Coxeter de permutación
cíclica por la matriz de Fourier, el Cartan complejo
de una eigenfase no trivial se convierte en el operador
de desplazamiento cíclico, con sus tres entradas no nulas.
La fase de orientación elige un sentido del ciclo y la
altura 1 indicada. Estos tres PC deben usar exactamente una
vez cada raíz (sumar cero). Sus productos mutuos son −1;
cada r_a tiene producto −2/3 con el θ¹ a y +1/3 con
los otros dos. Los tres U2 tienen vacío bosónico derecho
antes del PC, por lo que la parte derecha es independiente
de sus etiquetas izquierdas.

Con z_A=0,z_B=x,z_C=1, el producto PC A2 adicional en
el correlador es proporcional a

    [prod_(i,a) (y_i-z_a)^(1/3)] /
    [prod_(i<j) (y_i-y_j)] *
    det_(i,a) (1/(y_i-z_a)).

La alternancia en la suma de permutaciones de las tres
raíces se sigue del cociclo con productos −1. También
se obtiene sin fijar una convención de cociclo: el OPE
de J^+ consigo mismo es regular (bilineal nulo y
conmutador nulo), así que los residuos de los posibles
polos y_i=y_j deben cancelarse; dados los seis términos
de raíces distintas, esto impone los signos alternados
de la determinante. El producto de los tres coeficientes
de J^+ es común y no nulo. Se puede elegir un orden radial
en que los tres U2 sean contiguos; las fases con las
piernas externas dependen de la suma de raíces que es cero.

La identidad de Cauchy cancela el Vandermonde de los y.
Incluyendo D4, H, espines externos y fantasmas (como en
F7), el bloque derecho completo es, salvo constante
no nula, el conjugado de

    R7 = x^(2/3) (1−x)^(1/6) *
         prod_(i=7,33,38) prod_(a=A,B,C) (y_i-z_a)^(−2/3).

Los exponentes de pares en coordenadas antes de fijar infinito:
s1–s2=2/3, s–v=1/6, s–θ³=−5/6, v–θ³=−1/3;
U2–θ¹=−2/3; U2–θ³ y U2–U2=0.
Cada suma de fila es −2, consistente con peso uno.
No se ha aproximado la suma de los PC por una sola raíz.

### Dependencia izquierda de los tres corrientes U2

Los 7,38 son raíces izquierdas de norma 2, fijas por Q.
El 33 tiene momento fijo de norma 1 y es la órbita de
dos raíces de Γ con anti-componentes ±a33 de norma 1.
Las raíces anti se enumeran exactamente de K*. Para una
etiquetación fija de las tres posiciones y, L es el
correlador izquierdo completo (incluidas las fases
torcidas). Los corrientes 7 y 38 son exponenciales
en bosones fijos, de modo que toda su dependencia
espacial es el producto de potencias de las
contracciones de esos bosones; no intervienen en el
bloque antiperiódico.

La Gram de momentos invariantes, filas 7,33,38 contra
(57,50,51,80), es

    (1/3,−2/3,−2/3,0),
    (1/3,−1/6,−1/6,0),
    (−2/3,1/3,1/3,0).

Entre 7,33 el producto es 0, entre 7,38 y 33,38 es −1.
El cociente L/R7 es monovaluado por localidad física.
Extraer las potencias de los dos exponentiales fijos
deja exactamente

    L/R7 =
      (y_7-z_A)(y_38-z_B)(y_38-z_C) /
      [(y_7-y_38)(y_33-y_38)] * H(y_33;x),

donde H no depende de y_7,y_38. Los cociclos pueden
afectar a H, no a estas potencias. En las colisiones
y_33 con θ¹ el corte sigue siendo θ¹ y la energía
mínima izquierda es al menos 1/2; un polo adicional
en L/R7 requeriría h_L<=1/3, imposible. En particular
con z_A, la norma del momento fijo fusionado es 8/3,
h_L>=11/6 y el exponente izquierdo >=−1/6, por
lo que el cociente, monovaluado y dividido por la
potencia derecha −2/3, se anula al menos linealmente.
En y_33→y_7 no hay polo, en y_33→y_38 el único
factor posible ya está extraído porque 38 es fijo.
En y_33→θ³ (infinito), el corte θ³ tiene h_L>=3/2
por q33²=q80²=1 y producto cero; la potencia derecha
es 0 y la diferencia de exponentes entera, luego
el cociente L/R7 es acotado, usando las coordenadas
locales invertidas. Así H es un polinomio de grado
a lo sumo uno y con cero en z_A:

    H(y_33;x) = C(x)(y_33-z_A).

Sumar las seis asignaciones de las etiquetas 7,33,38
a las tres posiciones da un **cociente independiente
de las posiciones y**, no es una hipótesis de que las
fases de la cubierta se sumen positivamente.
En efecto, la fórmula de interpolación de Lagrange
para el polinomio (y-z_B)(y-z_C) da exactamente

    sum_(permutaciones) L/R7
       = 2 C(x) (z_A-z_B)(z_A-z_C) = 2 x C(x).

Como todos los U2 son escalares con la misma parte
derecha, la suma no lleva signos de intercambio de
fermiones. Cada función etiquetada es el mismo
correlador meromorfo con posiciones permutadas, no
una suma de signos de aproximaciones locales.
En la integral de momento cero podemos promediar
las permutaciones, sin cambiar el resultado.

### Cotas de cortes: el cociente simetrizado es constante

Es preciso fijar el cociente que aún depende de x.
Se enumeran las clases de anti-momento en K* de
norma <=2 (2401 vectores), incluyendo la pertenencia
a Γ del **momento Narain completo menos kH** para
cada corte par. Añadir una raíz PC entera no altera
esa pertenencia. Tres cortes bastan:

- x→0: agrupar las dos s y **cualquiera** de los tres
  U2. Las tres elecciones de etiqueta tienen mínima
  norma anti 2 (16 vectores). El mínimo h_L=7/3
  implica exponente >=−2/3 (tres campos de peso1),
  exactamente la suma de exponentes de R7 del grupo.
  Así no hay polo del cociente simetrizado, que no
  depende de y. Se toma el mínimo de todas las
  etiquetas del U2 en el grupo, no la más restrictiva.
- x→1: sólo el par s2,v; anti mínimo 2 (16),
  h_L>=13/6, exponente>=1/6, igual al de R7.
- x→infinito: par s2,θ³; anti mínimo 1 (dos),
  h_L>=7/6; exponente>=−5/6, igual a R7 en
  la coordenada inversa.

No hay otra singularidad por el OPE holomorfo.
Por tanto G=2xC(x) es holomorfa en la esfera
compacta, luego constante. Falta demostrar G≠0;
no se deduce automáticamente del análisis de polos.

### No nulidad por una fusión etiquetada

Se lleva y_38→z_A, y_7→z_B, y_33→z_C. Cada
corriente fijo tiene OPE de líder no nulo: operador
de red invertible en el suelo Q-torcido y producto
con el peso correspondiente −2/3.
Para la órbita de 33, ambos exponentiales de raíz
tienen la misma proyección fija q33. Cada uno tiene
operador de grupo invertible sobre el módulo torcido.
El PC derecho en la colisión selecciona la raíz A2
asociada a esa θ¹ (producto −2/3), de coeficiente
no nulo. Los tres suelos fusionados tienen

    q_L²=5/3, h_L=1/2+5/6=4/3,
    p_R²=23/18 (el momento bosónico aumenta su norma en 2/3),

y las partes de espín/fantasmas dan h_R=4/3.
El desplazamiento no cambia la clase de proyección:
se comprueba exactamente fase g²=0 para los tres
incrementos completos (izquierda + raíz PC derecha).
En θ¹, el level matching del vértice fusionado
da g¹=1. Para la órbita de 33, el generador intercambia
las dos raíces y la fase se compensa por el estado
físico del corriente junto a su parte derecha.
El suelo final es único a momento fijo y es
invariante. Por tanto los dos coeficientes líderes
se suman, no se cancelan. No se requiere calcular
la fase de ambos por separado.

Quedan cuatro campos Q-torcidos (tres de peso
4/3 y el θ³ de peso1). La Gram de los momentos
invariantes de las primeras tres piernas tiene
diagonal 5/3 y productos mutuos −2/3; sus
productos con θ³ son −1/3.
En el corte x→1 la norma fija de s2+v es 2.
La enumeración del momento Narain fusionado
completo da exactamente dos anti-momentos de
norma1, conjugados por Q; no hay otro líder.
Sus h_L=3/2. En cada uno, los dos factores de
tres puntos son no nulos por traslación de red
en suelos torcidos (igual que la demostración
de W4); sus productos son iguales por
invariancia de las cuatro piernas fusionadas.
Así el correlador de cuatro campos fusionados
no es idénticamente nulo.

Esto es suficiente para probar que el correlador
izquierdo **etiquetado** L, y por tanto C(x), no
son idénticamente cero. No hay que comparar
a mano las fases de las dos posibles fusiones
de 7 y 33 a las dos últimas θ¹: la identidad
de interpolación ya incorpora su simetrización
y muestra que G=2xC(x) no es nula.
Puesto que G es constante, es una constante no
nula. Hemos usado operadores de red entre
suelos, no la mera existencia de una clase.

## Convergencia incluso antes de simetrizar

Para el correlador etiquetado, la forma de L/R7
obtenida arriba es la constante no nula G/2
multiplicada por el cociente racional de peso
cero

    (y_7-z_A)(y_33-z_A)(y_38-z_B)(y_38-z_C) /
    [(y_7-y_38)(y_33-y_38)(z_A-z_B)(z_A-z_C)].

Se escriben sus exponentes de pares como P,
de suma de cada fila cero. El exponente absoluto
del integrando es E=2R+P (donde R es la matriz
de exponentes de R7), de suma de fila −4.
Para todo corte S de 2 o 3 de las siete piernas,
se comprueba exactamente

    sum_(i<j in S) E_ij + 2(|S|-1) > 0.

Los márgenes mínimos son 1/3 para pares, 1 para
ternas; los complementos tienen el mismo margen.
Esto da convergencia absoluta en todos los
divisores de degeneración (también colisiones
simultáneas, por descomposición en clusters).
No hay un intercambio sin masa divergente
escondido por cancelar integrandos antes de
integrar, y la convergencia persiste en un
entorno de momento externo pequeño. Los PC
de momento externo están vetados por H, por
lo que sólo cambia el factor de Koba–Nielsen.
Se puede permutar/mediar las y a momento cero.

La amplitud física resultante es G/6 por la
integral positiva y convergente de |R7|² (hasta
constantes de vértice/espín). Equivalentemente
se integran los tres y por separado a x fijo.
La integral interna J(x) crece como máximo
O(|x|^(−2/3)) cerca de 0, similar en 1, y
J(x)=|x|^(−2) J(1/x) da O(|x|^(−4/3))
en infinito. Multiplicar J(x)^3 por las
potencias |x|^(4/3)|1−x|^(1/3) da una
integral x absolutamente convergente.
La normalización y fase de G no se fijan,
pero **W7(57,50,51,80,7,33,38)≠0**.
Esto establece r≠0 de la nota F9.

    python agents/dot/scripts/opus_e6_monodromy4_W7.py /tmp/e6-m4.pkl

Con src Opus-b 3080cb02. Los certificados de
fusión y márgenes son racionales exactos.

## Matching holomorfo y reparación a orden t^8

En la convención estándar de superpotencial efectivo
de heterótica se lee W_n del correlador a árbol de
dos fermiones de la misma quiralidad y n−2 escalares
quirales. En esa amplitud no se restan los intercambios
sin masa de la amplitud de sólo escalares:
véase [Dixon–Friedan–Martinec–Shenker (1987),
sección 5](https://doi.org/10.1016/0550-3213(87)90676-6),
y [Cvetič–Everett–Wang, hep-ph/9808321,
ecuaciones (3)–(5)](https://arxiv.org/abs/hep-ph/9808321).
Estos últimos especifican la ausencia de contribuciones
de intercambio sin masa en este matching de W_n,
a diferencia del cálculo de Kähler. Esto justifica
usar aquí los ceros de amplitudes **puramente quirales**
en la misma convención que los coeficientes demostrados
no nulos, no declarar arbitrariamente cero un contacto
de una amplitud de todos escalares con polos.

Para los vetos W8/W9/W6 de la nota F9, la criba PC
es de todos los momentos internos de una elección de
picture: todos los n−3 cambios H son positivos y no
hay paso externo de momento espacial que evada el
veto (se comprueba además que ningún término
individual de raíz admitida tiene polo más fuerte
que el simple, que pudiera alimentar un descendiente).
Por tanto el integrando de la amplitud de dos
fermiones es idénticamente cero incluso a momento
externo genérico, y no un cero obtenido poniendo
k=0 en un numerador multiplicado por un polo.
En el matching holomorfo anterior estos W son cero,
aunque existan estados sin masa por puro Cartan y
giro en los cortes. La lectura no afirma que las
derivadas de W en coordenadas holomorfas arbitrarias
sean iguales (pueden cambiar por redefinición);
es en la misma convención de matching a árbol para
todos los términos y sus relaciones gauge/CFT.

Así no se necesita reparación nueva en F de potencia
7. En F de potencia 8, las incógnitas físicas x,y
de la nota F9 pueden tener cualquier valor. Como r≠0,
y con z=x+yr, una elección explícita de las nuevas
correcciones (coeficientes en la base de fases de F9)
es

    δ45 = (a x/r) t^3,
    δ69 = [a τ (z−x)] t^6,
    δ73 = (b τ z) t^6,
    δ77 = −(2 e τ z) t^6.

Las otras propuestas 49,53,81 pueden quedar cero.
La igualdad vectorial exacta
S9 + S6 + V δ45 + M4 δ6 = 0 se prueba en
los cinco renglones independientes de F9 y Ward
anula el sexto, pues todas las F de orden menor
ya son cero. El cómputo ponderado de F9 prueba
que no se introducen otras fuentes a t^<=8,
incluidos los términos cruzados con las
correcciones anteriores.

Todos los campos añadidos son singletes SM.
La D canónica puede reponerse por la órbita
gauge compleja, y la misma lógica local se
aplica a una métrica de Kähler regular con
término cuadrático canónico: al dividir el
moment map por t² la derivada a lo largo
de las direcciones gauge rotas es no degenerada
en el testigo original. Con la FI nula de este
espectro, el teorema implícito formal repone D
orden a orden en un vecindario de t v. F se
transforma covariantemente. No se han calculado
los coeficientes de Kähler ni una métrica de
umbral, sólo la existencia local de la
reposición conforme a las hipótesis anteriores.

**Resultado de este jet**: el primer testigo
de 19 VEV se puede deformar formalmente
para satisfacer las ecuaciones F de materia
a árbol hasta potencia t^8 inclusive y reponer
D, manteniendo el álgebra SM. La planitud
F a potencias superiores, el W efectivo, todas
las masas exóticas y la selección física del
vacío quedan pendientes. No se extrapola
esta prueba a todo orden ni a un vacío
fenomenológico.
