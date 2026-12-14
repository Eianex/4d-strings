# Orden 6: un vacío perturbativo conserva también el segundo Yukawa

**12 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** espectro y certificado D/F exactos, con el
transporte del Yukawa por continuidad a acoplamiento débil.
El punto alternativo más cercano tiene una rama de vacío que
cancela el término de Fayet–Iliopoulos (FI) y mantiene un
Yukawa sin masa que se sigue desde los tres cuantos
\(1/6,1/3,1/2\). Quedan al menos 59 pesos quirales primitivos
bajo las cargas no rotas. No se afirma que la ocupación exacta
sea una etiqueta tras dar valores de vacío, ni se incluyen
efectos no perturbativos.

En el [segundo punto del Yukawa](MIXED-SIX-A24-ONE-CYCLE-ALT-YUKAWA.md),
donde la línea de signo es la de \((1/3,1/3,0)\), el
[soporte FI del primer punto](MIXED-SIX-A24-ONE-CYCLE-FI.md)
no servía tal cual. El punto alternativo tiene **dos
corrientes abelianas izquierdas adicionales** cuando
no se activa el bloque de orden seis, y el antiguo
soporte no cancelaba sus componentes del término D.
En vez de variar otra vez la métrica, encontramos seis
campos que cancelan todas las componentes y para los que
las cargas excluyen toda masa inducida de las patas.

## 1. Espectro que hay que usar en el segundo punto

Los sectores \(g^{-1},g^{-3}\) no fijan \(\Phi_2\), así
que sus masas no cambian al mover sólo la línea de signo.
Para \(g^{-2}\), el momento de signo debe estar en
\[
                 (x,u,v)=t(1/3,1/3,0).
\]
El peso izquierdo deja \(14/9\) de norma fija si no
se impone un grado de oscilador. Se enumeran todas las
cargas de \(\Phi_1\) con ese presupuesto, y luego las
fibras del coset de momentos torcidos
([método exacto](MIXED-SIX-A24-ONE-CYCLE-DISCS.md)).
El proyector de signo del coset tiene \(x\in\frac16\mathbb Z\);
por tanto basta \(0<t\le2\) en semienteros, tomando \(-t\)
en el mismo par. Para cada candidato se exige que
\(7/9-(\|P_1p\|^2+t^2/3)/2\) sea un grado no negativo
múltiplo de \(1/3\).
Sólo aparece \(t=1\), en siete cargas: seis de grado cero
y una de grado \(1/3\), la del Yukawa.

La proyección no se supone a partir de ese recuento.
Se calcula en el punto mejorado de partida: para
\(t=1\) se busca la capa toral con
\((h_L,h_R)=(7/6,2/3)\), usando los cosets completos y
la proyección de espín y del levantamiento.
Como la norma de las cargas conservadas de esa lista es
al menos \(5/9\), no puede contribuir un oscilador entero
izquierdo de grado uno en la descripción toral (el
presupuesto tras ese grado sería \(1/3\) de norma).
A la derecha, el exceso \(1/6\) sólo puede ser un momento
fijo, no un oscilador derecho. La traza del proyector de
Hadamard sobre grado y norma de signo separa estas
capas. El cubo de la parte izquierda del levantamiento
intercambia las dos orientaciones de signo, conservando
las cargas que se usan aquí, de modo que cada orientación
recibe la mitad de la traza de momentos no nulos.
Resultan ocho estados nuevos por helicidad: seis suelos
y dos de grado \(1/3\). En total, con los que no cargan
momento de signo, \(g^{-2}\) queda en \((27,49)\) por
helicidades, frente a \((34,56)\) del punto inicial.

## 2. Diecinueve cargas y la traza anómala

La enumeración del subretículo de momento puramente
izquierdo en el segundo punto da 162 raíces fijas por
\(g\) y doce adicionales: las diferencias de dos sitios
del ciclo de igual paridad. Su álgebra es \(A_2\oplus A_2\)
antes de proyectar. Visto en la base toral inicial, cada
par de índices \(i,j\bmod3\) distintos tiene dos
combinaciones de raíz, representadas por
\(E_{ij}+E_{i+3,j+3}\) y \(E_{i,j+3}+E_{i+3,j}\).
Aquí importan sus cargas y fases: los sumandos de cada
combinación tienen la misma diferencia de fases del giro,
y las dos combinaciones difieren por un signo.
Al proyectarlas no queda raíz de ese bloque como corriente
de calibre, pero sus dos corrientes diagonales simétricas
sí sobreviven. Las únicas raíces invariantes no abelianas
son las 110 de \(SU(11)\). En total el álgebra de calibre
local es \(SU(11)\times U(1)^9\), de rango 19
(no se identifica su forma global).

En unidades de \(1/60\), la carga \(q\) de rango
17 usada antes medía la suma en el ciclo, los trece
momentos ordinarios externos y las diferencias de las tres
parejas externas. La ampliamos a
\[
  \widetilde q(p)=(q(p),\,p_0+p_3,\,p_1+p_4),
\]
con la tercera suma opuesta determinada por las otras.
Las dos sumas corresponden a corrientes que conmutan
con la deformación de signo; en el Hadamard se rotan
dentro de cada una de esas parejas, sin alterar sus sumas.
Estas cargas conservadas importan para encontrar un
soporte FI en el punto exacto del nuevo correlador,
sin activar la deformación de orden seis.

Contando \(142\) estados cargados por helicidad
en el sector no torcido, más los sectores torcidos,
el índice por cada \(\widetilde q\),
\(n(\widetilde q)-n(-\widetilde q)\), coincide exactamente
con el índice toral original restringido a esas
diecinueve cargas. En particular coinciden la traza
lineal y el tensor impar de anomalía original,
incluidas las dos cargas nuevas. La traza es
\(\widetilde q(T)\), con \(T\) definido en el
[cálculo FI original](MIXED-SIX-A24-ONE-CYCLE-FI.md);
las dos entradas nuevas de la traza valen
\((-1152,-192)\). Los campos neutros, incluidas las
corrientes y deformaciones diagonales neutras,
no intervienen en esa comprobación.

## 3. Un soporte de seis campos sin fuentes ni masas para las patas

Los seis campos son singletes de \(SU(11)\) y todos
están en \(g^{-1}\). La tabla da los cargos de
\(\widetilde q\): \(c\) es la suma del primer ciclo,
\(m\) es la entrada común a los once sitios ordinarios
intermedios, \(f\) son los dos últimos, \(d\) son las
tres diferencias de las parejas externas y \(a\) las
dos sumas opuestas nuevas. \(s_i\) es la norma cuadrada
del valor de vacío en la misma normalización FI del
primer cálculo.

| \(c\) | \(m\) | \(f\) | \(d\) | \(a\) | \(s_i\) |
|---:|---:|---|---|---|---:|
| \(-30\) | \(0\) | \((-10,40)\) | \((40,40,-40)\) | \((30,-50)\) | \(1/3\) |
| \(30\) | \(0\) | \((-10,40)\) | \((-20,40,-40)\) | \((-30,10)\) | \(1/2\) |
| \(30\) | \(0\) | \((-10,40)\) | \((-20,-20,20)\) | \((30,-50)\) | \(1/12\) |
| \(90\) | \(0\) | \((-10,-20)\) | \((-20,40,-40)\) | \((30,70)\) | \(7/12\) |
| \(18\) | \(-12\) | \((-22,28)\) | \((-20,-20,20)\) | \((6,-14)\) | \(5/12\) |
| \(18\) | \(-12\) | \((38,28)\) | \((40,-20,20)\) | \((6,-14)\) | \(13/12\) |

Las seis filas son independientes, tienen un sabor
cada una en \(g^{-1}\), y ninguna admite una transición
por las raíces de \(SU(11)\). Sus normas positivas
satisfacen \(\sum_i s_i\widetilde q_i=-\widetilde q(T)/48\),
exactamente, incluidas las dos últimas entradas \((24,4)\).
Con escala FI pequeña se puede ajustar el mapa de momentos
D completo analíticamente: su diferencial en las seis
direcciones rotas es no singular por la independencia
de las cargas y la positividad de las normas. Las
direcciones no rotas tienen suma cero y las VEV son
singletes de \(SU(11)\). Quedan \(SU(11)\times U(1)^3\).

Para comprobar F y las masas no basta mirar un orden
bajo. Usamos el funcional separador de la
[primera solución](MIXED-SIX-A24-ONE-CYCLE-FI.md#2-cinco-valores-de-vacío-sin-ninguna-fuente-f)
sobre las primeras 17 cargas; los valores en
estos campos son los negativos de
\((171600,177360,105360,26160,162672,247632)\).
Cada inserción adicional consume una cantidad
positiva acotada por abajo. Para una fuente F sólo
hay que compensar una carga externa, y para una masa
de una pata, la carga de esa pata y una compañera.
El funcional vale como máximo \(316032\) sobre el
espectro; usar también su valor en las patas
deja **80 vectores de exponentes** a revisar, contando
el vector nulo. Se usa \(\sum k_i=0\bmod6\) en
cada monomio, además de todas las cargas
\(\widetilde q\). Se incluye por exceso un estado
neutro en cada sector para que ninguna omisión de
campos neutros falsee la exclusión. Ni una fuente F
ni un término de masa de las patas pasa estas
condiciones.

Para las patas verificamos un conjunto que contiene
todos sus componentes relevantes, no sólo una terna
de cargas de la capa inicial. \(P\) tiene una sola
carga extendida, \(Q\) dos, y los tres componentes
torales a momento derecho fijo que generaban \(A\)
tienen dos. Las sumas nuevas, por sectores, son
\((30,-50)\), \((-60,20)\) o \((60,-40)\), y
\((-30,-30)\) o \((30,30)\), respectivamente.
El proyector de línea de signo y el de número
de osciladores de signo no generan más cargas:
las corrientes nuevas conmutan con el bloque de
signo cuyo transporte se hizo. El cálculo incluye
todos esos casos y comprueba que las cargas de
las patas no están en el espacio de las seis cargas
rotas; no se confunden con los grados de Goldstone.

El coeficiente distinto de cero de partida sigue
distinto de cero en un entorno perturbativo de
la rama: las patas se pueden seguir en el núcleo
de masas y la matriz cinética y los coeficientes
son continuos para VEV pequeñas. No se supone
que las ocupaciones de los osciladores sigan
diagonalizando la teoría una vez que condensan
campos torcidos. En las cargas que quedan, las
185 contribuciones del sector primitivo se
agrupan en 137 pesos distintos; al restar en
cada peso las posibles compañeras de helicidad
opuesta de **todos** los sectores, sobreviven
al menos **59** contribuciones quirales cargadas.
Es una cota conservadora, no un espectro completo
tras Higgs ni una cuenta de familias del Modelo Estándar.

Este segundo vacío tras FI es un resultado sobre la
consistencia perturbativa de la materia y su
interacción. No deduce un espacio-tiempo intrínsecamente
cuatridimensional ni prueba estabilidad no perturbativa.

**Reproducción:** PYTHONPATH=tests python -m unittest
test_mixed_six_a24_alt_fi.
