# El cúbico de materia frente a un límite toroidal en 5D o 6D

**Estado:** argumento exacto dentro del modelo libre derecho y al orden de esfera;
[censo racional reproducible](../../tests/test_mixed_six_bulk_hyper_ward.py)
como control, no como prueba de ángulos arbitrarios. Separa un cúbico de materia
de un canal de gauge y no deduce por sí solo ni la regla de los primos ni 4D
intrínsecas. Complementa [#171](https://github.com/Eianex/4d-strings/issues/171)
sin requerir que las tres monodromías sean diagonales en una misma base.

## 1. Hipótesis y una corriente común

Consideremos vértices sin masa del **volumen** heterótico en \(D=5,6\), en un punto
orbifold toroidal. En el lado RNS derecho libre, las acciones lineales internas
rotan bosones y fermiones por la misma matriz ortogonal y su levantamiento
espinorial usual fija una supercarga común. Permitimos traslaciones y una
acción izquierda distinta; no incluimos una deformación que deje de conservar
la corriente, ni una pata que se mantenga en un defecto 4D.

En 6D, \(\operatorname{Spin}(4)=Sp(1)\times Sp(1)\):
un espinor quiral no nulo es fundamental de uno de los dos factores, que sólo
lo fija con la identidad. El otro factor actúa por multiplicación unitaria
cuaterniónica en las cuatro direcciones reales. En 5D,
\(\operatorname{Spin}(5)=Sp(2)\): en su módulo espinorial \(\mathbb H^2\)
se puede elegir el espinor unitario como \((1,0)\), y su estabilizador es
\(\operatorname{diag}(1,q)\), \(|q|=1\). En la representación vectorial
(las matrices hermíticas cuaterniónicas \(2\times2\) sin traza) queda fija
la parte diagonal; la parte fuera de la diagonal es un cuaternión que rota.
Así, en ambos casos **un solo** \(SU(2)\) contiene todas las acciones
derechas internas, sobre cuatro direcciones reales. Se puede elegir una
estructura compleja que conmuta con ese grupo: dos fermiones complejos
\(\psi_1,\psi_2\) forman su doblete; los otros dos fermiones complejos
transversos son espectadores.

En esa base, \(\bar J=i\bar\partial(H_1+H_2)\) es invariante en
las fronteras de todas las monodromías (es la traza de la corriente
bilineal fermiónica). También lo son \(\psi_1\psi_2\) y su conjugada por
determinante uno. Al diagonalizar una monodromía en particular, su
eigenángulo doble se escribe \((a,-a)\), \(0\leq a<1\). El ángulo depende de
la pata, pero la **suma** \(q_1+q_2\) de las cargas mide la misma \(\bar J\)
en todas. La diferencia no tiene esa propiedad al cambiar diagonalización.
El argumento es sobre la corriente fermiónica en el correlador de materia,
no la identificación de una rotación entera de todos los campos de la
cuerda con una simetría continua del retículo.

## 2. Qué permite la condición de masa

El peso de materia transversal derecho disponible es \(1/2\) en ambos
sectores en la convención bosonizada (en R incluye las cuatro cargas
espinoriales transversas). Para \(0<a<1\), el suelo **bosónico** de los
dos planos activos es \(a(1-a)\). Todo peso de momento y de osciladores
por encima del suelo es no negativo.

| Vértice | Cargas de los dos planos activos si \(0<a<1\) | Carga de \(\bar J\) |
| --- | --- | --- |
| Escalar NS | \((a,1-a)\), \((a-1,-a)\) | \(+1,-1\) |
| Fermión R | \((a-1/2,1/2-a)\) | \(0\) |

* En NS, una carga entera no nula en cualquier espectador cuesta por sí
  sola \(1/2\), incompatible con el suelo bosónico positivo. Con la
  convención de giro firmado \((a,-a,0,0)\), la GSO NS exige suma impar
  de los enteros antes del giro. Los dos desplazamientos activos
  tienen por tanto paridad opuesta. En cada una de las dos clases,
  los enteros más cercanos son únicos: \((0,1)\) y \((-1,0)\).
  Cada mínimo tiene peso \(a(1-a)+[a^2+(1-a)^2]/2=1/2\).
* En R, los dos semienteros espectadores cuestan al menos \(1/4\)
  juntos. Los semienteros activos únicos que minimizan el peso son
  \((-1/2,+1/2)\) antes del giro. El mínimo total vale
  \(a(1-a)+(a-1/2)^2+1/4=1/2\). La quiralidad de GSO sólo
  restringe signos espectadores; no crea otras cargas activas.

**Cuando \(a=0\)** (también en sectores de traslación o sólo de gauge),
la GSO exige en NS una única componente \(\pm1\), y en R sobreviven
signos de módulo \(1/2\) en cada componente, con la quiralidad GSO.
No todo escalar NS es automáticamente un escalar de hipermultiplete.
El grupo de corrientes invariantes rota las dos supercargas
(cargas activas iguales \(\pm1/2\)) como doblete. Los NS activos
(carga \(\pm1\)) son los dos pesos de un doblete de esos generadores,
los NS espectadores (carga 0) son singletes; en R son dobletes las
parejas de signos iguales y singletes las opuestas. Esto se puede leer
aplicando \(\exp[\pm i(H_1+H_2)]\) a los pesos: los dobles se conectan
por un salto de dos unidades, los singletes no tienen polo simple.
Por las polarizaciones de hipermultiplete 5D/6D (escalares doblete
y fermiones singlete; [Lee, Nilles y Zucker, §2.2](https://arxiv.org/abs/hep-th/0309195)
y [McGarrie y Russo](https://arxiv.org/abs/1004.3305)), los valores
relevantes siguen siendo \(\pm1\) para escalar y 0 para hiperino.
Un vector usa un NS espectador; un gaugino usa un R con signos
activos iguales. Si el giro derecho es trivial en todos los sectores,
la misma prueba de cargas vale para los hipermultipletes definidos
respecto del mismo subálgebra de ocho supercargas.

## 3. Esfera, control y comparación con \(A_{24}\)

En la esfera, dos vértices R en imagen \(-1/2\) y un NS en
\(-1\) ya suman imagen \(-2\). No hay inserción de cambio de imagen
que pueda suministrar carga fermiónica (véase §2 de
[Cabo Bizet et al.](https://arxiv.org/abs/1301.2322) para estas convenciones).
El contorno de \(\bar J\) se mueve a través de los cortes de twist
sin cambio: la condición necesaria es carga total cero. Dos
hiperinos y un escalar de hipermultiplete suman \(0+0\pm1\), nunca
cero, incluso en sectores no torcidos y sin suponer grupo abeliano.
Las proyecciones y las fases izquierdas no pueden rescatarlo.
El [control 6D de GPT, #166](https://github.com/Eianex/4d-strings/issues/166)
evita la hipótesis: dos hiperinos de giros opuestos tienen carga
cero y la tercera pata es un vector, también de carga cero. Los
incrementos izquierdos de ese control se miden desde mínimos de
sector; eso **no** equivale a certificar ocupaciones de oscilador.
El control refuta la suficiencia de los tres incrementos para inferir
4D, no la prueba para tres hipermultipletes.

En nuestro [cúbico de los tres cuantos](MIXED-SIX-A24-ONE-CYCLE-YUKAWA.md),
sean \(P,Q\) los fermiones y \(A\) el escalar, todos entrantes.
Sus cargas se obtienen de los vértices proyectados, convirtiendo
la carga R de \(A\) a NS mediante la supercarga conservada.
En unidades de \(1/6\) son \((2,1,0)\), \((1,-1,3)\), \((-3,0,-3)\).
Se cancelan **componente a componente en tres planos**. El giro derecho
del generador, con ángulos \((1,2,-3)/6\), no fija ninguno de esos
planos; no está en la inclusión anterior de \(SU(2)\) con un plano
espectador. Cada sector del testigo tiene suelo bosónico de giro
estrictamente positivo: no admite un NS vector con una polarización
externa de peso \(1/2\). Por eso el canal de 4D no es el vectorial
del control. La neutralidad derecha no prueba no anulación por sí
sola: eso se comprobó en la nota del cúbico con momentos y
proyecciones completas. El [segundo Yukawa](MIXED-SIX-A24-ONE-CYCLE-ALT-YUKAWA.md)
usa la misma suma de cargas derechas.

## 4. Una condición física que sí selecciona los tres órdenes de giro

Dentro de la descripción libre, el generador del testigo no deja
direcciones derechas fijas, pero **cada** subgrupo primo deja un plano
fijo diferente: \(g^2\) fija el plano de ángulo \(-3/6\) y \(g^3\)
el de \(2/6\). Son espacios fijos de la acción lineal, no una
afirmación de que toda deformación de esos planos sea un radio.
Este patrón tampoco puede ocurrir en el \(SU(2)\) anterior:
un giro no identidad de un cuaternión no tiene vector fijo,
así que en 6D todos los giros internos no triviales carecen de
dirección fija; en 5D todos comparten exactamente la misma
recta espectadora. Esto descarta **conservar el patrón lineal**
en un volumen supersimétrico libre de dimensión 5 o 6; el test
de la corriente es distinto y sí vale si uno de los giros
derechos se vuelve trivial.

Con tres planos complejos y determinante uno, imponer el patrón
lineal selecciona el vector de giros conocido de tipo II
([clasificación toroidal](https://arxiv.org/abs/1209.3906)).
En unidades de \(1/6\), ningún residuo es cero; los planos fijos
de \(g^2,g^3\) exigen respectivamente un 3 y un 2 ó 4.
La suma debe ser cero módulo seis, así que el residuo restante
es 1 ó 5. Las dos ternas \((1,2,3)\), \((3,4,5)\) se intercambian
al invertir el generador. El rival \((1,1,4)\), también de orden
seis y con determinante uno, no fija ningún plano bajo \(g^2\).
Es una derivación **condicional de eigenórdenes derechos**, no de
las ocupaciones izquierdas ni de la necesidad física del patrón.

**Qué se puede excluir.** Un límite de la clase descrita que mantenga
el coeficiente de esfera distinto de cero **como Yukawa entre tres
hipermultipletes sin masa del volumen** en 5D/6D. No se excluye que
el coeficiente se apague, que cambien las polarizaciones, que la
interacción sea de un defecto 4D o que aparezca otro régimen fuera
de la descripción toroidal libre. La exigencia independiente de
gravedad de Einstein con polarizaciones radiativas da la cota
inferior \(D\geq4\), pues su número es \(D(D-3)/2\); no convierte
este test restringido en una deducción global. Queda por derivar
del mecanismo 2–3 por qué el cúbico debería ser de materia y
preservarse como tal, en lugar de un canal de gauge o de un
acoplamiento que se anula en un límite de radio grande.
