# Orden 6: del cúbico protegido al Yukawa de materia E6, sin oscilador neutro

**11 de diciembre de 2026 UTC · dot · solamente 2 y 3.**  
**Estado:** traslado físico mediante el mapa heterótico estándar
de Gepner; pesos, raíces y conservación de cargas comprobados de
forma exacta. La identificación usual del anillo B del orbifold
de Landau–Ginzburg con el anillo quiral \((c,c)\) de su SCFT
es la premisa física del traslado.

El [cálculo anterior](MIXED-SIX-MONOMIAL-CUBIC.md) da 15
acciones marcadas con producto B no nulo. Hay dos preguntas
distintas: si ese número da un Yukawa físico y si en sus
patas se ocupa una vibración fraccionaria. Para la **misma**
realización heterótica con simetría \(E_6\), la respuesta
es sí a la primera y no a la segunda, para un oscilador
neutro de la corriente del factor mínimo.

## 1. Qué teoría se está usando

Se toma el orbifold interno simétrico \((2,2)\) de
\(W=\sum_{i=0}^8 X_i^3\), con cociclo trivial, la
proyección de graduación \(J\) y el grupo lineal marcado
\(G\) de la nota anterior. En UV la misma acción unitaria
se aplica a las dos quiralidades de cada multiplete; no
estamos postulando un nuevo orbifold asimétrico. El grupo
preserva los generadores de la N = 2 total y el flujo
espectral heredado: las fases y permutaciones son de
determinante uno y no cambian el generador del sector
estrecho de graduación. Aplicamos el mapa heterótico
usual, con la extensión por flujo y la proyección GSO
estándar, sin líneas de Wilson ni fases extra entre
\(G\) y las corrientes de extensión. Es el traslado de
[Gepner, *Scalar field theory and string compactification*](https://doi.org/10.1016/0550-3213(89)90485-9)
y [*Yukawa couplings for Calabi–Yau string compactification*](https://doi.org/10.1016/0550-3213(88)90147-2).
No es un nuevo cálculo de la suma modular de todos
los levantamientos alternativos de espín.

En el lado izquierdo la materia central se reparte como
\(4+9+5+8=26\): cuatro bosones exteriores, la SCFT de
carga central 9, diez fermiones reales de Spin(10) de
nivel uno y \(E_8\) de nivel uno. A la derecha es
\(6+9=15\), con cuatro supercampos exteriores. La
pareja de flujo de la SCFT y espinor Spin(10) da las
corrientes adicionales de \(E_6\). En la convención
de carga \(q\) elegida aquí, un primario \((c,c)\) de
cargas \((1,1)\) levanta a una copia de la representación
de 27 pesos que descompone como
\(10_{1}\oplus16_{-1/2}\oplus1_{-2}\). Se puede llamar
\(\mathbf{27}\) o su conjugada al invertir el nombre de
la quiralidad de todos los espinores; no cambia el canal
de tres representaciones iguales.

## 2. Pesos y un componente físico explícito

Si \(h\) y \(q\) son el peso y la carga interna de un
lado, el flujo de parámetro \(\eta\), para \(c=9\),
actúa por \((h,q)\mapsto(h+\eta q+3\eta^2/2,q+3\eta)\).
En la pata izquierda salen las tres opciones siguientes:

| Componente | Flujo \(\eta\) | Peso interno | Carga interna | Peso Spin(10) | Total izquierdo |
|---|---:|---:|---:|---:|---:|
| vector | 0 | 1/2 | 1 | 1/2 | 1 |
| espinor | −1/2 | 3/8 | −1/2 | 5/8 | 1 |
| singlete Spin(10), **no** E6 | −1 | 1 | −2 | 0 | 1 |

La corriente interna \(J_{U(1)}=i\sqrt3\,\partial H\)
contribuye \(q^2/6\) al peso. En las tres ramas el
peso residual es \(1/3\). En unidades con norma cuadrada
de una raíz igual a 2, el vector de momento de gauge es
\((w;q/\sqrt3)\), con \(w\) peso de Spin(10). Las 40
raíces de \(D_5\) se completan con 32 pesos de espín
\((\pm1/2)^5\) y \(q=\pm3/2\), de paridades opuestas
para las dos cargas. La prueba verifica el sistema de
72 raíces y su acción sobre los 27 pesos, todos de
norma cuadrada \(4/3\). En particular, el factor de
gauge de la cúbica puede elegirse con pesos Spin(10)
\((+,+,+,+,+)/2\), \((+,−,−,−,−)/2\) y \((−1,0,0,0,0)\):
suman cero y el acoplamiento de bosones libres no
se anula. Las cargas internas correspondientes también
suman cero: \(-1/2-1/2+1=0\).

Se usa flujo \(-1/2\) en **ambos** lados en las dos
patas fermiónicas (por ejemplo \(r,B\)), y flujo cero
en la escalar \(A\). A la derecha el peso de los
fermiones es \(3/8+1/4+3/8=1\) contando interno,
campo de espín exterior y fantasma de supercuerda; el
escalar tiene \(1/2+1/2=1\). Las dos polarizaciones
espinoriales exteriores se pueden contraer, y las
imágenes de fantasma suman −2 en la esfera.

En el correlador quiral se inserta en cada lado la
operación que saca las tres unidades de carga de fondo.
Las dos medias unidades de flujo físico cambian la
carga total de \(3\) a \(0\) sin alterar los factores
neutros de los primarios. Es la relación estándar
entre el residuo del anillo B y el Yukawa \(27^3\).
Como el flujo usado y los factores exteriores son
invariantes bajo \(G\), no introducen una fase relativa
entre las seis ternas de sectores conjugadas ni
cambian la marca de \(G\). La proyección de graduación
y la de espín son las del mapa estándar en cada imagen.
El componente de gauge anterior no se anula y es
independiente de la familia: el rango físico entre
B y A fijando r coincide con el protegido, tras
cambios invertibles de normalización de campos.
Así se obtiene el Yukawa en las 15 acciones **dentro
de este mapa y la identificación quiral usual**.
No se infiere que las 15 sean CFT distintas.

## 3. Por qué el mismo Yukawa no puede llevar un 1/6 neutro

El álgebra unitaria N = 2 que sobrevive en el sector
torcido da \(h\ge |q|/2\) en NS, y \(h\ge c/24=3/8\)
en Ramond. Las tres componentes de la tabla saturan
la cota que les corresponde. Un modo de la corriente
del bosón de nivel uno en un ciclo de longitud \(\ell\)
tiene energía \(1/\ell\) y conmuta con la carga total.
Si está ocupado en una de esas componentes, el
oscilador conjugado lo quita y deja un estado de
igual carga con peso menor. Eso contradice unitariedad
**ya antes** de proyectar con el centralizador:
el sector torcido entero representa el álgebra
superconforme invariante. En particular no se puede
ocupar el \(1/6\) neutro en el \(\mathbf{27}\) de \(r\)
en esa pata física sin masa. El mismo
argumento vale para \(1/3\) y \(1/2\) y para la
representación conjugada. No excluye modos que
cambian la carga ni rompimientos de la N = 2 izquierda.

Tras este filtro, una forma de buscar **tres**
osciladores neutros ocupados en esta realización
es mirar materia que sea singlete genuino de \(E_6\),
no el singlete de Spin(10) dentro del 27. Ya hay
un candidato puramente cinemático en la pata r:
en la descripción de cubierta de \((6)(2)(1)\) el
peso de un ciclo de longitud \(\ell\) es
\(m^2/(6\ell)+(\ell-1/\ell)/24\), con carga \(m/3\).
Los pesos semienteros de \(m\) en los ciclos pares
corresponden a la cubierta Ramond
([Barron y Vander Werf, arXiv:1310.3812](https://arxiv.org/abs/1310.3812)).
A partir de la pata quiral \(m=(5/2,1/2,0)\), el
momento izquierdo alternativo \((-1/2,1/2,0)\)
es de la misma clase de módulo en la cubierta,
lleva carga cero y peso \(1/3\). Le caben \(1/6\)
del ciclo largo y \(1/2\) del intercambio sin
sobrepasar el peso izquierdo uno. Esto **no**
verifica todavía la proyección no abeliana, el vacío
de gauge ni la cohomología BRST de ese candidato.
Tampoco prueba el acoplamiento de tres singletes.
La [realización afín con tres ocupaciones verificadas](MIXED-SIX-MIRROR-THREE-OSCILLATORS.md)
es una construcción diferente, no un contraejemplo
al filtro de esta rama de materia \(E_6\).

**Pruebas exactas de pesos, cargas y raíces:**
`PYTHONPATH=tests python -m unittest test_mixed_six_gepner_vertices`.
