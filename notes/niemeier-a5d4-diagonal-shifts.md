# Qué desplaza el canal 6–3–2 del plano diagonal de N(A₅⁴D₄)

**Estado.** `numerical` exacto para los desplazamientos, raíces y
vértices proyectados. `formal` para el criterio de conservación
del color en la red fija. `literature` para la obstrucción
de signatura y la construcción de vértices. Tarea #126.
Usamos las [convenciones del pegado](leech-spacetime-plane.md).

En el [modelo diagonal](niemeier-a5d4-z6ii.md), mover los momentos
por un desplazamiento que deja fijo el giro puede cambiar el
espectro. Preguntamos si estos desplazamientos pueden mantener
el [Yukawa 6–3–2](niemeier-a5d4-yukawa.md) y generar quiralidad
con color en el mismo plano. Encontramos que el color exige
la clase de desplazamiento trivial sobre la red fija. En los
representantes de las clases que tienen parte de orden tres,
la conservación de momento del canal falla incluso antes de
comprobar todos los factores de la amplitud.

## El criterio de color vale para los 11 664 desplazamientos

Sea $I$ la red fija de rango seis en la construcción pegada
y $G$ su Gram. Un desplazamiento de orden divisor de seis
se escribe $h=aB/6$, donde $B$ tiene las seis filas de base
de $I$ y $a$ es una fila de coeficientes con entradas de
cero a cinco. La fase de nivel queda determinada por
$aGa^{\mathsf T}$ módulo doce. En los sectores de potencias
la parte lineal es entera al multiplicar por el orden de la
potencia, porque el desplazamiento tórico total pertenece
a la red fija. La clase que ve el momento primitivo es
$aG/6$ módulo uno, es decir, $h$ módulo $I^*$.

Las raíces de las dos primeras copias de $A_5$ tienen
fases distintas bajo los ciclos completos. En las
copias tercera y cuarta, las raíces que permanecen
ortogonales al plano diagonal están en las ternas
móviles y sus fases también son distintas. Un
desplazamiento fijo añade una fase común a cada
terna, por lo que las diferencias se conservan.
El único lugar donde pueden quedar al menos tres
direcciones que sostengan un factor de color es $D_4$.
En ese bloque la fase tiene forma $(1/2,0,E/6,F/6)$
en coordenadas cartesianas. Las raíces son
$\pm e_i\pm e_j$. Para que tres coordenadas
tengan la misma fase módulo signo, $E,F$ deben
ser ambos cero o ambos tres módulo seis. En
ambos casos sobrevive $D_3$, es decir, $SU(4)$
a nivel uno. Los otros bloques de raíces son
de rango uno.

Los dos enteros $E,F$ se obtienen de las
coordenadas cuarta, quinta y sexta de $a$
como $a_4-a_5+a_6$ y $-a_4+a_6$, respectivamente.
La forma cuadrática exacta figura en la prueba
del Gram. Al imponer $E,F$ iguales módulo seis
y con orden divisor de dos, los residuos
de $aGa^{\mathsf T}$ módulo tres y cuatro obligan
que $aG$ sea cero módulo seis. El recíproco se
verifica también. En Lean se comprueba la
equivalencia mediante las cinco coordenadas
que pueden contribuir a esas congruencias.
[Criterio en Lean](../lean/FourDStrings/DiagonalPlaneShifts.lean)
· [Gram y fases verificadas por código](../tests/test_niemeier_a5d4_shifts.py).

| Orden de $h$ módulo $I^*$ | Desplazamientos admisibles | Desplazamientos que conservan el color |
|---:|---:|---:|
| 1 | 432 | 432 |
| 2 | 864 | 0 |
| 3 | 3456 | 0 |
| 6 | 6912 | 0 |

## Censo del canal en las 27 clases de momento fijo

La tabla calcula el espectro y la interacción para el
primer representante de cada clase, en el orden de
la base entera del cálculo. Hay 432 desplazamientos
por clase. La clasificación de raíces anterior vale
para todos. Para los rangos de acoplamiento se usaron
los representantes indicados, pues un cambio que
conserve la clase en $I^*$ todavía puede actuar sobre
otras cargas del modelo.

| Orden de la clase | Clases | Estados de $g,g^2,g^3,g^4,g^5$ por representante | Entradas 6–3–2 | Rango en la pata de orden seis |
|---:|---:|---|---:|---:|
| 1 | 1 | 72, 54, 72, 36, 0 | 108 | 72 |
| 2 | 2 | 48, 42, 64, 48, 0 | 48 | 48 |
| 3 | 8 | 90, 9, 62, 0, 0 | 0 | 0 |
| 6 | 16 | 72, 0, 56, 9, 0 | 0 | 0 |

En cada clase de orden tres hay estados disponibles en
las tres patas. Aun así, la suma de momentos en las
dos copias $A_5$ con ciclos de seis jamás se anula.
El cálculo reduce por tanto este caso a una regla
izquierda común a los ocho representantes. En orden
seis falta la pata $g^2$, y tampoco hay estados
de la quiralidad contada en $g^5$ para completar
el canal con $g^4$. El representante trivial tiene
traza abeliana cero y los otros 26 la tienen no nula.
Solo en el representante de la clase trivial hay
ascensos de energía $1/6$ desde momento fijo nulo.
[Censo de clases](../src/strings4d/niemeier_a5d4_shifts.py).

## Por qué aparece la cota de cuatro dimensiones en este canal

El criterio dimensional depende de la construcción de
Niemeier, donde el plano de espacio-tiempo está fijo
antes del pegado. El giro izquierdo actúa trivialmente
sobre el discriminante del complemento, por lo que
la rotación geométrica derecha debe actuar trivialmente
sobre el discriminante de su red compacta $M$. El
Yukawa que calculamos tiene tres giros derechos
distintos y no triviales, de órdenes seis, tres y dos.
Para que las tres patas mantengan esta propiedad,
el generador derecho debe tener orden seis.

Con cinco direcciones internas derechas o menos,
una rotación supersimétrica tiene a lo sumo dos
planos activos. La conservación de un espinor
obliga que sus dos ángulos se opongan. Si el giro
tiene orden seis, el polinomio de la parte móvil
es $\Phi_6^2$ y su rango es cuatro. El operador de
retículo $\Phi_6(\theta)=\theta^2-\theta+1$ vale uno
en la parte fija y cero en la móvil. Es un proyector
entero y separa ortogonalmente ambas redes.
En la parte móvil, $1-\theta=-\theta^2$ tiene
inverso entero. Como actúa por cero en el
discriminante, esa parte sería par y unimodular.
Una red definida par y unimodular no puede tener
rango cuatro. Se aplica el mismo argumento del
[caso con dos planos activos de la red de Leech](leech-spacetime-test.md#proof-of-s5)
sin fijar el discriminante del plano.

Así, el canal con los tres giros derechos no triviales
exige al menos seis direcciones internas y permite
como máximo cuatro direcciones grandes. El modelo
diagonal alcanza esa cota. La deducción usa el pegado,
la supersimetría y las tres holonomías. Su aplicación
a otras realizaciones de la cuerda queda abierta.
[Serre, *A Course in Arithmetic*, cap. V, DOI 10.1007/978-1-4684-9884-4](https://doi.org/10.1007/978-1-4684-9884-4).
