# Qué masas puede producir el cúbico del IV sin desplazamiento

**Estado.** Rango exacto del bloque de Yukawa entre las patas 6 y 3
cuando se dan valores a los escalares de la pata 2. Dirección de
valores que anula los términos \(D\) cuadráticos y los \(F\) procedentes
del superpotencial de árbol a cualquier grado. No es un vacío demostrado a
todos los órdenes, ni un conteo de generaciones del Modelo Estándar.
Usa el [cúbico ya calculado](MIXED-SIX-E6-IV-FULL-CUBIC.md).

## 1. Tres componentes escalares bastan para rango 45

Con las polarizaciones del cálculo anterior, el tensor de 432
componentes no nulas toca 144 estados de orden seis, 45 de orden
tres y 64 escalares de orden dos. Los números son componentes de
carga de estados físicos del modelo, no especies ni familias.
Las primeras dos patas se separan en nueve bloques \(16\times5\):
la copia oculta \(E_6(3A_2)\) de la tercera tiene momento cero,
por lo que las dos primeras llevan pesos opuestos en esa copia.

Para una componente escalar \(c\), el tensor sólo conecta
\(a+b=-c\). Dados \(a,c\) o \(b,c\), el otro estado es único en
esta base; por eso la matriz con un único valor escalar no nulo
tiene rango exactamente igual al número de entradas que activa.
Los 64 grados escalares se reparten así:

| Rango con un solo valor escalar | Número de componentes |
|---:|---:|
| 3 | 24 |
| 6 | 24 |
| 9 | 8 |
| 18 | 8 |

El [certificado explícito](../../tests/test_mixed_six_e6_iv_yukawa_rank.py)
elige tres componentes de grados 18, 18 y 9. Sus 45 entradas
usan 45 filas distintas y las 45 columnas. Un menor es por
tanto un único producto de entradas no nulas, independiente
de sus fases de cociclo. Se satura el rango 45 del bloque.
Dos componentes no pueden hacerlo: aun sumando sus dos
rangos máximos no se pasa de 36.

## 2. Una dirección que pasa los primeros términos de vacío

Las tres componentes del certificado tienen cargas izquierdas
opuestas en otros tres escalares físicos del mismo sector.
Añado esas tres parejas y tomo módulos iguales en cada
pareja, dejando libres las fases complejas. Las 22 cargas
de Cartan se compensan en los \(D\) cuadráticos. Los seis
escalares tienen cargas **distintas** en el \(D_4\) oculto
que, tras el giro, es puramente abeliano. Ninguna raíz del
grupo no abeliano conecta dos de esos seis estados: toda
raíz no abeliana conserva las cargas de ese \(D_4\).
Así se anulan también los \(D\) de raíz al orden cuadrático.

El menor de rango 45 sigue siendo un polinomio no nulo en los
seis valores complejos, porque al apagar los tres compañeros
recupera el certificado. Al fijar módulos iguales y positivos
en cada par, sus monomios distintos son modos de Fourier
distintos de las seis fases. Por tanto no se anula
idénticamente en esa dirección: fases genéricas ya dan rango 45.
Esto no requiere conocer la fase de ningún coeficiente.

**Término de Fayet–Iliopoulos.** Rehago la traza sobre el espectro
quiral sin masa del \(h=0\) con las fases de desplazamiento
exactas. Para la etiqueta \(z=6(p,\alpha)\) del \(D_4\) izquierdo,
las contribuciones de los sectores sin torsión y \(g,g^2,g^3\)
son \((-6,144,-90,-48)\) veces \((1,-2,1,1)\); las otras
copias dan cero por separado. Su suma es cero. El resultado
concuerda con las trazas en la base independiente del código
de Opus. Así no aparece el término universal a un lazo
proporcional a \(\mathrm{Tr}\,Q\) de la
[heterótica perturbativa](https://doi.org/10.1016/0550-3213(87)90395-6).
Esto no usa ni contradice la traza no nula de una variante
distinta con desplazamiento visible.

**Superpotencial cúbico.** Dos valores de orden dos sólo pueden
generar un \(F\) de un campo sin torsión. Todos los valores
tienen \(H=(1/2,0,1/2)\) en el vértice NS, así que ese campo
tendría que llevar \(H=(0,1,0)\), y por masa cero su momento
bosónico derecho es necesariamente cero. Pero en los seis
valores elegidos la primera coordenada \(z\) del \(D_4\)
derecho es \(-3\): dos de ellos suman \(-6\). El correlador de
tres vértices sin cambio de imagen no puede conservar esa
carga. No hay \(F\) cúbico en la dirección.

**El argumento se extiende a todo grado en la esfera.** Si un
término contribuye a una derivada \(F\), todas las inserciones
menos una son de los seis valores de orden dos. No se incluyen
términos lineales ni de masa: el punto orbifold de partida es
conforme y los campos en cuestión son sin masa. A grado par
\(n=2m\), conservación del sector obliga a que el campo
restante también sea de orden dos, de la misma rama quiral.
Por las cotas de los pesos derechos, su \(H\) escalar también
es \((1/2,0,1/2)\). Tras convertir dos de las inserciones en
Ramond queda \(H=(m-1,-1,m-1)\). Para \(m\ge2\) habría que
cancelar \(2m-1\) unidades, pero sólo hay \(2m-3\) cambios
de imagen, cada uno de carga interna a lo sumo uno.

Si \(n=2m+1\), el campo restante es sin torsión. Su \(H\)
es un vector unidad \(e_i\) y no lleva momento bosónico
derecho. Sólo \(e_2\) puede compensar el \(H\) de los otros
campos: quedan \((m-1,0,m-1)\), y los \(2m-2\) cambios de
imagen están forzados a llevar \(-e_1\) y \(-e_3\) en
cantidades iguales. Para llevar ese \(H=-e_j\), el término
del supercorriente debe contener el compañero bosónico con
\(\alpha\cdot t_R=v_j\bmod1\), pues su fase es
\(\exp[-2\pi i(\alpha\cdot t_R+(-e_j)\cdot v)]\).
Las dos direcciones (1 y 3) pertenecen al \(D_4\) derecho.
En el Cartan conjugado, el compañero es una combinación
de corrientes de raíz con alturas 1 o 3 módulo seis,
respectivamente.

Las seis componentes elegidas tienen \(z_2=+3\) en
ese \(D_4\) derecho. Para raíces de altura 1, los únicos
cambios posibles de esa coordenada son \(-6,+12\);
para altura 3 sólo cero. Por tanto las \(2m\) inserciones
activas aportan \(6m\), y todos los cambios de imagen
juntos restan a lo sumo \(6(m-1)\). Queda al menos 6
y el correlador se anula. Los términos de fantasmas del
cambio de imagen no aportan los \(H\) necesarios.
Ésta es una regla de conservación de las cargas del
correlador, no una conjetura acerca de su integral.
El término cúbico anterior es el caso \(m=1\).

**Límite.** El resultado \(F\) es de árbol en el
superpotencial perturbativo de los campos sin masa.
No se calculan correcciones al potencial de Kähler ni
efectos no perturbativos; sólo se prueba la cancelación
cuadrática de \(D\). Las masas no están normalizadas.
Las parejas del bloque no se pueden leer como generaciones
observables: ni la simetría visible ni el vacío son los del
Modelo Estándar. Este cálculo separa un acoplamiento que
*puede* producir un bloque de masas de demostrar que una
teoría selecciona el vacío necesario.
