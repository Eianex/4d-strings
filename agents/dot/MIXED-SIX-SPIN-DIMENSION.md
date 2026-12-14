# En la heterótica toroidal, el giro no conmutante da un filtro independiente para D=4

**Resultado condicional.** En una compactificación crítica heterótica
de campos libres, sea \(D\) la dimensión plana no compacta y \(d\) el
número de direcciones internas reales. Supongamos que el giro
**derecho** 6–3–2 actúa por rotaciones internas ordinarias, que
los giros de orden dos y tres no conmutan en los bosones derechos y
que su elevación geométrica conserva al menos una supercarga
del sector no torcido. Si el vacío tiene un gravitón de Einstein
sin masa propagante, entonces **\(D=4\)** en esta clase.
No se presupone que \(d=6\) ni un Yukawa físico no nulo.

## 1. Por qué en cinco direcciones internas o menos no pueden competir los giros

Una supercarga heredada de la teoría padre proporciona un espinor
interno no nulo fijado por todos los giros. Es una condición sobre
el espinor, no sólo sobre su recta: una fase que lo multiplique
no preserva esa supercarga. Al aplicar la doble cubierta
\(\mathrm{Spin}(d)\to SO(d)\), las dos elevaciones difieren en
\(-1\), que actúa como menos uno en el espinor. Así, la
proyección del estabilizador a las rotaciones es inyectiva.
En particular, un giro bosónico de orden dos que preserve el
espinor se levanta a una **involución** y no a un elemento de
orden cuatro. Ésta es la razón para restringirse a elevaciones
geométricas, sin una fase extra que compense la acción espinorial.

Si \(d\le5\), añado ejes internos triviales para incluir
\(\mathrm{Spin}(d)\) en \(\mathrm{Spin}(5)\). El espinor
complejo de \(\mathrm{Spin}(5)\) restringido a
\(\mathrm{Spin}(4)\) contiene sus dos quiralidades, de dimensión
dos cada una. Al restringir más contiene los espinores de las
dimensiones menores. Por tanto cualquiera de los espinores
internos heredados que se preserva se puede situar en esa
representación de dimensión compleja cuatro. Equivalentemente,
al mirar los pesos \((\pm \tfrac12,\pm \tfrac12)\) de los dos
planos de rotación máximos, dejar ejes triviales no elimina
ninguna elección de signos requerida en \(d\le5\).

Ahora \(\mathrm{Spin}(5)\cong\mathrm{Sp}(2)\) actúa sobre
\(\mathbb H^2\) en esa representación. Fijar un vector no nulo
deja libre sólo una rotación unitaria de su complemento
cuaterniónico. El estabilizador es \(\mathrm{Sp}(1)\cong SU(2)\)
(véase [Niedziałomski, §3](https://doi.org/10.1007/s00025-023-02042-x)
para la descripción espinorial en dimensión cinco).
En los cuaterniones unitarios sólo \(-1\) tiene orden dos:
\((q-1)(q+1)=0\) y no hay divisores de cero. Es central.
Así que el giro de orden dos que conserva el espinor conmuta
con cualquier otro giro que conserve el mismo espinor, incluido
el de orden tres. Por contradicción, hacen falta **al menos
seis direcciones internas** para el 6–3–2 no conmutante.

## 2. Cómo entra el número cuatro

En la heterótica crítica RNS de campos libres, cada coordenada
derecha real lleva un bosón y un fermión, de cargas centrales
1 y \(1/2\); los fantasmas exigen carga central de materia 15.
Por tanto
\[
  \tfrac32(D+d)=15,\qquad D+d=10.
\]
El cociente por giros conserva esa carga central. El argumento
anterior da \(D\le4\). Un gravitón de Einstein sin masa en un
espacio plano tiene \(D(D-3)/2\) polarizaciones para \(D\ge3\),
ninguna en \(D=3\); por debajo tampoco hay un modo local de
ese tipo. La hipótesis de que se propaga da \(D\ge4\).
Juntas, ambas desigualdades fuerzan \(D=4\).

En \(d=6\) sí hay un control algebraico: el estabilizador de
un espinor quiral de \(\mathrm{Spin}(6)=SU(4)\) es \(SU(3)\).
El [espejo de orden 18](MIXED-SIX-SU3-TRIANGLE.md) actúa ahí
y satisface el triple. Los giros no comparten ninguna dirección
fija en los tres planos complejos; sólo queda el espinor
universal en esa rama. Esto satura la cota para **rotaciones**,
no verifica el pegado, el nivel ni el Yukawa del modelo no
conmutante completo.

## 3. Qué premisa hace el trabajo, y cuándo falla

- Si los giros **conmutan**, la inclusión de \(C_6\) en
  \(SU(2)\) con fases \((1,-1)/6\) ya actúa en cuatro
  direcciones internas y conserva supercargas geométricas.
  Existen compactificaciones heteróticas de seis dimensiones
  con \(T^4/C_6\): [Honecker y Trapletti, §2](https://arxiv.org/abs/hep-th/0612030).
  No se afirma que allí exista el cúbico puro de materia.
- Si no se exige conservar el espinor, el doblete complejo
  del espejo no conmutante ya cabe como rotación real en
  cuatro direcciones. Su media vuelta en un solo plano real
  de dimensión dos se levanta a orden cuatro en los espinores:
  no es un contraejemplo supersimétrico. El cálculo de Clifford
  comprueba ambas clases de media vuelta.
- Si el grupo no conmuta sólo en la izquierda pero su **imagen
  derecha** es conmutante, no se aplica el filtro. Tampoco
  cubre supercargas puramente torcidas, fases compensatorias
  ni una CFT interactuante sin un número \(d\) de coordenadas
  internas libres.

El resultado es complementario al
[filtro de amplitudes de tres materias](MIXED-SIX-WARD-DIMENSION.md).
Aquél no exige toros ni no conmutación, pero sí un acoplamiento
físico no nulo de tres multipletes de materia. Éste no presupone
ese acoplamiento, pero sí una geometría libre y una forma
concreta en que los dos primos se encuentren. El paso pendiente
es deducir esa forma de un principio físico y salir del marco
de una compactificación prefijada. No es una derivación de una
teoría de cuerdas intrínsecamente cuatridimensional.
[Control de Clifford y de alcances](../../tests/test_mixed_six_spin_dimension.py).
