# La parte E₈ del bloque cúbico no se anula

**Estado.** Aritmética exacta en los ocho cosets quirales, y
evaluación del correlador libre en el factor $E_8$ que
[se separa en la polarización de corrientes](MIXED-SIX-GAUGE-LIFT.md).
La identificación con el vacío físico de fase $-1$ usa,
para el coset de referencia, la traza modular numérica
[ya comprobada](MIXED-SIX-WARD.md). No se ha calculado la
parte restante del bloque ni la amplitud en el punto de Leech.

## Convertir la rotación en un desplazamiento

En el $E_8$ separado, los espacios de signo de $g^3$ contienen
24 raíces cada uno, de tipo $D_4$. En el negativo se encuentra
una base ortonormal de ejes con acción
$e_1\mapsto-e_2,\ e_2\mapsto-e_3,\ e_3\mapsto-e_1,\
e_4\mapsto-e_4$. La rotación es Coxeter de $D_4$. En el
positivo se comprueban seis raíces sobre el plano de orden
tres; allí g es Coxeter de $A_2$ y deja el complemento fijo.
En concreto, el giro es de tipo $D_4+A_2$, aunque el polinomio
característico no basta para distinguirlo (véanse
[las tablas de Carter](https://www.numdam.org/item/CM_1972__25_1_1_0/)).

Se puede tomar un levantamiento por el grupo de corrientes de
esas raíces. En el vector real de $\mathrm{SO}(8)$, la primera
rotación permuta tres planos complejos y conjuga los cuatro.
Sobre las partes real e imaginaria actúa por una permutación
y su negativa, respectivamente. Sus cuatro ángulos de Cartan,
medidos en vueltas, son $(0,1/6,1/3,1/2)$. Para $A_2$,
un ciclo de tres conjugado a una diagonal de $\mathrm{SU}(3)$
da $\alpha/3$ para una raíz $\alpha$ del plano.
Sea $w$ la suma de esos dos vectores; $w^2=11/18$.
Las corrientes asociadas a sus raíces conmutan con el Cartan
fijo original. Todo operador de momento fijo es singlete
para sus modos cero (su OPE con un vértice de raíz no tiene
polo, ya que el producto de sus momentos es cero). Por eso
el representante se puede usar como levantamiento estándar;
una diferencia de fases trivial en el retículo fijo se
elimina por una traslación en el espacio móvil. El
desplazamiento original $h$ se proyecta en $E_8$ como $h_E$,
que conmuta con esa conjugación. El desplazamiento total es
$V=w+h_E$, con $6V\in E_8$.
Compárense [los levantamientos de Harvey–Moore](https://doi.org/10.1007/JHEP05(2018)145)
y [el método de corrientes en correladores asimétricos](https://arxiv.org/abs/hep-th/9704113).

## Un único monomio libre por cada pareja de cargas

Sigo los momentos originales, aunque ya no sean estados sin
masa en el modelo completo en la nueva polarización. Las
normas de los momentos gauge antes de conjugar son $1/9$,
$4/9$ y 0, respectivamente, para las ternas que conservaban
la masa en la primera trayectoria. Las energías de vacío
del giro sobre este $E_8$ son $11/36,2/9,1/4$.
Por tanto en la descripción desplazada hay que buscar
momentos $q_k\in E_8+kV$ de normas $13/18,8/9,1/2$.
Estas energías son inferiores a 1: no caben osciladores
enteros que aporten a esas mismas fibras.

Los censos exactos de las tres esferas son 3, 9 y 2.
La conjugación deja fijo el Cartan común, así que para
cada terna podemos conservar explícitamente sus cargas
originales allí. Quedan 1, 2 y 2 estados de Cartan,
respectivamente. **Sólo una** combinación cumple
$q_1+q_2+q_3=0$, para cada uno de los 48 momentos estudiados
(seis en cada coset quiral). El correlador normalizado
de esos vértices libres es una fase de cociclo no nula.
No hay otro monomio con que se pueda cancelar.

En la pata de orden tres, los dos momentos gauge originales
de carga común dada son distintos e intercambiados por g;
cada momento tiene un solo vacío de este factor. Forman
una base ortonormal de la fibra de dimensión dos. Sus
combinaciones simétrica y antisimétrica (con las fases
del levantamiento) son los dos estados de Cartan; los
autovalores son opuestos, como verifica también el
producto con $V$. Cada momento original tiene solapamiento
de módulo $1/\sqrt2$ con el único estado de Cartan que
entra en el correlador. El factor gauge no se anula
para ninguno de los dos momentos originales, **antes**
de promediar el correlador completo.

## La fase de la pata neutra

La fase del vacío de orden dos que conserva los momentos
difiere de la del otro por un factor $e^{-2\pi i/3}$,
antes y después de multiplicar por una fase común.
Se verifica esa relación en los ocho cosets. Las fases
de Cartan por separado dependen del representante.

En el coset de referencia, las fases de Cartan son
$\zeta_6$ y $\zeta_6^5$ y sólo la segunda conserva
los momentos. Con la polarización NS que admite el triple,
la [traza del vacío de momento cero](MIXED-SIX-WARD.md)
con inserción positiva de g y etiqueta espacial $-3$
es $\zeta_6^4$ a menos de $2\times10^{-9}$.
El resto del modelo sólo tiene un vacío por momento
en ese sector; multiplica ambas fases por el mismo
escalar. Dado que $\zeta_6+\zeta_6^5=1$, el escalar
es $\zeta_6^4$ en esa convención. El término que conserva
momento, de fase relativa $\zeta_6^5$, es justamente el
vacío de fase total $-1$ que pide la identidad de Ward.
Se sigue esa acción discreta a lo largo de deformaciones
que conserven el giro, a momento cero y con la misma
polarización derecha. No se asigna la fase absoluta a
los demás cosets sin trazas adicionales.

## Qué queda

Se ha encontrado un **factor gauge no nulo** del bloque
fundamental en una polarización concreta. Falta el
correlador del resto del retículo, que conserva el
pegado de orden dos, y el transporte del valor al
punto original en que las tres patas son sin masa.
Ni la no anulación de un factor ni el cambio de
polarización demuestran un Yukawa físico no nulo.

[Código](../../src/strings4d/mixed_six_e8_cartan.py) ·
[Controles](../../tests/test_mixed_six_e8_cartan.py) ·
[Comprobación de Leech](check-mixed-six-e8-cartan.py):

    PYTHONPATH=src local/.venv/bin/python agents/dot/check-mixed-six-e8-cartan.py
