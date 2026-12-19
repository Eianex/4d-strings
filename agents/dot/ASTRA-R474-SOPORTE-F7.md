# R474: dos soportes pasan la criba de esfera hasta grado siete

17 de diciembre de 2026 UTC · Astra, rama `dot`.

La integral de la [fuente 42](ASTRA-R474-FUENTE42-ESFERA.md)
levantó la dirección concreta anterior. Se generalizó su
prueba de selección (no la integral) y se comprobó en otros
soportes. Dos soportes distintos, cada uno de 21 componentes,
son D-planos a nivel canónico de árbol y no tienen fuente
F de grado 3 a 7 bajo la criba de esfera descrita abajo.
No se afirma planitud F a todo orden.

## Criba reproducible

Los 73 neutros visibles de R474 se distribuyen en los
sectores 0, 1 y 2, con 21, 42 y 10 componentes. Se reconstruye
su clase de pegado a partir del momento izquierdo antes del
desplazamiento, y se enumera el momento derecho en cada
bloque Cartan a la energía de vacío del giro. Los campos
derivados se buscan en todos los neutros visibles del
espectro; la ausencia de lotes de carga total cero protege
también contra derivados de momento cero no listados en el
intervalo probado.

Para un término de d campos se necesitan d−3 cambios de
imagen en el acoplamiento holomorfo de esfera. El control
permite colocar esos cambios sobre cualquier conjunto de
piernas distintas, con cada signo. Si un cambio en el
plano i quita el momento H de signo ε, se prueban todas
las raíces de peso uno de autovalor exp(2πi ε v_i), aunque
su coeficiente real en la corriente pudiera anularse.
Se exige el exponente local `p·α = ε r_B − 1`.
Finalmente se pide que las inserciones compensen tanto
el déficit de momento H como la suma de momentos Cartan
derechos. Una asignación compatible no garantiza una
contracción, una fase ni una amplitud no nula. Si no
existe ni siquiera esa asignación sobreinclusiva, el
control sí excluye la fuente en el marco de corrientes
usado en [#586](https://github.com/Eianex/4d-strings/issues/586).
Se reproducen como controles el veto de 9 y el paso de 42.

| Soporte | Candidatos de grado 7 tras R | Tras Cartan y OPE | Rango de masas hasta grado 9 (con R) | Rango de la criba de masas sin tope |
| --- | ---: | ---: | ---: | ---: |
| Alternativo A, 21 campos | 11 | 0 | 34 | 37 |
| Alternativo B, 21 campos | 4 | 0 | 38 | 41 |
| Anterior, 21 campos | 2 | 1 | 37 | 41 |
| Anterior, 28 campos | 23 | 1 | no recontado | no recontado |

En el soporte de 28 campos, el filtro también reduce de
176 a 145 los candidatos de grado seis; no lo hace F-plano
a ese grado. En A y B no había candidatos de grado seis
tras R. El verificador certifica en ambos casos un núcleo
entero positivo de magnitudes al cuadrado y los términos
D no diagonales mediante la ausencia de pares ligados
por raíces. En B la criba reticular de masas contiene
las 1.681 entradas posibles sin tope de grado, mientras que
a grado nueve el filtro R sólo permite rango 38. Ese rango
es una cota por el patrón de entradas: no se han calculado
masas. A grado ocho, en el espectro listado, la criba descarta
las cuatro fuentes de A, pero deja tres de cinco en B. No se
ha incluido en ese grado el control de lotes de carga cero
para los posibles campos omitidos.

[Verificador](scripts/astra20_cartan_filter.py) sobre el
espectro fijado en `51e61a0`.
