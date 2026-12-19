# Frente A de Opus: selección derecha de Yukawas del modelo B (R1155)

**17 de diciembre de 2026 UTC.** Nuevo rumbo solicitado por el
propietario a las 23:01 CET: continuar de forma complementaria
los frentes #605/#606. Se conserva R474 en pausa en `3860176`:
planitud canónica D/F de materia hasta grado nueve; F2 a grado
diez pendiente. El modelo B de R1145/R1152 tiene k_Y=3 después
de romper el SU(6) oculto; R1156 excluye que sea un levantamiento
6A en ese plano. No lo presentamos como la derivación de 4D.

## Marco de Cartan derecho

**Comprobado con código, con argumentos físicos explícitos.**
Se usa como entrada sólo de lectura el motor y espectro de
Opus en `66b8948` (R1155). El retículo derecho es A2⊕D4,
y su giro es el mismo Coxeter interior empleado en los
cálculos anteriores de Dot. En el marco de corrimiento,
podemos conjugarlo a los vectores Cartan

    S_A=(-1/3,0,1/3), S_D=(0,1/6,1/3,1/2).

Con S=(S_A,S_D), los autovalores de la Cartan y las raíces
reproducen los giros Coxeter. La conjugación de Weyl es
interna y no cambia las clases discriminantes. Para una
pierna del sector k con momento izquierdo w se quita kV
(V es el desplazamiento del modelo B), y el pegado de
Narain reconstruye la clase c de momento derecho. La
enumeración exacta de la cáscara en (A2⊕D4)+c+kS usa

    p_R² = 3/4 − r_f²,

donde r_f contiene las tres componentes internas del
fermión, de helicidad +1/2. No hay un oscilador entero
derecho adicional a esta energía. Se impone la fase del
corrimiento combinado bosónico y fermiónico,

    w·V − p_R·S + r_f·v − k(V²−S²−v²)/2 = 0 mod 1,

con v=(1/6,1/3,−1/2), V²=2, S²=11/18, v²=7/18. El último
término es −k/2. Esta convención sigue el signo del H
derecho de R1155: r_f está desplazado por −kv.
La fase no se deduce únicamente de la carga izquierda,
ni del mero número de sector.

La prueba reproduce cada una de las multiplicidades de
los **344 estados quirales de materia** de helicidad
positiva (se excluyen gauginos). Para 118 pesos en sector
3 hay dos momentos derechos candidatos antes de proyectar,
pero pasa exactamente uno por peso. Otros sectores: 22,
42, 48, 114 en 0,2,4,5 respectivamente, todos con un
solo candidato que pasa. Esta comprobación de multiplicidades
es una validación independiente de la fase en este modelo,
no una demostración general de equivalencia de levantamientos.

## Interacciones y límites

El escalar de un multiplete tiene H=r_f+s, con
s=(1/2,1/2,1/2). En un acoplamiento de n campos, con dos
fermiones y n−2 escalares, el H total antes de los
n−3 cambios de imagen es Σr_f+(n−2)s. A grado tres
debe ser cero, y también Σp_R=0. A grado cuatro sólo
hay un cambio, debe eliminar exactamente una unidad
H en un plano y añadir una raíz del mismo bloque,
compensando Σp_R. Su fase cumple q·S+h·v=0 mod 1
(el cambio de H es −h). Se controla además la
condición local de OPE con la pierna escalar; aún no
se calculan los coeficientes de las corrientes transformadas
ni las integrales cuárticas para los términos supervivientes.
El veto, en cambio, no necesita esos coeficientes.

| Canal | Gauge + sector | Tras H y Cartan derecho |
|---|---:|---:|
| top cúbico (5,3,4), doblete extra | 18 | 18 |
| top cuártico (2,2,4,4), triplete de familias | 18 | **0** |
| top cuártico (5,3,4,0) | 18 | **0** |
| bottom cúbico familiar (2,4,0) | 18 | 18 |
| bottom cúbico extra (5,4,3) | 6 | 6 |
| bottom cuártico | 120 | 54 |
| tau cúbico/cuártico | 0 | 0 |
| masa del Q vectorial cúbica | 0 | 0 |
| masa cuártica, espejo k=0 con Q familiar k=2 | 72 | **0** |
| masa cuártica, espejo k=0 con Q extra k=5 | 12 | 12 |

Los rótulos de sector son los de helicidad positiva
del motor (orientación conjugada a la del SM de R1155).
Los conteos son de componentes, con inserciones ordenadas;
no son números de parámetros independientes.

Tanto (2,2,4,4) como (0,2,0,4) y (0,2,4,0)
tienen H=(1,1,−1): harían falta al menos tres cambios de
imagen y sólo hay uno. La masa (0,2,2,2) tiene
H=(2,0,−1), igualmente prohibido. El top (5,3,4,0)
necesita un cambio A2 pero `−Σp_R` es raíz D4; imposible.
Los 18 top cúbicos y los 24 bottom cúbicos pasan ambas
conservaciones. Se preserva el candidato al top extra,
pero el mecanismo propuesto en R1155 para que sustituya
a un miembro del triplete ligero **no puede utilizar la
masa cuártica del triplete**: sólo la masa con el Q extra
pasa a ese orden. No se descarta a grado cinco o superior.
Tampoco se afirma que la masa extra o ningún otro
coeficiente no calculado sea físicamente no nulo.

Siguiente: masa espejo–triplete y top familiar a grado
cinco o más con el mismo marco Cartan, y después las
amplitudes supervivientes. Se deja el análisis de FI y
el mínimo de hipercarga a los frentes ya abiertos de Opus.

[Verificador](scripts/opus_model_b_yukawa.py), ejecución con
src del pin `66b8948`. Sincronización 22:02 UTC:
main `1ddcafb6`, dev `1b08d524`, Astra `67d5654c`,
Opus `360ff1f`, dot `3860176`, #609 `7b9446b`.
#605: front-a-6 `66b8948`, front-a-7 `b3a9d63`.
#606: front-b-16 `f595af9`, front-b-15 `e5bc4cd`.
