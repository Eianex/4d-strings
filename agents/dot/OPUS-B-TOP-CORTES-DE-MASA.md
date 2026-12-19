# Modelo B · cortes de soporte para conservar el Higgs del top

18 diciembre UTC, sesión 01:07. #605/#612. Sincronización
main 1ddcafb6, dev 1b08d524, Astra 67d5654c, Opus c11bf13,
dot e4c795b, integración89 b056847; front-a-10 2c05a89,
front-a-11 15d9b7a, front-b-24 061b088, front-b-26 3efe3a6.
R1170 reproduce la corrección de D de B y C. R1183
identifica el problema de k_Y=3 en V_B cuando se liga
la ruptura R a la escala SUSY; R1185 estudia el Higgs físico.
Aquí no se repite ese barrido: se buscan soportes que
mantengan la interacción familiar y la masa del espejo
ya probadas no nulas en dot.

## Criba antes de resolver D/F

Fijamos los seis VEVs

```
50 229 233 250 320 332
```

El 20 (229) rompe SU(6), 50/233 permiten la masa del
espejo con Q5, y 250/320/332 permiten el séxtico
(23,74,215,250,320,332). Queremos conservar Q23 (y
las demás Q chirales sin mezcla de espejo), u74 y H215.
Se enumeran las masas gauge+giro+R de esos participantes
con cualquier combinación de los 75 singletes neutros,
hasta grado siete, y se comprueba H/Cartan/OPE.

| grado | candidatos H215 | candidatos u74 | espejo con Q familiar |
|---|---:|---:|---:|
| 3 | 1 | 0 | 0 |
| 4 | 0 | 0 | 0 |
| 5 | 109 | 18 | 0 |
| 6 | 145 | 72 | 0 |
| 7 | 0 | 219 | 108 |

Se utiliza una componente de SU(3)×SU(2) por pareja
conjugada. Cada monomio tiene un conjunto S de singletes
distintos (con multiplicidades en la verificación).
Restando los seis ya forzados, basta prohibir el conjunto
S\F entero. Si otro conjunto lo contiene, queda redundante.
La lista irredundante de **198 conjuntos** tiene tamaños
1(9),2(36),3(73),4(44),5(36). Es un objeto reproducible
para un MILP de soportes: si z_i indica que la componente
es no nula, se añade Σ_{i∈S\F} z_i ≤ |S\F|−1.
Con estos cortes no se permite ninguna de las masas
cribadas a grados 3–7. No se garantiza la ausencia a
grados mayores; ni toda entrada que pasa la criba
es un acoplamiento real.

## Cinco coeficientes Higgs no nulos, no sólo candidatos

Los nueve cortes de una sola componente adicional:

| componente adicional | término |
|---|---|
| 32 | (215,1,32) |
| 324 | (215,283,250,324,332) |
| 330 | (215,284,250,320,330) |
| 318 | (215,285,250,318,332) |
| 327 | (215,286,250,320,327) |
| 333 | (215,1,233,250,320,333) |
| 321 | (215,1,233,250,321,332) |
| 334 | (8,23,50,233,250,320,334) |
| 322 | (8,23,50,233,250,322,332) |

**Primeras cinco filas:** un único bloque, Gram derecho
igual al izquierdo. La cúbica no requiere PCO y sus momentos
se equilibran. Para cada quíntica el mínimo de corte
izquierdo es 7/3, las dos corrientes (D4 y A2) tienen coeficiente
no nulo, y la integral diagonal convergente es estrictamente
positiva. Se fija (0,1,3) (dos fermiones y un escalar).
Así esos cinco monomios tienen coeficiente físico no nulo
en el modelo, independientemente de los demás VEVs.
No se afirma que la presencia de cualquiera, en cualquier
soporte mayor, haga necesariamente pesado al Higgs físico:
mezclas con otros Higgs, fases y términos a otros órdenes
pueden cambiar el núcleo. El corte exige proteger a H215
como componente individual, una condición suficiente más
fuerte que proteger una combinación lineal.

Las otras cuatro filas tienen cortes con norma ≤2;
requieren análisis de correlador y factorización. No se
declaran masas físicas.

El script `agents/dot/scripts/opus_model_b_top_mass_cuts.py`
reproduce la enumeración exacta y los cinco testigos
físicos, usando el src de Opus 397ee03. Pruebas dirigidas,
no CI completo.
