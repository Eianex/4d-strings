# Modelo B · testigos F exactos, máscaras globales y coeficientes reales

18 diciembre UTC, sesión 03:07. #605/#612. Sincronización
main 1ddcafb6, dev 1b08d524, Astra 67d5654c, Opus c11bf13,
dot d063724, integración89 d315d3b; frente-b-25 746e251
y b-28 f9ec045 revisados: R1453 corrige el recuento Z6-I,
R1486 propone leer SU(3) familiar como color. No duplicamos
su proyección de sectores; aquí sigue R1183 de modelo B,
la rama de masas sin W.

## 1. Recuperar testigos, no sólo decidir existencia

El [método del semigrupo](OPUS-B-SEMIGRUPO-F.md) separaba
la parte de exponentes acotados de la parte cíclica y
decidía pertenencia a su red de columnas.
Ahora, si el residual t está en esa red, se usa la
descomposición Smith D=U A V de la matriz original.
Se divide U t por las entradas diagonales no nulas
de D y se fija cero en las variables libres. Multiplicar
por V recupera coeficientes enteros de las columnas
originales, no sólo de la base Hermite. Se comprueban
D=UAV y A x=t exactamente. La parte cíclica negativa
se hace no negativa sumando el múltiplo mínimo del
ciclo positivo cuyo giro/R es trivial. Se vuelve a verificar
gauge, giro y R en el testigo final.

En la práctica una descomposición Smith puede dar
una fuente de grado muy alto. Se propone una fuente
corta mediante MILP entero (incluidos un indicador de
la fuente y los generadores de módulo). Se verifica
el resultado entero exactamente; si falla el optimizador
se conserva el testigo Smith. No se usa la optimalidad
numérica como certificado.

Ejemplo: el primer soporte de 14 componentes de la
búsqueda adaptativa da por Smith algunas fuentes de
grado >100. El MILP de testigo encuentra en cambio
la fuente

```
(251,50,146,233,301,324,329)
```

de grado 7. El conjunto de inserciones adicionales
al soporte forzado es sólo (146,301,324,329), de modo
que el corte excluye todos sus supersets. El coeficiente
de este séptico concreto todavía **no** se ha probado
no nulo.

## 2. Cierre Weyl de los cortes

Hay 19 permutaciones de reflexión distintas que
actúan sobre todos los 344 estados y preservan el
conjunto de 75 singletes visibles. Se verifica
exactamente cada estado de peso reflejado, el
sector, H, el momento derecho y su fase R.
Aplicar dichas permutaciones a una fuente conserva
gauge/giro/R. El ejemplo de grado 7 tiene una órbita
de tamaño 36, que proporciona 36 cortes distintos
de soporte. Cada testigo de la órbita se verifica.
Esto acelera la búsqueda de planitud estricta
sin confundir candidatos con amplitudes.

## 3. Enumeración global de máscaras hasta grado 9

En vez de descubrir esos cortes uno a uno,
se fijan los cuatro singletes (9,50,229,233) de
las masas cúbica u y cuártica Q y el 20, se
excluyen pares de raíz incompatibles y se
enumeran todos los F_X con hasta ocho inserciones.
Los pesos de las fuentes posibles son exactamente
los 75 singletes visibles. Dos singletes adicionales
son incompatibles con el conjunto fijado; quedan 73
posibles. La búsqueda divide las inserciones en
bloques de hasta cuatro (meet-in-the-middle) y
conserva gauge/giro/R y H/Cartan/OPE.

| grado W | candidatos gauge/giro/R | pasa H/Cartan/OPE | máscaras mínimas acumuladas |
|---|---:|---:|---:|
| 2,3 | 0 | 0 | 0 |
| 4 | 144 | 144 | 108 |
| 5 | 555 | 555 | 660 |
| 6 | 0 | 0 | 660 |
| 7 | 9684 | 9684 | 3864 |
| 8 | 5591 | 5555 | 5248 |
| 9 | 0 | 0 | 5248 |

Son cuentas de fuentes orientadas (un mismo
monomio W puede dar varias derivadas).
Las 5248 máscaras irredundantes, después de quitar
las inserciones forzadas, tienen tamaños
2(108),3(12),4(3816),5(1204),6(108).
Son todas para este conjunto forzado y estas reglas
hasta grado 9, no para el modelo sin restricciones.

## 4. Los grados 4 y 5: amplitudes físicas, no sólo criba

Las 144 fuentes cuárticas corresponden a **36
monomios W distintos**. Para todos se encuentra una
elección de imágenes con un solo bloque:
- 27 con los Gram asimétricos de la [identidad F–masa](OPUS-B-U-CUARTICO-F.md),
  cuya integral es la mitad de la beta simétrica positiva;
- 9 con Gram derecho igual al izquierdo y corte
  mínimo 7/3>2, integral positiva convergente.

Las 555 fuentes quínticas corresponden a **111
monomios W distintos**. Para cada uno se verifica
una elección de dos fermiones y un escalar fijo
en la que sólo contribuye un bloque; su Gram
derecho coincide con el izquierdo, corte mínimo
7/3 y coeficientes de corrientes D4/A2 no nulos.
La integral diagonal converge y es estrictamente
positiva. Así los 147 monomios de W de grados 4/5
tienen coeficientes físicos no nulos; no se puede
eliminar su efecto apelando sólo a un posible
veto de correlador. No se excluyen cancelaciones
entre monomios de una misma fuente F.

En grado 7 hay 1674 monomios distintos:
1134 tienen corte mínimo 4/3, 216 de 7/3,
216 de 2, 72 de 1 y 36 de 0. En los 216
con todos los cortes >2 no se ha hallado
la prueba simple de un bloque diagonal único:
el número mínimo de bloques es 4 o 6. Se
requieren fases e integrales de varios bloques;
no se afirma su no nulidad.

## 5. Búsqueda adaptativa y alcance

En los problemas MILP se imponen los cortes
de soporte, pares de raíz, FI, los cuatro
singletes imprescindibles y al menos uno de
los 54 quínticos u reales. Las magnitudes
numéricas se limitan a una caja [1/16,200]
para campos activos en unidades FI; los
testigos finales de D se comprobarían
exactamente. La ausencia de una solución del
optimizador no es un no-go matemático. Se
rechaza un soporte si contiene cualquier
fuente gauge/giro/R, aun si luego H/Cartan
podría vetarla: el objetivo es planitud por
reglas estrictas, no cancelaciones.

En los barridos adaptativos iniciados con
máscaras hasta grado 5 aparecieron fuentes
de grado 7; con máscaras globales hasta grado
7, fuentes de grado 8. Ninguna dirección
D/F que levante dos pares u se ha certificado
todavía. El paso siguiente es reducir el
problema por simetrías de los 54 quínticos
y cortar a partir de las fuentes explícitas,
o estudiar sus coeficientes físicos.

Reproductores: `opus_model_b_semigroup.py`
(ahora extrae testigos exactos),
`opus_model_b_global_fcuts.py` (enumeración
hasta grado 9 y 147 pruebas físicas),
`opus_model_b_u2_adaptive.py` (búsqueda
iterativa acotada). Pin src de Opus 397ee03.
Pruebas dirigidas y lint; no CI completo.

**Continuación de esta misma sesión:** [prueba exacta de no-go para la clase estricta](OPUS-B-U2-NOGO-ESTRICTO.md), que supera la mera búsqueda MILP.
