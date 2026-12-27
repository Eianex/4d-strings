# Dos soportes de rango ocho, y una exclusión exacta de rango nueve en una clase

22-XII-2026 · Complemento al [soporte estricto de rango siete](OPUS-E6-ORBIT0-RANK7-PHYSICAL.md).
La búsqueda MILP previa se reemplaza por una clasificación
booleana con certificados racionales y RUP. En una clase
bien delimitada se obtienen exactamente dos soportes
de rango Cartan ≥8, ambos de rango8. Los dos satisfacen
D canónica y no tienen ninguna fuente F física de
materia hasta W9. Conservan la ventaja del top W5 y
reducen el grupo residual a SM×U(1)^2. No es una
exclusión global del rango9 de órbita0 ni un vacío
a todos los órdenes.

## Hipótesis de la clasificación

Usamos la misma lectura kY=10/3 de la órbita0:
C color conjugado, B débil, A familia. Los 69 singletes
SM corresponden a 65 tipos componente–etiqueta. Se
excluyen los seis singletes del SU(3) débil con T8>0:
todos los demás candidatos tienen T8≥0, luego D débil
prohíbe un valor positivo en cualquiera de ellos.

Fijamos los cinco componentes testigo de la primera
dirección W5 ligera: F30=(-1,0), F31=(0,1), F35=(-1,0),
A53=(2,-1) y A54=Cartan diag(1,1,-2) débil.
Se apagan los tres tipos de U3 (14,15,16) que
podrían invertir la proyección cúbica de Q, y el
singlete oscilatorio θ³=47. Es una elección de
sector de la búsqueda, no una imposición física.
Quedan 49 variables booleanas. Dentro del mismo
multiplete se prohíben dos pesos cuya diferencia
sea una raíz (suficiente para D de raíces, no
necesario para D general). No se exige cota al
cociente de módulos de los VEV.

La criba F estricta aquí en el certificado SAT es
la conservación componente-gauge, sector, H y PC
local a **todos los grados 3–7**. Una fuente que pase
esa criba puede ser físicamente cero; la exclusión
de rango9 se aplica a los soportes que no dejen
ni siquiera tales fuentes, y a estas hipótesis de
amplitudes/soporte, no a los que las cancelen.

## Certificado verificable

Con la matriz exacta de cargas, se dan 194 cortes
F (cada uno por un monomio cuyo campo externo y
valores esperados pasan la criba PC local).
Para D canónica, 89 cláusulas vienen de duales
racionales y sin cota de módulos: existe un vector y
con y·q_j>0 para un campo, de modo que si se activa
ese campo debe activarse al menos uno con y·q<0.
Se verifican todos los signos de y·q aritméticamente.
Hay 13 cláusulas de rango: a un soporte de rango<8
se le obliga a activar alguna columna fuera de su
espacio racional. Se excluyen las dos asignaciones
explícitas de rango8 después de obtener y verificar
cada una. Un certificado RUP de 134 cláusulas,
incluida la vacía, prueba insatisfacibilidad del
resto. El verificador no llama a optimizadores ni
a un solver SAT y reconstruye todas las cláusulas
a partir de las cargas y los testigos.

Los dos soportes resultantes son:

| mi | peso familiar A, I | peso familiar A, II | módulo² I | módulo² II |
|---:|:---:|:---:|---:|---:|
| 10 | 0 | 0 | 1 | 1 |
| 11 | 0 | 0 | 1 | 1 |
| 28 | (-1,0) | (-1,0) | 1 | 1 |
| 29 | (1,-1) | (-1,0) | 2 | 2 |
| 30 | (-1,0) | (-1,0) | 2 | 2 |
| 31 | (0,1) | (0,1) | 1 | 1 |
| 32 | (-1,0) | (-1,0) | 1 | 1 |
| 34 | (0,1) | (0,1) | 1 | 1 |
| 35 | (-1,0) | (-1,0) | 1 | 1 |
| 53 | (-1,2) | (-1,2) | 1 | 1 |
| 53 | (2,-1) | (2,-1) | 2 | 4 |
| 54 | Cartan B | Cartan B | 1 | 1 |

La matriz de Cartan tiene rango8, todos los módulos
son positivos y la suma de las D canónicas es cero.
Las dos raíces del adjunto familiar difieren por
(-3,3), no una raíz, por lo que también satisfacen
D de raíces sin usar cancelaciones con otros
multipletes. El grupo residual es SU(3)×SU(2)×U(1)^3
(Y más dos U(1) extra).

## Las únicas fuentes y el grado nueve

Las dos redes aumentadas (6q, sector, R3,R6, con
sus períodos) son iguales. Exactamente tres tipos
de fuente entre los 65 singletes pueden completarse
en esa red: N0 mi0, N50 mi45 y N51 mi46.
Cada solución entera no negativa para una fuente
y hasta grado9 se enumera mediante la resolución
afín exacta de Xn=-q: los parámetros libres son
coordenadas de n, y la suma de n está acotada
por ocho. Se comprueba sector/R3/R6 para todos.

En ambos soportes existe **una sola** fuente
de grado 3 a 9 que pasa esas condiciones:
W8, fila mi45, monomio
(28,32,35,45,53,53,53,54).
Todos los campos son singletes de SU(3) débil
salvo el adjunto mi54, que aparece una sola vez.
No hay invariante gauge: se exigiría tr(8B)=0.
Por ello el coeficiente físico es cero y la
planitud F de materia se extiende a W9 sin
cancelar fuerzas. A grado10 quedan fuentes
posibles; no hemos demostrado su no nulidad
ni las hemos reparado. Es un resultado de
orden finito, distinto del rango7 estricto.

## Masa de Q y Yukawas

Para el primer soporte, seguimos teniendo Q y D
de θ³ masivos con Tbar por las constantes cúbicas
físicas de 53/54. El adjunto familiar es ahora
suma de las dos raíces simples, nilpotente;
la matriz líder bI+aE_α1+cE_α2 tiene rango3.
El Q de U1 no tiene entradas cúbicas de masa.
Los u de θ¹ no tienen conjugado, sus seis d
antiquarks no tienen masas con D permitidas,
las 5×8 parejas de dobletes y 5×2 singletes
cargados siguen sin términos de masa por la red.

La colección de 72 amplitudes permite demostrar
dos menores de rango2 a orden t², sin suponer
fases relativas:

- Con Hu40, las filas Q(0,-1),Q(-1,1) y las
  columnas u19,u20 tienen monomio único con los
  factores W5 (20,40,29,53,3) y
  (19,40,30,53,3), usando respectivamente
  las raíces α2 y α1 del adjunto 53.
- Con la mezcla Hd36,37 el menor de esas dos
  filas y las columnas d18,d21 tiene dos
  factores (21,37,34,54,3) y
  (18,36,35,53,3), monomio único.

Son acoplamientos de materia ligera en la
expansión de los valores propuestos, no todavía
un vacío exacto (F de grado≥10 pendiente).
La red aumentada veta udd,uude,QQQL,QQD,LLe
de materia ligera a todo orden holomorfo;
hay 27 ueD y 54 QLd candidatos de carga/etiqueta,
no amplitudes calculadas aquí. No se cubre
SUSY rota, intercambio no holomorfo ni
resolución de los exóticos.

Reproducción desde las fuentes High pin 94bcbb8:

    PYTHONPATH=/ruta/high/src:/ruta/high/agents/opus-5.5-high/scripts \
      python agents/dot/scripts/opus_e6_orbit0_rank8_cert.py

Certificado independiente:
`agents/dot/data/opus_e6_orbit0_rank8_certificate.json.gz`.
