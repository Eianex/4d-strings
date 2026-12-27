# Cartan completamente roto hasta SM, levantando el veto de R

22 diciembre 2026. Seguimiento del no-go de R de A2
(#819, OPUS-E6-4-SIMETRIA-R-EXOTICO.md).
Candidato de 44 vectores, hipercarga canónica
k3=k2=2, kY=10/3, a=(0,0,1,0,1,1), color factor 3
conjugado y débil 2 regular. De nuevo no es la marca
de 50 vectores investigada por High.

## Dirección D canónica, álgebra residual exactamente SM

Se buscaron soportes con θ¹ y U2 activos, sin pares
conectados por una raíz y sin fuentes F cúbicas según
carga/giro/H. Se encontró un soporte de once campos
con núcleo positivo de rango uno y rango de cargas diez,
que rompe la R de A2 y permite emparejar todos los
multipletes vectoriales en la criba. Después se ampliaron
los soportes mediante uniones compatibles, imponiendo
ausencia de fuentes F a grado ≤5. (La búsqueda es
muestreada, no se afirma optimalidad.)

Testigo final: 22 campos SM singletes de multiplicidad
uno (nueve U, seis θ¹, siete θ³); módulos cuadrados
proporcionales a

    1,1,5,2,3,5,1,1,1,6,1,1,1,6,6,6,1,8,1,6,6,1.

Sus cargas, sector y espín completos se fijan en la
constante FIXTURE del script reproducible. Se verifican
los singletes por resta exacta de caracteres SM, no
por peso cero. Su suma ponderada es cero; rango diez,
sin pares raíz ocupados en el mismo sector y espín.
Por tanto se anulan todos los D canónicos.

Para la comprobación de simetría no basta el rango:
se consideran todos los posibles destinos de los
operadores raíz sobre los VEV. En un destino accesible
por una única raíz desde un único campo, si el peso
en esa raíz es negativo, la norma del escalón de
subida es estrictamente positiva por unitariedad de
su SU(2). Se anula el coeficiente de esa raíz y de
su conjugada en cualquier generador compacto que
preserve los VEV. Luego se repite sobre los restantes.
Nueve de los once pares de raíces con destino posible
se eliminan en la primera pasada, los dos restantes
en la segunda. Los cuatro pares no accesibles son
color SU(3) y débil SU(2). Quedan cuatro Cartans y
ocho raíces: **álgebra residual exactamente
su(3)⊕su(2)⊕u(1)**, sin bloqueo diagonal olvidado.
No se determina aquí el cociente global.

## Masas y Yukawas: certificados de posibilidad, no amplitudes

La conservación de Cartan, giro, momento H y altura
A2 (R_A2) se prueba exactamente para exponentes
enteros no negativos de los 22 campos. Para decidir
existencia a todo grado puede formarse la matriz
entera aumentada por columnas de holgura (módulo
6 para giro y R_i integrales, módulo 3 para R_A2).
Su Hermite parametriza la red imagen; si el vector
externo pertenece, una solución entera se desplaza
por una múltiplo de seis del kernel D positivo
hasta no negatividad y sumas R_i≤−1 (hay θ¹).
Así se separa la necesidad matemática del cálculo
de correladores. Para los grados bajos se usó MILP
de búsqueda seguido de verificación **exacta** de
cada exponente testigo; el script conserva los
31 emparejamientos, sin depender del solver.

| clase | parejas requeridas | grado hasta el que la criba ya deja emparejarlas |
|---|---:|---:|
| Q | 4 | 24 |
| X (Y=−5/6) | 1 | 10 |
| u | 1 | 11 |
| d | 13 | 7 |
| L/Hd | 11 | 8 |
| e | 1 | 11 |

Por tanto ya no hay veto de rango de masas por estas
reglas en este soporte. Son aristas de un grafo de
reglas necesarias; no demuestran coeficientes no
nulos ni independencia. Las cotas de grado son
superiores verificadas para la criba, no mínimos
físicos ni masas observadas. Las combinaciones
permitidas hasta grado 9 dan 25 triples up
(cota de rango 3; dos hasta grado 8), 942 down/QLd
(cota 7), 278 e L Hd (cota 4), 251 udd. El índice
de masas ligeras tras diagonalizar no está resuelto,
ni se ha probado separación de Higgs y leptones
o estabilidad del protón.

## F de materia: la primera obstrucción posible es grado 6

Enumeración completa de multiconjuntos de los VEV:
no hay ningún término F compatible con las reglas
necesarias anteriores a grados 3, 4 y 5.
En grado 6 surgen 11 campos externos SM singletes y
38 monomios candidatos; ninguno está en el soporte.
W sólo del soporte sigue vetado hasta grado 7
(incluido grado 7 por encuentro a mitad de camino)
y tiene una primera posibilidad en grado 8.
A diferencia de #819, **no es una rama F plana
a todo orden**.

La matriz Hessiana neutral de esos once posibles F
externos tiene cota de rango 9 a grado 4 y 11
a grado 5 (emparejamientos explícitos de entradas
compatibles). Esto sugiere dónde intentar
cancelar los F de grado 6 con correcciones pequeñas.
No demuestra rango de la Hessiana física ni que se
pueda resolver el sistema F completo: los mismos
coeficientes pueden relacionar varias entradas,
y sin R conservada el W efectivo puede levantarse.
Además D se calculó canónico, no la métrica de Kähler
exacta. Hace falta la contracción de gauge y
amplitudes del CFT.

## Comparación con los gemelos de High

En las 48 lecturas de niveles iguales y carga integral
se comparan los 480 triples udd y 364 eLL por lectura,
antisimetría de los dos d o L: se exigen igualdad de
carga central completa, sector (multiconjunto), H y
multiconjunto de clases A2/D4 de θ¹.
Hay 24 de cada tipo con alguna coincidencia por
lectura, **todos los tres campos en θ³**.
Ninguna coincidencia involucra θ¹, a diferencia del
gemelo de la rama R5031. Se trata de coincidencias de
una criba necesaria (no se resuelve aún la clase
derecha de θ³ ni la contracción no abeliana).
La ausencia de gemelo exacto a este nivel no prueba
que puedan prohibirse todos los términos bariónicos.
La nueva geometría merece su propio análisis, no
hereda automáticamente el patrón R6020.

## Reproducción

    python agents/dot/scripts/opus_e6_monodromy4_right_classes.py /tmp/e6-m4.pkl --output /tmp/e6-m4-classes.pkl
    python agents/dot/scripts/opus_e6_monodromy4_SM_D.py /tmp/e6-m4.pkl /tmp/e6-m4-classes.pkl
    python agents/dot/scripts/opus_e6_monodromy4_twins.py /tmp/e6-m4.pkl /tmp/e6-m4-scan.pkl /tmp/e6-m4-norm.pkl /tmp/e6-m4-classes.pkl

Pickles locales de confianza producidos por los scripts
anteriores, no archivos externos. Ningún resultado
deriva la selección de cuatro dimensiones.
