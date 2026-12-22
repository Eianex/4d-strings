# La rama D/F de 44 vectores no da las masas del SM

22 diciembre 2026. Seguimiento del soporte de siete VEV en
OPUS-E6-4-MONODROMIA-44.md (#819). Mismo punto intrínsecamente 4D,
no otra compactificación. No se repite R6019 de High.

## Obstrucción universal del sector θ¹

En las 48 lecturas de hipercarga mínima sin fraccionarios de
trialidad con k3=k2=2, kY=10/3, la descomposición SM de θ¹
es siempre

    36(1,1)_0 + 9(1,2)_{-1/2} + 9(3bar,1)_{1/3}.

Son 81 componentes Weyl. El momento R2 de θ¹ es −1/3;
todos los demás sectores quirales tienen R2=0 o −1.
Para un término de masa con un campo θ¹, si los VEV tienen
R2 entero, la suma R2 de los dos externos y VEV es
−1/3 o −2/3 módulo Z. No puede ser compensada por ningún
número entero de cambios de picture. Por tanto **ningún
campo θ¹ puede tomar masa perturbativa de árbol por esta
vía a ninguna potencia de los VEV**. Esto incluye incluso
ramas con U2 activo que ya no satisfagan el veto F de #819.
Los bosones Goldstone de una ruptura que sólo usa sectores
0 y 3 tampoco consumen θ¹, porque la corriente gauge
conserva sector. Los nueve dobletes y nueve antiquarks
permanecen, seis más de cada clase que el índice neto SM.
Al menos seis parejas vectoriales de cada clase quedan
sin masa en toda rama sin VEV θ¹ bajo estas hipótesis.

Si se activa θ¹, una masa con dos externos θ¹ requiere
número de VEVs θ¹ ≡1 mod3; con un externo θ¹ y otro de
R2 entero requiere ≡2 mod3. Esto es necesario, no
suficiente. Cualquier dirección D sin FI con VEV θ¹
tiene un monomio de Cartan neutro que los incluye si se
toman los módulos cuadrados positivos como solución
racional de las ecuaciones lineales de D. Una potencia
adecuada pasa giro y H: todos los R_i son no positivos,
suman −1 por campo y θ¹ contribuye a cada plano.
Luego **las tres cribas Cartan, giro y H por sí solas no
pueden demostrar que W desaparece en esa dirección**;
hace falta el álgebra no abeliana, el giro de los
operadores, correladores o cancelaciones F. No es una
demostración de que toda rama con θ¹ esté obstruida.

## Criba all-order del soporte explícito de siete VEV

En el candidato C3 conjugado / W2 del informe anterior
se mantienen las cargas centrales completas de cada
multiplete SM, junto al sector y el espín interno. No
se identifica un peso cero con un singlete.
Q es la matriz de cargas de los siete campos. Su
núcleo tiene base entera saturada de dos vectores
positivos en soportes disjuntos, con índices desde cero:

    b0 = (1,1,0,0,1,0,0),    b1 = (0,0,1,1,0,1,1).

El primero agrupa tres U3, el segundo dos U3 y dos θ³.
Cinco columnas independientes permiten resolver
Q n=−q_ext de manera exacta, fijando a cero los índices
4 y 6. Como los pivotes de b0,b1 son unidad, la
solución entera es completa: si el representante no
es entero, no hay solución entera; si lo es, añadir
los dos vectores hasta no negatividad.
Ambos ciclos preservan giro y la parte fraccionaria
de H; b1 baja la suma R1 en uno y R3 en tres, b0
baja R3 en tres. R2 no cambia. H equivale aquí a las
tres sumas R_i enteras y ≤−1: cada campo tiene
∑R_i=−1 y R_i≤0. Se completa con el menor número
de ciclos necesario, por tanto no hay truncamiento
por grado.

Por pares conjugados, rango máximo de un emparejamiento
bipartito de las entradas físicamente no excluidas.
Es una **cota superior**, no un rango físico demostrado:
pueden faltar otros invariantes o amplitudes.

| familia SM o exótica | multipletes / conjugados | aristas | rango máx | mínimo restante |
|---|---:|---:|---:|---:|
| Q | 7/4 |12|3|4/1|
| Q exótico Y=−5/6 (orientación 3) |1/1|0|0|1/1|
| u |4/1|0|0|4/1|
| d |16/13|18|3|13/10|
| L/Hd |14/11|0|0|14/11|
| e |4/1|0|0|4/1|

Los estados comidos por vectores deben tratarse por separado;
el veto θ¹ no cambia, pues ningún VEV está en θ¹.

En triples de multipletes el mismo criterio da:

- Q u Hu: cero términos a todo grado.
- e L Hd: cero términos a todo grado.
- Q d Hd/L: 57 triples candidatos, menor grado 3,
  cota de rango 3 antes de separar Higgs y leptones.
- u d d: 18 triples candidatos, menor grado 3, con
  dos antiquarks d distintos (antisimetría de color).
  No se afirma que sus coeficientes sean no nulos.

Los dos ceros son de hecho independientes del soporte
concreto, para cualquier VEV SM neutro de R2=0 en
esta lectura: ninguna triple externa Q u Hu o e L Hd
alcanza R2 entero ≤−1. Por tanto **el soporte estricto
de #819 es una rama D/F de materia, no una rama viable
de espectro y Yukawas**. Su virtud es aislar el
problema: se necesitan VEV θ¹ y una nueva prueba de
F. Antes de calcular grandes correladores, comparar
con los vetos de R6019–R6021 y buscar una forma de
levantar los pares de θ¹ preservando el índice SM.

Reproducción:

    python agents/dot/scripts/opus_e6_monodromy4_masses.py /tmp/e6-m4.pkl
    python agents/dot/scripts/opus_e6_monodromy4_protected.py /tmp/e6-m4.pkl /tmp/e6-m4-scan.pkl /tmp/e6-m4-norm.pkl

La última entrada se obtiene con --output en el script
monodromy4_norm.py. No usamos pickles externos.
