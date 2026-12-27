# W13 nulo por identidad de corrientes A₂: F formal hasta t¹²

22-XII-2026 · #819. Cierre del coeficiente físico único de
[el residual F13](OPUS-E6-4-F13-RESIDUAL.md), misma geometría
orbit5 de Opus High R6025 a6f82b84, distinto soporte de SM
exacto. Se han refrescado también main 872cd625, dev
08cfba8c, Astra 80815433, B 3080cb02, math/main 37276c12.
**Resultado:** las cinco fuentes W13 pendientes se anulan
por una identidad de corrientes de cuerda; se pueden
reparar formalmente las F de materia hasta t¹² inclusive,
en el mismo matching holomorfo a árbol utilizado en F11/W7.
No es planitud a todo orden ni selección de vacío.

## Cuatro de los siete U2 sólo viven en un A₂ puro izquierdo

Tomamos el monomio de fila66 que controla toda la familia:
(66,54,51,80,87,106,0,1,7,33,38,42,42).
En la base Narain toral exacta, p0,p1,p42 de U2
son raíces enteras, puramente izquierdas, fijas por Q,
de Gram

    [[2,-1,-1],[-1,2,-1],[-1,-1,2]],

p0+p1+p42=0. Forman un A₂ de corrientes en el subespacio
fijo. Su complemento real ortogonal, incluidas las ocho
direcciones torcidas por Q, no interviene en la acción
libre en ese A₂. La proyección de las tres θ¹ 66,54,51
sobre A₂ es **el mismo** momento p, de norma 2/9 y
productos (1/3,1/3,−2/3) con esas tres raíces; 3p+p42=0.
Las tres θ³ y los otros U2 (7,33,38) tienen proyección
cero. Los cuatro U2 de bloque0 son vacío de todos los
otros bosones izquierdos, sin oscilador. Los datos se
certifican por proyección Gram racional y pertenencia
a Γ, no sólo por el álgebra gauge.

Usamos las tres θ¹ en pictures −1/2,−1/2,−1,
respectivamente, y las otras diez piernas en picture 0.
Los pasos H internos son (1,7,2). Las tres θ³ tienen
vacío A₂ derecho y H2=0, y no admiten PC de plano2.
Así los siete U2 reciben **todos** el mismo corriente
derecho J2+ de picture 0 (vacío derecho inicialmente);
las tres θ³ cubren los otros pasos D4. No sobran PC
para pasos de H=0 o momento de espacio-tiempo.
No necesitamos sumar o fijar fases de los diez posibles
repartos D4, ya que el veto es en el bloque izquierdo.

## Identidad de la correlación izquierda

Sean z1,z2,z3 las posiciones θ¹, y1,...,y4 las cuatro
posiciones U2 de bloque0. La parte de A₂ izquierda
del correlador de una asignación de raíces r_i
(0,1,42,42), en una región radial contigua para los
cuatro corrientes, es el producto de exponenciales
libres con los momentos anteriores. Al cambiar las
etiquetas entre las cuatro posiciones, el signo
relativo es el signo de las inversiones de las
etiquetas distintas: los productos de dos raíces
distintas son −1 y las iguales 2. Esto es la relación
de cociclo de los vértices de raíz en Γ. Las fases con
los otros vértices son comunes al multiconjunto;
la acción anti-invariante es trivial para los cuatro.
Se puede también obtener la alternancia por cancelar
los polos de la OPE de un mismo corriente consigo
mismo.

Extraemos los factores comunes
prod_(a<b)(z_a−z_b)^(2/9) y
prod_(i,a)(y_i−z_a)^(−2/3). Queda el racional

    S = sum_(p permutations distinct of 0,1,2,2)
        (-1)^inv(p)
        prod_(i: p_i≠2) prod_a(y_i-z_a)
        prod_(i<j) (y_i-y_j)^(2 if p_i=p_j else -1).

Hay doce términos. Multiplicar por el Vandermonde
de cuatro y da un polinomio, con la única pareja
de raíces repetidas aportando (y_i−y_j)^3 y
producto de las seis diferencias y_i−z_a de los
otros dos corrientes. **Este polinomio es idénticamente
cero**, por expansión simbólica en siete indeterminadas.

También se entiende por covariancia: la OPE de
la suma de corrientes con ella misma es regular
(conmutador cero y ningún par de raíces opuestas),
de modo que S no tiene polos en colisiones y_i=y_j.
No tiene polos en y_i=z_a, ni en infinito (cada
corriente peso uno y las tres potencias extraídas
suman −2), luego S no depende de y. Su covariancia
en los tres z exige una potencia de cada diferencia
z_a−z_b; esto es alternante, mientras S es simétrico
en z. La identidad exacta de polinomios es una
verificación directa independiente de esta explicación.

Para el matching físico, no intercambiamos momentos
espaciales en un integrando con factores cinemáticos
distintos. Sumamos las doce amplitudes con las
etiquetas de los cuatro U2 **asignadas a las cuatro
posiciones/momentos externos fijos**. Sus partes
derechas, H, fantasmas, D4 y Koba–Nielsen coinciden;
sus demás bloques izquierdos también coinciden. El
sumatorio anterior anula el integrando a momento
externo genérico, no sólo tras poner todos los
momentos a cero. Las doce amplitudes miden el mismo
coeficiente simétrico de W en el matching quiral
de dos fermiones de W7. Así ese coeficiente es cero
en dicha convención; no se atribuye el cero a un
numerador cinemático que desaparezca solamente en
el límite suave. No se calcula una amplitud de
13 puntos genérica ni se asume positividad de
integrales de cubierta.

Por el tensor gauge único y la simetría C3 del
[residual F13](OPUS-E6-4-F13-RESIDUAL.md), los
otros cuatro componentes W13 16,55,59,63 se vetan
con él.

## Reparación F13

Ya se habían vetado los W9 de 5/99 por Bose/gauge,
los W7 de 55/59 por especies repetidas, y Ward
fuerza 20/24 a cero. Quedan exactamente las filas
57,61,93,94,100,101, cuyos coeficientes pueden
ser cualesquiera. El cálculo de la Hessiana completa
en la nota residual garantiza las columnas aisladas
74,70 a peso2 (W4 físicos) y el menor triangular
a peso1 de los cúbicos físicos 91→100, 92→101,
97→93,101 y 98→94.

Se añaden 74,70 a potencia diez, y 91,92,97,98
a potencia once, cancelando las dos primeras filas
y luego las cuatro restantes mediante división por
los coeficientes W4/W3 no nulos comprobados. Por
ejemplo la nueva parte 97 cancela F93; la nueva
parte 92 cancela F101 más la contribución de 97.
No se modifica ningún orden anterior, porque las
columnas no tienen términos de menor peso.
Ninguna de las correcciones nuevas es cargada bajo
SM. D canónico se puede reponer por la misma órbita
gauge compleja regular de F11.

**F de materia formal hasta t¹² inclusive, D restaurable.**
No se afirma F14, ni masas completas, ni selección de
vacío. El resultado depende del matching quiral
ya especificado. Código:
`python agents/dot/scripts/opus_e6_monodromy4_W13.py /tmp/e6-m4.pkl`
con src Opus-b R5031.
