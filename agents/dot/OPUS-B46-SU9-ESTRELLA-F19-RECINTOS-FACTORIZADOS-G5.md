# W18: recintos por bloques en la fibra de ramas reales

19 diciembre 2026 UTC · dot · sigue #690. Punto físico de referencia:
Opus `8a7f6b8`. Ramas fijas $b_j=(2j-11)/20$, j=0,…,11.
La normalización y el orden A₂,C₁,A₀,C₂,C₃,C₄ son los de la
[contracción de seis ordinarios](OPUS-B46-SU9-ESTRELLA-F19-SEIS-ORDINARIOS-G5.md).
Los prefactores que sólo dependen de ramas siguen fuera del cálculo.

## El izquierdo con cuatro posiciones libres

Con $C_3=-13/10$, $C_4=-8/5$ se encierran los 3 600
coeficientes izquierdos (grados máximos 5,9,5,9). Se usan
los cuatro radios (.37,.46,.39,.49), conjugación real
(1 808 muestras independientes), determinantes Arb y DFT de
intervalos. La cota máxima observada para el radio de un
coeficiente es $1.541\cdot10^{-38}$ a 144 bits.
Al fijar también $A_0=19/10$, $C_2=29/20$, los 60
coeficientes reducidos contienen los respectivos racionales
de la prueba independiente de una sola pareja. Dos controles
fuera de malla solapan con determinantes directos.

El evaluador extendido para las dos axiales construye
menores máximos de los determinantes rectangulares,
aparta los que admiten un certificado de falta de
emparejamiento en su patrón exacto de ceros, y para el
resto usa una submatriz invertible certificada. Si su
determinante o su resolución no se pueden certificar,
calcula los menores directamente, con el polinomio
característico como respaldo de determinante. Así se
transporta el mismo par de determinantes a los 81 pares
axiales de una vez. Tres controles del bloque agrupado
solapan los recintos directos de todas las hojas.

## El derecho: perfiles de multiplicación

Se recorren una sola vez las 3 110 400 hojas del grafo
de conservación. Para una hoja, los factores que no
tocan A₂,C₁,A₀,C₂ se guardan en la constante; para cada
una de esas posiciones se guarda el vector de exponentes
de sus pares. Los cuatro productos se comparten por
vectores idénticos, sin sumar ni identificar hojas.
Los números de perfiles, en orden C₁,A₂,C₂,A₀, son
492,182 532,492,182 532. La multiplicación por las
dos axiales se mantiene en 492 máscaras exactas.

Para una pierna ordinaria i que toca un axial, las dos
orientaciones se convierten en $z_{axial}-z_i$ y
$w_{axial}-z_i$ con la misma corrección de fase para
ambos. La corrección cuadrada es +1. Cada A aporta
potencia uno que cancela el factor externo −1; los
otros C aportan cero. Las F que quedan marcan exactamente
el producto $v_S(z)v_S(w)$ con ocho ramas.

Las entradas se convierten a diádicos comprobados
antes de multiplicar. Se usa binary128, sin contracción
FP y con redondeo al más próximo. Los productos de
perfiles y la constante sólo reagrupan las mismas
potencias; con los productos de unión sobran menos
de ocho multiplicaciones adicionales por hoja.
En la suma por máscara se unen bloques binarios y
cada hoja atraviesa a lo sumo 48 sumas de dos términos.
Se conserva la cota $2^{-97} S$ por componente,
donde $S$ es la suma calculada de
$|\Re\text{hoja}|+|\Im\text{hoja}|$, incluyendo
el margen para el redondeo de $S$. Tres controles
normalizados (con las axiales fijas) solapan el
enumerador binary128 anterior que vuelve a calcular
los productos completos por posición. Esto prueba
compatibilidad de implementaciones además de conservar
todas las hojas y fases por construcción.

En concreto, con $u=2^{-113}$, la incertidumbre de
cada factor leído es a lo sumo $8u$ relativa y una
multiplicación compleja sin FMA se acota por $4u$
del producto de módulos. Hay menos de 180 pasos de
producto y conversión por hoja (se acota cada paso
por $16u$). La acumulación binaria y el cálculo de
$S$ usan menos de 50 redondeos por camino. Componer
estos presupuestos, usando la multiplicatividad del
módulo y la desigualdad triangular entre hojas, deja
la cota $2^{-97} S$ por componente. Las entradas
tienen módulos entre $2^{-64}$ y $2^{64}$; los
productos de módulos quedan en el rango normal
binary128, y el error absoluto subnormal de una
componente cancelada queda por debajo de ese
presupuesto. No se usa un error relativo de la suma
casi cancelada como si fuera el error de las hojas.

La simetría derecha reduce la cuadrícula a 675
muestras sin parejas coincidentes. En cada pareja,
una fila sin su diagonal tiene exactamente los
nodos necesarios para fijar el polinomio de grado
a lo sumo $n-2$. El modo de Fourier $n-1$, que
debe ser cero, da la diagonal. Se compone esa
regla con la DFT de bolas como una matriz fija.
Un control con polinomio disperso complejo
recupera las 2 025 entradas exactas sin usar
comparaciones en coma flotante para cerrar radios.

## Reducir el núcleo de Cauchy a recintos semilla

Para el núcleo $K_{mnpq}$ se conserva la identidad exacta

    K_(m+1,n,p,q) − K_(m,n+1,p,q) = Gram_A(m,p) · Gram_C(n,q).

Se obtiene multiplicando por $a-c$ antes de integrar; las
entradas implicadas son absolutamente integrables. La reflexión
$z\mapsto-z$ anula las entradas de suma par de grados.
Así las 2 700 entradas se recuperan de 337 semillas
(más los dos Gram) en vez de calcular cada una mediante
un recinto de borde independiente. El banco Gram comparte
los períodos entre las entradas: radios máximos observados
$1.92\cdot10^{-18}$ para A y $8.83\cdot10^{-16}$ para C.

La cuadratura de borde agrupa ahora por grado derecho p
y grado izquierdo m de A. Cada grupo comparte la proyección
de A, las primitivas y los atlas; varían los grados n y q de C.
En cada nodo, los términos son sumas de productos exteriores.
En los rectángulos de cobertura se acotan esos factores
por separado y todos se mantienen holomorfos en el
dominio requerido por la cota de Clenshaw–Curtis. No se
deduce un error de la diferencia entre mallas. Al convertir
Chebyshev para acelerar la evaluación, las incertidumbres
se mantienen en la base original y sólo se convierten
los centros. Dos semillas de control solapan con la
cuadratura en bolas evaluada entrada por entrada.

Para la contracción, el programa admite tanto propagación
directa de bolas como una expansión centrada: la derivada
de los factores de Cauchy/Gram repetidos se agrupa antes
de inflar por su error; las contribuciones de grado dos
o mayor se acotan por un producto de matrices positivas.
Estos son pasos de certificación en una fibra separada,
no una integral sobre toda la modulación de ramas.
