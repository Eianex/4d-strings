# CC completo en ordinarios; cinco soportes en unidades comunes

21 diciembre 2026 UTC · dot · #690 · pin físico `8a7f6b8`.
La fibra de \(S=T\cup\{3,7\}\), \(T=(0,2,5)\), es no nula
tras los seis ordinarios y la forma en el mismo testigo de nueve
ramas que X/Y, CCAA y AA. En la proyección común, los **cinco**
términos con coeficiente positivo no se anulan. No se asignan
los signos del empalme, no se integran aquí las nueve ramas y
no se infiere que el residuo total W18 sea no nulo.

## Dos identidades sin fijar las ramas exteriores

Para AA el alternante se conserva con **todas** las variables
exteriores libres. A nivel \(q^{-10}\), al reunir diferencias
repetidas ya colapsadas al nodo y suprimir factores de
exponente cero, la diferencia de los coeficientes interiores
\(\alpha-\beta\) se anula clave por clave. Había 162 claves
antes de borrar potencias cero, y en 108 de ellas las dos
entradas parecían distintas. La igualdad final no depende
de la elección del testigo numérico de AA.

Para CC se usa la base de cuatro polinomios derechos de la
[reducción de forma](OPUS-B46-SU9-ESTRELLA-F19-DOBLE-C-MOMENTOS.md).
En el grado derecho cuatro, las 184 437 hojas del líder
admitidas por el DAG tienen un solo grupo de prefijos:
**mismo estado** y **mismo monomio cruzado firmado para
cada opción exterior**. Se certifica esto antes de elegir
las ramas exteriores: cada factor tiene parte entera +1
o −1, por lo que sustituir cada módulo exterior por 2 en
las tablas cruzadas codifica de forma inyectiva su exponente
entero desplazado y su signo. Las aristas completamente
exteriores no entran en la clave y se ponen a 1 en este
control. El producto total con el exterior se repone después.

En Q(√−3), el vector interno de ese grupo, hasta la unidad
racional positiva \(1/49358138940850176\), es

    (-1+√−3, -1-√−3, -1-√−3, 2).

Así \(r_1-r_2=0\) es una identidad del líder en derecha,
no una cancelación numérica en la malla. La comparación
con el motor GMP directo usa cuatro formas y verifica
el número de hojas y las dos coordenadas enteras.

## Integración de los cuatro ordinarios exteriores de CC

A izquierda el coeficiente crudo es \(q^{-6}\), con
histograma \((-6:216,-5:144,-4:120,-3:144)\), y da
108 patrones de Laurent en las dos bases interiores.
Los dos A exteriores se normalizan retirando peso
tal que la suma de potencias por variable es 5
(nueve ramas y el nodo 0). Los dos C axiales retiran 8.
Una inserción de peso uno cae como \(z^{-2}\): los
grados regulares son a lo sumo 3 y 6 respectivamente.
Al llegar al nodo, cada A puede activar un par cruzado
y por tanto un polo simple a izquierda. El piso de
CCAA prohíbe el polo doble simultáneo. Los A no
tienen ahí polo a derecha y los axiales no lo tienen
en ninguno de los dos bloques. Los pares exteriores
usan los pisos adaptados para retirar las potencias
comunes; las bases de los axiales son simétricas.

La reconstrucción racional usa \(5^2\cdot28=700\)
puntos a izquierda y \(4^2\cdot28=448\) a derecha.
Se guardan cuatro controles adicionales, fuera de
malla en cada caso. Para la contracción ordinaria se
usan los Grams A y C absolutos con las diez raíces,
y la fila de polo simple del nodo para A. En unidades
reducidas, el coeficiente que multiplica \(I_K^{\rm rat}\) es

    (4.47399087806 - 8.31623887994 i) × 10^44.

En particular es no nulo sin necesidad de calcular
\(I_K^{\rm rat}\) por separado. Su signo es conocido:
\(I_K^{\rm rat}<0\). Un control numérico independiente
de la misma forma plegada, con 47 392 celdas y cota
de cap menor que 0.184, da \(6264<-I_K^{\rm rat}<6267\).
El integrando es la suma de cuadrados positiva del
plegado con el peso de la norma racional.

## Fase y proyección común

El libro mayor de CC da el mismo prefactor de rama
negativo que CCAA en el testigo. Los dos controles
puntuales reconstruyen la fase desde sus factores
originales, sin reutilizar el valor ya restaurado.
En la proyección de [los cuatro soportes](OPUS-B46-SU9-ESTRELLA-F19-CUATRO-SOPORTES-UNIDAD-COMUN.md)
que mata el momento impar de CCAA, la contribución
CC vale \(c(-I_K^{\rm rat})\), con
\(c\in(2.0626,2.0628)\,10^{87}\). Es positiva.
La suma X+Y+AA+CC aporta más de \(2.99\cdot10^{92}\)
antes de añadir el término positivo de CCAA. En la
proyección rotada de X/Y el signo de CC no es el
mismo; no se usan dos proyecciones como si fueran
iguales.

### Reproducción

~~~sh
export PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1
base=agents/dot/scripts/opus_b46_su9_neutral_g5_
python "${base}double_a_exterior_left.py" --verify-global --verify
python "${base}double_c_exterior.py" --check-shell
python "${base}double_c_exterior.py"
python "${base}double_c_shape_certificate.py"
python "${base}common_units.py" --verify-cross --verify-trio --verify-cc --control-units
~~~
