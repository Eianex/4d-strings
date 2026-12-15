# R052. Qué se puede separar al intercambiar los ciclos del toro

**Cálculo simbólico y argumento algebraico.** Usamos la intersección de rango
nueve de [R051](current-closure.md), con su métrica y sus nombres de ejes.
Estudiamos caracteres de red, antes de elegir una proyección física.
Las tres pruebas de [test_spin_glue.py](../tests/test_spin_glue.py) usan
aritmética exacta. Para las convenciones de la representación de Weil véase
[arXiv:1108.0202](https://arxiv.org/abs/1108.0202).

## Las clases y el cambio de espín

Sea K la red impar de esas nueve direcciones y E su parte de cuadrado par.
El índice dos multiplica el determinante de Gram por cuatro, de 27 a 108.
Una clase es un momento del dual de E considerado módulo E. El peso reducido
Q de una clase es la mitad del cuadrado del momento módulo uno.

Escribimos p=e/3, q=f/3, J=p+q+x+y, δ=a+b+c−h−k−m y w=a+b−δ/3.
Los generadores de las clases, en este orden, son

    ρ=3J/2,   2p,   q,   w.

Sus órdenes son 4, 3, 3 y 3. La prueba comprueba pertenencia al dual y cuenta
108 residuos distintos. Los productos cruzados son enteros, por lo que para
coeficientes (r,i,j,k) el peso se suma sin términos mixtos

    Q = 3r²/8 + (2i²+j²+2k²)/3  módulo uno.

El sector impar x equivale a 2ρ. El medio flujo J/2 tiene peso 3/8 y clase
(3,1,2,0). Es importante conservar su componente de orden tres. El momento
ρ por sí solo tiene el mismo peso reducido pero pertenece a otra clase.
Por R051, J·v coincide con v² módulo dos en K. Así, rodear J/2 con un
momento v produce el signo de su paridad.

## Dos operaciones sobre el toro

Para las funciones theta de E divididas por la novena potencia de eta,
el intercambio S de ciclos es la transformada de Fourier con núcleo
exp(−2πi B)/√108. Aquí B es el producto escalar módulo uno obtenido
polarizando Q. El giro T da exp(2πi Q) por una fase común exp(−2πi·9/24).
Usamos etiquetas formales aunque dos funciones sin fuentes puedan coincidir.

En el factor de orden cuatro llamamos Xᵣ a cada etiqueta. Tomamos las
combinaciones A=X₀+X₂, B₀=X₀−X₂, C=X₁+X₃ y F=X₁−X₃. En este factor
S conserva A, intercambia B₀ y C y multiplica F por la unidad imaginaria.
T, sin fase común, intercambia A y B₀ y multiplica C y F por exp(3πi/4).
Quedan una órbita de tres y otra de una, salvo fases. Simultáneamente actúan
las tres transformadas ternarias y sus fases. Cada transformada es unitaria
porque los tres caracteres de una frecuencia no nula suman cero.

En particular, la suma diagonal de módulos cuadrados de los 108 caracteres
es modularmente invariante. Esto construye una opción bosónica para E.
No establece una suma física de espines para la cuerda ni conserva por sí
sola la extensión impar como álgebra quiral.

## El pegado y las cuatro alternativas internas

El vector w tiene peso 2/3. Su compañero δ/3 tiene peso 1/3 en el complemento.
Ambos tienen orden tres en las partes pares correspondientes. Su suma a+b
tiene peso uno. En estos dos factores la suma sobre etiquetas iguales queda
invariante por T y por S. En efecto, para etiquetas de salida i,j la suma
de Fourier sobre n=0,1,2 es la de exp(−2πi n(4i+2j)/3) dividida por tres.
Vale uno si i=j y cero en otro caso. En cambio, conservar solo el cero
de w genera las tres etiquetas al aplicar S. Esto concierne al factor ternario,
sin prescribir cómo acoplar las paridades del complemento.

¿Puede w incorporarse sin compañero externo? Por sí solo falla T.
Una extensión par interna de índice tres requiere una recta de peso entero.
En coordenadas de (2p,q,w), salvo cambiar el signo, hay exactamente cuatro

    (0,1,1), (0,1,2), (1,1,0), (1,2,0).

Solo la última tiene producto entero con J/2. Podemos representarla por
2p−q, de peso uno y carga cero. Los productos con p y q son 2/3 y −2/3.
Por ello ambos dejan de ser sectores locales individuales del álgebra
extendida, mientras que p+q sigue siendo local. Esto limita esta extensión
concreta. Fases externas o sectores torcidos podrían cambiar la conclusión.

## Por qué trece se comporta de otra manera

En el plano de trece filas de R051 están x,y y los cuatro semivectores
ortogonales del bloque final. Son seis vectores unitarios de la red impar.
Una carga que reproduzca la paridad debe tener proyección entera impar sobre
cada uno. La suma de los cuadrados de esas proyecciones exige norma cuadrada
al menos seis. La corriente de carga de un álgebra N=2 con carga central
trece tiene norma cuadrada 13/3, menor que seis. Es imposible imponer esa
identificación en toda la intersección de trece, incluso cambiando la
orientación de la corriente. El cierre local de R051 sigue siendo válido.

**Límite.** El criterio de paridad interna es adicional. No se han clasificado
otros planos ni extensiones con carga externa. Falta comparar la suma de
espines con los grados de libertad del espacio-tiempo y los fantasmas.
