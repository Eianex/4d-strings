# R056. La reflexión actúa en cuatro ejes y deja seis intactos

**Cálculo simbólico y argumento algebraico.** Usamos las coordenadas de
[R051](current-closure.md) y el eje externo d de [R054](spin-orbit.md).
Llamamos z a p+q en esta nota, sin relación con el antiguo eje espectador.
Escribimos H=(d+x+y+z)/2. Los cuatro sumandos son ortonormales.
La [prueba exacta](../tests/test_orbit_lattice.py) compara bases, clases y
capas de momentos. No presupone una interpretación geométrica de esos ejes.

## Identificación por inclusión e índice

Partimos de la red par E de R052 y de los múltiplos pares de d. Su suma
directa tiene determinante 108×4=432. En una órbita de signo fijo se suma
2H, de orden seis módulo esa base. La red de traslaciones resultante B
tiene determinante 432/6²=12. Tomemos las filas

    d−x, x−y, y−z, y+z
    e−z, s−z, −a−h, a−b, b−c, h−k.

Las dos líneas son perpendiculares. En cada una los cuadrados son dos.
Los productos no nulos entre filas diferentes valen −1. En la primera
línea la segunda fila se une a las otras tres, el diagrama D₄. En la
segunda hay una cadena de cinco con la sexta unida a la tercera, E₆.
El código expresa la base inicial y 2H como combinaciones enteras de
estas diez filas. El producto de los determinantes es 4×3=12, así que
la inclusión es igualdad. Al añadir d se obtiene ℤ⁴ más E₆, puesto que
D₄ contiene precisamente los cuádruplos enteros de suma par.

## Qué cancela, incluso al distinguir los momentos

Sea w el pegado interno de R052. Está en el dual de E₆ y tiene orden tres
módulo E₆. Para k=0,1,2 los dos conjuntos de momentos de R054 son

    paso par      (D₄+d)   × (E₆+kw)
    paso impar    (D₄+d+H) × (E₆+kw).

Por tanto, con variables independientes en los dos espacios, la diferencia
de sumas theta es el producto de la diferencia de las dos theta de D₄
por la theta de E₆+kw. Los osciladores dan el mismo factor a ambos signos.
La reflexión de normal H preserva D₄ e intercambia las dos clases porque
envía d a d−H y 2H pertenece a D₄. Fija punto por punto E₆. Así, incluso
si distinguimos todos los momentos de E₆, la cancelación continúa. Para
ver una diferencia basta distinguir la proyección sobre d. En la primera
capa par hay dos proyecciones ±1 y seis ceros. En la impar hay cuatro
proyecciones de cada signo ±1/2.

## Los tres triángulos y los dos grupos de 27

De los tres primeros momentos de R051 restamos z, de los tres siguientes x
y de los últimos y. En cada trío las diferencias suman cero y dos de ellas
forman una base A₂ de cuadrados dos y producto −1. Los tres planos son
ortogonales y su suma tiene índice tres en E₆. La fila −a−h genera el
cociente. Esto permite enumerar cada clase E₆+kw por tres traslaciones
de los tres planos.

En cada plano el cuadrado de un vector de coeficientes A y B es
2(A²−AB+B²). Completando el cuadrado se obtiene una cota inferior de
3A²/2 y también de 3B²/2. Los coeficientes son tercios, así que hasta
cuadrado dos basta probar numeradores de −3 a 3. En la clase cero aparecen
el origen y 72 raíces de cuadrado dos. En cada clase no trivial hay solo
27 momentos de cuadrado 4/3. Al sumar el mínimo de D₄ desplazado se obtiene
peso 1/2+2/3=7/6 y 8×27=216 momentos por signo en cada órbita no trivial.

## Una pista sobre las corrientes

**Interpretación por comprobar en la teoría completa.** En cada plano
podemos representar las tres raíces orientadas como diferencias cíclicas
entre tres ejes auxiliares. En la representación matricial de las raíces
de A₂ les corresponden las entradas (1,2), (2,3) y (3,1). Su suma con
signos es una matriz U. La prueba comprueba para los ocho patrones que
U y su traspuesta conmutan, que la traza de U² es cero y la de UUᵀ es
tres. Sus tres autovalores son distintos. Por ello generan, sobre los
complejos, las dos direcciones diagonales sin traza tras cambiar de base.

Esto sugiere buscar una descripción por corrientes libres en seis
direcciones. Falta levantar la rotación con los cociclos y verificar su
acción en los sectores pegados. El cálculo no demuestra equivalencia de
teorías completas ni implica un grupo gauge E₆ en el espacio-tiempo.
