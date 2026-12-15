# R067 · De los desplazamientos a un índice con todas las cargas

Comprobado por código con enteros y racionales en
`tests/test_orbit_twist.py`, pruebas `test_shift_orbits` y
`test_order_three_weight_index`. Partimos de [R065](shift-screen.md).

## Simetrías del recuento

Sea L la red de raíces de E₆ con matriz de Gram G en la base de R058.
Escribimos A = a/6 y representamos a módulo 6L por seis dígitos.
Cada reflexión simple resta a la coordenada i el producto escalar de
a con la raíz simple i. Cerramos bajo las seis reflexiones hasta agotar
los 6 804 residuos con a² divisible por 12. Para cada raíz α, su fase
en sextos es α·a módulo 6. Las reflexiones permutan las raíces.

| Representantes en orden de traslación central | Tamaño por órbita | Estabilizador | Raíces de fase cero | Recuentos por fase de 0 a 5 |
|---|---:|---:|---|---|
| 000000, 240240, 420420 | 1 | 51840 | E₆ | 72,0,0,0,0,0 |
| 000033, 210210, 120120 | 27 | 1920 | D₅ | 40,0,0,32,0,0 |
| 000240 | 240 | 216 | A₂³ | 18,0,27,0,27,0 |
| 000123, 001230, 000213 | 2160 | 24 | A₂ + 2A₁ | 10,12,15,8,15,12 |

El estabilizador se obtiene dividiendo el orden de Weyl 51 840 por el
tamaño de la órbita. Las raíces positivas indescomponibles dan los
rangos 6,5,6,4 y determinantes 3,4,27,12. La inversión intercambia tres
pares de órbitas y deja siete clases. Sumar 6W a a, con
W = (1,2,0,1,2,0)/3 en la red dual, preserva las fases de raíz y
cicla cada fila. Al dividir por esta acción libre sobre residuos quedan
1, 27, 80 y 2160 elementos por fila, en acuerdo con
[E3](niemeier-e6-z6ii.md). Las dos últimas filas reúnen los 6 720
residuos sin vectores internos de R065. Esta clasificación aritmética
no identifica teorías completas.

## Contraste con momento izquierdo no nulo

En la teoría simétrica el fermión transversal izquierdo ya cuesta
medio nivel. Aquí ensayamos por separado un nivel izquierdo entero
como en una izquierda bosónica. Falta completar esa teoría y probar su
consistencia modular. El índice siguiente solo mide una pareja de capas
de materia, sin osciladores.

Para 000240, recorremos los sectores k de 0 a 5 y las clases c de 0 a 2.
Tomamos p = P + kA con P en L + cW y p² = 2. A la derecha usamos la
capa espinorial de R062 de norma cuadrada uno en la clase ±c. Exigimos
igualdad módulo uno de la fase derecha y (p − kA/2)·A. Con x = 12p
y t = 12A la fase izquierda en sextos es (2x − kt)·t/48. El último
eje bosónico pesa dos. Como x² = 288, basta enumerar de −16 a 16.
Para cada p sumamos el doble de la helicidad derecha con su signo.

Ordenamos las raíces simples invariantes lexicográficamente y las
reagrupamos con índices 0,5,1,2,3,4 desde cero. Su matriz tiene tres
bloques A₂. En cada bloque T denota los pesos (1,0), (−1,1), (0,−1)
y T* sus negativos. Para el desplazamiento fermiónico −1/2 obtenemos

    I = −3 (T − T*) ⊗ (T − T*) ⊗ (T − T*).

El producto combina un peso de cada bloque y multiplica los signos.
Hay 108 pesos con +3 y 108 con −3. Cambiar a +1/2 invierte el signo
global y ambos pegados coinciden. Al restringir cualquiera de los tres
bloques al SU(2) de su primera raíz y olvidar la carga complementaria,
T y T* dan los mismos valores 1,0,−1. El índice se anula incluso
resolviendo los otros dos bloques. El tres no cuenta familias físicas.
Queda determinar qué separan las cargas abelianas y comparar con 000123.
