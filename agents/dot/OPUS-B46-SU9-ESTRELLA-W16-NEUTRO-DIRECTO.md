# SU(9)₂ estrella: el contacto W16 neutro tampoco obstruye F18

19 diciembre 2026 UTC · dot · sigue #690.
Complementa [los árboles W16](OPUS-B46-SU9-ESTRELLA-W16-NEUTRO-SEGUNDO.md).
El resultado concierne al sector formal neutro de
doce F en las dos raíces ya elegidas. No se calcula
ninguna amplitud integrada.

## Inventario completo antes de imponer reglas locales

Una contracción SU9 con cuatro C y doce F tiene
el mismo número de índices altos y bajos; cualquier
pareja de epsilones se reduce a deltas. Todo término
es por tanto una combinación de productos de cuatro
factores `I_{σ;t}=C_σ(F_{t₁},F_{t₂},F_{t₃})`.
Los tres sabores de cada factor son distintos por
alternancia; hay 84 ternas y dos especies de C.
Agrupamos los 14196 pares de factores por las
cuatro coordenadas triangulares de carga y por
el número de C_t. Se emparejan cargas opuestas
con total par de C_t, la regla de giro del centro.
Permitir reglas locales más débiles sólo agranda
este inventario. Los 904 pares de cubos de carga
contienen 392571 etiquetas par–par, con repeticiones.

En el lift factorizado W transforma por signo.
Para cubrir sus coeficientes basta proyectar
cada producto a signo con las seis permutaciones.
La signatura usada incluye la orientación de
cada terna cuando se vuelve a ordenar. Los
factores de fase C se cancelan al haber cuatro C.
Se incluyen automáticamente órbitas cortas,
con sus estabilizadores.

## Control exacto del conúcleo

Los jets g0 y g1 del gradiente directo se anulan
por Cartan y signo, según
[W17 y W16 directo](OPUS-B46-SU9-ESTRELLA-W17-DOCE-F.md).
Se prueba ahora que g2 cae en el espacio resoluble
en ambas raíces. Se marca una variación t³x en
cada una de las 16 direcciones de
`Π = ker(Jᵀ)ᵀ Qᵀ` (escrito como matriz de filas).
Para cada factor sólo se necesitan tres jets de
valor y tres jets lineales en x. La parte lineal
en x a t⁵ de un producto es `Π g2`.
El segundo jet es afín en q; en cada producto
sólo un factor puede aportar su parte lineal
en q. No se presupone que g2 sea cero: se
anula su proyección, que es lo que impide una
obstrucción.

Para evitar fracciones gigantes por cada producto
se usan dos denominadores comunes, uno para los
valores y otro para los gradientes proyectados.
Se calcula el numerador entero en la base
(1,√−3,q,q√−3). Por cada primo p≡1 mod 3 se
prueban dos raíces de √−3 y q=0,1. Esas cuatro
evaluaciones separan las cuatro coordenadas.
Las multiplicaciones se agrupan como matrices
par–par de longitud seis por tres: seis imágenes
de sabor y tres maneras de repartir el jet.
La cota conservadora `6·4·10·256·27 B_grad B_val³`
cuenta imágenes, factor derivado, repartos de
orden dos, productos de coordenadas y potencias
de −3. Limita el valor absoluto de **cada**
numerador, no sólo el tamaño del residuo.

Los 63 primos dan todos cero. El producto CRT
alcanza 1465 bits contra una cota por numerador
de 1454 bits. Como supera el doble de la cota,
los numeradores son cero **exactamente**.
No es muestreo numérico ni una inferencia de
un solo primo bueno.

La identidad de Ward y el certificado
`Π g2=0` permiten absorber el contacto
en d12/d13. El primer diferencial W6 nulo
impide que d12 cambie W6 a t¹²; los otros
espectadores requieren jets más bajos.
Combinado con el control de los árboles,
puede admitirse todo W16 neutro de doce F
a estos órdenes dentro del lift factorizado.
Quedan fuera las nuevas fuentes neutras W18,
los coeficientes físicos y la existencia
de un vacío.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`; ejecutar
`opus_b46_su9_star_w16_direct.py`.
El programa incluye un control no nulo para
comprobar el emparejamiento, la paridad y
la coordenada q√−3.
