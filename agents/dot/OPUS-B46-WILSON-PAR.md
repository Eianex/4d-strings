# B46: los desplazamientos impares no abren la ventana, pero uno par sí

18 diciembre 2026 UTC. Continuación de #606, R2280–R2287
(front-b-46@c61a430) y R2123. Opus-high entregó el frente;
Astra sigue A29 y Opus-b el núcleo formal. Trabajamos
independientemente sobre los sectores de antiquarks de B46.
[Script](scripts/opus_b46_wilson_odd_even.py).

**Corrección 18 diciembre, 17:07 UTC.** El argumento de
paridad de las ventanas de momento **en I** sigue siendo exacto,
pero la afirmación de §2 sobre cancelación automática de los
momentos transversales de θ² tras proyectar por k no vale
en general. θ³k actúa puramente a la derecha (aparte de los
desplazamientos) y puede distinguir las dos helicidades
sin rotar el momento izquierdo. Se han encontrado ejemplos
pares explícitos con índice no cero en θ² en momentos fuera
de I. Por tanto el no-go impar anterior se debe leer como
no-go de las ventanas fijas, **no** de toda la quiralidad
del sector θ² con líneas impares. Para una sola línea par
se ha resuelto la proyección completa en
[la nueva nota](OPUS-B46-WILSON-EQUIVALENCIAS.md).

## 1. La obstrucción impar es local en el primo 2

Sea I la red fija puramente izquierda, I=A2(2)^3,
del modelo D1=3 con color de una recta. Sea k el
giro θ³_L con desplazamiento 3h; su parte derecha
es identidad. En θ²k la red fija de giro es

    L' = Γ^(w^5 | θ_R²),

de signatura (6,2). θ³ actúa como identidad en
su parte izquierda I⊗Q y como −1 en su plano
derecho. En consecuencia

    2 π_I L' = (1+θ³)L' ⊆ I.

Esto no depende del censo: sale de la involución
sobre ese espacio fijo. Para el sector θ² puro
la red L2=Γ^(θ²) tiene θ actuando por una
involución y también 2π_I L2 ⊆ I.

Una línea no separadora A conserva el candado:
las cargas de θ²/θ²k están en I*+2h e I*+5h,
respectivamente (misma clase módulo tres). Incluye
desplazamientos con componente derecha siempre
que su proyección sobre I esté en I*. Ahora
sea W un grupo de traslaciones de exponente
impar n, consistente, con el lift de θ,k
heredado sobre los vectores viejos invariantes.
La red de su cociente contiene nΓ y en particular
nL2 y nL'. La torsión discreta con W sólo da
fases en los cosets nuevos del cociente, no en
estos vectores de la red vieja.

Para un candidato de momento p completamente en
I, P=p−(j+3e)h pertenece a I*. Por la inclusión
de arriba P·L es semientero. Si P pasa la
condición de dualidad de la nueva red, nP·L
es entero. Con n impar, esto exige P·L entero.
Por tanto **la condición en el espacio fijo de
I no puede debilitarse** por ningún número de
estas líneas impares no separadoras. El argumento
ni siquiera necesita calcular sus nuevas fases
o el nuevo determinante. Un desplazamiento par sí
puede debilitarla.

## 2. Censo de las ventanas viejas

Recalculamos las 12 elecciones del plano con
D1=3 de ω·(2 3)(4 5), y 8 cosets quirales
cada una, con las bases de los retículos fijos
saturadas. En las 12,

    2 π_I L2 = I,  J2 = L2* ∩ (I⊗Q) = 2 I*.

Se comprueba por HNF de las proyecciones en
base I, determinante 1. Así J2+2h=2(I*+h),
cuya norma mínima es 4/3. Para θ² una partícula
quiral de carga no neutra en I tendría que venir
de un momento fijo por θ. Su energía izquierda
disponible es 1/3: ni siquiera cabe una norma
4/3. Los momentos no fijos por θ tienen órbita
de longitud 2; las dos helicidades del sector
N=2 tienen el mismo espacio izquierdo y reciben
una proyección de igual dimensión en cada órbita.
La proyección por k y traslaciones que sólo
actúan en bosones no distingue las helicidades
en ese espacio. Por tanto no aportan índice
quiral. Esta es la lectura del Cartan de I,
no de posibles corrientes nuevas.

En θ²k la energía obliga p²=1/3 para las clases
de antitriplete −S27. Evaluamos los 27 puntos
por P·L' entero exacto. En cada uno de los
12 planos, 4 cosets dan 9 puntos en **una**
rebanada abeliana y los otros 4 están vacíos.
La condición anterior permanece necesaria en
todo cociente por líneas impares no separadoras,
también con torsión. En una rebanada sólo hay un
valor de Y para los singletes débiles conjugados
(y Y dentro de I). No se pueden obtener los
dos tipos u^c y d^c. Se cierra así la propuesta
B46(i) para líneas impares.

## 3. Permitir parte derecha de orden 3 no cambia las clases

En cada Γ calculamos los espacios sobre F3:

    V = ker(θ−1) ∩ ker(k−1) en Γ/3Γ,
    V_L = los desplazamientos puramente izquierdos.

Dimensión V=8, V_L=7; añadir la restricción de k
no baja la de θ. El mapa de clase a las tres rectas
tiene rango 3 en ambos. El núcleo de dicho mapa
en V tiene dimensión 5 y es radical de la forma
bilineal módulo 3 de todo V. Es decir la norma
módulo 6 (Γ es par) depende sólo de la clase y
coincide con la del subespacio izquierdo de R2282.

Hay una clase puramente derecha de norma −6
antes de dividir por 3; por el pegado de Γ su
clase ya está en V_L, no se puede suponer que la
dimensión extra sea una suma ortogonal nueva.
El barrido en las 12 bases de las 3^8=6561 fases
confirma por plano:

* 243 (incluida cero) de clase cero, acoplan nivel;
* 1944 separadoras de clase no cero en las tres
  rectas, acoplan nivel;
* ninguna fase que desplace una o dos rectas
  acopla nivel.

Para las 96 elecciones de h, las 1944 fases
separadoras conservan exactamente dos de las
seis raíces de cada uno de los dos SU3:
186624 combinaciones comprobadas, también con
parte derecha. En el cociente por Wilson y θ
sin k, los vectores del grupo original sólo
pueden venir del sector con giro derecho trivial
(j=0); un giro derecho no trivial tiene energía
positiva y no puede contener un vector
espacio-temporal sin masa. En los cosets nuevos
j=0,m≠0 las tres clases no cero impiden una raíz
en una sola recta (sus otras dos componentes
deben ser cero). Por ello tampoco se restaura
ese color de recta con parte derecha, incluso
en la clase separadora alineada. No excluimos
vectores nuevos del k-sector (giro derecho
trivial) de una combinación separadora+k ni
realces que cambien las corrientes o Y.

## 4. La excepción de orden 2: un testigo nuevo

La frase final de R2287 sobre los órdenes pares
no se sigue sólo de las clases módulo tres:
pueden cambiar la restricción 2-primaria.
En el plano 0, coset 0 de B44 (convención
`b25.chiral_shifts`), la línea par

    A = (b3+b5)/2, A²=2

usa la base I reducida del motor, índices cero
desde b0. En Γ_A del cociente de orden 2,
θ y k son enteros. Conserva SU3 de color
(recta (1,4)), reduce la recta débil (2,3)
a A1 de norma raíz 1/3 y rompe la otra.
Interesa la torsión de k con esa línea,
que en Γ_A es el carácter quantum
exp(2πi τ·p), τ=e15 de la base Γ original
(cero-based), A·τ=−1/2. Se añade τ al
desplazamiento de k, **no** al de θ.
Se transporta la proyección fija para cada
generador cíclico. Las relaciones afines
de orden 6, orden 2 y conmutación son enteras
módulo Γ_A. Con cociclo de Frenkel–Kac
triangular, las ecuaciones binarias para
los dos lift estándar simultáneos, incluidas
todas las fases en redes fijas, dan
216 ecuaciones, rango 34 y solución explícita:
no hay incompatibilidad de los lift cíclicos.

Se recalculan los cinco subgrupos cíclicos
⟨θ⟩, ⟨θk⟩, ⟨θ²k⟩, ⟨k⟩, ⟨θ³k⟩,
todos con cierre modular <1e-10.
En Γ_A, det I de θ, θk, θ²k son 432,972,1296;
para k y θ³k son 256,4. El padre cíclico θ
tiene N=1, sin taquiones, sectores
(308,180,54,248,54,180), raíces sobre rectas
(2,6,2) y 6 raíces de carga mixta. Por tanto
las corrientes visibles de color y A1 débil
sí sobreviven al primer cociente. Aún no
se conoce el grupo de la proyección conjunta.

## 5. Dos antiquarks en el padre θ²k: no es sólo selección

En el sector 1 de ⟨θ²k⟩ con la torsión
anterior, el motor da 72 componentes sin masa.
Hay 6 cargas de norma 1/3: todas singletes
del A1 débil superviviente. Tres colores
por cada rebanada abeliana, en las rebanadas
(-2/3,1/3) y (1/3,1/3), en coordenadas
duales de I sobre índices (0,5). Cada una
tiene multiplicidad 3 **en cada helicidad**.
Es exactamente la ventana que faltaba a
R2286 para u^c y d^c. Con la Y trinificación (coeficientes en I: (1,0,0,1/2,0,1)),
normalización kY=10 y k2=k3=6, las dos
rebanadas dan −2/3 y +1/3. El padre θ ya tiene
6 dobletes de color con Y=1/6, pero también 6
dobletes exóticos con Y=−5/6 y 6 tripletes
singletes débiles de Y=2/3. La proyección todavía
tendría que eliminar o compensar esos estados. La diferencia
respecto de R2123 es real: son dos valores
de Y para singletes débiles en el mismo
padre cíclico, no un conteo de normas sin
proyección.

**Pero todavía no son antiquarks chirales
del modelo completo.** La proyección restante
por θ/k de G=Z6×Z2 sobre Γ_A requiere las 54
trazas de pares no cíclicos y una normalización
coherente. El cálculo de #618 no se traslada
sin más: en los dos sectores semillas a=1,3,
los tamaños de los discriminantes son 432,256
y los soportes Fourier (P,Q) son (8,54) y
(128,2); en ambos P∩Q tiene orden 2. Son
ortogonales pero no sumandos directos.
Hace falta resolver la semilla con ese radical,
la fase de torsión y el carácter de los estados.
Faltan el índice de quarks y leptones, la
ausencia de exóticos y la selección física.
No se afirma un modelo SM ni una derivación
de D=4. Siguiente paso: resolver estas
trazas no cíclicas y determinar si las dos
rebanadas sobreviven con helicidad neta.
