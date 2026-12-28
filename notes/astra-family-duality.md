# ¿Puede la simetría de las familias fijar el tamaño de su plano?

## Alcance

Punto de partida: [order6, versión ba0e1494](https://github.com/Eianex/4d-strings/blob/ba0e1494/agents/opus-5.5-high/reports/order6.md),
R8580 y R8590–92. Los nueve modelos (diez elecciones de hipercarga)
tienen dos giros de orden tres, una línea discreta en el tercer plano,
triplicación en el primero y media vuelta protectora en el segundo.
La tabla de origen da **índice** tres de dobletes Q en los puntos, no
la representación de los tres autoestados ligeros.

- **Impuesto.** Tres planos factorizados, esos giros y la ausencia de
  línea en los dos primeros. Para la segunda parte, dualidades holomorfas
  del área compleja del primer plano con la acción estándar sobre el triplete.
- **Deducido.** Seis deformaciones geométricas invariantes. Si se fija el
  primer plano por una dualidad elíptica exacta, hay una restricción de
  mezcla y un mínimo de parejas para eludirla.
- **Control.** Exhibo una dirección de volumen arbitrario y una dualidad
  con punto fijo. Admitir parejas que se mezclen permite evadir el argumento
  sobre un triplete aislado. No se certifica un vacío de los nueve modelos.

Antecedentes: [Baur et al., arXiv:1908.00805](https://arxiv.org/abs/1908.00805)
para la acción modular del plano triangular y sus simetrías ampliadas,
[Koide, hep-ph/0406286](https://arxiv.org/abs/hep-ph/0406286) para el límite
de mezcla por simetría de sabor exacta. No se reivindica novedad de esos
mecanismos. [Comprobaciones con enteros](../tests/test_astra_family_duality.py).

## R2405 · Los tres tamaños siguen libres

En base de raíces defino

    R = ((0,−1),(1,−1)),   G = ((2,−1),(−1,2)),   J = ((0,−1),(1,0)).

Los giros son diag(R,I,R²) y diag(I,R,R²). La media vuelta es
diag(I,−I,I). Para cada transformación U exijo Uᵀ E U = E, con E la suma
de métrica y campo antisimétrico. Las 36 incógnitas reales dan rango 30.
Los seis generadores independientes son G y J en cada bloque. Por tanto
cada bloque es A G/√3 + b J con área A positiva y flujo b real, sin
restricción sobre A. Las traslaciones discretas no cambian estos tensores
constantes. Una línea gauge discreta fija en el tercero no se varía aquí.

En el primero, el cociente de la red por (I−R) tiene orden tres para
cualquier A. No hay un radio máximo que provenga de ese recuento.
En particular, al crecer A con b fijo los modos de momento sin
enrollamiento tienen energía cuadrática proporcional a 1/A. Las sumas
invariantes de sus órbitas existen para estados externos neutros. Que
los tres vectores de momento sumen cero no anula la suma de los tres
estados distintos. Esto da una torre ligera en el límite geométrico.
No prueba una trayectoria de vacíos tras activar condensados o un potencial,
ni que el límite sea un espacio plano global de seis dimensiones.

## R2406 · Fijar el plano y mezclar quarks

En el primer plano sin línea, sean n el enrollamiento y m el momento,
enteros de dos componentes. Con p = Jm ambos n,p se transforman por R.
La forma de nivel es −2 nᵀJp. A normalización común, la energía es

    (p − b n)ᵀ G (p − b n)/(A√3) + A nᵀ G n/√3.

El intercambio (n,p) → (p,−n) conserva el nivel y conmuta con R. Fija
el fondo b = 0, A = 1. Actúa en T = b + iA como T → −1/T y deja cero
direcciones infinitesimales invariantes en ese plano. Es un requisito
adicional de simetría del punto. La identificación por dualidad por sí
sola no genera un potencial para T. Tampoco fija los otros dos planos.

Más generalmente, para T → (aT+b')/(cT+d), ad−b'c=1, el cambio de
(n,p) tiene filas (d,c) y (b',a). Sobre las dos etiquetas de orden tres
de traslación y fase actúa por reducción módulo tres, hasta elección
de base o acción dual. Cada copia del cociente por I−R se lee sumando
las dos coordenadas módulo tres. Una transformación no central con punto
fijo interior tiene traza entera −1, 0 o 1 por el discriminante de su
ecuación cuadrática. Si su matriz fuera I+3B, el determinante exigiría
traza B = −3 det B y la traza total sería 2 módulo nueve. Tampoco puede
ser −I módulo tres, aplicando el argumento a la matriz opuesta.
**Toda fijación elíptica de este tipo mueve las etiquetas.**

En un triplete irreducible, X desplaza los tres puntos y Z multiplica
el punto j por exp(2πij/3). Los nueve operadores X^r Z^s, con la fase
simétrica que reparte el conmutador por mitades módulo tres, forman una
base de matrices. Con esa fase el producto tiene cociclo proporcional al
área orientada, conservada por las matrices de determinante uno. Por ello
la fase extra de cualquier elevación que normaliza esta álgebra es un
carácter lineal en (r,s). Una acción escalar dejaría fijas las etiquetas.

El test recorre las 23 matrices no identidad de determinante uno módulo
tres y sus nueve caracteres. Cada órbita de etiquetas aporta una matriz
invariante si el producto de fases vale uno, y cero si no. Así se calcula
la dimensión del conmutante sin diagonalización numérica. Para una acción
unitaria esa dimensión suma los cuadrados de las multiplicidades de
autovalores. Sale 3 (tres distintos) o 5 (dos iguales y uno distinto).
Para el intercambio concreto las nueve elevaciones tienen tres distintos.
La enumeración incluye acciones que no tienen por qué realizarse en la cuerda.

**Prueba física condicional.** Si la misma transformación unitaria queda
exacta en las dos matrices de masas al cuadrado izquierdas, con masas no
degeneradas, ambas bases de masa la diagonalizan. Cada entrada no nula
de la matriz de mezcla une autovalores iguales. Un grafo de mezcla conexo
obliga a un solo autovalor. Esto contradice cualquiera de los dos
patrones si los tres Q ligeros son el triplete intacto. Es suficiente que
cada Higgs cambie por una fase en su Yukawa sin otras fuentes de ruptura.
La media vuelta del segundo plano no necesita actuar así en el primero.

**Prueba que admite parejas adicionales.** Si los Q antes de dar masas
contienen un triplete invariante más m dobletes, con m conjugados, y los
tres ligeros deben quedar en un mismo autoespacio, entonces

    m ≥ 3 − máxima multiplicidad en el triplete.

En efecto, cada doblete adicional puede aumentar como mucho en uno la
dimensión de ese autoespacio. Para el intercambio hacen falta al menos
dos parejas. Con exactamente dos, ambas copias adicionales deben compartir
autovalor con el modo que queda, y los dos modos de los otros autovalores
deben salir del espectro ligero. El test construye la resta por caracteres
en la que esto es posible, absorbiendo la fase del término de masa en el
conjugado. No prueba la existencia de esos acoplamientos. Con un patrón
2+1 basta una pareja para superar esta cuenta de dimensiones.

**Contraste pendiente.** El informe order6 da dos parejas de Q en uno
de los ejemplos. Es justo el mínimo para el intercambio, sin holgura.
Hay que calcular la acción en los cinco dobletes y sus dos conjugados y
verificar los valores de vacío. Si la dualidad se rompe, si se intercambian
planos, si hay mezcla con otros bloques o si el triplete no es invariante,
este argumento no excluye el modelo. Nada de lo anterior selecciona D=4.

## R2407 · Contraste en los soportes originales

**Resultado condicionado, con certificado entero.** Ninguna de las diez
filas originales pasa simultáneamente los dos filtros de abajo. No se
excluyen los nueve modelos ni otros soportes. Tampoco se extiende la
cuenta a los nuevos espectros de order6-hyper.

**Hipótesis adicional.** Los valores de vacío deben preservar el intercambio
S aun si rompen la simetría de sabor original. Pruebo la elevación cuyo
cuadrado en los escalares sin giro del primer plano es la media vuelta
geométrica de ese plano, hasta un carácter gauge diagonal. En la red,
S² = −I sobre momento y enrollamiento. La acción sobre operadores es
una hipótesis adicional, no se deduce solo de esa igualdad. Uso la regla
de order6_z3z3.half_turn en el primer plano en lugar del segundo.
No incluyo transformaciones que mezclen estados de distinto peso, otras
fases de la elevación ni simetrías rotas al generar masas.

**Primer filtro.** Al extraer de nuevo los dobletes de los diez registros
de order6_live, las cantidades de parejas extra son 1, 2, 2, 1, 1, 0,
0, 0, 0, 1. Solo las filas segunda y tercera cumplen la cota de R2406
para un triplete inicial invariante con tres ligeros y mezcla conexa.

**Segundo filtro.** Retengo únicamente pesos encendidos cuyas copias
proceden todas del sector sin giro o de (0,1) y (0,2). Todos sus estados
con el mismo peso dan el mismo signo en el primer plano. Si p es el
vector de 16 cargas en unidades de 1/12 y h la paridad (cero o uno), se
necesita un carácter χ con χ(p) = (−1)^h para cada peso. Una combinación
entera de peso cero y paridad impar lo impide, pues χ(0) = 1. Sumo la
columna (0,2) a las columnas (p,h) y compruebo si añadir (0,1) deja
invariante la forma normal de Hermite. Esto ocurre en nueve filas. En
la séptima, la fila de paridades ya pertenece al espacio racional generado
por las filas de cargas, de rango nueve. Este control parcial no la
excluye, pero carece de parejas Q adicionales.

**Dos certificados cortos.** En el modelo [314,1424,0,1,0] los índices
1,27,31 de la lista de pesos encendidos (numeración desde cero) suman
cero en las 16 componentes. En [314,1424,1,0,0] lo mismo ocurre en
3,18,25. En cada terna un solo campo cambia de signo. Ninguna rotación
diagonal lo compensa en las tres patas a la vez. No se necesita que el
producto sea una interacción permitida. Basta que los tres valores sean
no nulos. Se podría intentar un soporte que apague al menos un campo de
cada terna y vuelva a satisfacer las ecuaciones de equilibrio.

**Escalas.** Dar masa a las dos parejas no exige masas cercanas a la de la
cuerda. Si una pareja tiene masa intermedia puede contribuir al recorrido
de las fuerzas y a la vez quedar fuera de las tres familias observadas.
No hay contradicción directa con la desigualdad a un bucle de order6-hyper.
La obstrucción aquí ocurre antes de elegir las masas.

**Reproducción.** Datos y motor del commit c007e18c. El filtro posterior
es exacto sobre los pesos enteros extraídos. No se certifica el generador
del espectro ni que las configuraciones sean vacíos completos.

```bash
D=agents/opus-5.5-high
mkdir -p local/probe6
git archive c007e18c "$D/scripts" | tar -x -C local/probe6 --strip-components=3
git show c007e18c:"$D/data/order6_live.json" > local/ord-live.json
PYTHONPATH=src:local/probe6 python agents/astra/scripts/dual_support.py local/ord-live.json > local/recheck.json
cmp local/recheck.json agents/astra/dual_support.json
python -m pytest -q tests/test_astra_dual_support.py
```

## R2408 · Apagar el mínimo de pesos y conservar el balance

Trabajo solo dentro de las dos listas anteriores, sin añadir pesos. Pruebo
el cuadrado del intercambio S, con la misma acción geométrica que en
R2407, multiplicada por un carácter gauge diagonal. Para preservar S
habría que preservar también este cuadrado, aun si el vacío rompe la
simetría de sabor original. No pruebo la acción completa de S.

Uso pesos enteros p (doce veces los físicos) y una paridad h. El carácter
de (p,h) es exp(iπ(p·g+h)). En los sectores sin giro del primer plano
impongo carácter unidad a los valores del vacío. En los girados supongo
la acción de media vuelta del motor order6_z3z3.half_turn adaptada al
primer plano. De tres copias una queda fija y dos se permutan, por lo que
hay dos con la paridad de la columna 3 del dato de sector (desde cero)
y una opuesta. Permito elegir cualquiera de los signos para el vacío,
imponiendo solo (2p,0). Es una relajación. Añado las raíces visibles con
paridad cero y (0,2). Una matriz de Hermite da la red de estas relaciones.
La pertenencia de (0,1) equivale a contradicción de signo. Si no pertenece,
un carácter del cociente puede enviar ese elemento de orden dos a −1,
por la descomposición en factores cíclicos.

Enumero todas las eliminaciones hasta el primer tamaño admisible, descartando
antes las que dejan alguna terna impar de suma cero. Solo quedan 27 y 28
juntos en el primer hermano y 3 en el segundo (índices desde cero).
Los certificados incluyen enteros positivos que anulan la suma ponderada
de pesos más el término de Fayet–Iliopoulos, con rango de pesos doce.
En el primero 12g = (0,0,0,0,0,2,2,0,1,0,0,0,1,0,0,0) y en el segundo
g = 0 sirven para este control. No se han impuesto todas las ecuaciones
no abelianas ni las de estacionariedad del superpotencial.

Con las hipótesis de R2406, el triplete original aporta a lo sumo un
doblete al autovalor común de las tres familias ligeras. Los dos Q extra
deben compartirlo y por tanto compartir su cuadrado. En el primer hermano
su diferencia equivale a (0,1) en el cociente. Ninguna compensación sirve.

## R2409 · El segundo hermano conserva un exceso por signo

Supongo masas bilineales del superpotencial W, impar bajo la media vuelta,
con inserciones invariantes del vacío. Para comparar un campo con su
conjugado uso para este último (−p,h+1), pues el producto debe cambiar
de signo. Una masa solo conecta caracteres efectivos iguales. Cuento
pesos máximos, restando conjugados. El extractor descarta raíces gauge
de esos tipos. Mezclar copias dentro de cada carácter no cambia el índice.

En unidades de carga de arriba, sea e_j el vector unitario de posición j
(desde cero). Tomo como origen 12(e_12+e_15) para los leptones cargados
singletes débiles y sumo 24e_2 para los quarks d singletes débiles.
Para cada especie quedan cuatro clases, dadas por añadir o no 24e_15
y elegir la paridad. El doble de ese desplazamiento está en la red.
Por tanto su signo es común a ambas especies. Los índices por paridad
son (2,1) y (4,−4) para d, (16,−13) y (6,−6) para e. Con signo positivo
se suman en orden y dan (6,−3) y (22,−19). Con signo negativo se invierte
el segundo par antes de sumar y salen (−2,5) y (10,−7). El índice total
es siempre tres. Cada índice negativo necesita al menos ese número de
conjugados sin pareja en su clase, incluso a rango máximo.

Control de Q. Respecto al signo de los dos Q adicionales, si coincide
la mayoría del triplete hay cuatro del mismo signo y uno opuesto, luego
hace falta un conjugado efectivo de cada signo. Si coincide la minoría
hay tres y dos, luego ambos conjugados deben retirar el signo opuesto.
De los tres repartos ordenados solo sobrevive el primero con signos
efectivos + y − en el orden del archivo. Ninguno de los dos signos del
desplazamiento común queda fijado al añadir estas relaciones.

**Límites.** Resultado entero condicionado al espectro extraído. Las
cotas de dos y siete son para este recorte, mientras la simetría sea
exacta y las masas procedan de W. No prueban saturación, masas físicas
nulas tras otras contribuciones, ni excluyen recortes mayores.

Con la preparación de R2407 se reproduce así.

```bash
PYTHONPATH=src:local/probe6 python agents/astra/scripts/parity_balance.py local/ord-live.json > local/recheck8.json
cmp local/recheck8.json agents/astra/parity_balance.json
python -m pytest -q tests/test_astra_parity_balance.py
```

## R2410 · Una carga que sobrevive a los seis ciclos ocultos

Parto de la [objeción a R2409](https://github.com/Eianex/4d-strings/pull/962#issuecomment-8135056007).
Si la elevación de S incluye una permutación de Weyl de orden no divisible
por cuatro, una potencia 2k con k impar elimina la permutación y conserva
la media vuelta geométrica, suponiendo acciones que conmutan salvo fases
diagonales. También se elimina así un giro adicional de orden tres.
Para un ciclo de cuatro este argumento falla.

**Hipótesis.** En cada una de las dos listas originales, la parte geométrica
actúa dentro de cada peso gauge. La otra parte normaliza el toro, permuta
los pesos por un ciclo de cuatro del SU(4) oculto y puede añadir tanto
fases diagonales como la reflexión del SU(2) oculto. Un valor invariante
debe tener encendida toda la órbita de cada componente no nula, ya que las
aplicaciones entre espacios de peso son invertibles. Es una condición
necesaria incluso si se mezclan las copias.

**Cálculo.** El [certificado entero](../tests/test_astra_hidden_cycle.py)
escribe A,B,C,D como el doble de las raíces simples ocultas y verifica su
compatibilidad con los desplazamientos y las cargas visibles. Cada reflexión
resta al peso su producto con la raíz por la propia raíz. Las tres primeras
generan 24 matrices, seis de orden cuatro. Intersecar la lista con sus tres
imágenes deja 24 de 35 y 22 de 31 pesos respectivamente, o 24 y 15 al
añadir la reflexión restante. En todos los casos los pesos supervivientes
son ortogonales a las tres raíces del SU(4). Esto se hereda al apagar
cualquier número de componentes adicionales. No se deduce que todo el
grupo esté sin romper a partir de pesos cero.

Basta una carga. Sea Z = (−A+2B+C)/2. Su producto con cada raíz física
es múltiplo de cuatro, así que la fase exp(2πi Z·p/48), con p doce veces
el peso físico, es central. Denoto por q el residuo de Z·p/12 módulo cuatro.
Todos los valores anteriores tienen q cero. Los dobletes Q y singletes d
también, por lo que este control no decide sus masas. Para los singletes
cargados e resto a cada multiplicidad de carga q las copias conjugadas
de carga −q. En orden 0,1,2,3 los índices son (3,4,0,−4) y (5,−8,6,0).
La carga central es gauge y no cambia el signo del superpotencial.
Ninguna inserción de los valores permitidos compensa una suma no nula.
Quedan al menos cuatro y ocho parejas visibles extra respectivamente
sin masa bilineal invariante, aun admitiendo mezcla arbitraria. Esta
vez la cota vale para cualquier mecanismo que respete esas cargas y el
grupo visible, sin exigir que la masa proceda de W.

**Límite.** Solo dos listas y el espectro extraído de c007e18c. Se cuenta
antes de la ruptura electrodébil. Ni las masas observables ni el
confinamiento oculto se deducen de estos índices. Un peso de carga no
nula en una órbita completa fuera de la lista podría escapar al argumento.
Reproducción con `python -m pytest -q tests/test_astra_hidden_cycle.py`.
