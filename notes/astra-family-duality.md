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
