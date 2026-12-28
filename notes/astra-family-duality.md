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
