# SU(9)₂ estrella desigual: continuación F9 con W9 arbitrario

19 diciembre 2026 UTC · dot · sigue #690 y #606.
Contexto leído: main `1ddcafb`, dev `1b08d52`,
dot `795739a`, Opus-high `8a7f6b8`, Opus-b
`050a636`, Astra `7d11944` y su rama R2338
`f1e9422` (PR #696 abierta al revisar).
R2338 trata periodos reducidos y no resuelve este
W de la estrella. No se toca ninguna de esas ramas.

**Resultado simbólico condicional.** Para el fondo desigual
de aristas (1,2,3) y la **elección representativa de W7
neutro** `C_s(I,A,AB)=1`, la rama formal F8 se prolonga
a **F9**. Esto vale para cualquier coeficiente W9 neutro
compatible con el lift anterior, directo o inducido por
X,Y, y no exige escoger los coeficientes espectadores
W6/W8. F9 es la ecuación de grado físico ε⁸ del gradiente,
no la contribución ε⁹ a la Hessiana de masa. No se afirma
la misma continuación para todos los W7 neutros ni una
solución convergente o a todo orden.

## 1. W9 normal: reducción de todos los polinomios a 351 jets

En el sector neutro sin S, de las reglas de carga, giro y
R2 quedan tres F y un C ligero. Los adjuntos son neutros
en carga y preservan el corte visible/oculto. El balance
entre F y C también se lee al escalar sólo los cinco
índices visibles: un peso determinante no nulo hace cero
la restricción a campos ocultos. Esto vale para sus
derivadas neutras. A grado W9 un árbol de eliminación
contiene a lo sumo dos propagadores cúbicos (los vértices
neutros tienen grado ≥5), así que un término con 12 F
no puede entrar a este grado. La neutralidad en cada
vértice exige que las tres F estén juntas, en una sola
terna del lift. Las seis ternas se suman en orden de
clases. No se varía el coeficiente entre ternas.

Las inversas de los bloques pesados son racionales,
regulares en el fondo: A₃ es invertible. Multiplicando
por determinantes adjuntos puede usarse el cálculo
ordinario de invariantes GL9; con tres índices arriba
y tres abajo quedan deltas, o pares de épsilon que
se reducen a deltas. Así el W neutro efectivo se
representa como suma de contracciones
`C_t(w1 F, w2 F, w3 F)` con factores escalares
racionales, regulares en el fondo; una C_s eliminada
también se incluye en tal representación. Las
contracciones se anulan en el fondo, por lo que la
primera derivada de un factor escalar no aporta.
En particular las dos Cartan visibles relativas
no reciben fuente por derivación de trazas ni de
determinantes.

Para no suponer una lista de inversas o de cadenas
cortas, se abarcan **todas** las palabras en A,B a
primer orden, aun más de las permitidas a W9.
En el bloque oculto `m(A)=A³+28A²−14A=0` y
`E=A+B=0` en el fondo. A primer orden:
- una palabra que usa E una vez se reduce a
  `A^i E A^j`, con i,j≤2;
- una potencia pura de A se divide módulo m²
  y se representa por `A^i` y `A^i m(A)`, i≤2;
- en el producto de tres cadenas como máximo una
  puede tener valor líder nulo.

Esto da 27 columnas de valor y 324 de variación;
la evaluación de sus gradientes da **rango 7** en
las 72 coordenadas. Las siete columnas independientes
no reciben componente gauge. En el cokernel H5
su imagen es la **misma recta** que la fuente W7
`g0`, y en el cokernel del mapa F8 `J` es cero.
Es una cota para coeficientes físicos desconocidos:
no afirma que cada columna corresponda a un
correlador independiente de cuerda.

## 2. Reparación exacta de las 72 F

Se parte de d* y de la corrección d2,d3 que resuelve
F8 para el W7 indicado. Escribiendo `s(t)=s0+t d*+
t²d2+t³d3+…`, se extrae de
`∇w5(s)+t²∇w7(s)` su término t⁴ con d4=0.
Llamo r al residuo. Su proyección sobre el
cokernel de H5 está en la imagen de J (rango
aumentado 4). Un ajuste de d3 en ker H5
absorbe esa parte **sin cambiar F8**. Para
cada una de las ocho columnas (r y las siete
fuentes W9) se vuelve a evaluar el gradiente,
incluida la inversa cúbica, tras hacer el
ajuste de d3. Las 40 ecuaciones del cokernel
dan cero y se resuelve H5 d4 en el espacio
original de 72 componentes. Como las respuestas
en este orden son lineales, valen con cualquier
combinación de fuentes W9. La columna sin W9 se
verifica además por sustitución a todos los
órdenes t⁰…t⁴.

## 3. Espectadores y masa

A F9 de las S sólo pueden contribuir el jet
cúbico de la fuente W6 y el primer jet de W8.
Las 30 combinaciones W6 del lift se anulan
cúbicamente en la trayectoria, con la C_s
compensada. Tampoco se necesita ningún coeficiente
de W8: se anulan los 1440 primeros jets de
palabras (las dos especies por cada elección),
y las trazas se reducen a las pruebas de cero y
una inserción. En el pesado W8 inducido, los
bloques relevantes son `P5 A3⁻¹ Q6` y
`P6 A3⁻¹ Q5`. El valor y primer jet de Q6
con una S se anulan en los 30 canales; Q5 y su
primer jet al restringir a d* ya eran cero.
Los vértices W4 con dos S no dan fuente al
poner S=0. Las F cargadas están vetadas por
las simetrías no rotas. La D canónica puede
restaurarse por la gauge compleja próxima al
fondo, como en F8 (misma Gram invertible de
los generadores rotos a orden líder).

La rama corregida tiene un veto **un orden más fuerte,
hasta ε¹⁰**. Se verifica en los ocho jets resueltos
(referencia y referencia más cada una de las siete fuentes)
que A y B conmutan con GL(Z) hasta d4, y que las C
neutras tienen peso det⁻¹. Los agregados de sabor T0…T4
no tienen parte antisimétrica sobre dos ranuras Z y
por tanto no contienen det(Z), ni det(Z)⊗Z cuando
las tres ranuras son Z. Es una verificación para
cualquier combinación de las siete fuentes: los cambios
empiezan en d3 y los coeficientes hasta t⁴ dependen
afínmente de ellos.

Esto veta el tercer jet W9 y el primero W11, directos
e inducidos. Para W7 al quinto jet, un d5 desconocido en
las formas multiplicaría T0 simétrico (cero para
cualesquiera formas); T5 desconocido multiplica las
especies iguales del fondo, de Hessiana cero para
cualquier tensor F. En W7 inducido, una fuente
Q5⁵ cualquiera multiplica la Hessiana líder nula de
P5; una variación quinta de P5 multiplica Q5⁰=0.
Para todos los términos intermedios se aplica
GL(Z): Q5 hasta cuarto jet tiene peso central
Z a lo sumo uno, y para la masa hacen falta dos
o tres piernas Z. No hay un W par en este sector,
y el siguiente grado impar aún no entra a ε¹⁰.
El ajuste de d3 elegido absorbe F9 y preserva el
veto; no se presume la existencia de d5 o planitud F10.

**Continuación:** el [certificado de W7 general](OPUS-B46-SU9-ESTRELLA-F9-GENERAL.md) elimina la elección representativa para F9.

**Queda abierto en esta nota:** W7 neutro arbitrario, F10/F11,
el valor de los coeficientes de cuerda y el
cálculo físico de las masas a orden superior.
Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_b46_su9_star_f9.py`.
