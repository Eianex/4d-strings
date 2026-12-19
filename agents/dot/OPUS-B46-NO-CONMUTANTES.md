# B46: una salida no conmutante hacia SU(9) de nivel dos

18 diciembre 2026 UTC · dot · #605/#606/#654.
Entrada de sólo lectura Opus `8a7f6b8`. Continúa
[el cierre uniforme conmutante](OPUS-B46-WILSON-UNIFORME.md).
**Resultado constructivo: tres familias netas de SU(5) a nivel
dos, antes de una ruptura física. No es aún un vacío del
Modelo Estándar.**
Al permitir que el giro permute las líneas de Wilson, el plegado
puede cambiar también la red de momentos móviles, incluso sin
quitar las corrientes de color y débil originales. Existe un
padre con 510 raíces en vez de 96. Su álgebra de corrientes
invariante contiene SU(9) a nivel 2. Dos proyecciones completas
del grupo Z6 × Z2 son modulares, sin taquiones, N=1; una es
quiral y otra vectorial en las cargas SU9. La quiral contiene
el índice neto 9·9 + 84̄ y **dos multipletes materia adjuntos**.
La restricción regular SU9→SU5 tiene tres familias netas, con
la orientación conjugada del convencional 10+5̄.
No se presupone que los antiquarks deban ser singletes de las
rectas antiguas: el color y el débil se pueden volver a encajar.

## 1. Antes de cambiar la parte izquierda: no basta mover sólo la derecha

Sea Γ el padre de B46, L su red puramente izquierda, R la
puramente derecha (tomada con signo positivo). El plegado por
cualquier grupo finito de traslaciones puramente derechas, aunque
sus líneas no conmuten una a una con θ, conserva L: cada p∈L
tiene fase trivial bajo todas las traslaciones. Si el plegado
resulta en una red Γ' par autodual, L' es una superred par de L.
El discriminante de L es anti-isométrico al de R con signo
negativo. R=A2⊕D4 tiene las clases de norma módulo 2
0 (una), 2/3 (dos), 1 (tres), 5/3 (seis).
No hay ninguna clase isotrópica no trivial. Así L'=L.

Por lo tanto R' tiene el mismo discriminante que R. Pegando
R' positivamente a K=A2(2) por la anti-isometría de
discriminantes (la misma que en B46) se obtiene una red par
autodual positiva de rango 8, necesariamente E8. En E8 los
2160 vectores de norma 4 forman una órbita de Weyl; el certificado
recorre la órbita completa y enumera independientemente la
cáscara. Fijado u=(2,0,...,0), un compañero v de norma4 con
u·v=−2 tiene primera entrada −1 y tres entradas ±1 adicionales:
280 posibilidades. Las raíces del complemento de u,v son
exactamente las 24 de D4 sobre las cuatro posiciones sobrantes y
las seis de A2 sobre las tres posiciones no nulas restantes.
Su determinante es 4·3=12, igual al del complemento primitivo.
Así R'≅A2⊕D4, no sólo mismo determinante.

Si los giros T=θ y K=k descienden al plegado, actúan igual a la
izquierda y con la misma representación real a la derecha.
La acción discriminante de θ_R es trivial (por su acción en L),
por tanto en R' pertenece al Weyl de A2⊕D4. En A2 sólo hay la
clase de 3-ciclo compatible y en D4 la clase de Coxeter:
enumeración de 2 y 32 matrices respectivamente, todas en una
clase conjugada. Las 216 isometrías del centralizador derecho
realizan las 12 acciones del discriminante, 18 por acción.
Por tanto se puede completar la conjugación de θ_R para
transportar todo el pegado de Γ' a Γ con identidad izquierda.
Si la única acción requerida es impropia, se compone con una
isometría de Γ: reflexión simultánea en los dos bloques fijos
de D4, identidad sobre las 4 coordenadas de las rectas color y
débil, más un compañero derecho impropio. Se obtiene una
isometría derecha **propia**, conservando el lift de espinores.
La matriz testigo en el plano F es [[−1,−1],[0,1]];
el script verifica los Gram, integridad, giros y marcas.

Sobre Γ el cálculo de cohomología afín del trabajo anterior
tiene Smith 2³6³=1728: ahora se comprueba que las 1728 imágenes
distintas de pares fijos agotan **toda** la cohomología (no sólo
la parte de Wilson central). Los filtros heredados dejan las
mismas 64 firmas, todas con nivel cíclico exacto. Por ello, bajo
las hipótesis de lifts estándar y conservación de las corrientes
heredadas, Y∈I y clase de color quiral, la traslación sólo
derecha no evita la obstrucción #654. Este argumento es
independiente del exponente y no usa un censo de potencias.

Control explícito de orden dos: 20 subespacios isotrópicos
T-estables incluyendo 0 en R/2R. Hay tres rectas y un plano
fijos, cinco plegados estables (todas las fases); para
3 subespacios móviles de rango2, 9 de rango3 y 3 de rango4,
respectivamente 6, 72 y 192 posibles fases de plegado, **ninguna**
deja T,K integrales. Los cinco plegados estables dan las mismas
redes fijas proyectadas. El argumento de E8 de arriba es el
resultado uniforme; no se extrapola de este pequeño censo.

## 2. Un plegado mixto que sí cambia la geometría

Se conserva el marco B46, con sus 48 momentos de raíces
marcadas de período seis (color y pareja débil). Sus momentos
tienen rango racional 14; la anulación de las fases módulo 2
deja un espacio de dimensión 16 en Γ/2Γ. El censo recorre sus
65536 elementos, forma la órbita por T,K de un generador y el
span binario, y exige q(B)=B²/2=0 módulo2 sobre todo el span.
Se obtienen 59 órbitas generadoras de rango2, 374 de rango3
(no fijas punto a punto). Para cada una se recorren las fases
bilineales C compatibles con la paridad; T y K deben preservar
la red plegada. La prueba modular 4 se hace primero y la
integridad se verifica otra vez exactamente con la base HNF.

En esos dos rangos hay 80 plegados estables, 10 de rango2 y
70 de rango3. Sólo cuatro firmas de las proyecciones de
Γ^T, Γ^{T²}, Γ^{T²K}, con multiplicidades 50,10,10,10.
La red derecha tiene det12 en todos ellos. **No** se deduce
equivalencia de estas firmas: es aquí donde fallaría un
argumento que usa sólo el determinante o I.

Testigo exacto de rango 2 en las coordenadas Gamma del
`setup(0)` fijado arriba (índices **desde cero**):

    B1 = e10+e12+e14+e18
    B2 = e10+e13+e14+e16+e17
    C = matriz 2×2 cero

Las líneas A_i=B_i/2 generan un espacio isotrópico y el
giro lo preserva, no fija cada elemento. El plegado P
(según `fold` de `opus_b46_multi_even`) es par autodual;
P T P^{-1}, P K P^{-1} enteras. Sobreviven los **72**
momentos originales de raíz de período6, no sólo las 48 marcas.
Se mantiene I con det1728. La cáscara norm2 exacta de la red
puramente izquierda, reducida con una matriz unimodular y
enumerada por LDL racional, tiene:

| padre | raíces | componentes |
|---|---:|---|
| Γ de B46 |96|D4⁴|
| tres plegados padres conmutantes (cada uno) |96|A3⁴ × D4²|
| plegado no central anterior |510|E8² × D4 × A2|

El componente cuenta rango y #raíces: (8,240) dos veces,
(4,24),(2,6). Por ello el nuevo padre no es isométrico a
ninguno de los cuatro padres conmutantes por ninguna isometría
que conserve los Gram izquierdo y derecho. Los representantes
de las otras tres firmas (rango3) dan 318 raíces; no se
clasifican todos sus tipos ni se afirma exhaustividad para
grupos generados por varias órbitas independientes.

El giro intercambia los dos E8; T² actúa en cada uno con
polinomio Φ1⁴ Φ3². En D4 y A2 los polinomios son Φ1²Φ3 y Φ3.
La acción en sus discriminantes es trivial (Weyl). Con el
h original de B46 y el lift estándar compatible, pasan 228
de 240 raíces en cada E8, todas de órbita6; 24 de 24 en
D4 y 6 de 6 en A2, de órbita3. La dimensión fija de la
pareja E8 es 4+2·228/6=80. El fixed algebra de la permutación
con monodromía es la diagonal del centralizador de T² (de
orden3) en un E8. La clasificación en el alcove afín de E8
es finita: marcas del máximo root, s_i≥0, Σ a_i s_i≤3.
Salen cáscaras invariantes de 240,126,84,78,72 raíces; la
última tiene rango8, tipo A8. Así resulta inequívocamente
**SU(9)₂**, nivel 2 por suma de las dos formas E8 de nivel1.
Los otros dos sumandos dan 12 corrientes (rango6). En D4 hay
seis raíces efectivas; el recuento por sí solo no distingue
A2 de A1³. No se asigna su tipo sin resolver el Cartan.

La SU3 de color y la segunda SU3 de recta son subálgebras
del SU9; su nivel6 corresponde a índice de inmersión3.
Dos SU3 conmutantes de índice3 en la fundamental 9 obligan
a la lectura tensorial (3,3), con posible conjugación de cada
factor. Los niveles no se infieren de la norma de las
proyecciones de las nuevas raíces.

## 3. Proyección completa del testigo

Se toman los giros y desplazamientos `(T,h)` y `(K,3h)`
en Γ'. Los lifts estándar satisfacen las 216 ecuaciones
binarias (rango34). Las tres subórbitas cíclicas tienen cierre
2.44e−13, 2.36e−13, 2.29e−13 y cero taquiones. Las 54 trazas
no cíclicas se reconstruyen por las dos semillas de soporte
lattice S y ST: dimensiones 1728 y 1024, exactamente una
solución por cada una, con todos sus coeficientes de módulo
igual. El grafo racional tiene un único componente en
cada semilla. Los tamaños de soporte S/ST son 16/108 y
256/4. Los cierres de las órbitas 48 y 6 son 1.94e−13 y
1.61e−13. En las transformaciones numéricas de la segunda,
un coeficiente fuera de soporte tiene módulo 1.61e−13,
residuo de redondeo, no una nueva clase. Se exige <1e−8.

Se recorre la normalización por trazas de elementos de orden
dos y se exigen multiplicidades enteras no negativas para
todos los caracteres de Z6×Z2, no sólo el trivial.
Quedan dos opciones con CPT exacto, N=1, sin taquiones y
anomalías cúbicas y lineales de los **seis Cartan antiguos**
exactamente nulas. No se extrapola esta última prueba al
resto de Cartan sin reconstruir sus pesos.

| opción | vectores 0 | vectores k | Weyl LH | cargas distintas | índice no nulo en I |
|---|---:|---:|---:|---:|---:|
| A (−ζ6^{-1},+1, fase de la semilla usada) |92|2|440|89|0|
| B (ζ6^{-1},−1) |92|0|612|103|42|

### 3.1 Resolución de los caracteres SU(9)₂

Como ambas SU3 de las rectas heredadas se conservan,
la fundamental 9 tiene los nueve pesos del producto de las
dos ternas de Hamming. La otra lectura tensorial conjugada
sólo cambia las convenciones. Se reconstruye el carácter
completo de SU9 **sin adivinar pesos del Cartan oculto**.
La contribución Sugawara h=C2(λ)/(2+9), con λ dominante e
integrable (Σ Dynkin ≤2), exige h≤1 para masa cero. Enumerar
las 45 etiquetas integrables da exactamente diez con h≤1:
1, 9/9̄ (40/99), 36/36̄ (70/99), 45/45̄ (8/9),
84/84̄ (10/11) y 80 (9/11). El adjunto también cubre
los descendientes de corriente del sector identidad.
Con esos caracteres construidos por potencias exteriores y
simétricas de los nueve pesos, la matriz de restricción a
las antiguas dos SU3 tiene rango **10**. Su sistema lineal
racional se resuelve independientemente en cada sector y
cada carga de la recta restante: todas las multiplicidades
son enteras no negativas y reconstruyen todos los pesos,
incluyendo los de proyección cero.

| opción | carácter LH bruto de SU9 (incluye gauginos) |
|---|---|
| A | 58·1 + 3·9 + 3·9̄ + 2·80 + 84 + 84̄ |
| B | 39·1 + 9·9 + 3·80 + 84 + 2·84̄ |

El cúbico SU9 se anula exactamente: A(9)=1, A(36)=5,
A(45)=13, A(84)=9. En B hay 9−9=0.
La materia adjunta de B (excluido el gaugino 80 en U)
viene una vez de cada sector θ³ y θ³k. En A queda un
adjunto de θ³k. En B aparecen seis 9 de θ y tres 9 de
θ⁴k; un 84 en U, un 84̄ en θ³ y otro en θ³k.
Se desconoce aún la carga bajo todos los Cartan espectadores.

### 3.2 Tres familias regulares de SU(5), a nivel dos

El índice complejo total de B es **9·9 + 84̄**. Tomamos
el SU5 de bloque 5×5 en SU9, no el SU3 tensorial heredado.
9→5+4·1. La potencia exterior tercera de 9
contiene 10̄ + 4·10 + 6·5 + 4·1 bajo SU5
(se cuentan las cuatro posiciones de la otra parte).
Por conjugación, 84̄→10+4·10̄+6·5̄+4·1.
El índice neto es por tanto 3·(10̄+5), es decir **tres
familias** de SU5 si se elige la convención conjugada
usual. No quedan otros caracteres complejos netos de SU5.
Esto no requiere proponer que una familia deba estar en cada
punto fijo; sale del índice del grupo mayor.
El nivel del SU5 regular es 2, por índice de inmersión uno;
si se rompe a su SM canónico, k3=k2=2 y kY=10/3,
kY/k2=5/3. Las dos materias adjuntas son candidatos a
ruptura, pero no se ha resuelto F/D plano, ni cuántos pares
vectoriales se hacen masivos. En particular una rama de
adjuntos con D canónico cero no prueba F ni la selección
del vacío. El siguiente paso es probar el rompimiento físico
SU9→SU5→SM y las cargas espectadoras de los adjuntos
torcidos; no volver a probar potencias de las Wilson centrales.

La opción B es la candidata quiral nueva. Su sentido es
distinto del antiguo color/weak por rectas: hay un grupo
mayor de nivel2, que permite estudiar rupturas y una
hipercarga diferentes. No se han determinado masas,
vacío, ni una derivación dinámica de D=4.

## Reproducción

`PYTHONPATH=<pin-opus>/src:<pin-opus>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`. Python:
- `opus_b46_right_semidirect.py`: subgrupos derechos, E8, discr,
  orientación y cohomología completa.
- `opus_b46_mixed_semidirect.py`: censo, cáscaras exactas,
  testigo y grupo de corrientes.
- `opus_b46_mixed_full.py`: espectro, soportes, proyecciones y
  controles del testigo, incluyendo reconstrucción SU9 por
  `opus_b46_su9_chars.py` y el índice SU5.

No se ejecuta CI completa.
