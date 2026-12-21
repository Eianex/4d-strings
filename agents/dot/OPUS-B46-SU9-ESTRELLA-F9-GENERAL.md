# SU(9)₂: F9 sin fijar W7 neutro en la rama desigual normalizada

19 diciembre 2026 UTC · dot · sigue #690.
Modelo de referencia Opus-high `8a7f6b8`.
Continúa [la reparación F9 representativa](OPUS-B46-SU9-ESTRELLA-F9.md).
Se mantienen los perfiles efectivos W5 y el lift común
de las seis ternas. No se calcula ninguna amplitud
de cuerda nueva.

**Resultado simbólico condicional.** La continuación
F9 admite
los coeficientes compatibles de W7 neutro **directo
e inducido** y los de W9. La comprobación no se
restringe a un ejemplo numérico ni a W7 representativo.
Los coeficientes espectadores W6/W8 tampoco necesitan
ajuste. Para λ≠0 la masa de la pareja 10 sigue vetada
hasta ε⁹ en general; el veto ε¹⁰ sigue certificado
en la elección W7 de referencia. El caso λ=0
se resuelve por separado y alcanza también
el veto ε¹⁰. No se demuestra F10 ni convergencia.

## 1. Qué hay que anular (sólo orden finito)

Se normaliza λ=1, esto es, el cociente de fuentes W7
en ker H5 coincide con `g0`. La homogeneidad recupera
cualquier λ no nulo al tomar `d1=√λd*` y escalar
las fuentes relativas W7/W9. El caso λ=0 se trata abajo sin dividir por λ.

Después de resolver F7 y F8, d2 y d3 dependen
afínmente de los coeficientes W7 en una elección
lineal de sus reparaciones. Denoto por P la
proyección `Null(J)·Qᵀ`: una fuente F9 que se
anula bajo P puede absorberse con un nuevo
d3 en ker H5, seguido de un d4. La proyección
gauge es cero porque las F de grados inferiores
ya son cero y la potencial es gauge-invariante.
Se controlan separadamente las dos Cartan visibles
relativas. Los gradientes W9 eran abarcados por
los 351 jets de la nota anterior, todos sin
obstrucción bajo P y sin fuente visible adicional.

La parte F9 que queda es un polinomio de grado
a lo sumo dos en los parámetros W7 normalizados:
W5 es lineal en d3 y cuadrática en d2 a ese orden;
W7 aporta el segundo jet de su gradiente, que
es lineal en d2 y en los coeficientes W7 por
separado. Se calcula todo el polinomio, no se
extrapola de probar un conjunto aleatorio.

## 2. W7 directo y las cinco direcciones d2

Se conservan las 80 palabras, los 18 casos con
traza2 y los dos tipos de traza3. La ampliación
por diferentes palabras de traza3 no cambia
el filtro: el valor escalar de la cuña sin
insertar es cero hasta segundo jet, incluso
después de variar d2, y su primer gradiente
proyectado por P también es cero. Se incluye
la derivación de las trazas en las dos Cartan
visibles relativas (direcciones proporcionales
a diag(2,2,2,−3,−3)); no se omiten los términos
que podrían haber sido fuentes ahí.

El espacio de desplazamientos d2 de los 100
parámetros directos tiene rango **cinco**.
Se polariza en esas cinco coordenadas: W5
aporta 5 cuadrados y 10 cruces; el Hessiano
W7 sobre cada una de las cinco direcciones
no depende de las 95 combinaciones restantes
en el núcleo del mapa d2, después de proyectar.
Se verifican exactamente el término
constante, las 100 columnas lineales y todos
los coeficientes cuadráticos. Son cero, también
en las dos filas visibles añadidas.

## 3. W7 inducido: por qué no hace falta fijar P5

La parte pesada neutra es `R(v)·Q5(v)` con
`R=−P5 A3⁻¹`: P5 es lineal en X,C y contiene
tres adjuntos o sus trazas. Q5 sólo depende
de B y las F. En el fondo y en la primera
dirección d*, A/B conservan GL(Z), Z=ker(y),
mientras C tiene peso det(Z)⁻¹. Por eso R0
y R1 son covectores en el subespacio det⁻¹
de dimensión dos. Sus efectos F7/F8 se
obtienen de las cuatro columnas Q5 de la nota
F8: el R1 extra sólo añade en F8 una
fuente de imagen H5 y modifica d3, no d2.
Se permite R1 independiente, un superset
de los valores que producen los vértices.
La variación física d2 por R0 tiene rango uno
y está contenida en las cinco direcciones
directas ya calculadas.

En el segundo jet de `∇(R Q5)`, el término
`R2 DQ5⁰` ya cae en imagen H5. Los que llevan
Q5⁰ y Q5¹ son cero. Por tanto sólo se necesitan
`R0 DQ5²`, `R1 DQ5¹` y `(DR)0 Q5²`.
La fuente Q5² recorre una sola recta
(en las coordenadas del certificado, la de
(0,−18,−32,−10)); también DQ5[V] para cada
variación d2 de base está en esa recta.
Se calculan `(DR)0` sobre esa recta para las
23 distribuciones simétricas de adjuntos
sobre las tres patas de X (incluidos los
tipos con trazas), con ambas especies de C.
Se obtiene la acción en Λ³ por
antisimetrización, incluida la derivada de
A3⁻¹ y del compensador C_s. Un derivado
de traza multiplicaría R0(Q5²)=0; su efecto
sobre R1 ya está en el control libre. Los
46 casos y las dos direcciones libres R1
dan residuo lineal cero; cada cruce con las
cinco variaciones d2 se reduce al mismo
cruce directo ya vetado. No se supone cero
el vértice P5.

## 4. Espectadores y masa

Las 30 fuentes W6 cúbicas se prueban en la
referencia y las cinco variaciones d2. En ese
orden dependen afínmente de d2; d3 multiplica
la primera derivada W6, que se anula
idénticamente. W8 y Q6 sólo requieren el
primer jet d*, ya controlado. Por tanto
se pueden dejar arbitrarios los acoplamientos
espectadores admitidos.

Los jets hasta d3 de la elección F8, antes
del nuevo ajuste d3 de F9, se comprueban
para una base de excursiones conjuntas
(d2,d3), directas y pesadas: A/B conservan
GL(Z), C tiene carácter det⁻¹ y T0…T3 no
contienen la parte antisimétrica en dos
ranuras Z que exigiría una masa 10. Esto
controla W9 hasta segundo jet y W7 hasta
cuarto jet; un d4 desconocido sólo aparece
con los ceros estructurales de W7. La
corrección F9 de d3 está en ker H5 y
conserva el veto ε⁹ por el certificado
bilineal anterior. W11 líder permanece
vetado. La prueba es de la Hessiana
holomorfa, no una selección de vacío ni
una afirmación sobre un condensado.

## 5. Caso λ=0: el ajuste cuadrático sube de d1 a d2

Se eligen d1=d3=0. La parte de W7 proyectada
sobre el cokernel H5 se anula por hipótesis λ=0.
Para d2 se toma la combinación lineal **u** de las
cinco reparaciones F7 (la misma elección afín de
núcleo que se usó para las variaciones de F8).
Quedan F7 y F8 satisfechas. En F9, antes
de ajustar d2, el residuo es

    Q₂(u) + H₇ u + g₉ .

No hay J, pues d1=0. Esta vez se comprueba la
proyección completa Qᵀ (además de las Cartan
visibles), no sólo Null(J)·Qᵀ. Cada cuadrado,
cruce y variación pesada del residuo pertenece
a la **recta Qᵀ g0**, sin ninguna otra componente.
Qᵀ g₉ ya pertenece a esa recta para todos los W9
compatibles. El cruce al reemplazar u por u+σd*
no añade nada al cokernel: es la misma ecuación
lineal de variaciones F8 que hacía posible
elegir d3 en la rama λ≠0. El cuadrado de este
ajuste contribuye `−σ² Qᵀ g0`. La raíz compleja
del coeficiente requerido resuelve F9, junto
con el correspondiente d4. No se supone que
todos los coeficientes pertenezcan al campo
exacto usado para comprobar las identidades.

Las fuentes espectadoras F9 son cero con la
elección de jets pares d1=d3=0: en el orden
impar sólo habría el primer jet, ya vetado.
Los modos d2 de la base y d* preservan la
condición GL(Z) necesaria a segundo jet.
Así se veta la masa 10 a ε⁹, incluso con
d4 no fijado por esa condición. A ε¹⁰ los
jets impares anteriores son cero; un d5
eventual sólo entra aislado en W7 con los
ceros estructurales de primer orden
(T0 simétrico o C_s=C_t, y los factores
pesados análogos). También se veta ε¹⁰ en
esta rama par, sin resolver F10.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_b46_su9_star_f9_general.py`.
