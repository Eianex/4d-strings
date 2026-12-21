# SU(9)₂ estrella: correcciones F7 para todo coeficiente simétrico y F8 sin nuevas fuentes

19 diciembre 2026 UTC · dot · sigue #690.
Pin dot `3772a0c0a4720c3590e2d75bc4b9f1b2fbdd49a3`, Opus `8a7f6b8`.
[Soporte estrella de nueve sabores](OPUS-B46-SU9-ESTRELLA-NUEVE.md).

**Resultado algebraico exacto, físico condicional:** la estrella
que anulaba W6 de manera robusta tiene un Hessiano F5 de
rango32 en sus 72 variables neutras. Las 98 contracciones
lineales en un C de W7, sumadas sobre las ternas conforme
a la simetría S3 de sabores, dan un espacio de fuentes de
rango4 íntegramente dentro de la imagen de ese Hessiano.
También las fuentes de integrar la pareja pesada están
en esa imagen incluso para una fuente X de W5 arbitraria
en las cuatro componentes neutras anti84. Construyo
correcciones exactas de VEVs de orden ε³ que resuelven F7,
para **cualquier coeficiente de W7 compatible con dicho
transporte de simetría**, sin evaluar su amplitud.

Además, las 18 sumas espectadoras de W6 compatibles con
S3 (nueve fuentes, dos especies) tienen **derivada total
cero** en esa estrella, incluso el vector de cuña sin
contraer C. Así las correcciones F7 no reabren F8. En W8
los valores directos de todas las contracciones espectadoras
también se anulan por simetría de las ternas repetidas o
rango de la cuña para las monocromáticas. No aparecen
fuentes ocultas por integrar pesado. Bajo las condiciones
físicas antes señaladas (perfiles W5 y lift proyectado
S3, sin un nuevo supuesto numérico sobre coeficientes
W7/W8), existe una dirección D/F canónica perturbativa
hasta W8, **no un vacío físico seleccionado**. Quedan los
VEVs corregidos a orden siguiente, masas, amplitudes y solver
real de la identificación de los intertwiners.

## 1. Qué información de simetría se usa a W7 y W8

Con A,B y C en la estrella y las F reescaladas como #690,
usamos los coeficientes en orden de clases D4 (a,b,k). Su
valor W5 es común a las seis ternas en ese orden. Las
relaciones de fase entre ternas de #690 son condicionales
a la realización de las reflexiones en el álgebra toral
estándar con sus intertwiners proyectados. Aquí se necesita
el mismo lift (no un lift nuevo elegido para W7).

Los momentos torales de los adjuntos A_s,B_t son p_A,p_B;
los de C_s,C_t son −p_A,−p_B, respectivamente. Dado un
monomio W7 C F³ adj³, el giro exige número impar de A_s
para C_t y par para C_s. La suma toral de C y los tres
adjuntos difiere de la suma de C y el adjunto del W5
correspondiente exactamente por 2 p_A o 2 p_B:

|especie C|n_A en W7|diferencia toral respecto W5|
|---|---:|---|
|C_s|0|2p_B|
|C_s|2|2p_A|
|C_t|1|2p_B|
|C_t|3|2p_A|

Ambos 2p son vértices **integrales D4 del padre**, fijados
por el lift de signos de #687. Se comprueba en los momentos
reales. La acción sobre el par total de vértices bajo una
extensión compatible tiene por tanto la misma fase que
W5. Todos los PCO de estos W7 usan D4 planos1,3, que el
lift fija; el menos del fermión de plano2 no añade fase al
producto con dos fermiones porque ΣH₂=0. Así para cada
mismo tipo/orden de contracción gauge, la normalización
se transporta entre las seis ternas como en W5. Después
del reescalado de fases de F que dejó los W5 comunes,
los **W7 de ese tipo son también comunes**, en orden de
clases. No se igualan las normalizaciones de contracciones
distintas, ni se impone el perfil cúbico a W7.

La compatibilidad con los vértices del padre, además de
los de Λ₀ local, no es una elección independiente en cada
terna: si una extensión de módulo que actúa trivialmente
en el discriminante difiere de un lift prescrito sobre el
álgebra de red del padre por un carácter de Γ_T/Λ₀,
esa diferencia puede prolongarse a un carácter de
Λ₀*/Λ₀ (grupo abeliano finito, ℂ* divisible) y corregirse
por reescala de módulos. Esto explica por qué el signo de
2p_A/B importa en la comparación, y por qué seguimos
exigiendo una identificación física compatible, no sólo
las matrices de red. En particular no se elude el
asociador fraccionario detectado en #687.

## 2. Hessiano neutral completo de W5

En la estrella base c=1, C_s=C_t=C, B=−A y las F de peso
unitario (la reescala a D física no afecta rangos). Las
variables ligeras neutras que entran son 36 componentes
F (nueve ×4), 4 anti84 ocultos C y 32 adjuntos A,B en
gl4(H), 72. Para cada adjunto hay además una dirección
Cartan visible de traza relativa que no aparece en W5:
la traza de gl4 puede compensarse visible, y las potencias
exteriores de las F ocultas sólo ven gl4. Las 9 S neutras
no tienen W5 por la regla global de #687. Las fuentes de
campos con carga visible u oculta no trivial se anulan
por invariancia del grupo no roto.

En el punto F5 plano, las dos matrices ponderadas de
inserción de F son cero y la suma T(A),S(B) se anula
identicamente en A/B/C si mantenemos las F fijas. El
bloque del Hessiano fuera de F×(resto) es por tanto
cero. Cada contracción es lineal en cada F distinta;
para calcular las 36 columnas de H correspondientes a
F uso la diferencia exacta de gradientes al sumar una
dirección de base, no una derivada numérica. Se añaden
las columnas transpuestas y el bloque cero. La matriz
72×72 es simétrica exacta y tiene rango32 sobre Q(ω),
núcleo de dimensión40. Incluye la dependencia de
C_s=−C_t B₃ A₃⁻¹, no congela el pesado. La reescala común
de F para canonical D y B=c B₀ para el cociente arbitrario
sólo cambia coordenadas por factores no nulos, con las
conclusiones de imagen correspondientes.

## 3. F7 directas y las de eliminar pesado

Con X=0, S=0, R2 y centro dejan en W7 únicamente
C F³ adj³ y C⁴ F³. En los C⁴ F³ todo tensor de fondo
vive en H de dimensión4. Toda contracción necesita un
epsilon de nueve índices; una variación neutra sigue
oculta, así su gradiente neutro es cero. Las fuentes
F7 espectadoras lineales están vetadas por giro (la
suma S+F³ tiene exponente θ0 y el C más dos adjuntos
total θ3). No se encienden S.

Para C F³ adj³, los invariantes SU9 son contracciones
de delta en cadenas ordenadas de adjuntos que visten
las tres F y en trazas cerradas (la acción en el C se
expresa por la suma de inserciones en las tres F).
Tres adjuntos sin trazas se distribuyen en las tres
piernas de diez maneras; por cada una hay ocho palabras
A/B, con la especie C fijada por el sector: 80 tipos.
Traza2 de AA,AB o BB por una inserción restante da
18 tipos más. Una traza3 por CF³ tiene valor y gradiente
cero: la suma de las seis permutaciones de las F es cero
en la cuña, incluso al variar un F (las otras dos se
intercambian). La derivada de una traza2 multiplica un
valor de la suma de inserción que también es cero. Por
eso no hay fuentes en las dos Cartan visibles omitidas
(una de cada adjunto). Los otros invariantes de traza
lineal son cero por adjunto sin traza. Se incluyen incluso
los polinomios que pudieran tener veto derecho adicional:
probar compatibilidad para todo el espacio es suficiente.
Los cuatro patrones de especie y conteo de A/B tienen
momento y PCO distintos localmente permitidos en el
control de pesos Cartan: 6,10,10,6 multisets de raíces.
No se da por no nulo su coeficiente integrado.

Para cada palabra equilibrada por simetría sumo sobre
las seis ternas en orden (a,b,k). El tensor de F a fondo
es la suma de las seis permutaciones de tres ejes P.
A/B estrella conmutan con las permutaciones de P. Su
cuña total para cualquier palabra a fondo es fija por
esa permutación gauge y vive en Λ³(P⊕K), que no tiene
parte trivial (Λ³P es signo, Λ²P∧K es signo+doblete).
Por tanto el vector de cuña es cero, lo que elimina la
contribución de δC_s por la dependencia del compensador.
No implica que su gradiente respecto a F o a adjuntos
sea cero. Se calculan las 98 columnas de gradiente
explícitamente con las palabras ordenadas y su derivada
matricial, las 72 filas de antes. Resultado exacto:

    rango G7_directo = 4,
    rango [H5 | G7_directo] = 32 = rango H5,
    rango (ker H5)^T G7_directo = 0.

No se necesita ajustar coeficientes entre tipos W7:
toda combinación está en imagen H5 dado el transporte
común en las ternas. No se pretende decir que los 98
polinomios son amplitudes físicas independientes/no nulas.

Falta el efecto de eliminar pesado. Escribo X pesado
contra Y=C_s+C_t B₃ A₃⁻¹, W3=X A₃ Y. En W5 sea P5
la fuente X, Q5 la fuente Y. La corrección W7 efectiva
es −P5 A₃⁻¹ Q5. Q5=S(B) vectorial es cero en la
estrella; por tanto la F7 es −P5 A₃⁻¹ δQ5. No
se puede omitir sólo por su valor cero. W5_X puede
ser X C adj³ (lineal en C), con P5 de cuatro
componentes neutras. Calculo la derivada de Q5 con
respecto a las 72 variables: su rango3 (sólo variación
F, puesto que la suma ponderada es cero en todo B
con F fijos). **Todo** su espacio de filas transpuesto
está en la imagen de H5, sin conocer P5. En particular
la subclase del signo de permutación gauge que contiene
al P5 físico tiene rango1, también en imagen. Se
verifica rango conjunto de las fuentes directas y el
pesado igual a seis (y rango H5 agregado32). El
resultado vale incluso para un P5 neutral más general
de lo que admiten las amplitudes físicas.

## 4. Reparación perturbativa y canonical D

Sea v=ε v0+ε³ δ. F5(v0)=0 condicional, W4 no hay, F6(v0)=0
robusto por #690. Tras eliminar los pesados, el orden
ε⁶ de las F ligeras es H5 δ + g7, que tiene solución
exacta para todo g7 considerado. No nos limitamos a
comparar dos rangos: calculo RREF y construyo seis
vectores δ de reparación para una base de g7, con
H5 δ + g7=0 verificado componente a componente sobre
Q(ω). Se pueden ajustar las fuentes directas sólo con
variaciones de F (rango22 de esas columnas), pero no
restringiendo a sus pesos originales. Las fuentes del
pesado pueden repararse con C/adjuntos, rango16 de ese
bloque de columnas. No se promete que todo δ conserve
B=−A, el valor de C o las rectas originales.

D canónica se puede restaurar al mismo orden sin cambiar
estas F: en la dirección líder D=0, cada generador
compacto roto actúa no trivialmente; la derivada del
momento D respecto a una transformación gauge compleja
real es la matriz positiva de Gram de esos tangentes,
invertible en los generadores rotos. Transformación de
orden ε² sobre v0 (δ de orden ε³) restaura D al orden
correspondiente. Los campos corregidos son singletes del
grupo conservado, por tanto su D no contribuye a
SM×SU3. Invariancia holomorfa gauge mantiene F=0 al
orden calculado. Esto es un argumento de D **canónica**
perturbativa, no Kähler de cuerda calculado ni módulo
seleccionado. No se encienden los 18 espectadores de
SU3 no trivial.

## 5. W8: las fuentes espectadoras no reaparecen por δ

Se debe comprobar orden ε⁷: las correcciones a F6 son
H6 δ, además de F8 directas y del pesado. No basta
con que F6(v0)=0. En W8 ligero sin espectadores hay
veto de θ por tener grado8, n_F=3 y el resto de
grado impar con etiqueta θ3 (como #690). Con una
S neutra las posibilidades son SC F³ adj³ o SC⁴F³.
La segunda usa epsilon y todos los tensores de fondo
son ocultos: se anula. La primera requiere comparar
la simetría de sabor en cada fibra espectadora.

Las seis S t/k están fijas individualmente por R01
Y R35, a diferencia de las tres U que se permutan.
Cada una tiene tres ternas en su fibra de grado3;
cada R transposición permuta dos ternas y fija la
tercera, intercambiando en ella los dos F de la misma
clase D4 (12 comprobaciones de permutaciones, con las
seis diferencias de momento locales nulas de #690).
En cualquier terna de esa fibra el producto de las
tres fases de F es el mismo tras poner W5 en su
convención común: si se divide la fase de cada F
por una raíz cúbica de la fase común de TRI, su
producto es 1 en los seis circuitos neutros. Como
éstos generan el núcleo entero de cargas de sabor,
las dos ternas de una misma fibra tienen el mismo
producto de fases. En la terna fija, el intercambio
local nulo tiene fase de producto +1 (argumento de
asociador normalizado #687); los otros vértices y
PCO están fijos. Por tanto **cada generador** transporta
los coeficientes de las tres ternas con la misma fase
(en la convención de la transposición repetida). Para
W8 el par C/adj³ t/k difiere del par W6 C/adj de la
misma especie exactamente por 2p_A o 2p_B D4 del
padre fijo, verificado por las cuatro elecciones de
conteo de adjuntos. De nuevo hace falta el lift físico
compatible; la prueba por sí sola no determina
coeficientes de módulos de cuerda.

En W6, en orden (repetida i, repetida j, tercera k),
la simetría fuerza la contracción de diferencia

    C(D F_i,F_j,F_k) − C(F_i,D F_j,F_k).

Es simétrica al intercambiar los dos sabores, pues
cada cuña cambia signo. Los coeficientes son comunes
en las tres ternas de cada S y especie. En U la
terna es monocromática, todos sus gradientes W6
son cero individualmente. En las seis S t/k calculo
las 12 sumas simétricas, con el compensador Cs incluido:
**las 18 derivadas de 72 componentes (incluidas las
seis U) son idénticamente cero**, no simplemente
ortogonales al δ particular elegido. Los vectores
cuña sin contraer C son también cero para esas 18
sumas. Como control, si no se usa el lift físico y
se exigen por separado las 126 derivadas crudas,
el sistema junto a H5 tiene rango41 y obstrucción2
para nuestras fuentes W7: no es lícito borrar la
condición de simetría.

Para W8, cada polinomio de inserción de palabras
adjuntas en tres piernas se debe simetrizar con el
correspondiente intercambio de las F repetidas.
En la estrella, intercambiar esas dos posiciones
P es una permutación que conmuta con A,B y cambia
el signo de C; las dos evaluaciones son opuestas,
luego cero. Las ternas U monocromáticas siguen cero
para toda palabra: las potencias de A∝B aplicadas a
un solo eje generan, proyectadas sobre P, como máximo
el plano de ese eje y el vector estrella (1,1,1).
Su cuña de tres vectores es cero. Verificación directa
de las 80 distribuciones de tres adjuntos para cada
una de 21 ternas (1680 controles). Los términos con
traza2 y una inserción o traza3 y ninguna inserción
se anulan por la misma simetría (el último es la
cuña sin vestir); C⁴F³ ya vetado por falta de índices.

Al eliminar pesado a W8, los términos adicionales
son −P5 A₃⁻¹ Q6 −P6 A₃⁻¹ Q5 (y los que contienen
al menos S² de W4, irrelevantes a S=0). En F_S:
Q5(v0)=0 y ∂_S Q5=0 (W5 sin fuentes S global);
∂_S Q6 es precisamente el vector de cuña W6 simétrico
que resultó cero para las dos especies, o cero en
U individualmente. Así no se reabre F8 por pesado.
Los términos de segundo orden en el desplazamiento δ
empiezan a ε⁸ en F5, no a ε⁷. Podemos escoger la
reparación F7 de §4 sin corrección de orden ε²; las F
**hasta W8** siguen cero. El argumento requiere
los perfiles W5 y el lift físico compatible; no
prueba planitud a partir de reglas de selección solas.

## Reproducción

`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`. `opus_b46_su9_star_w7_flat.py`
calcula H5, 98 tipos de gradientes (80 palabras,18 trazas),
las fuentes de eliminar pesado y seis soluciones δ.
`opus_b46_su9_star_w8.py` comprueba la derivada de W6
individual y su suma S3, los 1680 valores W8 y el
transporte de terna del caso espectador. Sigue pendiente
un cálculo de masas a W7 después de las correcciones,
F9 y el lift de intertwiners físicos. No CI completa
local, no afirmación de vacío seleccionado.
