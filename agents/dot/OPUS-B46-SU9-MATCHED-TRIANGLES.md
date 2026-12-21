# SU(9)₂: obstrucción de dos planos distintos y un candidato de planos paralelos

19 diciembre 2026 UTC · dot · sigue #683 / #681 / #677.
Pin Opus `8a7f6b8`, dot `68c04e9`.
[Monoide, fases cúbicas y período](OPUS-B46-SU9-MONOIDE-PERIODO.md).

**Resultado condicional.** Si el perfil t de W5 obtenido
en #683 a partir de la cubierta afín es el físico
(tres coeficientes del mismo módulo no nulo para cada
triángulo), **no existe F5 plana** para dos triángulos
neutros disjuntos cuyos F sean bases ortogonales de
los dos planos anti84, cuando estos son distintos.
La prueba no restringe las constantes s, A,B ni las
rotaciones de las dos ternas, aparte de A₃ invertible
para eliminar la pareja pesada. Es una obstrucción
de clase, no un muestreo ni un no-go de SU9.

Existe en cambio un candidato con **ambos anti84
en el mismo plano**, dos triángulos de F en la misma
terna, adjuntos normales no conmutantes. D canónica
y F cúbicas cancelan, queda exactamente la simetría
SM×SU3 espectador. Su W5 efectivo tiene un testigo
algebraico con los seis perfiles t de #683 de
igual módulo, y los 18 coeficientes s todos no nulos.
Las cifras son un testigo en el espacio de polinomios
gauge con constantes s libres, no un cálculo de
esas constantes físicas ni un vacío F/D a todo orden.

## 1. Hipótesis y mapa exterior

H=ℂ⁴ es el bloque oculto de la lectura SM regular
en SU9. X=0 al orden líder por #683. No se encienden
espectadores. Sólo se encienden F en dos triángulos
neutros disjuntos (dos filas o dos columnas de la
cuadrícula de #683). Los demás triángulos contienen
como mucho dos F no nulos; no contribuyen a F_A
al grado W5, porque toda derivada adjunta conserva
las tres piernas F. Sean C_t,C_s anti84 ligeros
en Λ³H*. Se supone C_s,C_t≠0, con núcleos K_t,K_s
rectas distintas. Para las dos ternas de F, supongo
que son bases ortogonales respectivamente de
H_t=K_t^⊥ y H_s=K_s^⊥, con módulos arbitrarios
no nulos. Ésta incluye el soporte y las variantes
de dos anti-triples de #677 y sus rotaciones.

En la teoría efectiva de #681 se elimina
C_s=−C_t B₃ A₃⁻¹, con A₃ acción exterior tercera
invertible; las constantes físicas cúbicas no nulas
se absorben en A,B. Las variaciones SM-singlete
de los adjuntos recorren todo gl(H) por compensar
la traza en las direcciones visibles.
El argumento usa sólo F_A, no D ni F_F, y no
requiere A,B hermíticos.

Identifico Λ³H con covectores mediante una forma
de volumen fija, w↦ℓ_w(v)=vol(w,v).
Una 3-forma C se representa por κ, C(w)=ℓ_w(κ);
su núcleo es la recta κ. Elijo κ_t,κ_s unitarios,
C_t,C_s sus múltiplos complejos no nulos.
Escribo f_i y g_j bases ortonormales de sus
hiperplanos, absorbiendo los módulos de los F
en dos productos d_t,d_s (no nulos).
La variación D en la pierna i de un volumen
f₁∧f₂∧f₃ tiene el covector

    δ_i ℓ = d_t [(f_i† D f_i) κ_t† − (κ_t† D f_i) f_i†].

Se comprueba al insertar la expansión de D f_i
en la base (f₁,f₂,f₃,κ_t). Las otras dos
direcciones f dan cuñas cero; la κ_t intercambiada
de posición da el signo menos. La suma sobre i
es ℓ tr D−ℓD, acción dual de Λ³. El script
comprueba las igualdades para las 16 variaciones
de unidades matriciales en dos bases ortogonales,
una con núcleos no ortogonales.

## 2. Prueba de la obstrucción

Llamo u_i y v_j a los tres coeficientes de tipo t
por triángulo (nomenclatura de #681); los tres u
tienen mismo módulo >0, los tres v mismo módulo >0,
pero no se fija la relación entre los dos módulos
ni ninguna fase. Ésta es una hipótesis más débil que
los perfiles cúbicos (1,ω,ω²) de #683.
Defino

    T₁ = d_t Σ_i u_i f_i f_i†,
    T₂ = d_s Σ_j v_j g_j g_j†,
    r = κ_s† κ_t.

T₁ y T₂ son múltiplos de matrices unitarias
en H_t y H_s, respectivamente; anulan κ_t y κ_s.
En el W5 efectivo escribo W=C_t (T(A)−B₃A₃⁻¹ S(B)),
donde T y S son los vectores cuña de los términos
t y s con todos los coeficientes, y
Y=A₃⁻¹ S(B). La condición F_A para toda variación
D (incluida la dependencia del compensador) es

    C_t δT = C_s D₃ Y.

Usando la identidad de §1, y absorbiendo la razón
de normalización C_s/C_t en un covector ℓ de Y,
resulta la igualdad matricial exacta

    T₁ + r T₂ − T₂ κ_t κ_s† = z I − κ_s ℓ,
    z=ℓ κ_s.

En efecto, cada δ de T_t produce tr(D T₁);
la terna H_s produce tr(D [rT₂−T₂κ_tκ_s†]).
Cada término de C_s D₃Y da z·tr D−ℓDκ_s.
No se ha impuesto F_C ni F_B ni se ha restringido
el vector Y: se permiten **todos** los coeficientes s.

Multiplico la igualdad a la derecha por κ_t.
El lado izquierdo se anula exactamente: T₁κ_t=0,
los otros dos se cancelan. Como κ_t,κ_s
son independientes, z=0 y ℓκ_t=0.
Multiplico a la izquierda por κ_s†. Como
κ_s†T₂=0, se obtiene ℓ=−κ_s†T₁.
En particular

    κ_s† T₁ κ_s = 0.

Sea P_s=I−κ_sκ_s†, y W=H_t∩H_s, de dimensión2
por ser los núcleos distintos. Proyectando la
igualdad matricial sobre H_s y restringiendo a W,

    P_s T₁|_W = −r T₂|_W.

En H_t, T₁†T₁=a²I con a>0; en H_s,
T₂†T₂=b²I con b>0. Para los operadores de Gram
en W esto implica

    (a²−|r|²b²) I_W = (κ_s† T₁|_W)†(κ_s† T₁|_W).

El miembro derecho tiene rango ≤1 y el izquierdo
rango 2 salvo si su coeficiente es cero. Luego
a²=|r|²b² y κ_s†T₁|_W=0. Si r=0 ya
contradicción. En otro caso T₁ mapea W a W
(porque también mapea H_t a H_t).
Al ser un múltiplo de unitario en H_t, su
complemento ortogonal unidimensional dentro de
H_t es invariante. Lo genera
u=P_t κ_s≠0 (los núcleos son distintos).
Se cumple T₁u=λu con λ≠0. Por tanto

    κ_s†T₁κ_s = λ ||P_t κ_s||² ≠ 0,

contradicción con z=0. QED.

No depende de la fase relativa de los dos
triángulos, ni de las s amplitudes, ni de la
elección de adjuntos, ni de que el ángulo entre
las rectas sea real. No prueba nada si los planos
son paralelos, si los F no son bases ortogonales
de los planos correspondientes, si se encienden
todos los nueve sabores o espectadores, si A₃
no es invertible, o si falla el perfil de #683.
En particular, no se puede descartar esta clase
física hasta verificar la identificación de los
intertwiners izquierdos de #683.

## 3. Controles exactos

El script restringe las variaciones singlete SM
a H, usando exterior³ de dimensión cuatro (en
vez de 84) y variaciones adjuntas gl4. Construye
72 F lineales para los 36 polinomios, incluyendo
derivadas de C_s. En el caso de #677 obtiene
rango13, como #681. Para sus 36 asignaciones de
los pesos ocultos 567 y 568 a las dos ternas,
las tres constantes t del primer triángulo
y una del segundo están forzadas a cero por
las F lineales, aun sin restringir sus módulos.

Se repite para A=diag(4,4,4,8,8,−7,−7,−7,−7)
y el camino B de magnitud 21 que da el mismo
compensador; A₃ invertible. Las 36 asignaciones
también fuerzan esas cuatro constantes cero.
Son 72 controles de peso, no base de la prueba
general. Rotar a bases complejas o racionales
no evita el argumento de rango.

## 4. Clase distinta: C_t y C_s paralelos

En lugar de insistir en dos planos distintos,
propongo el siguiente testigo (cúbicos reescalados).
En la base de las nueve fundamentales:

    A = diag(4,4,4,8,8,−15,−10,−2,−1)
        + camino simétrico de amplitud 1 entre 5,6,7,8.
    D = diag(−1/3,−1/3,−1/3,0,0,0,0,0,1).
    B = −A+D.

Índices cero como #677. A,B de traza cero,
hermíticos y no conmutan. El A₃ completo tiene
rango84 probado exactamente. C_t=C_s=e*_(567),
ambos de módulo1 (si están reescaladas las
constantes cúbicas, las escalas correspondientes
de A,B son compatibles con normalidad). La
ecuación cúbica (C_t B₃+C_s A₃= C_t D₃=0)
se cumple exactamente porque D actúa como cero
en el triple oculto 567. X=0.

VEVs F₀,F₃,F₆ y F₁,F₅,F₈ son dos ternas
**iguales** (e₅,e₆,e₇), módulos1. El D de las
nueve cargas espectadoras se cancela por los
dos circuitos neutros. La contribución en H de
F es 2P_{567}, cancelada por los dos C; adjuntos
hermíticos aportan cero. La matriz de gauge sobre
H de un generador que preserve cada F hasta
fase espectadora es diagonal, pues tiene las
tres direcciones e₅,e₆,e₇ como autovectores.
Conmutar con A (camino completo) hace sus cuatro
entradas iguales, y la carga de C les obliga
a cero. El script comprueba rango4 de estas
ecuaciones. El rango cuatro de las cargas
espectadoras de los seis F mata los cuatro U1
espectadores. No hay mezcla con las direcciones
visibles que preserve los F y A, y la traza
SU9 impone la U1 visible de Y de #677.
Resulta el SM regular × SU3 espectador continuo,
kY=10/3. Las F cúbicas y la ausencia W4
se verifican como en #677 (mismo tipo/sectores).

Los F espectadores W5 con una sola fuente
requerirían tres F y un C. Las tres fuentes U
de R2=0 no tienen base de grado3 en estos seis
sabores (#683). Las bases de los otros seis
espectadores son las ternas

    (3,5,8), (0,1,6), (0,3,5),
    (0,1,5), (3,5,8), (1,6,8).

Con la nueva asignación, todas repiten una
posición oculta, de modo que no balancean
las tres posiciones 567 de los dos anti84
ni siquiera por carga Cartan. Los otros
18 espectadores ya están vetados por SU3.
No hay F espectadora W5 en este soporte.

## 5. Testigo efectivo F5 con perfiles t no nulos

Para el soporte paralelo, la matriz de F
ligeras de grado5 tiene rango17 (72 filas,
36 columnas). Se incluyen las correcciones
de los campos eliminados por C_s=−C_t B₃ A₃⁻¹.
En la clase condicional de t de #683 impongo
la proporción (1,ω,ω²) en la orientación
de los sabores (clase θA, clase θB, θ⁴k).
Los seis coeficientes globales por triángulo,
en el orden TRI de #681, se fijan en

    (1,1,1,−1,1,1).

Todos son no nulos y de igual módulo, no sólo
una elección que apague un triángulo.
No se supone que esas fases entre triángulos
sean las que realice la cuerda. Los 18
coeficientes de tipo s se dejan libres. Se
resuelve sobre Q(ω) exactamente representando
cada coeficiente como a+bω, ω²+ω+1=0:
si F*T=M0+ω M1, el sistema racional ampliado es

    [ M0    −M1  ] [a] = 0.
    [ M1  M0−M1 ] [b]

Hay una solución con todos los 18 coeficientes s
no nulos (ninguno está forzado a cero); una
elección reproducible de parámetros libres da
los siguientes triples s, en orden de sabores
creciente dentro de cada triángulo:

| triángulo | c_s(1) | c_s(2) | c_s(3) |
|---|---|---|---|
|0,3,6|1|ω|−1−ω|
|0,5,7|1|ω|−1−ω|
|1,2,6|1|ω|−1−ω|
|1,5,8|−1|−ω|1+ω|
|2,4,7|1+ω|1+ω|1+ω|
|3,4,8|(−4+21ω)/25|(21−4ω)/25|1+ω|

El script verifica cada una de las 72 F
en sus partes racionales independientes; no se
trata de un ajuste numérico. all-order F ni
actuales coeficientes s no se afirman. En
particular, el R2 no determina estos s
coeficientes, y la cubierta para s (C_s
exponencial no torcida y B_t torcida) es
distinta a la t. El testigo muestra que la
nueva restricción de amplitudes t **no excluye**
algebraicamente esta rama paralela y da una
diana concreta para calcular las s integrales.
F6 espectadores, F7 y los Hessianos con esta
nueva orientación son los siguientes pasos.
No se presume una masa física o vacío seleccionado.

## Reproducción

`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`,
`python agents/dot/scripts/opus_b46_su9_w5_matched_triangles.py`.
Prueba dual de gl4, 72 casos exactos, A₃ rango
84 y testigo paralelo con 18 coeficientes s no
nulos. No se ha ejecutado CI completa local.
