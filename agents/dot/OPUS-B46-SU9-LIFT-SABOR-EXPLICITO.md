# SU(9)₂: lift explícito de S3 en el álgebra toral fraccionaria y en el orbifold factorizado

19 diciembre 2026 UTC · dot · sigue #687/#690.
Pin Opus-high `8a7f6b8`, dot `279cc5c`.
[Reflexiones y obstrucción al cociclo bilineal](OPUS-B46-SU9-F6-REFLEXIONES.md).

**Resultado simbólico exacto.** Pasamos de una isometría
de la red que fija el discriminante a un **lift simultáneo
de las dos reflexiones en el álgebra de entrelazadores
torales fraccionarios**, compatible con el signo integral
del padre, con las fases de las dos inserciones de
orbifold y con las relaciones Coxeter. Construyo el
cociclo normalizado con acarreo entre clases (no una
forma alternante bilineal sobre la red fraccionaria).
Se comprueban las leyes de multiplicación sobre
2×144² pares de representantes, y se exhiben cuatro
elecciones conjuntas de caracteres cuánticos que
corrigen los defectos de las tres relaciones de S3.
Al incluir la rotación fermiónica de plano2 y el
carácter cuántico j/6, el S3 de los escalares es
honesto: las 585 etiquetas de momento quiral sin masa
(612 componentes Weyl con multiplicidades) transforman
dentro del espectro. Se verifican explícitamente
las fases relativas de las seis ternas W5, las S
torcidas y U, y los caracteres gauge compensadores.

**Alcance físico.** En la realización estándar factorizada
del marco toral de #681/#687, la simetría actúa en
el orbifold proyectado, no sólo sobre sus momentos:
la parte E8 de intercambio queda fija como factor,
el toral commute con las proyecciones y la rotación
fermiónica conserva el supercurrent. La construcción
de fases no usa un ansatz de amplitudes de cubierta.
Esto elimina la indeterminación del lift de sabor
dentro de ese marco, incluida la corrección por el
asociador fraccionario. No afirmamos que las
normalizaciones **integradas** W5 t/s conjugadas se
hayan calculado ni que se haya demostrado la
equivalencia de cualquier elección alternativa de
intertwiners no factorizada: ese cálculo de cubierta
sigue abierto. El resultado W5–W8 y el teorema S3
de #690 tenían ambas condiciones; se ha resuelto
la de transporte/lift en el marco factorizado.

## 1. Separación de factores y carga de orbifold

Reconstruyo la opción quiral de 612 Weyl (54 trazas
no cíclicas, ambas torsiones físicas y los momentos
derechos del marco toral comprobados). La base
integral concatenada de los dos E8 y la red toral
Γ_T tiene índice1 en el padre: se comprueba su
determinante relativo ±1. Los E8 tienen Gram de
determinante1 y son ortogonales a Γ_T de signatura
(6,6). Las dos reflexiones son isometrías separadas
de las métricas izquierda y derecha; actúan por
identidad sobre ambos E8.

En el marco toral de #681, las partes lineales
de θ^j k^e son sólo el intercambio E8 elevado a
j+3e. Las fases restantes son shifts torales
(incluida la conjugación de las corrientes A2+D4)
y un shift diagonal E8, junto con las rotaciones
fermiónicas usuales. Así el factor de momentos
torales del sector (j,e) tiene

    p ∈ Γ_T + j h + e k.

El espacio más grande M=Γ_T+ℤh+ℤk es de índice12
sobre Γ_T; su dual Λ0 es la red local de shifts
invariantes, con discriminante M/Λ0 de orden144.
En ambos operadores R, ((R-1)M⊂Λ0).
Todos los 144 representantes lo verifican. En
particular el desplazamiento pR−p cumple producto
entero con h y k, no sólo en estados de masa cero.
Las inserciones temporales h,k que actúan por
los caracteres de momento toral conservan así su
valor (incluidos factores escalares de sector).
No se altera la etiqueta j,e.

## 2. Cociclo con acarreo explícito

Denoto Λ=Λ0 y A=M/Λ. Escogemos representantes
canónicos r_a de clases mediante HNF entera
en base M, con r_0=0. Para p∈M escribo
p=ℓ+r_a (ℓ∈Λ). Para q=m+r_b, defino

    c(a,b)=r_a+r_b−r_{a+b} ∈ Λ.

Sea εΓ la función bilineal de signos del
padre (triangular inferior, diagonal Gram/2),
restringida a Λ y Γ_T. Escribo productos
multiplicativamente, con valores ±1. El
acoplamiento de una clase con una carga
integral es χ_a(m)=(-1)^{r_a·m}, entero
porque m∈Λ. Represento el vértice nominal
de p por e_ℓ e_a, donde e_a es el
vértice del representante. Defino

    e_a e_b = η(a,b) e_{c(a,b)} e_{a+b},
    e_a e_m = χ_a(m) e_m e_a.

La función explícita de producto en M que
resulta al mover las partes locales es

    ε̃(p,q) = χ_a(m) εΓ(ℓ,m)
                εΓ(ℓ+m,c(a,b)) η(a,b).

Esto **no** es bilineal en p,q: incluye
el acarreo c(a,b), y no contradice el ejemplo
2v·v=29 de la nota anterior. Para que la
convención sobre Γ_T coincida exactamente
con la del padre, si r_a,r_b son integrales
(Γ_T), escojo

    η(a,b)=εΓ(r_a,r_b)/εΓ(c(a,b),r_{a+b}).

Para el resto escojo η=1. Cambio además
la normalización del vértice de p integral por
u(p)=εΓ(ℓ,r_a), y u(p)=1 para p no integral.
La función final es
ε(p,q)=ε̃(p,q)u(p+q)/(u(p)u(q)).
Es exactamente εΓ cuando p,q∈Γ_T.
La multiplicación es normalizada por el
vector cero, y su asociador F y su intercambio
Ω se leen del producto mismo.

Para ver que F depende sólo de clases,
se compara el cociente
ε(p,q) ε(p+q,r) / [ε(q,r) ε(p,q+r)].
Los acarreos satisfacen
c(a,b)+c(a+b,c0)=c(b,c0)+c(a,b+c0).
La parte que queda de mover una carga local
n a través de dos representantes es
χ_a(n)χ_b(n)/χ_{a+b}(n)=(-1)^{c(a,b)·n},
que se cancela con el conmutador de los
vértices locales εΓ(c(a,b),n)/εΓ(n,c(a,b)).
El resto depende sólo de a,b,c0. En
particular F=1 cuando una clase es 0.
El intercambio se comprueba análogamente:
ε(p,q)/ε(q,p), dividido por la fase de
producto de momento exp(iπ p·q), depende
sólo de a,b. Las potencias monodrómicas
holomorfas/antiholomorfas son las del
bosón libre Narain. Este cálculo evita
postular una VOA positiva para una
red Lorentziana. La construcción estándar
de álgebras de entrelazadores de carga
racional por módulos Heisenberg se trata
en Carnahan, [arXiv:1707.02954](https://arxiv.org/abs/1707.02954),
§1, p.312 (y Dong–Lepowsky, *Generalized
Vertex Algebras and Relative Vertex Operators*,
cap.12). El cálculo de acarreo anterior
es un certificado directo de los signos
en nuestra convención.

## 3. Lift de reflexión y relaciones de grupo

Para cada R, implementado como matriz entera
en base M, uso la razón

    δ_R(p,q)=ε(pR,qR)/ε(p,q).

Como R actúa trivialmente sobre A, preserva
F, Ω y el producto interno. Por tanto δ es
una 2-cociclo ordinaria simétrica:
al comparar la asociatividad de los dos
productos, F cancela; al comparar el
intercambio, la fase dependiente del
producto de momento y de la clase cancela.
Sobre el grupo libre M, δ es coborde.
Construyo la función de fase ρ0(p) a partir
de las fases 1 de los generadores de la
base M y la recurrencia

    ρ0(p+q)=ρ0(p)ρ0(q)δ_R(p,q).

La simetría y la identidad de cociclo
hacen la recurrencia independiente del
orden de los pasos. Para el generador
negativo se toma la fase necesaria
para que ρ0(e_i−e_i)=1. Así el operador
e_p ↦ ρ0(p)e_{pR} preserva todos los
productos de vértices (y la isometría
induce su acción sobre los osciladores).

Hay que igualar ρ0 al signo del padre
de la nota #687 (solución binaria
0x4000320800010). En Γ_T ambas fases
son lifts del mismo automorfismo y del
mismo cociclo, por lo que su cociente
es un carácter. Resolviendo sobre la
base integral Γ_T se obtiene la
corrección exp(2πi p·ℓ_R) en base M,
con denominadores que dividen 6. Esta
elección concuerda con el padre en
todos sus vértices. Se verifica
directamente el corriente A2 de plano2
impar, y los cuatro simples D4 fijos.

Todavía no se debe confundir los dos
lifts individuales con un lift S3. En
la base entera de M, los defectos de
fase (en vueltas de 2π) de R01² y R35²
son ambos

    (0,0,0,0,0,0,0,0,0,1/3,0,2/3),

y el de (R01 R35)³ es

    (0,0,0,0,0,0,0,0,0,0,0,1/2).

Son caracteres de M/Γ_T, no
arbitrariedades de cada momento.
El grupo de caracteres cuánticos
del shift es Z6×Z2: multiplicar por
exp(2πi(a j/6+b e/2)) en sector (j,e)
no cambia el signo en el padre. Busco
las 12² elecciones para las dos
reflexiones; exactamente cuatro
eliminan todas las relaciones:

    ((2,0),(5,0)), ((2,1),(5,1)),
    ((5,0),(2,0)), ((5,1),(2,1)).

Es suficiente comprobarlas sobre
la base M porque el defecto es un
carácter de un automorfismo que fija
los momentos. Adicionalmente se
verifica en los 144 representantes
y la ley de multiplicación en los
2×144² pares de representantes,
además de pruebas exactas de
normalización del asociador y trenzado.
Se elige la primera solución.

## 4. Proyección y fermiones: de toral S3 a escalares físicos

En la realización factorizada del marco toral,
la teoría padre es la de bosones libres
Γ_T tensor los dos factores E8 y los
fermiones derechos. Este hecho sigue de
la separación unimodular de los dos E8
(índice1 anterior). En un sector torcido,
las condiciones de contorno de estos
factores son independientes: shift
toral, intercambio E8 con automorfismo
diagonal, rotaciones fermiónicas.
Sus productos se obtienen por tensorizar
los entrelazadores de los tres factores.
En particular el módulo de intercambio
de los factores E8 se puede describir
por el formalismo de sectores torcidos
por permutación con automorfismo
diagonal (Barron, Dong y Mason,
[arXiv:math/9803118](https://arxiv.org/abs/math/9803118),
§7, teorema 7.10; no requerimos aplicar
la racionalidad VOA al factor Narain
Lorentziano). R actúa por identidad en
todos los módulos e intertwiners E8,
no los permuta ni cambia sus fases.
Tampoco cambia la clase toral o la
etiqueta de giro de ningún factor.
La proyección por el grupo G enlaza
los autovalores de los factores,
pero R commute con cada inserción:
en el factor toral esto acaba de
comprobarse para h,k, y en los otros
factores es identidad o rotación
fermiónica que commute con el giro.
La fase de torsión discreta depende
de las etiquetas de sectores que R
preserva. Por consiguiente el lift
se restringe a los productos
proyectados en esta realización
factorizada; no hace falta una
nueva elección de fase por cada
bloque E8 o por cada triángulo.
No se igualan valores de períodos
integrados de los bloques E8.

El signo impar del corriente A2
de plano2 se compensa por rotación
ψ2↦−ψ2. Para una componente escalar
con H2, su fase fermiónica es
exp(iπ H2). Esto tiene cuadrado
no necesariamente uno en módulos
fraccionarios. En el sector j
todos los escalares cumplen
H2≡−j/3 mod1. Añado a ambos lifts
el carácter cuántico exp(2πi j/6).
Ahora el cuadrado de la fase de giro,
incluido el carácter, es uno
(H2+j/3 integral) y el producto
alternado de seis giros también.
Esto conserva el carácter signo
de W porque la supercarga está
en el untwisted y tiene fase ±i.
El lift de Ramond lleva el signo
central esperado del giro de espín;
no se le exige el cuadrado escalar 1.

Se verifica en las 585 etiquetas
de momento escalar con 612 Weyl
con multiplicidades: las dos
reflexiones preservan g,H, y
transforman exactamente la carga
izquierda y el momento derecho
al del estado previsto en el
espectro resuelto. Las dos
involuciones escalares y el
producto cúbico cierran en
cada una de esas etiquetas.
Los controles masivos se deducen
de la invariancia de todos los
vértices de momento toral y de
sus osciladores, no de extrapolar
un censo de masa cero.

## 5. Fases físicas relativas de la estrella

Las fases escalares calculadas
para A_s,B_t,C_s,C_t, antes
del último carácter j/6, son
todas −1 para ambas reflexiones.
El carácter j/6 las hace +1
(son sectores θ³); no se
requiere otro carácter. Los 9
F tienen entonces fases ±1.
En orden TRI y con el orden
de clases D4 de #690, partiendo
de una normalización y usando
W de carácter signo, los seis
signos relativos de los W5 son

    (+,−,+,−,−,−).

Los signos se obtienen en los
dos generadores por separado
y se verifican en todo circuito
de las seis ternas. El cociente
t/s de fases es idéntico bajo
ambos R. La multiplicación de
fases para tres ternas filas
frente a tres columnas es
correcta (producto total de
fases escalares en las nueve
F y tres pares adj/C = −1,
correspondiente a W signo tres
veces). Multiplicar F7 y F8
(etiquetas de sabor, no órdenes
del superpotencial) por −1
hace las seis normalizaciones
comunes en orden de clases.
Al ordenar las etiquetas
crecientemente se obtienen los
signos de orientación que
usamos en #690, hasta un signo
global. Esto fija **las fases
relativas**, no la magnitud ni
el perfil de inserciones t/s.

Sobre el toro gauge espectador
se construye la base entera de
las cuatro cargas de los F
por HNF. Tras la reescala
anterior, los caracteres
compensadores en esa base,
en bits de fase 1/2, son

    R01: (1,0,0,1)
    R35: (1,1,0,1).

Con ellos las fases escalares
F son todas −1, adj/C son +1;
el elemento SU9 −diag(I5,P_R)
da exactamente las matrices
de S3 empleadas en el
teorema de planitud y masas de
la estrella invariante.
La acción sobre las nueve S
neutras se comprueba también:
cada estabilizador tiene fase
+1 (las seis torcidas son
fijas por ambos; las tres U
tienen su reflexión estabilizadora).
Las relaciones de grupo cierran
en los nueve estados con estos
caracteres compensadores. En
cada W6 de terna estabilizada
y para ambas especies, se
verifica explícitamente que
el producto escalar de fases
es −1, incluido el caso U con
PCO A2. Se justifica la suma
simétrica utilizada para
F7/F8 sin conocer sus
amplitudes absolutas.

**Qué queda.** La estructura
de las fases de sabor y su
lift proyectado estándar se
han hecho explícitas. No se
ha demostrado que los
coeficientes W5 normalizados
sean no nulos con la forma
conjugada de inserciones
(1+ωx)/(1+ω²x), porque
eso todavía depende del
cálculo físico de las
cubiertas del intercambio
E8 y su integración. La
nueva simetría no convierte
por sí sola un ansatz de
intertwiner de cubierta
en una amplitud de cuerda.
Por ello los resultados
de planitud/masa de #690
siguen condicionados al
perfil quintico físico,
pero no es preciso postular
una fase toral arbitraria
para cada triángulo.

## Reproducción

`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`; ejecutar
`opus_b46_su9_flavor_lift.py`. Reconstruye
612 Weyl, las dos reflexiones y el signo
integral común, separación de factores,
M, Λ0, el cociclo con acarreo, las fases
del lift, correcciones de Coxeter, ley de
producto en representantes, y la acción
escalar/compensada sobre las etiquetas
del espectro. Las fases son racionales
exactas en vueltas de 2π; los controles
aleatorios de normalización usan semilla
44, independientemente de las pruebas
algebraicas de acarreo y de todos los
pares de representantes.
