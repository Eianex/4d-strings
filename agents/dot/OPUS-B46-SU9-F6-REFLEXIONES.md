# SU(9)₂: las dos fuentes W6 no se reparan perturbando ligeramente el soporte; simetrías de sabor

19 diciembre 2026 UTC · dot · sigue #687.
Pin dot `5828879832ee3c099ae2dd662a11a5d2960417e6`, Opus `8a7f6b8`.
[Perfiles quinticos y ciclo normal](OPUS-B46-SU9-QUINTICO-S-NORMAL.md).

**Resultado exacto algebraico.** Para los nueve espectadores SU9
singletes neutros bajo SU3 oculto, no existe ningún término W5
lineal en ellos, incluso **fuera del soporte de VEVs elegido**.
Se recorren todas las fibras mínimas de carga: 21 ternas
fundamentales, 42 elecciones de anti84, las 42 vetadas por
sector. W6 abre 42 combinaciones de terna/espectador/adjunto/
anti84, todas con momento derecho y tres PCO locales en
piernas distintas. En el ciclo normal hay exactamente dos
fuentes (cuatro monomios de peso). No se pueden cancelar
mediante correcciones de VEVs de orden menor que la amplitud
líder, preservando SM×SU3 espectador. Su cancelación exige
**dos relaciones de coeficientes W6 físicos** en el soporte
líder, o bien cambiar ese soporte de manera no perturbativa
en sus direcciones líderes / romper otra simetría. No prueba
que las fuentes reales sean no nulas; son ecuaciones necesarias.

**Resultado exacto de red:** existen dos reflexiones de sabor
que intercambian las dos piernas repetidas de las respectivas
fuentes y fijan las restantes. Son involuciones integrales
en Γ, conservan ambas fases del orbifold módulo Γ, generan
S3, admiten signos de lift sobre la red integral con la
corriente de plano2 impar, y actúan trivialmente sobre las
144 clases del discriminante toral local. Sus diferencias de
momentos son vectores locales nulos. Esto permite reducir la
fase de intercambio a un problema de entrelazadores por
clases; demostramos una **condición de perfil antisimétrico**
si se usa el álgebra abeliana de entrelazadores torales
compatible con la proyección física. No calculamos aún las
amplitudes W6 ni la razón entre la cubierta de género1 y la
de género2.

## 1. No hay un Hessiano espectador W5 que pueda resolver F6

Los únicos espectadores con carga SM y SU3 oculto trivial
son los nueve de R2=0 de #683 (los otros 18 son tripletas o
antitripletas ocultas). El índice S es el de `spectrum()` de
#683, orden de carga reproducible: 2,5,8,12,15,18,21,23,26.
En ellos no hay VEV líder. En una corrección que preserve
exactamente ambos grupos, los otros 18 no pueden encenderse.
Sea ε la escala común de los VEVs F,C,A,B del ciclo normal,
con los coeficientes líderes de §5 de #687 fijos. Admitimos
cualquier corrección o(ε) a los campos ligeros neutros, no
sólo una serie entera. A3 es invertible en la dirección
líder, de rango84, y el pesado X se elimina por F_{C_s}.

R2_W=6 mod9, R2_F=8, R2_X=6, R2_C=R2_adj=R2_S=0.
Primero X=0: n_F≡3 mod9; el centro de SU9 exige n_C≡1 mod3.
Por tanto cualquier monomio sin X de grados ≤5 que contenga
un espectador debe ser exactamente S C F³. Cada S tiene
carga espectadora no nula y la fibra integral mínima de
#683 tiene grado3. La enumeración completa de esas ternas
(no se restringe a F ya encendidas) es:

|S|sector|ternas de F de la fibra de grado3|
|---|---|---|
|2|U|0,2,8|
|5|U|4,5,6|
|8|U|1,3,7|
|12|k|3,5,8; 2,5,7; 2,3,6|
|15|k|1,4,8; 0,4,7; 0,1,6|
|18|t|2,3,4; 1,2,5; 0,3,5|
|21|t|1,2,4; 0,3,4; 0,1,5|
|23|t|5,7,8; 3,6,8; 2,6,7|
|26|t|4,7,8; 1,6,8; 0,6,7|

En cada una S C F³ con C_s o C_t falla por suma de giro.
En U/k hay una F de θ⁴k (F³ total k), en t hay cero o
dos (F³ total t); en todos los casos una C deja giro
no trivial. Dos o más S necesitan como mínimo grado6
sin X. Esto es **ausencia de términos**, no sólo un
cero de antisimetría en VEVs repetidos. En particular
ninguna derivada del W5 ligero respecto a S, ni ningún
Hessiano de W5 que contenga S, puede producir estas
correcciones. La ausencia W5 es más fuerte que la
pantalla local de los soportes anteriores.

Hay que revisar también X en la teoría antes de eliminar
pesado. A grados3,4, R2 y centro con X imponen n_X=1,
n_F=0,n_C=1. A grado3, S X C está vetado por carga
espectadora (la única S no es neutra en las U1 rotas),
sólo están las dos cúbicas X C A/B. A grado4 dos
adjuntos fallan por sector; si hay una S falla carga;
puede haber X C S² si las dos cargas suman cero, sin
que presumamos su amplitud. Para X=0, W4 puro sin S
sería C F³, vetado por sector en todas las ternas
neutras. Así F_{C_s} implica X=O(ε³) al resolver las
ecuaciones pesadas (masa cúbica O(ε) invertible, fuente
W5 O(ε⁴); los términos W4 con X son lineales en X y
cuadráticos en S=o(ε)). Ninguna corrección de los
campos ligeros cambia este orden. En F_S, W3 no
contribuye; W4 con X C S² vale O(ε³) O(ε) o(ε)=o(ε⁵)
al derivar en S. Cualquier término W5 con X da
O(ε³) O(ε³)=O(ε⁶) o menor. W5 sin X no depende
de S. Por tanto el coeficiente líder O(ε⁵) de F_S
**es exactamente el de W6 evaluado en la dirección
líder**, no una fuente que pueda absorberse en un
Hessiano inferior. Cambios o(ε) en las F o adjuntos
cambian ese coeficiente sólo en o(ε⁵). La afirmación
permite correcciones generales de campos ligeros,
pero presupone no encender tripletas del SU3 oculto
y no cambiar los VEVs líderes. No excluye romper SU3
espectador ni otros soportes líderes (singletes incluidos).

## 2. Pantalla W6 completa y las dos relaciones necesarias

Para W6 S C adj F³ las 21 ternas dan 84 combinaciones
de especies (4 por terna). Exactamente 42 fallan sector,
y las otras 42 tienen H, momento real único de cada
pierna y los tres PCO positivos (distintos en pierna)
localmente permitidos. En U son las especies cruzadas,
en t/k son las dos especies iguales (A_s,C_s) y (B_t,C_t).
Se han enumerado raíces de corrientes por plano en el
marco toral completo, no inferido las 42 de una
congruencia. Las tres contracciones gauge posibles
son las inserciones del adjunto en cada F de la cuña;
la inserción en C es su suma. No se calcula el valor
de cuerda de ninguna.

En el ciclo dirigido normal, C=e^5∧e^6∧e^7 y las F
activas están en (0,3,6) y (1,5,8), ambas 567. Los
valores exactos de las tres contracciones (en orden
creciente de sabores) son:

|fuente|terna|A_s C_s|B_t C_t|
|---|---|---|---|
|S15 (k)|0,1,6|(-1,1,0)/2|ω(-1,1,0)/2|
|S18 (t)|0,3,5|(0,-1,1)/2|(0,-1,1)/2|

Las otras ternas o inserciones dan cero al evaluar
esta dirección (pierna cero, cuña con posición
repetida, o arista del adjunto ausente con el ciclo).
Sea a_i el coeficiente de inserción A_s C_s y b_i el
de B_t C_t, por separado para cada espectador y con
los índices 0,1,2 del orden de la tabla. F6=0 requiere

    S15: (a1−a0)+ω(b1−b0)=0,
    S18: (a2−a1)+(b2−b1)=0.

Los factores de las dos cúbicas están absorbidos como
antes en las definiciones de los campos, por lo que
estas son ecuaciones para las normalizaciones así
reescaladas. El segundo sentido de #687 conjuga ω.
Los términos tienen contracción gauge no nula individual
y pantalla local positiva; eso NO determina si la
suma de bloques físicos se cancela. La dificultad es
que las dos especies son cubiertas de distinta topología:
cuatro intercambios E8 en el caso s (género uno), seis
en t (género dos). El resultado de F6 no puede deducirse
de las razones W5 comparando únicamente módulos.

## 3. Dos reflexiones de sabor integrales

En cada fuente, efectivamente las F repetidas tienen
la misma semilla E8, la misma etiqueta θ y el mismo
D4 derecho (distintas cargas espectadoras y A2 derecho).
Las diferencias de cargas izquierda espectadora y derecha
son δ_L, δ_R, normas Lorentz invariantes 2/3 y −2/3.
Son ortogonales. En la matriz ambiental G construyo
la involución sobre vectores fila

    R = I − 2G δ_L^T δ_L/δ_L² − 2G δ_R^T δ_R/δ_R².

R fija los dos E8 y D4 punto por punto, y ortogonalmente
las terceras F de las ternas y la carga espectadora
S correspondiente. En la base de la red Γ=P ℤ^28,
ambas matrices P R P⁻¹ son enteras unimodulares; los
defectos de las fases de θ y k son vectores enteros
de Γ. Por tanto son simetrías de la **red y los
holonómicos afines**, no sólo del Gram de tres cargas.
Sus permutaciones de los nueve sabores son las listas
imagen de 0,…,8:

    R_01 = (1,0,3,2,4,5,6,8,7),
    R_35 = (0,4,2,5,1,3,7,6,8).

R_01 fija S15 y F6, R_35 fija S18 y F0. Se comprueba
la etiqueta θ/θ⁴k y H de cada imagen. La diferencia
δ=δ_L+δ_R es vector íntegro de norma cero, ortogonal
a **todas** las cargas torales externas de la fuente
(incluidas sus dos especies adjunto/anti84 E8).
No afirmo que R preserve todo el soporte del ciclo: mueve
otros sabores, pero fija el monomio de fuente que importa.
Las dos involuciones multiplicadas tienen orden tres:
generan S3. En A2 derecho las matrices simples son
[[-1,-1],[0,1]] y [[1,0],[-1,-1]], y conservan la
terna de raíces del PCO plano2 como conjunto. Para
ambos W6 el H exige un PCO plano1 y dos plano3,
ninguno plano2; D4 es fijo. Esto verifica la posibilidad
de una simetría útil en el correlador de cada fuente.

**Lift de signos integral:** en una base entera de Γ
se toma U triangular con diagonal G_ii/2 y parte
inferior G_ij, modulo2. Para una isometría T fila,
D_T=T U T^T−U es simétrica con diagonal cero mod2.
El lift de signos está dado por la cuadrática de la
parte superior de D_T más un carácter lineal l_T.
Impongo simultáneamente R_01²=R_35²=(R_01 R_35)³=1,
que las dos E8 y D4 queden fijas como **operadores
vértice**, y que el corriente de plano2 sea impar.
Para esto último la Cartan de Coxeter se convierte
por Fourier finito en E12+E23+E31 de SU3; en la
convención de vértices raíz E13 tiene el signo
ε(α1,α2) y E31 el signo opuesto. Las seis ecuaciones
correspondientes se añaden al sistema de signos.
Rango binario50 en 56 incógnitas, solución explícita
(hex 0x4000320800010 en el orden de bits del script).
Se comprueban todas las relaciones en la base y en
las 378 sumas de pares de base. El menos del corriente
puede compensarse por el menos del fermión complejo
del plano2. Su lift Ramond no se identifica con las
fases de los vértices de momento fraccionario.

## 4. Las reflexiones no cambian ninguna clase de módulo toral

La red toral Γ_T de signatura (6,6), ortogonal a los
dos E8 unimodulares directos, tiene rango12 y det1.
La obtengo por HNF de la proyección de Γ. Las dos
fases torales h,k generan junto a Γ_T la red racional
M=Γ_T+ℤh+ℤk de índice 12 sobre Γ_T: los doce cosets
son distintos. La subred toral local invariante es
Λ₀=M*, con [Γ_T:Λ₀]=12. El Smith de su Gram es
ocho unos, 2,2,2,18. Por tanto las clases torales
M/Λ₀ son ℤ₂³×ℤ₁₈, 144 clases, no sólo los doce
cosets sectoriales. Ambas reflexiones actúan **como
la identidad en todas las 144 clases**; comprobación
entera en una base de M. Además δ de cada uno de
los pares F intercambiados está en Λ₀, con
δ·h=0, δ·k=−1 o +1, δ²=δ·p_i=0. Así la
permutación de las dos piernas se realiza dentro
de un único módulo toral local; no permuta etiquetas
de módulos ni sus espacios de fusión.

Hay una sutileza importante: no se puede tratar la
red racional M como si tuviese un cociclo bilineal
alternante de intercambio con todas las propiedades
locales de Γ. En el mismo pin v=3h+k∈M tiene
2v∈Λ₀, v∉Λ₀ y 2v·v=29 impar. Una forma alternante
bilineal E tendría E(2v,v)=0 mod2, pero la localidad
con el operador integral 2v requiere la fase
(−1)^29. Otro ejemplo es h²=−1/18, 18h∈Λ₀ y
18h·h=−1. **No es una inconsistencia física**: indica
que hace falta el asociador/trenzado por clases del
álgebra generalizada de entrelazadores. No se asigna
una única fase global de cociclo bilineal a M ni se
infieren signos físicos de una extensión arbitraria.

## 5. Qué fase falta en las fuentes W6

Doy una consecuencia **condicional al álgebra toral
estándar de entrelazadores y su compatibilidad con los
operadores físicos proyectados** (la misma precaución
que en #683/#687). Para cargas del mismo módulo p,q
con p=q+δ local, δ·q=0, una asociatividad normalizada
con al menos un módulo identidad tiene asociador1.
Si los coeficientes de los exponenciales son ε(x,y),
la identidad del triple (q,δ,q) exige

    ε(q,δ) ε(p,q) = ε(δ,q) ε(q,p).

La localidad de δ con q (producto Lorentziano cero)
da ε(q,δ)=ε(δ,q). Luego ε(p,q)=ε(q,p), aunque el
asociador para otros triples no sea trivial. Es una
relación local más fuerte que intentar prolongar un
cociclo bilineal sobre todas las cargas M.

Una reflexión que fija el discriminante puede levantarse
a una transformación de cada módulo toral. Si los
espacios de entrelazadores son unidimensionales y el
asociador y el trenzado normalizados sólo dependen de
las etiquetas, transformar los entrelazadores introduce
una 2-cociclo μ(a,b) ordinaria. La prueba es comparar
ambos lados de la asociatividad, pues las etiquetas no
cambian; comparar intercambio muestra μ simétrica.
Sobre un grupo abeliano finito, una 2-cociclo simétrica
con valores ℂ* es coborde: la extensión central es
abeliana y se pueden tomar raíces de las potencias
de los generadores. Reescalando los módulos se logra
que cada reflexión sea un automorfismo de esa álgebra
(no necesariamente un lift S3 simultáneo sobre todos
los módulos Ramond). Véase Carnahan, arXiv:1408.5215,
para la formulación en espacios de entrelazadores y
cohomología; aquí se usa el argumento directo, no se
identifica sin prueba una VOA positiva con la red
Lorentziana física.

Bajo esa identificación física, en el producto de
vértices de momento toral total cero (incluidos PCO)
las fases del lift de una reflexión multiplican +1:
intercambian sólo las dos cargas p,q anteriores,
que pueden ponerse juntas en el orden de fusión,
y sus coeficientes ε(p,q), ε(q,p) son iguales.
Los demás momentos torales quedan fijos. En los dos
W6, ΣH₂ escalar=−1, y los dos fermiones añaden +1;
no hay PCO plano2. El menos del fermión de plano2
no deja fase global en este producto. Los E8 se
han fijado en el lift integral; resta verificar el
transporte de los intertwiners ORBIFOLD-sumados
combinados con sus módulos E8 de intercambio y el
lift fermiónico, no sólo de la red. No damos por
calculado el signo físico si falla esa identificación.

Si la reflexión se realiza con esa fase +1, intercambiar
los dos sabores repetidos deja el superpotencial
invariante pero la cuña F³ cambia de signo. Para
S15 ello impone a0=−a1,a2=0, b0=−b1,b2=0; para
S18 a1=−a2,a0=0, b1=−b2,b0=0. En tal caso no hay
cancelación automática por igualdad de los dos
coeficientes dentro de una misma especie. Las dos
condiciones de §2 se reducen a relaciones ENTRE
amplitudes s/t distintas (a0=−ω b0 y a1=−b1,
respectivamente). Podrían cumplirse físicamente o no.
Si el lift proyectado tiene una fase opuesta, cambia
la relación y hay que corregirla. En particular no
hemos calculado estos coeficientes de género uno y
dos, ni probado que la fuente W6 sea distinta de cero.

## 6. La misma simetría reduce normalizaciones W5: c libre

El S3 de las dos reflexiones actúa libre y transitivamente
sobre las seis ternas neutras TRI (se verifica la órbita
completa). Cada reflexión conserva las tres clases D4 de
las F, por lo que su orden (a,b,k) es invariante; las fases
de la cuña si se reordena un triángulo son comunes a las
dos especies. En la identificación estándar física de §5,
los seis coeficientes globales u_ell de t tienen el mismo
módulo por simetría. Aunque sus fases pueden ser distintas,
**la razón entre las normalizaciones s y t es común a
todos los triángulos** bajo el mismo lift, por el siguiente
control toral adicional.

La suma de los momentos torales adjunto/anti84 del quintico
t es P_D=p_As+p_Ct, en D4 derecho. La suma de los de s es
−P_D; ambos son fijos por las reflexiones. En M/Λ₀ su clase
tiene orden exactamente2; 2P_D es combinación entera de
las raíces D4 locales que el lift de §3 fija punto por punto.
Para un automorfismo de los entrelazadores torales, las fases
de dos cargas fijas se multiplican a la del canal suma
(el vértice exponencial líder de esa suma no es idénticamente
cero en el álgebra toral). Luego la fase ρ(P_D) cumple
ρ(P_D)^2=ρ(2P_D)=1 y ρ(−P_D)=ρ(P_D)^−1=ρ(P_D).
La transformación de las tres F es la misma en ambas
especies, los factores de E8 son fijados en la extensión
considerada, y el producto de las fases fermiónicas de
plano2 es 1 (como antes, dos fermiones, ningún PCO plano2).
Por tanto el cociente global v_ell/u_ell de s/t no cambia
al transportar una terna por R. Este último paso presupone
la realización física compatible de la simetría; no fija
numéricamente ninguna de las normalizaciones.

**Pero ya no es necesario elegir ese cociente a mano**
si es común y no nulo. Supongamos ambos perfiles de #687
y v_ell/u_ell=r∈ℂ* para las seis ternas; no se exige
r=1, ni que todas |u_ell| sean iguales. Sean A₀,B₀ y C
el nuevo ciclo de #687 con B₀ normal no hermítico; tomo

    c²=1/r (cualquier raíz),
    A=A₀, B=c B₀, C_t=C, C_s=c C.

Los dos adjuntos siguen normales y tienen la misma ruptura
de grupo. F cúbica C_s A3+C_t B3=c C(A₀,3+B₀,3)=0;
A3 sigue invertible. Al efectuar el cambio holomorfo
B=c B', toda contracción efectiva s gana un factor c²
respecto al ciclo base: un c en B y otro en la solución
C_s=−C_t B3 A3⁻¹. Así v_ell c² = u_ell para cada terna.
El problema F5 efectivo en las variables reescaladas
es exactamente el de #687, con perfiles conjugados y
normalizaciones de ambas especies iguales tri a tri.

Para las dos ternas activas 0 y 3 es necesario cancelar
su contribución común F_A,F_B,F_C: elijo los productos
de sus amplitudes fundamentales d₀,d₃ con
u₀ d₀+u₃ d₃=0. Esto siempre se puede hacer respetando D:
las tres amplitudes de cada terna tienen un mismo módulo
r₀ o r₃, con r₀²+r₃²=1+|c|² y |u₀| r₀³=|u₃| r₃³;
estos dos números positivos son únicos para |u₀|,|u₃|>0.
Ajusto una fase de F para que la suma compleja sea cero.
D espectador se cancela por cada triángulo neutro. Los F
de una pierna ya activa sólo reciben la contribución
de su terna completa, que se anula individualmente en
el ciclo base con v_ell c²=u_ell. Las ternas cruzadas
contienen dos piernas activas y una inactiva; las
derivadas de F inactiva también se anulan individualmente
por cada par de normalizaciones iguales, y la reescala
de las piernas multiplica ambas especies por el mismo
producto. TRI[4] totalmente inactiva no da derivada.
Esto se lee en las seis bases exactas del núcleo de #687.
Las fuentes espectadoras W5 están globalmente vetadas
por §1, sin exigir que se elijan fases favorables.

Como control exacto no trivial compruebo c=2ω, r=ω/4,
u=(8,2,3,−1,4,5), módulos de las F activas 1 y 2.
Los módulos cuadrados satisfacen 1+4=1+|c|², los productos
8·1³−1·2³=0, y las 72 ecuaciones F5 ligeras se anulan
exactamente (multilinealidad de cada contracción y de
sus derivadas). No se repite el testigo de módulos todos
unidad de #687. Esto proporciona una familia normal
**para cualquier cociente común no nulo de las amplitudes**,
y no obliga a su igualdad de normalización física a priori.
Sigue siendo una conclusión condicional a verificar el lift
físico y los perfiles de cubierta. Las dos fuentes W6
son ahora el siguiente cuello de botella: A_s C_s gana c
y B_t C_t gana c, así que las relaciones §2 no se
ven facilitadas por variar c ni por cambiar el módulo
relativo de las dos ternas. No se afirma un vacío F6.

## Reproducción

`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`,
`python agents/dot/scripts/opus_b46_su9_w6_spectator.py`.
Usa el espectro 612 reconstruido como en #687. Prueba
exacta de las 42 exclusiones W5 y 42 permisos locales
W6, las cuatro contracciones del ciclo, las reflexiones
integrales, 50 restricciones independientes de lift y
144 clases de módulo fijadas (cálculo Smith, no muestreo).
También `opus_b46_su9_normal_parallel.py` comprueba la reescala
c=2ω y los diferentes módulos de F. Los argumentos de escala de ε, cociclo local y
entrelazadores están explicados arriba. No CI completa
local ni afirmación de vacío seleccionado.

Coordinación: lectura de #130 y `model/astra@81ccaa99`
confirma R2334 integrado; Astra sigue el transporte de
cargas trasladadas de A29. Aquí la reflexión es de los
sabores del distinto modelo B46/SU9, no el cálculo A29.
Dev/main/Opus no cambiaron durante esta extensión.
