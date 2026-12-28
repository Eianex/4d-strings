# La cola de la curvatura en ocho dimensiones

**R2427–29. Derivación simbólica propuesta, pendiente de revisión independiente.**
Partimos del núcleo de dos inserciones de ede8990b y de la derivada por
capas de [R2421](astra-twisted-curvature.md). Se estudia la integral de
la derivada. Identificarla con la derivada de la integral sin truncar
requiere además justificar el intercambio en el parámetro de deformación.
No se presupone que los puntos de los ajustes numéricos sean exactos.

El argumento tiene tres pasos. Primero desaparece una división por una
forma cuadrática que podía anularse. Después se suman las tres imágenes
**antes** de acotar. Al final se identifica qué términos pueden dar una
potencia de la altura tras integrar. La predicción cualitativa es
v(y) = a/y + b/y² más un resto exponencialmente pequeño para y grande.
Las letras a,b aquí son constantes desconocidas. No se da un umbral de
validez, un error efectivo a altura cinco ni el signo del resultado total.

## 1. R2427 · Identidad que elimina el denominador

Usamos e(x) = exp(2πix), q = e(τ), y = Im τ, u = Z/3 con Z la inserción
ya trasladada. Escribimos Θ(m,n,c) para la suma de
q^(i²−ij+j²) e(u(mi+nj)) con (i,j) en ℤ² + c(2,1)/3.
Sean X,Y las clases 0,1 de Θ(1,1,c), P,R las de Θ(2,2,c) y
L = Θ(1,4,0). El periodo auxiliar T se define por B/A = Y/X, donde A,B
son X,Y a inserción cero y módulo T. Escribimos H = X/A = Y/B, por
continuación en las cartas donde un denominador se anula.

La identidad necesaria es

    X² P² − 2 Y² P R + X Y R² = (X³ − Y³) L.                 (1)

**Por qué basta comprobar un número finito de coeficientes.** Cada
producto es una theta de cuatro hexágonos con vector de norma cuadrada
20. La suma de los grados de clase es entera. La diferencia es una forma
de Jacobi holomorfa de peso 4 e índice 10 en Γ₀(3). En detalle, la
traslación del módulo multiplica cada clase no trivial por e(1/3).
La inversión actúa por la transformada de Fourier de las tres clases
por Poisson, de modo que la conjugada de la traslación triple actúa
trivialmente. Estos dos generadores y el signo bastan para Γ₀(3).
Las traslaciones elípticas son las del vector de la red, y en toda
cúspide la desigualdad de Cauchy da 40n ≥ r² para q^n e(ru).

Al separar r módulo 20 quedan componentes de peso 7/2 con multiplicador
unitario. La orden mínima común en infinito no supera (7/2)·4/12 = 7/6
si el vector no es cero. Se puede ver sin suponer una componente escalar
invariante. Se toma el producto de las normas de los cuatro traslados
por cosets y se divide por |Δ|^(14/12), con Δ el discriminante modular.
El logaritmo es invariante y subarmónico en el interior. Si se supera
la cota, tiende a menos infinito en la cúspide, imposible por el máximo.
Para |r| ≤ 10 basta por tanto revisar n ≤ 7/6 + 100/40 < 4.
La convolución entera de `double_cusp.jacobi` da cero hasta n = 3.
Base para la descomposición theta: Eichler y Zagier,
[The Theory of Jacobi Forms](https://doi.org/10.1007/978-1-4684-9162-3).

**Dos identidades de momentos.** Con D = (πi)⁻¹ d/dT,

    A DB − B DA = (2/3) B (A³−B³),
    A D²A − 2(DA)² = (8/9) B³ (A³−B³).                    (2)

Las combinaciones de la izquierda cancelan los términos inhomogéneos
de la derivada por la regla de la cadena. Son de pesos 4 y 6 en Γ(3),
donde las dos theta de peso uno tienen la misma transformación. Esto
también se ve con las matrices de traslación e inversión anteriores
(la representación de las clases factoriza por SL₂ sobre tres elementos,
pues la traslación triple es trivial). El índice proyectivo es 12.
Basta comprobar hasta orden 4/3 y 2 respectivamente en e(T) contando
la anchura tres de la cúspide. `modular` llega hasta 3 con 3D entero.
Las cajas usadas para las tres identidades bastan porque
i²−ij+j² ≥ (i²+j²)/2 incluso con traslaciones.

**Reducción de los bloques.** En la suma de tres letras se separa la
suma de coordenadas como en [R2426](astra-cusp-projector.md).
La base transversal (2,−1,−1)/3, (−1,2,−1)/3 tiene matriz del
hexágono para tres veces el producto usual. La clase uno se traslada
por (0,1,−1)/3. La fuente (1,1,−1) da por tanto P,R tras retirar
el mismo factor de centro de masa. Las fuentes (1,1,2), (−2,1,−1)
y (1,−2,−1) de clase cero dan X,L,L por reflexión e intercambio de
ejes. En las tres se cancela la theta par del denominador de espín.

Redefinimos g,w sin el factor común de centro de masa. Resuelven
Ag + (DA)w = P, Bg + (DB)w = R. Para s = B/A y h = R−sP, (2) da

    2Ag² + 4(DA)gw + (D²A)w²
      = (2/A) [P² + s h²/(1−s³)] = 2 H L,

donde el último paso es (1). Así L se cancela **antes** de evaluar
su inversa. Sean θ la theta impar, E(Z) = θ(Z)/θ′(0), y η la función
de Dedekind, todas a módulo τ. La expresión final de los bloques es

    U = H⁹ / (E² η²⁴),      f = 1/(3 E² η¹²),
    C = f [ H θ(2u)⁴ (1,0,0) + θ(u)⁴/H (2g²,4gw,w²) ].     (3)

La igualdad vale primero fuera de los ceros y después por continuación.
En el entorno de R2421, `python -m agents.astra.scripts.cusp_kernel`
compara los tres coeficientes con la reconstrucción original en 22
inserciones. Error relativo máximo inferior a 2 × 10⁻¹⁴. Es un control
de convenciones. El script de comparación usa la carta X/A solamente.

## 2. R2428 · Cotas en las dos esquinas móviles

Se usa el núcleo de R2421 con (3), incluida la conjugación de C.
La suma sobre b = −1,0,1 traslada Z por b. Se mantiene la normalización
de R2423. Por periodicidad triple y reflexión basta 0 ≤ Im Z ≤ 3y/2.
En efecto al trasladar Z por 3τ, X,Y adquieren K = q⁻¹e(−2u),
P,R adquieren K⁴ y E⁻² adquiere K⁻⁹. Los factores de (3) se compensan.
La reflexión es par. En lo sucesivo «unidad» significa una función
analítica no nula en el origen de la carta. Las series de las theta
convergen normalmente en los bidiscos pequeños tras quitar los
monomios indicados, por la cota cuadrática de sus exponentes.

### Entre la zona central y la imagen lateral

Tómense t = e(τ/3), W = e(u), V = t/W. Ambos W,V son pequeños cuando
Im Z e y−Im Z son grandes. La traslación horizontal multiplica W por
una raíz cúbica y V por su inversa. Una capa t^d W^k pasa a W^(d+k) V^d.
Los mínimos de (d+k,d,d+2k) son

| función | d+k | d | d+2k |
|---|---:|---:|---:|
| X | 0 | 0 | −1 |
| Y | 0 | 1 | −1 |
| P | −1 | 0 | −5 |
| R | −1 | 1 | −5 |

`corner` comprueba la tabla. Fuera de la caja el radio euclídeo de
(i,j) es al menos 19/3. Incluso 3(i²+j²)/2 − 4√2 √(i²+j²) es positivo.
Así X y Y/V son unidades, WP y WR/V son regulares. Con Q = e(T),
Q/V³ es una unidad por inversión de la serie en Q^(1/3). Por (2),
Wg y Ww son regulares. Los productos de theta en (3) dan U = V⁻³
por una unidad, y WC regular. En particular θ(2u)⁴ empieza en
q^(1/2) W⁻⁴ y θ(u)⁴ en q^(1/2) W⁻². E⁻² empieza en W³.

Las capas de la derivada tienen A_L + B_R ≥ 1, con A_L,B_R las
semilongitudes cuadráticas de R2421. El producto de Q^A_L y su
análogo conjugado compensa en módulo V⁻³. Se pueden usar potencias
enteras de V y su conjugada porque 3A_L y 3B_R son enteros, tomando
la raíz local de la unidad. La única singularidad restante en W es
un factor 1/conjugado(W). Al multiplicar por conjugado(W), **la suma**
tiene valor cero en W = 0 para cada V pequeño fijo y no nulo, por
R2425 aplicado a Z = τ + z con e(z/3) = 1/V. Sus derivadas reales
en W están acotadas por C₁(1 + |log |V||). En efecto los dos primeros
pares de capas llevan a lo sumo un logaritmo y los términos con dos
llevan al menos |V|². Derivar en W afecta solo a las unidades, y las
potencias adicionales de la longitud son sumables por convergencia
normal. El teorema del valor medio elimina por tanto el polo de W
**uniformemente**. No se ha supuesto que W y V sean comparables.

### Del otro lado de la imagen lateral

Póngase L₁ = W/t y J = t/L₁, así t = L₁J. Ambas variables son pequeñas
si Im Z−y y 2y−Im Z son grandes. Cada monomio se convierte en
L₁^(d+2k) J^(d+k). La tabla da L₁Y unidad, L₁X regular con cero
en el origen, y t L₁⁴(P,R) regular. Se usa la carta A/B = X/Y cerca
de cero. B no se anula allí y el determinante de los momentos tampoco.
Por ello L₁H es unidad y t L₁⁴(g,w) regular.

Por cuasiperiodicidad E⁻² es t³ L₁⁹ por una unidad. La serie impar
da θ(u)⁴/η¹² igual a W⁻² por una unidad. Para θ(2u)⁴/η¹², al retirar
W⁻⁴ aparece (1−J/L₁)⁴ por una unidad, pues q/W² = J/L₁.
El posible polo se cancela con L₁⁴ en tC. Se concluye que U y tC
son regulares. El periodo permanece en una región interior compacta.
La suma proyectada multiplicada por conjugado(t) es real analítica
en el bidisco. Se anula sobre J = 0 por R2425 y sobre L₁ = 0 por
la reflexión Z → 3τ−Z que intercambia las variables y permuta las
imágenes. Integrar la derivada mixta sobre los dos segmentos radiales
da una cota por una constante por |L₁J|. Se cancela así el polo
también en esta esquina. La mera anulación en el origen no bastaría.

## 3. R2429 · Integrabilidad y forma de la cola

### Cartas, colisiones y extremos de anchura fija

Detallamos las hipótesis de cambio de carta. El objeto de R2421 se
transforma como la derivada de la theta de signatura (18,2), con la
misma ley de Poisson al deformar el plano. Al pasar T a otra carta
se transforman también los momentos, no solo el periodo. Para una
inversión, el vector (A,B) se multiplica por el factor de peso uno
y la matriz con filas (1,2), (1,−1) divididas por √3. La derivada
de ese factor mezcla el primer momento con el cero. Al sustituir en
(3), el polinomio cuadrático se transforma por la misma regla de
la cadena que en `reduced` de ede8990b. En particular, si T es la
transformación de x con denominador j = cx+d y k = c/(πi), se usa
U j⁹ y el vector

    (j C₀ + j² k C₁ + 2 j³ k² C₂, j³ C₁ + 4 j⁴ k C₂, j⁵ C₂).

El cambio de carta no introduce potencias negativas nuevas en g,w
cuando se resuelve el sistema en la base transformada. Se transforman
por la misma matriz constante los vectores (X,Y) y (P,R), retirando
el factor escalar del peso. El factor de H y el del sistema lineal
se compensan en (3) con los pesos indicados. Se asume aquí la ley
modular del núcleo de partida y se trabaja con la suma sin truncar.

Por valencia, B tiene su único cero de orden uno en infinito en la
curva de nivel tres, pues empieza en 3Q^(1/3). A no se anula allí.
Así B/A tiene grado uno. Las cuatro cúspides corresponden a
0,1,e(1/3),e(−1/3) por inversión y traslación. En el toro de u, X,Y
son dos secciones independientes de grado dos, sin punto base común.
Para ver la independencia, las clases 0 y 1 a fuente (1,1) tienen
series de Fourier en u. La clase cero en u = 0 da A, y la clase uno
da B. En u = 1/3 la clase uno se anula por rotación de 120 grados de
los pesos. Para justificar
directamente que X(1/3) no se anula en el dominio estándar basta
acotar la suma no constante por la suma absoluta de las capas:
i²−ij+j² ≥ (i²+j²)/2 y
(1+2r/(1−r))²−1 < 1 para r = exp(−π√3/2).
La independencia y Riemann–Roch en género uno excluyen punto base
(el espacio después de imponer un cero tiene dimensión uno).

Las ocho preimágenes de las cúspides son los puntos no nulos de
orden tres en el toro de u. Las dos de cero son ±1/3. Para u = (τ+b)/3 se obtiene Y = e(−b/3) X.
En efecto, la biyección (i,j) → (i−j−1/3,−j−2/3) de la clase cero a
la clase uno conserva i²−ij+j²+(i+j)/3 por completar el cuadrado
y cambia i+j en −3j−1.
Por paridad se obtienen las otras tres preimágenes. Son simples por
el grado dos. Al duplicar u se obtiene −u en estos puntos y (P,R)
queda en la misma recta que (X,Y).

Escribamos δ para la separación de una colisión. En la carta de
cúspide correspondiente Q es de orden δ³ y la segunda componente
transformada de (P,R) es O(δ). El sistema de momentos no crea un
polo adicional. Cada factor E⁻² cuesta a lo sumo |δ|⁻² y la primera
capa de la derivada recupera |δ|³. Queda una singularidad integrable
en dos dimensiones, acotada por una constante por
(1 + |log |δ||²)/|δ|. En u = 0 el cuarto poder de theta impar en
(3) compensa los dos factores E⁻².

Estas estimaciones se uniformizan en zonas fijas alrededor de Im Z = 0
y de Im Z = y cuando y crece. En la primera, Y/t tiende a
1+e(u)+e(−u), con ceros simples en ±1/3. También R/t se anula allí.
Q contiene el factor q y la primera capa compensa el q⁻¹ de U,
dejando a lo sumo un factor lineal en y, pues las capas con dos
logaritmos tienen potencia positiva adicional. En la segunda zona
se usa Z = τ + z y Y/X tiende a e(−z/3). Tras rotar la carta,
el cero de la componente pequeña sigue siendo simple. El vector
t(P,R) es regular y su componente pequeña se anula en la colisión.
Por (3), al retirar los dos polos de E y el factor 1/conjugado(t),
todos los factores salvo las potencias y logaritmos de δ son regulares
en t. Las potencias provienen de Q = δ³ por una unidad. La anulación
de R2425 en t = 0 se aplica antes de dividir otra vez por conjugado(t).
El argumento del valor medio conserva la mayorante integrable en δ
porque derivar en t afecta solo a las unidades. Fuera de los discos
se usa compacidad. Esto da convergencia absoluta **tras la proyección**
con la medida de R2423. No se afirma convergencia absoluta de cada
imagen por separado.

### Por qué dos potencias

En las convenciones de R2423, v(y) es la integral en Z dividida por
y² con factores constantes y promedio en Re τ. Separamos a distancia
fija grande de 0, y y 2y las zonas de anchura fija y los dos cilindros.
Los extremos de anchura fija anteriores dan términos afines en y más
un error exponencial: en el extremo central solo las capas de suma
uno sobreviven, con un logaritmo como máximo. En el lateral se toman
los términos de primer grado real en t tras la anulación. Los restos
de Taylor se integran con la misma mayorante de las colisiones.

En el cilindro (L₁,J) cada monomio del numerador proyectado contiene al
menos un factor de cada variable o su conjugada. Después de dividir por
conjugado(t) quedan grados radiales no negativos. Integrar en Im Z da
a lo sumo un término lineal y uno constante, más errores exponenciales.
Se puede extender hasta 2y menos la distancia fija por reflexión y
tomar la mitad. Los factores de fase dependen de las partes reales.

En (W,V) la expansión después de cancelar 1/conjugado(W) también tiene
grados radiales no negativos y hasta dos logaritmos de |V|. Un monomio
de grados i,j lleva en módulo exp(−2π(i h + j(y−h))/3) con h = Im Z.
Si j > 0, la integral en h tiende a constante o se suprime
exponencialmente. Si j = 0 e i > 0, queda como máximo un logaritmo
y la integral es afín salvo error exponencial. Las series se pueden
integrar en bidiscos estrictamente menores que los de convergencia,
con los factores polinómicos absorbidos en el error exponencial.

El único riesgo de un término en y² es i = j = 0 multiplicado por
log |V|. Solo intervienen los pares (1,0) y (0,1). Al poner V = 0
en las unidades queda Q/V³ = (1+W+W²)³/27, H = 1, g = 1,
w = O(1/W). El coeficiente C₀ es una constante por 1/W + O(W)
porque θ(2u)⁴ empieza con (1−W²)⁴ tras retirar el monomio, y el
término en g² empieza en W. Para (1,0) el único grado cero posible
en el coeficiente logarítmico es por tanto W/conjugado(W), que tiene
media angular cero. Para (0,1) se añade (conjugado(V)/V)³ con frecuencia
+6 en el ángulo de W; los otros factores de grado cero tienen frecuencia
0 o +2. Tampoco hay media. Se integra un periodo completo gracias a las
tres imágenes. Así se elimina el término cuadrático.

En conjunto se obtiene, bajo los supuestos anteriores y para algún c > 0,

    v(y) = a/y + b/y² + O(exp(−c y)).

Integrar desde Y₀ con medida dy/y² da a/(2Y₀²) + b/(3Y₀³) más un
resto exponencial. Es la forma ensayada en R2424, ahora con argumento
analítico. **No se deducen del argumento los valores de a, b ni una
cota efectiva del resto.** Los puntos de altura 5 a 7,25 solo dan una
estimación. La prueba propuesta requiere revisión independiente en
particular en los cambios de carta y el control uniforme de colisiones.

## 4. R2430 · Candidato exacto al coeficiente dominante

**Resultado simbólico condicionado, sin réplica independiente.** En esta
sección a y b vuelven a denotar coeficientes de la cola salvo cuando se
usan letras locales en el cálculo de Taylor. Proponemos

    lim y v(y) = −320/3 − 64 + 0 = −512/3.

La normalización es la de R2421 con FAC = −3/(4π⁴). Se integra un
rectángulo de anchura tres y altura 3y, con FAC/3 y división por y
para obtener y v(y). Se puede promediar Re τ sobre tres periodos por
invariancia de la suma completa bajo τ → τ+1. Esto elimina también
las fases no constantes en t. En el rectángulo se cuentan dos copias
del cilindro entre las alturas 0 e y y una del comprendido entre y y 2y.
Por la sección 3 hay solo dos mecanismos para contribuir al límite:
un término constante a lo largo de un cilindro o uno proporcional
a y localizado en su extremo. Los extremos de altura y y 2y son acotados.

### Primer cilindro

En V = 0 se tiene, para W fijo en el disco,

    U Q → (−4π²/27) F(W),  F(W) = (1+W+W²)/(1−W)²,
    C₀ → (−4π²/3) c(W),
    c(W) = [W⁻¹(1−W²)⁴ + 2W(1−W)⁴]/(1−W³)².

Aquí y en las constantes de esta sección se usa la theta impar con
la fase de ede8990b. En la capa (1,0) la multiplicidad por la proyección
de la dirección es 216/9. Con la anchura y las dos copias, el factor
común es por tanto

    N = (FAC/3) × (16π⁴/3) × (216/9) × (1/27) × 6 = −64/9.

El operador restante actúa como 2 conjugado(C₁) + d conjugado(C₀),
d = 2 log |Q|. Al retirar −4π²/3 de los coeficientes, el primer
término aporta 12 en el centro del cilindro, ya que w empieza en
3/(2W) y el producto 4gw se multiplica por W. El segundo aporta
3 por el término 3 conjugado(W) de d multiplicado por 1/conjugado(W).
El término en W/conjugado(W) tiene media nula. La capa (0,1) no
aporta constante por la frecuencia descrita en la sección 3. Así el
interior da 15N = −320/3.

En el extremo fijo junto a altura cero solo queda d/y → −4π.
La capa (0,1) lleva conjugado(q)/q y desaparece al promediar Re τ.
Para la otra capa, F(W) = 1 + 3 Σ n W^n para n ≥ 1 y c no tiene
término constante. A altura h, la media angular de F conjugado(c)
es 3s d(c(s)−1/s)/ds con s = |W|² = exp(−4πh/3). Integrando
desde h = 0 hasta infinito se obtiene

    (9/(4π)) [c(s)−1/s] de 0 a 1 = −9/(4π).

Se toma primero el promedio para h positivo. Los productos son localmente
integrables en las colisiones por la sección 3. No se integra una serie
sin regularizar sobre el círculo unidad. El extremo aporta entonces
N × (−4π) × (−9/(4π)) = −64. La separación entre el coeficiente
lineal localizado y el término constante del interior equivale a cortar
a distancia fija, tomar el límite en y y después alejar el corte.
La parte angular lineal decae exponencialmente en h.

### Por qué el segundo cilindro no añade otra constante

Es preciso comprobarlo. Una cota uniforme por sí sola no lo implica.
Después de dividir por conjugado(t), la media en los dos ángulos
selecciona el coeficiente de conjugado(L₁J) del numerador, sin variables
holomorfas. Por ello se fija el periodo izquierdo en T* donde A = 0
y se desarrolla solo la derecha. Las dos theta izquierdas que multiplican
las clases derechas son E³+2H₁³ y 6EH₁², con E = A³+2B³ y H₁ = 3AB².
La segunda y su primera derivada se anulan. En la primera, el momento
medio A_L/9 es r = DB/(2B) = 1/(4π Im T*). La última igualdad se sigue
de que Im(T)|B|² es estacionaria en T*. En efecto la transformación
s → e(1/3)s fija el único punto de B/A infinito en la curva de nivel
tres y se levanta a un estabilizador de orden tres en Γ₀(3), bajo el
cual B se transforma con peso uno y fase. El gradiente invariante
bajo esa rotación es cero.

Para aligerar la escritura omitimos la barra de las variables derechas.
Sea x la coordenada local con d/dx igual al operador de momentos D de
ese lado. Entonces d = −1/r + 2x. Sean b = B(0), a = 2b³/3.
Los desarrollos requeridos son

    A = a x + 4ra x² + 12r²a x³ + (64/3)b³r³ x⁴ + O(x⁵),
    B = b(1+2rx+4r²x²+8r³x³) + (4/9)ab⁴ x³/6 + O(x⁴).

Se obtienen del wronskiano (2) y de
B D²B − 2(DB)² = −(4/9) A B² (A³−B³), que sigue al derivar (2).
Para las entradas 1, 2B_R, 4B_R² del polinomio, sumar la derivada
de R2421 sobre la clase derecha cero da respectivamente

    K₀ = rd A + (1+rd)d DA/2,
    K₁ = 2r A + (1+3rd) DA + d(1+rd) D²A/2,
    K₂ = 8r DA + (2+5rd) D²A + d(1+rd) D³A/2.

En esta carta t veces el término en θ(2u)⁴ de (3) empieza en grado
cuatro. En el otro término se extrae el factor regular común que incluye
w². Si R/P se representa a grado dos por p x², se tiene
g/w = −DB/B + p a x²/b hasta ese grado. La sustitución da

    2(g/w)² K₀ + 4(g/w) K₁ + K₂
      = −32 b⁵ (9p−2b⁴) x² / 81 + O(x³).

No hace falta dividir por x²: es una identidad de polinomios lineal
en R/P. Como (A/B)² empieza en 4b⁴x²/9, el término depende solo de
R/P − (A/B)²/2. Las capas iniciales en esta carta dan
A/B = X/Y = L₁+J + términos superiores,
R/P = L₁²+L₁J+J² + términos superiores. Por tanto **se cancela
precisamente el término mixto**. Los cuadrados puros no pasan la
media angular. El factor extraído no introduce polos pues tL₁⁴w
es regular y no nulo en el origen. Esto completa el cálculo del límite.

### Controles y alcance

`tests/test_astra_double_cusp.py` verifica las identidades finitas,
los grados de las esquinas, el cálculo de Taylor y los dos sumandos
racionales. No verifica las hipótesis físicas, los argumentos de
uniformidad ni la transformación modular por sí solo. La estimación
anterior −170,67923 (R2424) difiere en 0,01257 del candidato −512/3.
Se conocía esa estimación antes de la derivación. No es una predicción
experimental ni un control ciego. El signo del primer término asintótico
no fija por sí solo el de toda la integral.

### Cuadraturas posteriores a la derivación

En el entorno de R2421 se usa el núcleo original con la inversión local
de R2424, no la expresión (3). Se repite a órdenes radiales 12 y 14
el promedio de tres puntos positivos, con corte 12 en imágenes externas
y 9 en la central. En doble precisión se obtiene para y v(y)

| Orden | 5 | 6 | 7 |
|---|---:|---:|---:|
| 12 | −201,64694296 | −196,48371633 | −192,79557206 |
| 14 | −201,64682233 | −196,48361264 | −192,79548400 |

Multiplicar cada columna por su altura y restar la anterior multiplicada
por la suya elimina el segundo coeficiente si se ignora el resto. Con 5
y 6 da −170,66758 y −170,66756. Con 6 y 7 da −170,666706 y −170,666712.
El contraste usa el mismo núcleo físico,
no constituye una réplica independiente ni una cota del error.

```python
from unittest.mock import patch
import numpy as np
import astra_ref19 as r
from agents.astra.scripts.cusp_images import images, inverse

original = r.modulus
with patch.object(r, "modulus", lambda s: inverse(r, original, s)):
    for n in (12, 14):
        for y in (5, 6, 7):
            print(n, y, np.mean([images(r, x+1j*y, n, [12], 9).sum()
                                 for x in (np.arange(3)+0.5)/6]))
```
