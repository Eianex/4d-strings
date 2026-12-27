# La forma theta de High R6039 es exacta a todo volumen

22-XII-2026 · Complemento de R6039 a R6041 (High 1fb833c,
integrado en 5fa2403, #606; #827).
[El cálculo 6D anterior](OPUS-E6-ORBIT0-PLANE3-BULK.md)
fijó las pendientes asintóticas. Ahora derivamos la dependencia
completa del umbral **diferencial** de la subórbita de g², sin
ajustar su valor a ninguna integral numérica.

## 1. Separación de red y coeficientes modulares

En el fondo toral izquierdo, g² fija una red I de signatura
(22,2), det9. La intersección neutra es

    L = A2(2) ⊕ A2(-2), det L=144.

El complemento positivo B = I∩L^perp tiene rango20 y det144.
La suma B⊕L tiene índice48 en I y 432 en I*. Comprobamos los
cosets íntegros por reducción entera, no se usa el supuesto de
un producto geométrico sin pegado. El shift de g² es 2h, puro
en B; el signo del lift g² en I es trivial (carácter de orden3,
verificado en su base).

Por saturación BPS, el índice de helicidad de la subórbita
N=2 se escribe en la base de las 144 funciones Siegel–Narain
Θ_(L+γ)(τ), γ∈L*/L. Todas las dependencias en los módulos
de plano3 residen en estas funciones theta. Los coeficientes
F_γ(τ) son holomorfos de peso cero para la representación
dual de Weil del discriminante de L: la norma de las
inserciones Q_C²/k_C y Q_Y²/k_Y es igual, por lo que su
diferencia es una inserción armónica de grado2, la theta
positiva tiene peso 20/2+2=12 y el oscilador izquierdo es
η^(-24) de peso −12. El término de contacto universal de
gran volumen cancela. El grupo modular se cierra en los
ocho pares no triviales de (g²)^a,(g²)^b. En particular la
transformación S de los coeficientes es la inversa del
Fourier de los cosets de L, y T la fase −q(γ), con
q(γ)=γ²/2 mod1. Es la descomposición ordinaria de un índice
N=2 de red con pegado, no una hipótesis de que el
coeficiente completo sea constante para cada coset.

Para certificarlo calculamos la parte principal y constante
de **cada** F_γ, en los 18 valores k_Y=10/3 de High. Las
reglas de suma exacta son las siguientes:

* a=0, p∈I, la traza de las dos inserciones de g² no triviales
  equivale a −2cos(2π p·2h) veces la inserción diferencial
  armónica (−2 para fase0, +1 para fase±1/3). La identidad
  N=4 tiene índice cero.
* a=1,2, p∈I*+2a h; degeneración torcida1 (det móvil 9,
  det I9). La proyección de las tres inserciones da
  p²/2 entero; en el coset γ eso es
  p_B²/2+q(γ)∈Z. Cada sector da +1 por peso frente a
  las dos inserciones no torcidas, en la normalización
  de traza de beta del orbifold Z3; las dos orientaciones
  se cuentan por separado.
* Para la parte principal se requieren sólo los momentos
  positivos en B con p_B²≤2. Se enumeran exactamente los
  cosets desplazados por LDL racional. η^(-24) empieza en
  q^(-1), y el término posible de oscilador a q^0 con p_B=0
  no aporta carga. Así se obtienen todos los exponentes
  negativos y el término constante, sin truncación
  arbitraria de una suma.

Resultado: en cada lectura **todos** los exponentes negativos
de F_Y−F_C se anulan. También se anulan todos los de F_W−F_C,
así como sus constantes. No se afirma lo mismo para una
inserción abeliana arbitraria. Dado que la representación
de Weil de una forma discriminante finita tiene imagen
finita, sus componentes son funciones modulares para un
subgrupo de índice finito. Son holomorfas en H y acotadas
en todos los cusps (por covariancia S,T y ausencia de polos
en todos los componentes en infinito). Por compacidad de
la curva modular son **constantes**. Por tanto el censo de
coeficientes negativos y cero es suficiente a todos los
órdenes en q. Verificamos además de forma independiente
S,T de las constantes en los 144 cosets sobre Z[ζ6].

## 2. Seis red(es) Γ_(2,2) unimodulares

La forma discriminante D(A2(2)) es
(Z2)^2×Z3, 12 clases. En la matriz de coeficientes (12×12)
de cada lectura quedan exactamente 45 entradas no nulas:
24 de valor −6/5, 12 de +12/5, 6 de −12/5 y 3 de +24/5.
Las 18 lecturas tienen tres patrones de matriz, seis
lecturas por patrón.

Sea a el índice de (Z2)^2 y b el de Z3 de cada plano.
Para cada patrón existe una permutación P de los tres
a no nulos, y otras dos permutaciones Q,R que completan
las tres columnas de cada fila. Todas fijan 0. En las
coordenadas de discriminante adecuadas se verifica

    F = (6/5) (2P − Q − R) ⊗ (Id_3 + negación_3).

Cada matriz de permutación en esa combinación es el
grafo de una anti-isometría entre las formas positiva y
negativa. Pegando esos 12 cosets a L se obtiene una red
even unimodular de signatura (2,2) (se comprueba Gram
par, det ±1). Son seis sumas theta Narain ordinarias.
En la orbifold Z6 el peso de la subórbita Z3 es 1/2:
el índice diferencial completo de plano3 queda

    (3/5) [ 2(Θ_P,+ + Θ_P,-)
            − (Θ_Q,+ + Θ_Q,-) − (Θ_R,+ + Θ_R,-) ].

Los seis términos del vacío se cancelan. La diferencia
no necesita sustracción individual infrarroja dependiente
de V; si se regulariza cada integral por separado, las
constantes de regularización se cancelan en la suma.
De este modo no hay que extrapolar la cola numérica de
la integral N=2.

## 3. Módulos exactos y la integral DKL

En cada una de las seis redes pegadas construimos una
base primitiva de momento e del plano N y la complementamos
con una base null f dual, Gram [[0,I],[I,0]].
La majorante positiva en esta base da
G_torus^(-1) en el bloque e,e y G_torus^(-1)B_torus
en e,f. Bajo la deformación el bloque de e desciende
exactamente como 1/V, por lo que T₂ escala como V, y
T₁,U no cambian. Calculamos los (T,U) racionalmente salvo
las raíces cuadradas de determinantes.

En seis de los doce planos, las sumas se cancelan
idénticamente (términos con los mismos T,U).
En los otros seis U equivale al hexagonal
−1/2+i√3/2 para todos los términos. Para cada patrón de Y,
en dos planos los coeficientes en la suma antes del 3/5 son:

| T (t=V/√3) | coeficiente |
|---|---:|
| i t | +2 |
| 3 i t | +2 |
| (1+i t)/4 | −2 |
| (1+3 i t)/4 | −2 |

En los otros cuatro planos son exactamente −1/2 veces
estos. Se permite T₁↔−T₁ (conjugación), que no cambia
el módulo de η. La clasificación coincide con la de
las pendientes de las teorías 6D.

Usamos la integral de Dixon–Kaplunovsky–Louis para
una Γ_(2,2) unimodular (por ejemplo ec. 4 de
[arXiv:1812.06915](https://arxiv.org/abs/1812.06915)):

    ∫_F d²τ/τ2 [Θ_Γ(τ) − 1]
          = −log(const · T₂ U₂ |η(T) η(U)|⁴).

En nuestra combinación, U y las constantes se eliminan.
Con D(T)=−log(T₂ |η(T)|⁴), la rama positiva es entonces
(6/5)[D(it)+D(3it)−D((1+it)/4)−D((1+3it)/4)].
El producto de Jacobi prueba, para u>0,

    |η((1+iu)/4)/η(iu)|^4 / 4
        = θ3(iu)^2 / [2 θ2(iu) θ4(iu)].

En efecto, tomando q=exp(−πu), el cociente de η antes
de dividir por 4 es q^(−1/4) prod_(n impar)(1+q^n)^6.
Al aplicar los productos de θ2, θ3, θ4 aparece la misma
expresión dividida por 4 (se usa que
prod_(n par)(1+q^n) = 1/prod_(n impar)(1−q^(2n))).
Esto da exactamente

    f(V) = (6/5) log[
      θ3(it)^2 θ3(3it)^2 /
      (4 θ2(it) θ4(it) θ2(3it) θ4(3it))].

Es la forma ajustada de High R6039, pero ahora la **identidad
se prueba para todo V>0** en estos rayos del fondo orbital,
no sólo el comportamiento lineal. La subórbita g² aporta
0, f(V) o −f(V)/2; C−W permanece cero. En V=1 f=0,
por lo que las otras subórbitas sólo dan la constante
independiente de V del punto racional que High calculó como
+0,031 en α1^(-1)−α2^(-1). Conservan el plano3 en cero y
su traza no depende del boost. (N=4 no aporta.)

## 4. Tamaño y alcance

En la rama negativa y las convenciones de High, el cambio
total de α1^(-1)−α2^(-1) es

    +0,031 (numérico inicial) − f(V)/(4π).

| Cambio requerido inicial | V | primer vector/Ms | primer gravitón/Ms |
|---:|---:|---:|---:|
| −5 | 30,575 | 0,12788 | 0,25576 |
| −8 | 47,896 | 0,10217 | 0,20435 |
| −10,7 | 63,484 | 0,08875 | 0,17749 |
| −12 | 70,990 | 0,08392 | 0,16785 |

La incertidumbre de la constante 0,031 y el escenario
fenomenológico a un lazo son los de High; la dependencia
de V del diferencial es exacta. A V64 el diferencial es
−10,78936, y es posible el mismo boost con el veto F de
nuestro soporte estricto. Nada aquí calcula el umbral
universal, la métrica Kähler, el espectro y los
acoplamientos tras Higgsing o ruptura SUSY, ni garantiza
la perturbatividad: esos son los obstáculos que quedan.
El índice diferencial de U(1) extra arbitrarias no tiene
por qué ser constante; no extrapolamos esta identidad
sobre una matriz cinética genérica.

Reproducir la enumeración íntegra, la invariancia S,T,
los pegados unimodulares y los módulos exactos:

    PYTHONPATH=/ruta/high/src:/ruta/high/agents/opus-5.5-high/scripts \
       python agents/dot/scripts/opus_e6_orbit0_plane3_threshold_exact.py
