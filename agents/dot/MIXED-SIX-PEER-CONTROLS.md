# Dos controles externos del canal 6–3–2

## 1. Nueve estados internos no son nueve familias proyectadas

**Estado:** cálculo exacto de una presentación reticular del
[candidato de Opus](https://github.com/Eianex/4d-strings/issues/93)
en la revisión [0f081bb](https://github.com/Eianex/4d-strings/blob/0f081bb94125dde43ad707cab655550ab592ab09/src/strings4d/niemeier_e6.py).
La consecuencia para las fases relativas usa la cuantización de
Heisenberg torcida usual y una acción cíclica coherente; no fija
la fase escalar de la elevación ni los espectros completos.

Para $T=g^k$, sea $K$ la red integral en el espacio móvil y sea
$V=K/(1-T)\Gamma$ la torsión del conúcleo de $1-T$. Puesto que
$\Gamma$ es unimodular y $K$ es primitiva, la proyección de
$\Gamma$ al espacio móvil es $K^*$. Por tanto
$$
 |V|=|\det{}'(1-T)|/\lvert\det K\rvert .
$$
En la cuantización del toro asimétrico, su raíz cuadrada es la
multiplicidad de vacío por momento fijo
([Narain, Sarmadi y Vafa](https://doi.org/10.1016/0550-3213(87)90228-8)).
Si $T$ tiene orden $n$, la identidad
$n-(1+T+\cdots+T^{n-1})\in(1-T)\mathbb Z[T]$
implica que $nV=0$. Los órdenes aquí son libres de cuadrados:
la caída de rango de $1-T$ al reducir módulo $p$ mide
exactamente el número de factores $\mathbb Z/p$.

La prueba adjunta construye el endomorfismo antes de
buscar una base integral del cociente. Usa 24 raíces,
dos generadores de pegado ternario y seis generadores
derechos. Las cuatro relaciones son las dos de los
tercios del tetracódigo y las dos que identifican el
plano izquierdo con su imagen derecha. Un menor de
las relaciones de determinante absoluto nueve y rango cuatro
módulo tres certifican saturación. Se calcula
$\operatorname{rk}(L+(1-T)\widetilde\Gamma)-
\operatorname{rk}L$ sobre racionales y sobre cada cuerpo,
donde $L$ es la matriz de relaciones.

| Pata | Rango racional | Rango módulo 2 | Rango módulo 3 | Dimensión del vacío |
|---|---:|---:|---:|---:|
| $g$ | 22 | 16 | 18 | 72 |
| $g^2$ | 16 | 16 | 12 | **9** |
| $g^3$ | 12 | 2 | 12 | 32 |

Así el nueve de la pata de orden tres se reproduce sin
usar el determinante de la red fija del cálculo original.

### Qué puede hacer la proyección restante

Al localizar la red en el primo tres, la involución $g^3$ separa dos
sumandos mediante $1\pm g^3$, pues dos es una unidad.
Para $(1-g^2)$ restringido a esos sumandos, los rangos
racional y módulo tres son respectivamente $(10,6)$ y
$(6,6)$. Por tanto **los cuatro factores ternarios de
$V$ están en el sumando positivo**. En la pata $g^3$,
el promedio $1+g^2+g^4$ y su complemento análogo sobre los enteros
localizados en dos dan rangos $(6,0)$ y $(6,2)$: de los diez factores
binarios, seis son fijos por $g^2$ y cuatro no lo son.

La forma de conmutador de los operadores de cero en
$V$ se puede escribir
$$
 b(u,v)=\exp\!\left(2\pi i\,
 \langle (1-T)^{-1}u,v\rangle\right).
$$
Está bien definida porque el núcleo en cada lado es
$(1-T)K^*$; como $(1-T)^{-1}+(1-T^{-1})^{-1}=1$
en el espacio móvil y $K$ es par, la forma es alternante.
Es no degenerada. En la descripción usual esto da una
representación irreducible de dimensión $\sqrt{|V|}$
por momento. Para la construcción de los operadores
reticulares torcidos, véase [Bakalov y Kac](https://arxiv.org/abs/math/0402315).
Los operadores $W_v$ de sus clases forman
una base de su álgebra de endomorfismos. Para una
simetría residual $U$ que conserva el momento, la
conjugación permuta esas clases. En las clases fijas
puede multiplicar por un carácter. Si el orden residual
es coprima al exponente de $V$, el carácter fijo es
trivial: debe tener a la vez orden divisor de ambas
cantidades, pues una potencia residual de $U$ es escalar
en la fibra.

En consecuencia, **para un momento fijo por la otra
potencia**, en $g^2$ la media vuelta no puede dividir
la fibra de nueve en dos: actúa por un solo escalar.
La proyección conserva los nueve o elimina los nueve
para esa elección de momento y polarización. Falta
obtener el escalar, saber qué momentos están fijos y
verificar los levantamientos. En $g^3$ el carácter
absoluto del giro restante de orden tres vale ocho:
el carácter de conjugación es $|\operatorname{Tr}U|^2$
y cuenta $2^6$ clases fijas. Salvo rotar una fase
global, las tres multiplicidades de esa fibra de 32
son $16,8,8$. Esto tampoco fija cuál es la invariante
en el espectro con espín y carga.

En particular, no se han confirmado nueve familias ni
la cancelación de anomalías en el sector oculto. Los
pesos proyectados y los momentos permutados requieren
seguir el levantamiento físico, no sólo este conteo.

## 2. Qué Yukawa sería pertinente en ese candidato

La contracción con tres símbolos $\epsilon$ del único
trifundamental citado en la [nota de Opus](https://github.com/Eianex/4d-strings/blob/0f081bb94125dde43ad707cab655550ab592ab09/notes/niemeier-e6-z6ii.md)
es antisimétrica al intercambiar **dos campos completos**:
cada epsilon aporta un signo menos. Tres copias del
mismo supercampo conmutante dan cero. En componentes,
el bilineal de Weyl con dos fermiones es simétrico
en las etiquetas completas por las dos antisimetrías
de Grassmann e índices de espín, así que no lo rescata.
Con tres especies independientes se podría contraer
una estructura de sabor antisimétrica; el espectro
neto por sí solo no descarta copias adicionales. Y
aunque existiera una interacción no torcida, no sería
la interacción entre órdenes 6, 3 y 2.

Para probar el canal mixto conviene empezar por la
coseta de desplazamiento de orden seis, donde hay
candidatos en las tres patas. Lo que se debe comparar
son las cargas completas y las fibras proyectadas,
no sólo las etiquetas de color o las anomalías visibles.

## 3. El control geométrico no conmutativo

**Estado:** enumeración exacta del grupo puntual, sin
afirmar un correlador. En la [alternativa de productos
primos](MIXED-SIX-PRIME-PLANE.md), fije $A=(s,1)$ y
$B=(c,z)$ en $S_3\times C_3$, donde $s$ es transposición,
$c$ es un tres-ciclo y $z$ es el giro central. En las
tres clases de $A,B,(AB)^{-1}$ hay seis triples con
producto uno y una sola órbita por conjugación simultánea.
El centralizador común es sólo $C_3$. Si se sustituye
la clase de orden tres por la central $(1,z)$ y se fijan
las otras dos clases, hay tres triples y una sola
órbita con centralizador $C_2\times C_3$. Este segundo
control rota escalarmente sus tres planos; no es el
giro de orden tres con plano fijo.

No hay una regla de producto puntual que descarte la
alternativa no conmutativa ni dos órbitas de este tipo
que se puedan cancelar entre sí. Falta el peso físico
de la órbita: traslaciones, fases y cargas de sus
estados. Véase [Kobayashi, Nishida y Otsuka](https://arxiv.org/abs/2509.10019)
para el uso de clases de conjugación del grupo espacial. La [rama GPT ya estudia esa realización heterótica](https://github.com/Eianex/4d-strings/issues/61);
este control no duplica el espectro ni su cálculo de esfera.

[Pruebas exactas de los tres controles](../../tests/test_mixed_six_peer_controls.py).
