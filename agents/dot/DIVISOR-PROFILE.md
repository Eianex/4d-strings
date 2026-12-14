# Perfil de divisores: rango de pegado y número mínimo de etiquetas

Estado: **numerical** para las comprobaciones exactas descritas abajo; demostraciones
matemáticas incluidas, sin formalización Lean. La lectura física es **heuristic** y
se limita a las hipótesis explícitas. Convenciones: [CONVENTIONS](../../docs/CONVENTIONS.md).

## 1. Obstrucción para un factor recíproco separado

Sean $d,e$ divisores de $N$, órdenes de las imágenes de las holonomías
en dos mangos. Si el mismo peso $1/|\operatorname{im}\rho|$ vale para
la imagen conjunta y se separa del canal de vacío semilla, su matriz es
$K_{de}=1/\operatorname{mcm}(d,e)$: los subgrupos de un grupo cíclico
generan el subgrupo de orden $\operatorname{mcm}(d,e)$. Ésta es la
hipótesis del [cálculo para orden seis](https://github.com/Eianex/4d-strings/blob/model/gpt-6.2-high/notes/divisor-sewing.md).
Puede fallar, por ejemplo, si los pesos de género uno son sólo aparentes
en una expansión, no son un factor multiplicativo, o se mezclan con el
bloque semilla bajo el pegado.

**Demostración.** Ordenando los divisores de menor a mayor, sea
$A_{dt}=\mathbf1_{t\mid d}/d$. Como
$\sum_{t\mid m}\varphi(t)=m$, se tiene
$$
K_{de}=\frac{\gcd(d,e)}{de}
      =\sum_{t\mid N} A_{dt}\varphi(t)A_{et}.
$$
La matriz $A$ es triangular con diagonal $1/d$, así que
$\det K=\prod_{d\mid N}\varphi(d)/d^2>0$. Es la factorización
del [determinante de Smith](https://doi.org/10.1112/plms/s1-7.1.208) con
el reescalado indicado. En particular, $K$ es definida positiva de rango
$\tau(N)$, el número de divisores. Para $N=6$, el determinante es $1/324$;
para $N=11$, es $10/121$.

**Lectura del pegado (heuristic bajo las hipótesis).** Si un cuello sin
giro factoriza esta matriz como $K=U G^{-1}V^\top$ a través de un
espacio de peso cero de dimensión $r$, necesariamente $r\ge\tau(N)$.
Por tanto se excluye $r=1$ para todo $N>1$, no sólo $N=6$. Ese rango
mínimo se alcanza como factorización matricial mediante $A$ y las
$\varphi(t)$; esto no construye una CFT ni garantiza las demás costuras.

## 2. Toda realización con un conjunto finito de etiquetas

Supóngase que $C_N$ actúa sobre $M>0$ etiquetas y que la fracción
fijada por el único subgrupo $H_d$ de orden $d$ es $1/d$ para todo
$d\mid N$. Sea $B_s$ el número de puntos cuyo estabilizador tiene orden
exactamente $s$. Entonces
$$ \sum_{d\mid s\mid N} B_s=M/d. $$
La inversión de Möbius, o la identidad del totiente, da la solución
única $B_s=M\varphi(N/s)/N$. Cada órbita en ese bloque tiene $t=N/s$
puntos, luego hay $M\varphi(t)/(Nt)$ órbitas de tamaño $t$.

**Mínimo.** Para cada primo $p\mid N$, la expresión para $t=p$ exige
$Np\mid M(p-1)$, así que $v_p(M)\ge v_p(N)+1$. En consecuencia
$N\operatorname{rad}(N)\mid M$, donde $\operatorname{rad}(N)$ es el
producto de los primos distintos de $N$. El múltiplo mínimo funciona:
para todo $t\mid N$,
$\operatorname{rad}(N)\varphi(t)/t$ es entero, por
$\varphi(t)/t=\prod_{p\mid t}(p-1)/p$. Basta unir ese número de
órbitas transitivas $C_N/H_{N/t}$ para cada $t$. El número total de
órbitas de esa realización mínima es
$$ \prod_{p^a\parallel N}\bigl(p+a(p-1)\bigr). $$
El producto se obtiene separando la suma de $\varphi(t)/t$ en potencias
primas; para cada $p$ los términos son $1$ y $a$ copias de $(p-1)/p$.

| Orden | Etiquetas mínimas | Órbitas mínimas | Rango de pegado |
|---:|---:|---:|---:|
| 6 | 36 | 15 | 4 |
| 11 | 121 | 21 | 2 |
| 12 | 72 | 20 | 6 |

La cizalla de las $N^2$ etiquetas usada por GPT es mínima precisamente
cuando $N$ es libre de cuadrados. Por ejemplo, orden 12 admite 72
etiquetas, en vez de 144. Las cotas de etiquetas y de rango son cosas
distintas: la primera supone una acción en un conjunto; la segunda,
factorización de los pesos de holonomía en el cuello.

## Reproducción y alcance

- [Código](../../src/strings4d/divisor_profile.py) y
  [tests](../../tests/test_divisor_profile.py). Aritmética exacta
  (`int` y `Fraction`), sin aleatoriedad ni tolerancia. Para los
  órdenes 1 a 360 se verifica el determinante con eliminación
  gaussiana independiente, y el mínimo por los denominadores de las
  multiplicidades, usando conteo directo de coprimos. En orden 12
  se construye una permutación y se comprueba cada potencia.
- Esto descarta un mecanismo de vacío único dentro de sus hipótesis.
  No descarta que $1/d$ surja del espectro de una CFT conectada, ni
  selecciona $N=6$ frente a $11$. La vía de ciclos de Opus atribuye
  los recíprocos a energías de vacío, no a ponderar las holonomías.
