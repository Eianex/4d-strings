# A29/R2246: ruptura GUT por una deformación exacta de Narain

18 diciembre 2026 UTC. Complemento de #605.
Entrada `front-a-29@03266bc`; lectura de caracteres contrastada con
Astra R2303 (73d0962, #633/#634). No duplicamos su cálculo
del cúbico mixto. En vez de suponer una masa de teoría de campos,
movemos el fondo de cuerda. [Script reproducible](scripts/opus_a29_adjoint_boost.py).

## 1. Una adjunta geométrica que sí rompe al subgrupo adecuado

En la lectura de A29, la red de Cartan fija I incluye dos direcciones
ocultas y cuatro visibles; las otras dos Cartan visibles del SU6×SU2
se encuentran entre las corrientes de raíz de carga I cero. Sean
F los seis pesos restringidos (en sextos) del sector 5, en orden
lexicográfico:

    (-2,-4,-5,2), (-2,-4,1,2), (-2,2,1,-4),
    (-2,2,1,2), (4,2,1,-4), (4,2,1,2).

El doblete D del SU2 extra proyecta en ±(0,0,3,0).
La dirección Cartan S = 3(b2+b3+b5), índices 0-based en la
base **del motor** de I, evalúa F en

    (-2,-2,-2,1,1,4).

Evalúa el doblete D (y el cuarteto) en cero. Es por tanto
una dirección de la adjunta de SU6, no una componente de SU2 extra:
el sector cúbico del plano segundo contiene la adjunta de SU6
y la de SU2 con los caracteres comprobados por A29 y R2303.
La igualdad de tres y dos entradas deja SU3 × SU2; la sexta
tiene valor diferente. El SU5 usual sobre las primeras cinco
entradas da kY/k2=5/3. No se requiere escoger la particular
diagonal (2,2,2,-3,-3,0) de R2246, que en este Cartan
restringido no es pura SU6.

En coordenadas de raíces E6 del primer bloque la dirección
es u=(2,-3,1,0,2,1), con u²=30. El giro g la manda al
segundo bloque (mismo signo), al tercero (signo opuesto) y
de vuelta al primero. S=u0+u1+u2. Es fija del retorno c,
y sus componentes ortogonales a S,

    L=(u0-u1, u1-u2),

tienen Gram positiva 30 A, A=[[2,-1],[-1,2]], y giro
ω=[[0,1],[-1,-1]] en la base indicada. En el A2 derecho,
la única plano real con giro de orden 3 tiene una base
R con Gram −A y **la misma** matriz ω (e0,g_R e0).
Es la dirección de corrientes de la adjunta del plano segundo,
no de los tensores de los otros dos planos.

## 2. Un movimiento de cuerda, no sólo un potencial efectivo

Se puede deformar la separación izquierda/derecha sin cambiar
la red par y autodual, la acción entera, el desplazamiento ni
el lift. En las coordenadas de (L,R) usamos el boost racional

    M(t) = [[a Id,30 b Id],[b Id,a Id]],
    a=(1+30t²)/(1−30t²), b=2t/(1−30t²).

Satisface a²−30b²=1 y por ello conserva diag(30A,−A).
Conmuta con diag(ω,ω); en el complemento ortogonal es identidad.
Si P contiene las cuatro filas L,R en la base Gamma y
G=G_L−G_R, la matriz completa es

    T = Id + G Pᵀ(P G Pᵀ)⁻¹ (M−Id)P.

Se verifican exactamente TGTᵀ=G, Tg=gT, hT=h.
Los nuevos Gram son TG_LTᵀ, TG_RTᵀ. Los caracteres de lift
originales se transportan con cambios unimodulares de las bases
reducidas de las redes fijas, **no** se reutilizan como coordenadas
numéricas en las nuevas bases. Todas las condiciones de cierre
orbifold siguen siendo las del original: la red bilineal, acción
y fases no cambian, sólo el reparto de energía L/R. El boost
conmutante constituye una familia de CFT de Narain exactas;
en el punto infinitesimal es una deformación por corrientes
abelianas, equivalente a una VEV compleja de Cartan de la adjunta.

Esto demuestra la existencia de una dirección marginal de la
adjunta y el D/F **de árbol** (sin FI radiativo) de la deformación,
no que todo valor arbitrario de la adjunta sea plano ni que
se haya seleccionado un vacío cuántico.

## 3. Espectro de un punto racional y masas

En t=1/100, a=1003/997, b=20/997, se comprueba de nuevo el
motor modular: cierre <1e-10, N=1, sin taquiones. Tabla de
todos los componentes sin masa (ambas helicidades incluidas):

| sector | antes | después |
|---|---:|---:|
| 0 | 700 | 300 |
| 1 | 144 | 144 |
| 2 | 162 | 162 |
| 3 | 160 | 160 |
| 4 | 162 | 162 |
| 5 | 144 | 144 |

Los vectores de helicidad +1 son **42 → 20**, exactamente
la pérdida de las 22 raíces de SU6 que conectan bloques de
tamaños 3,2,1. El álgebra restante es
SU3_3 × SU2_3 × SU2'_3 × U1⁶ (dos U1 visibles, cuatro
ocultas), aún más que el SM. No hay vectores de realce en
este punto. Los fermiones untwisted de helicidad +1/2 son
175 → 75: 22 gauginos, 22 componentes de la adjunta y 28
de cada uno de los dos (20,2) dejan de ser sin masa.
En los dos (20,2) hay 12 componentes supervivientes por plano,
que son u/u^c vectoriales (es decir, singletes débiles) en
esta lectura de SU5, no decenas completas.

Se obtienen **masas de cuerda reales**. Para una raíz untwisted
p pura izquierda de un bloque, el cuadrado de su proyección
sobre L es (2/3)(u·p)²/30. Su energía derecha tras el boost
aumenta en

    Δ h_R = p'_R²/2 = (30 b²/90) (u·p)².

Las raíces rotas tienen |u·p|=3 (16) o 6 (6); los dos tensores
(20,2) tienen |u·p|=3 (24 por tensor), 6 (4), 0 (12).
Las energías positivas son respectivamente 1200/994009 y
4800/994009, en unidades de peso conforme derecho.
El motor calcula directamente las desapariciones del espectro
sin masa; la fórmula muestra a dónde han ido esas vibraciones.
No es un mero acoplamiento permitido. Los estados de oscilador
Cartan y las raíces ortogonales permanecen sin masa.

## 4. Lo que la adjunta no puede hacer: separar dobletes y tripletes

Para todo t del boost, T es identidad **sobre la red fija de
g y de g², y sus espacios racionales completos**. Por ello
los sectores 1,2,4,5 y todas sus inserciones modulares tienen
las mismas masas, osciladores y fases (no sólo las cargas I).
Los 3·15bar, 3·(6bar,2), 12·6 de los sectores 2,4,5 de
R2245 quedan exactamente sin masa por toda esta familia.
En el punto t=1/100 también el sector 3 queda idéntico
peso a peso, lo verificamos pero no lo extendemos a todo t.

En particular, los nueve pares extra 5+5bar de R2245
no adquieren masa ni se separan doblete/triplete por **esta**
adjunta, aun después de la ruptura visible. Se necesitan
VEVs adicionales y coeficientes del superpotencial. Es
compatible con R2303: la adjunta sí altera las decenas
untwisted del canal mixto, por lo que no se debe calcular
la proyección ligera usando decenas completas.

## 5. Control de otras direcciones geométricas

Se reprodujeron los dos caracteres restringidos (20,2)
de R2303 de 40 componentes, incluyendo las multiplicidades
de los pesos proyectados; en plano 3 hay cuatro singletes
adicionales. Para todo Cartan geométrico, sus seis valores
v_i sobre F satisfacen

    (v0+v1)/2+v3+v4 = (v0+v1)/2+v2+v5 = 0,

y los dos valores del SU2 extra son ±(v0−v1)/2.
Enumeramos las 60 particiones ordenadas de las seis posiciones
en bloques color/tamaño 3, débil/tamaño 2, singlete/tamaño 1.
Sean los tres valores distintos a,b,c con c=−3a−2b.

| particiones compatibles | espacio de (a,b) | pesos de (20,2) que quedan exactamente cero |
|---:|---|---|
| 8 | dos parámetros | ≥12 (6 Q + 6 Qbar componentes) |
| 8 | a=−b/5 | 14 (los anteriores y 2 singletes) |
| 4 | a=−2b | 12 (u y u^c, 6+6) |
| 40 | sólo soluciones degeneradas | no dan 3+2+1 |

Los nombres Q,u se refieren a los tipos de SU3×SU2, con
la Y usual de SU5 y la elección de orientación apropiada.
Así ninguna sola dirección Cartan **geométrica** de este tipo
levanta todo el (20,2). Este cálculo de caracteres no cubre
las otras corrientes Cartan no geométricas de SU6 ni VEVs
de materia. Para la dirección de §1 se verifica además la
predicción en la CFT deformada, no sólo el carácter.

## 6. El FI sigue abierto

La traza de las seis cargas fijas, en la convención +1/2
de A29, es exactamente (−24,0,0,0,0,0) antes y después.
La adjunta es neutra en la dirección anómala; no cancela
la FI a un lazo y siguen el SU2 extra y U1 de más. Por tanto
lo que hemos construido es una familia de fondos de árbol
y una ruptura GUT comprobada, **no un vacío fenomenológico
supersimétrico**. Próximo paso: combinar la deformación
con singletes cargados de θ⁴/θ⁵ y resolver la FI, los Cartan
ocultos no resueltos, los F y las masas de los nueve pares.
