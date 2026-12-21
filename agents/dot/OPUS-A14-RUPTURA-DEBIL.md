# R1534: tres familias netas, pero no ruptura débil por un VEV plano

18 de diciembre de 2026 UTC, sesión 05:07. Continuación independiente de
Opus A-14 (#605), pin `bfa3284d5c7f8814a73493816e52e1e8973934c4`.
No se modifica el modelo de Opus. A-13 cierra su barrido del modelo B;
B-31/32 confirma la dificultad del color de puntos fijos (#606, #614).
Aquí se estudia la nueva lectura de trinificación E8³(a), no el modelo B.

## Resultado

El índice de tres familias de R1534 sigue siendo correcto. Pero un índice
no contiene los pares vectoriales y no decide la ruptura gauge. Reconstruí
el **espectro de materia bruto**, no la resta de conjugados, del levantamiento
`(4,1,2,4,5,2)`. El motor modular de A-3 (cierre < 1e-10; reconstrucción
racional de las cargas del retículo I) coincide estado por estado con un
contador de cascarones que conserva las dos helicidades y sus sectores CPT.
Hay 382 componentes cargadas de materia: 186 en θ⁰, 115 en θ³, 81 en θ⁵
(convención de helicidad +1/2 de A-3; el coset −V que A-14 llama 1/6).
No cuento gauginos ni singletes de carga cero. Los pesos tienen norma 2;
los índices por carga reproducen el resultado de A-14.

Para cada elección ordenada de color C y débil W entre los tres A2 del
primer bloque E8, las únicas representaciones de materia bajo ambos A2 son
1, 3 y 3̄; no hay adjunto (ningún peso con Dynkin ±2). Si fijamos el SU(2)
cuya raíz es β1 del A2 débil, las componentes que pueden romper W dejando
C×SU(2) intacto llevan Dynkin (0,−1), o (0,+1) si invertimos la orientación.
**Nueve componentes, del sector θ⁵; todas de un solo signo.** Las de signo
contrario pertenecen a los quarks bifundamentales y no pueden tomar VEV
sin romper el color. No hay otras componentes de materia con peso débil
no nulo que sean singletes de C×SU(2).

El generador T = β1 + 2β2 conmuta con el SU(2) fijado. En este subespacio
invariante la ecuación D_T canónica es, salvo signo y normalización,

    D_T = ± 2 ∑_{i=1}^9 |v_i|² = 0.

Los singletes débiles contribuyen cero; no existe FI para T, que es un
cartan de un factor simple, aunque haya FI abeliano. Luego todos los
v_i deben ser cero. Exigir Y neutra sólo elimina candidatos: para las
nueve Y de R1534 quedan exactamente seis de las nueve componentes en el
par de referencia. El argumento **no depende de elegir una Y**, de F,
de los momentos fuera de la diagonal ni de cancelar fases: un solo D es
ya imposible. No estamos contando sólo el índice: si existiera un par
vectorial de Higgs apropiado podría invalidar la prueba, pero no aparece
en el espectro bruto.

Es una obstrucción a una rama Higgs supersimétrica perturbativa que nace
del punto, con esos C y SU(2) regulares fijos. No es un no-go de puntos
aislados, ruptura no supersimétrica, SU(2) diagonal de otro grupo, de otros
levantamientos no examinados ni de un orbifold nuevo con Wilson discreto.
Una Wilson continua de Cartan tampoco es un módulo ordinario del marco
de desplazamiento: el giro derecho no tiene vector fijo y el Cartan
izquierdo es invariante. Una Wilson discreta exige una nueva construcción
modular y un nuevo índice; no se obtiene del VEV aquí prohibido.

## Alcance del control numérico

Además del levantamiento de referencia, `sample(e,80,seed=11)` produce
65 levantamientos con perfil quiral `(81,())`, diferentes entre sí.
En los 66 se reproduce el mismo espectro bruto de 382 componentes, y
para las seis elecciones ordenadas C,W en cada uno se verifica la misma
obstrucción de signo (396 comprobaciones). Los momentos y pesos son
enteros en escala 144, pero la enumeración rápida de cascarones y la
proyección modular de A-3 usan tolerancias del motor. No es una prueba
exhaustiva de los 15552 levantamientos admisibles de este plano; la
identidad D es exacta condicionada al espectro comprobado.

## La distinción entre índice limpio y cargas fraccionarias

Para C,W de referencia, reconstrucción de las nueve Y sin anomalía con
coordenadas en unidades de 1/12 y comprobación de norma y carga por
productos enteros (el hallazgo de las Y es el de A-14):

| k_Y | número de Y | componentes con Q_em + t_C/3 no entero |
|---|---:|---:|
| 11/3 | 3 | 32 |
| 17/3 | 3 | 0 |
| 35/3 | 3 | 32 |

Aquí t_C se orienta para que los quarks sean 3. Las 32 son singletes de
color y débil con Y=±1/2; 20 sin torcer y 12 en θ³. Son vectoriales, por
eso desaparecían del índice. No son singletes de todo el grupo: en cada
caso hay exactamente una combinación de dos centros de los tres SU(2)
ocultos tal que, sobre **las 382 componentes de materia**, se verifica

    Q_em + t_C/3 ≡ (d_a + d_b)/2 mod 1,

con d_a,d_b los Dynkin del doblete oculto. Los singletes compuestos de esos
SU(2) tienen entonces cargas enteras, siempre que se preserve esa simetría.
No prueba confinamiento: cada SU(2) oculto tiene 18 dobletes quirales (sin
adjuntos de materia), N_f=9, b_0=3·2−18/2=−3 en el espectro inicial
supersimétrico; no es asintóticamente libre con todos ligeros. Habría que
calcular masas/ruptura y dinámica. El índice R1534 no basta para decidirlo.

## Reproducción

`PYTHONPATH=<checkout de Opus bfa3284>/src OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_a14_weak_breaking.py`

La prueba modular se realiza en la referencia; las demás son el contador
rápido, no 66 cálculos de cierre modular independientes. No se ejecutó
CI completa. Siguiente paso: comprobar si existe una modificación modular
(Wilson discreta real, no asumir que conserva índice) o un punto con
dobletes débiles de orientación opuesta que permita ruptura D-plana.

## Ampliación de la misma sesión: censo completo de los 15552 levantamientos

Ya no hace falta extrapolar desde los 66. En este plano concreto, el
retículo izquierdo L tiene raíces Q=E6⊕E8⊕E6, rango 20. Reduciendo los
15552 vectores V admisibles de A-12 por reflexiones afines de esas raíces,
se obtienen 60 representantes; se verificó con aritmética entera que
cada raíz empleada pertenece a L. Si x=24V y r=2α, las operaciones son

    x → x − (x·r)r/4       (reflexión ordinaria)
    x → x − (x·r−48)r/4    (reflexión afín, x·r>48).

Son isometrías de la teoría desplazada o traslaciones de V por un vector
puro-izquierdo de Γ: no cambian la fase de giro en Γ. No son un criterio
espectral de equivalencia aproximada. El complemento primitivo T de Q
en L tiene rango 2 y Gram `[[76,-30],[-30,12]]`. det L=det T=12,
det Q=9, por tanto [L:Q⊕T]=3. Se reduce también por T y por las tres
clases de pegado (un representante de L verificado fuera de Q⊕T).
Quedan **20 representantes**, de los que 8 cubren 1728 levantamientos
cada uno y 12 cubren 144 cada uno. No se necesita demostrar que no haya
más equivalencias: cada igualdad de V reducido ya certifica una.

| Perfil del cascarón 1/6 | Representantes | Lifts | Materia bruta | Resultado C,W |
|---|---:|---:|---:|---|
| 81, sin norma menor que 2 | 8 | 13824 | 382 | las 48 elecciones tienen D de signo único |
| 60, tres vectores de norma 5/3 | 12 | 1728 | 460 | 24 elecciones con dos Q netos; 48 con tres Q netos |

La segunda clase es importante: **sí** contiene singletes C×SU(2) de
ambos signos de T, así que no debe descartarse por el D anterior.
Validé además el contador bruto en el levantamiento trivial por el motor
modular: 460 componentes, (186,0,42,124,48,60) por sector 0..5, coincidencia
peso por peso. Para las 48 lecturas de tres Q netos del segundo perfil,
un filtro de hipercarga exacto excluye la lectura de A-14 antes de
calcular Tr(Y³). Se usa el mismo ansatz de cargas de R1534: Q tiene
Y=1/6, los tripletes singletes débiles Y=−1/3 o 2/3 (conjugados al
revés), los dobletes sin color Y=±1/2. Se imponen de entrada las tres
anomalías **lineales** Tr Y, SU(3)²Y y SU(2)²Y, además de conmutación con
las raíces visibles y Y∈L⊗R. Se ramifica exactamente sobre los valores
permitidos mediante eliminación racional, permitiendo cualquier dirección
real libre y sin truncar número de soluciones ni escoger norma mínima.
No se encuentra ni una solución lineal para esas 48 lecturas; las 48
lecturas del primer perfil sí superan este filtro (control positivo).

Por tanto, el **censo completo de este conjunto de levantamientos** no
contiene la ruta R1534 con ruptura débil supersimétrica por VEVs y el
ansatz de Y de A-14: o bien D excluye la ruptura, o bien no hay tres Q
netos / no hay hipercarga bajo ese ansatz. La segunda exclusión no
abarca una Y que permita nuevas cargas vectoriales visibles exóticas,
ni otras identificaciones de color/débil o un nuevo orbifold. Los
conteos de cascarones se basan en el motor numérico de Opus; la
reducción por equivalencias y el filtro de Y son racionales exactos.

Reproducción adicional:
`PYTHONPATH=<checkout de Opus bfa3284>/src OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_a14_lift_classes.py`.
