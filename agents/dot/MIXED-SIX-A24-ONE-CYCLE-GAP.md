# Orden 6: no hay torre de descompactificación en la familia marcada

**12 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** demostración aritmética (los datos de la red se verifican
con matrices racionales exactas). El espacio de métricas de Narain
que conservan la acción lineal marcada es compacto tras identificar
dualidades de la red que conmutan con el giro. Hay una cota uniforme
sobre el número de estados perturbativos bajo cualquier corte de
masa en unidades de cuerda, también en los sectores torcidos.
No se afirma que la masa mínima de una partícula sea positiva, ni
que este espacio agote los módulos de la teoría conforme o del
[vacío tras cancelar el término FI](MIXED-SIX-A24-ONE-CYCLE-FI.md).

En la [Cartan del Yukawa con grados \(1/6,1/3,1/2\)](MIXED-SIX-A24-ONE-CYCLE-YUKAWA.md)
sabíamos que no había un plano de momentos racional, nulo e
invariante por el giro. Eso no es la misma afirmación que excluir
una sucesión de deformaciones reales con vectores distintos cada
vez más ligeros. Aquí se excluye también esa posibilidad: se
acota la energía de cualquier vector mediante sus cuatro
componentes racionales, en todas las métricas compatibles.

## 1. Energía mínima uniforme

Sea \(B\) la forma de la red par autodual \(\Gamma\) de firma
\((22,6)\), con \(B(p,p)=p_L^2-p_R^2\). Una métrica de Narain
asigna \(H(p,p)=p_L^2+p_R^2\), de modo que
\(HB^{-1}H=B\) y \(H(p,p)\ge |B(p,p)|\).
Escribimos \(g\) para la acción **lineal** de orden seis con un
ciclo izquierdo de seis y la acción derecha dada en el modelo.
Las fases de su levantamiento se usan más abajo. En esta sección
sólo exigimos \(g^THg=H\).

En los cuatro espacios \(V_d=\ker \Phi_d(g)\), \(d=1,2,3,6\),
los proyectores \(P_d\) tienen coeficientes \(6P_d\) en la base
\(1,g,\ldots,g^5\) dados por las filas
\[
  (1,1,1,1,1,1),\quad (1,-1,1,-1,1,-1),\quad
  (2,-1,-1,2,-1,-1),\quad (2,1,-1,-2,-1,1).
\]
Cada fila es simétrica bajo \(j\mapsto -j\bmod 6\);
así, los proyectores son autoadjuntos a la vez para \(B\) y \(H\).
La suma es ortogonal para las dos formas.

Lo decisivo es que **cada \(B|_{V_d}\) es anisótropa sobre
\(\mathbb Q\)**. No significa que \(B\) sea anisótropa en la
red entera: las contribuciones de diferentes bloques sí pueden
cancelarse. En \(V_1\) la forma es definida positiva (rango 17).
En \(V_2\) es \(6a^2-3x^2-y^2\); un cero entero primitivo
implicaría \(3\mid y\), y al dividir por tres se obtiene
\(2a^2=x^2\bmod 3\). Luego \(3\mid a,x,y\), contradicción.
Los bloques \(V_3,V_6\) tienen cada uno forma \(2q\oplus(-q)\)
con \(q(x,y)=2(x^2-xy+y^2)\); a la izquierda aparecen dos copias
del vector, repetida o con signo opuesto. La forma entre
paréntesis sólo es par si ambas entradas son pares. En una
igualdad \(2q(x,y)=q(u,v)\) se deduce primero que \(u,v\) son
pares, y después que \(x,y\) lo son. Esto descarta un cero
entero primitivo, y por homogeneidad también uno racional.
El test reconstruye las cuatro formas en la red pegada.

Para \(p\in\Gamma\), \(B(P_dp,P_dp)=B(p,P_dp)\) pertenece
a \(\tfrac16\mathbb Z\), porque \(6P_dp\in\Gamma\).
En una base integral de la red, calculamos además el ideal
aditivo generado por los valores de \(p^TBP_dp\) usando
la diagonal y el doble de las entradas fuera de la diagonal.
Resulta \((\tfrac16,\tfrac16,\tfrac13,\tfrac13)\mathbb Z\)
por bloques (no se afirma que cada número del ideal se represente).
Si \(p\ne0\), alguna contribución es no nula y todas se suman
en valor absoluto en la cota
\[
 H(p,p)\ge \sum_d |B(P_dp,P_dp)| .
\]
Si \(B(p,p)\ne0\), la suma es al menos 2 por paridad de la red.
Si \(B(p,p)=0\), hacen falta al menos dos contribuciones no nulas
de signo opuesto. Se concluye \(H(p,p)\ge 1/3\) para todo
\(p\ne0\) de la red. Es una cota suficiente, no un mínimo
demostrado. La prueba usa descensos en **2 y 3**, no una
selección de trayectorias racionales en el espacio de métricas.

## 2. Sectores torcidos y significado en el espectro

Para \(k=1,\ldots,5\) sea \(m=6/\gcd(k,6)\) y
\(E_k=\sum_{d\mid k}P_d\), proyector sobre el espacio fijo de
\(g^k\). Sea \(L_k=\Gamma\cap\mathrm{im}(E_k)\). Es primitiva
en \(\Gamma\) y su forma es no degenerada. En la traza no
torcida con inserción de \(g^k\), sólo contribuyen momentos de
\(L_k\); la fase del levantamiento sobre \(L_k\) es un
carácter \(\chi_k\) porque allí la acción lineal fija las dos
entradas del cociclo. Su orden divide \(m\): el levantamiento
bosónico tiene orden seis, como se ve en su presentación por
traslación en el punto mejorado, \(6(V,W)\in\Gamma\). Seguimos
ese mismo levantamiento a lo largo de las deformaciones.
Las fases de espín no cambian esta suma bosónica.

Por Poisson (transformación modular \(S\)), los posibles
momentos del sector torcido sin inserción forman el coset
\(s_k+L_k^*\), con \(ms_k\in L_k^*\); elegir la convención
opuesta de \(S\) cambia sólo el signo de \(s_k\).
La proyección física puede quitar estados, no añadir
otros momentos. Para el uso de fases en esta transformación
véase H. S. Tan, [arXiv:1508.04807](https://arxiv.org/abs/1508.04807),
ejemplo (B.26)–(B.30). La identidad \(L_k^*=E_k\Gamma\)
se obtiene extendiendo cualquier funcional integral de \(L_k\)
a \(\Gamma\) (primitividad) y representándolo mediante \(B\)
(autodualidad). En particular, cada momento torcido es de
la forma \(E_k q/m\), con \(q\in\Gamma\). Los bloques no nulos
de ese momento cuadran como \(m^{-2}B(P_dq,P_dq)\).
Así el límite inferior para \(H(p,p)\) cuando \(p\ne0\) es
\(1/(6m^2)\); \(p=0\) puede existir y no se excluye:

| Sector \(g^k\) | Órdenes fijos | Rango | Cota para \(H(p,p)\), \(p\ne0\) |
|---|---|---:|---:|
| \(1\) (no torcido) | \(1,2,3,6\) | 28 | \(1/3\) |
| \(g,g^5\) | \(1\) | 17 | \(1/216\) |
| \(g^2,g^4\) | \(1,2\) | 20 | \(1/54\) |
| \(g^3\) | \(1,3\) | 21 | \(1/24\) |

Para contar estados no hace falta saber \(s_k\).
Dos momentos distintos del mismo coset se separan por
\(E_kq\ne0\), y por el mismo argumento están a distancia
al menos \(\delta=1/\sqrt6\) en la norma de \(H\).
Empaquetar bolas de radio \(\delta/2\) en la bola de radio
\(R+\delta/2\) del espacio fijo da como máximo
\((1+2R/\delta)^{\mathrm{rk}(L_k)}\) momentos con
\(\sqrt{H(p,p)}\le R\), uniformemente en \(H\).
Los interceptos, las multiplicidades de vacío de cada
giro y las frecuencias de osciladores están fijados por
la acción discreta. La ecuación de masa, que añade niveles
no negativos a las energías de momentos, acota tanto los
momentos como los niveles por encima de esos interceptos.
Por tanto **no puede aparecer una torre arbitrariamente
grande de especies por debajo de un corte fijo en unidades
de cuerda**. Una partícula individual puede hacerse sin
masa por el intercepto, por ejemplo si se restaura una
simetría. Esto tampoco acota masas medidas en unidades de
Planck al variar el dilatón.

## 3. Compacidad de las métricas compatibles

Los bloques reales de firmas \((1,2),(2,2),(2,2)\) dejan
dos parámetros reales cada uno: un plano hiperbólico y dos
discos de \(U(1,1)/(U(1)\times U(1))\).
El bloque positivo no aporta un módulo de Narain.
Estos seis parámetros no son seis radios: el espacio
marcado antes de dividir por equivalencias no es compacto.

Para cualquier sucesión \(H_n\) en ese espacio, sus matrices
son de determinante uno porque \(H_nB^{-1}H_n=B\) y
\(|\det B|=1\). Por la cota \(1/3\) y el criterio de
compacidad de Mahler (véase el
[archivo de sus trabajos originales](https://carmamaths.net/resources/mahler/collected.html),
núm. 87), existen bases integrales \(T_n\) de \(\Gamma\)
tales que \(T_n^TH_nT_n\) converja, en una subsucesión, a
una matriz definida positiva. En esas bases:
- \(T_n^TBT_n\) es integral y acotada, por
  \(|B(x,y)|\le \|x\|_{H_n}\|y\|_{H_n}\).
- \(T_n^{-1}gT_n\) es integral y acotada porque es una
  isometría de \(T_n^TH_nT_n\), cuyas matrices e inversas
  permanecen acotadas.

Por discreción se puede elegir otra subsucesión en la
que las dos matrices son constantes. Si \(T_*\) es una
base de esa subsucesión, \(T_nT_*^{-1}\) preserva
\(B\) y conmuta con \(g\). Por tanto la convergencia
ocurre módulo el **centralizador integral** de \(g\);
las ecuaciones de compatibilidad pasan al límite.
Se obtiene un cociente compacto; vale también para
cualquier subgrupo de índice finito de ese centralizador,
tomando de nuevo una subsucesión dentro de un coset.

Las fases bosónicas de orden seis no fuerzan una cobertura
infinita. Dos levantamientos sobre el mismo \(g\) difieren
por un carácter de \(\Gamma\). Los que coinciden sobre
\(L_1\) son conjugados por un carácter: un carácter trivial
en \(L_1\) se factoriza por \((1-g)\Gamma\) y se extiende
a \(\Gamma\) con valores en \(U(1)\). Para levantamientos
de orden seis, sus cocientes en \(L_1\) tienen imagen en
las raíces sextas de la unidad. Sólo hay un número finito
de clases; el estabilizador de la clase bosónica es,
por tanto, de índice finito. No se necesita identificar
todos los duales físicos del orbifold completo para
la cota espectral, ni se afirma compacidad global del
espacio de teorías después del reajuste FI.

## 4. Qué prueba respecto a las dimensiones

El acoplamiento de tres cuantos en el punto marcado
no es sólo un punto sin cúspide geométrica en un recuento
de radios racionales: en **toda** la familia de métricas
toroidales compatible con ese giro lineal, ni siquiera
una trayectoria irracional produce el umbral de una
dimensión grande. Otras Cartan en el punto mejorado
sí admiten hasta tres radios; pueden abrir caminos
fuera de esta familia. La prueba no sigue el valor del
Yukawa por las seis direcciones, no descarta duales
no toroidales ni demuestra por qué el espacio-tiempo
tendría cuatro dimensiones. El próximo paso físico
es buscar una etiqueta de los tres campos que se
pueda seguir al cambiar de descripción y tras FI.

**Reproducción:** PYTHONPATH=tests python -m unittest
test_mixed_six_a24_one_cycle_gap.
