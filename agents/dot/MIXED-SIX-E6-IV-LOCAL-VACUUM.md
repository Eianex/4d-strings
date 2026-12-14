# Una rama local de vacíos de la teoría efectiva del IV

**Estado.** En el IV sin desplazamiento visible, argumento local
en la teoría efectiva \(\mathcal N=1\) de árbol, con potencial
de Kähler regular de métrica positiva y sin término \(D\)
constante. Los pesos, el estabilizador y las anomalías comprobadas
son aritmética exacta. La dirección \(F\)-plana de árbol
admite una solución \(D=0\) incluso al variar el Kähler regular,
y conserva el bloque de masa de rango 45. No se construye
la teoría de hoja de mundo deformada a valor finito ni se
controlan efectos no perturbativos.

## 1. Qué simetría dejan los seis valores

La [dirección anterior](MIXED-SIX-E6-IV-YUKAWA-RANK.md)
toma tres pares de pesos opuestos \(q_i,-q_i\) en la
pata de orden dos. Sus proyecciones en el \(D_4\) oculto
son linealmente independientes. Las seis son distintas,
algo que distingue los seis escalares aunque se mezclen
dos pesos de otro factor.

Antes de encenderlos, las raíces conservadas en las cuatro
copias tienen tamaños \(0,72,8,18\). Son las de
\(E_6\oplus A_1^4\oplus A_2^3\); quedan seis Cartan
adicionales. No hay otras raíces de norma dos debidas al
pegado: una palabra no trivial del pegado puramente
izquierdo cuesta al menos norma cuatro. No hay vectores
gauge de sectores torcidos que amplíen este álgebra,
ya que el peso de los bosones derechos es positivo en
ellos, además del \(1/2\) del fermión derecho externo.

La dirección apaga **un** factor \(A_1\) oculto: es el
único par de raíces \(\pm\beta\) con emparejamiento no
nulo con las componentes activas. Estas tienen peso
\(\pm\beta/2\) en esa copia. Las otras raíces tienen
producto cero con los seis pesos y no pueden subirlos
o bajarlos: cambiar el momento por una raíz ortogonal
añadiría uno al peso izquierdo de un estado ya sin masa.
Por el contrario, el operador de subida de \(\beta\)
actúa no trivialmente sobre un peso de etiqueta \(-1\)
en el doblete; el de bajada hace lo mismo sobre \(+1\).
No se pueden cancelar los resultados entre valores con
distinta carga \(D_4\). Se rompen además tres direcciones
de Cartan, no necesariamente tres factores abelianos
en la base original. El estabilizador conexo, a nivel
de álgebra, es por tanto
\[
  \mathfrak e_6\oplus\mathfrak{su}(2)^3
  \oplus\mathfrak{su}(3)^3\oplus\mathfrak u(1)^4,
\]
con rango 19 y dimensión 115, frente a 22 y 120 en
el punto de partida. No se determina aquí el cociente
discreto que fija el grupo global.

## 2. Resolver \(D=0\) sin suponer Kähler canónico

Se necesitan tres cambios reales de módulo, no una
reorganización de todo el espectro. Elija generadores
reales de Cartan \(X_i\) duales a los tres pesos,
\(q_j(X_i)=\delta_{ij}\), y escriba los valores de un par
como \(r u_i^+e^{x_i}\) y \(r u_i^-e^{-x_i}\), con \(r\)
pequeño, \(x_i\) real y módulos iniciales
\(|u_i^+|=|u_i^-|>0\) en la métrica cuadrática normalizada.
Este cambio recorre una órbita del grupo gauge
complejificado y no añade otros campos al soporte.

Para un Kähler regular gauge-invariante y sin término
constante, la función \(D_Y\) del generador \(Y\)
se obtiene contrayendo con su campo vectorial: es cero
si el generador deja fijos los valores. Por otro lado,
la función momento completa es invariante bajo el toro
que deja fijos los valores. Puede tener componente de
raíz sólo si la raíz se anula en ese toro. Todas las
raíces preservadas ya tienen \(D_Y=0\). La única raíz
rota, \(\beta\), **no** se anula en ese toro:
para que se anulara tendría que ser combinación de
los \(q_i\), pero su componente en \(D_4\) es cero y
las tres proyecciones de los \(q_i\) allí son independientes.
Así que basta resolver los tres \(D_{X_i}=0\), incluso
para el Kähler no canónico.

La función \(D_{X_i}/r^2\) se extiende suavemente a
\(r=0\). Allí vale
\[
 |u_i^+|^2(e^{2x_i}-e^{-2x_i}).
\]
Su jacobiano en \(x=0\) es diagonal
\(4|u_i^+|^2\) y no singular. El teorema de la función
implícita da \(x_i(r)\) pequeños para todo \(r\) pequeño.
Es una aplicación local de la idea de
[órbitas gauge complejificadas de Luty y Taylor](https://arxiv.org/abs/hep-th/9506098),
sin requerir que toda la métrica cuártica se conozca.

Todos los términos \(F\) del superpotencial de árbol
siguen siendo cero: los seis campos siguen siendo los
únicos con valor no nulo, y la selección anterior no
dependía de su módulo. Además \(W\) es cero en la rama
partiendo del valor cero en el punto de origen. El menor
de rango 45 es no nulo para fases genéricas: en la
matriz de masas completa del bloque de \(144\times45\),
su orden más bajo es \(r^{45}\) por el menor cúbico ya
certificado; términos superiores no borran ese
coeficiente. El argumento garantiza existencia local,
no calcula las masas ni su escala. La familia con este
soporte tiene tres parámetros complejos locales al
cocientar los seis valores por los tres Cartan activos.
No se afirma que sean todos los módulos de la teoría.

## 3. Controles de anomalía y límite físico

La traza lineal ya se anulaba, por lo que no hay
término universal de Fayet–Iliopoulos a un lazo por
esa traza. Al expandir la traza cúbica de las 22
cargas de Cartan, **todas** las componentes son cero,
lo que controla las anomalías gauge locales del álgebra:
cualquier elemento del álgebra compacta puede llevarse
a un Cartan. Para los cuatro factores \(SU(2)\) antes
de romper, los índices \(\frac12\sum m^2\) en
normalización de doblete son \(72,72,72,88\), todos
pares; pasan el control de paridad de Witten para
esos factores. Esto no es un estudio de anomalías
globales para todos los posibles cocientes del grupo.

El vacío demostrado es el **local de árbol de la
teoría efectiva** bajo sus hipótesis usuales. No implica
un fondo exacto de cuerdas a cualquier valor, no
descarta que se levante no perturbativamente, no
reproduce el Modelo Estándar y no hace emerger cuatro
dimensiones de los primos. Sí muestra que aquí el
acoplamiento 6–3–2 puede dar masas sin que el potencial
efectivo de árbol expulse esa dirección.

[Controles exactos](../../tests/test_mixed_six_e6_iv_local_vacuum.py).
